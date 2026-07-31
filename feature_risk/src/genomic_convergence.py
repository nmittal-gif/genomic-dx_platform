#!/usr/bin/env python3
# ==============================================================================
# MAIN PIPELINE EXECUTION
# Pipeline stages:
#   1. Extract NCBI GenBank gene annotations
#   2. Detect genomic biomarkers
#   3. Parse AMR and virulence genes
#   4. Integrate MOB-suite outputs
#   5. Generate genomic convergence summary

# ==============================================================================

import os
import sys
import re
import pandas as pd
import argparse
import json
import logging
from Bio import Entrez, SeqIO
from io import StringIO
from pathlib import Path
from matplotlib.colors import ListedColormap
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed

NCBI_GENE_COLUMNS = [
    "Accession",
    "Replicon_ID",
    "Gene",
    "Locus_Tag",
    "Product"
]

SUMMARY_BASE_COLUMNS = [
    "Accession",
    "Contig_id",
    "Contig_type",
    "Organism",
    "Threat_Category",
    "High_Risk_Stx_Genes",
    "Last_Resort_AMR_Genes",
    "Plasmid_type(rep)",
    "Predicted_mobility",
    "Mpf_type",
    "Relaxase_type",
    "Mge_types"
]

###############################################################################
# ARGUMENTS
###############################################################################
def parse_args():
    parser = argparse.ArgumentParser(description="High-Throughput Configuration-Driven Big-Data Aggregator")
    parser.add_argument("--hr_metadata", required=True, help="High Risk threat classification output file")
    parser.add_argument("--mob", required=True, help="Root directory holding the mob_accession repositories")
    parser.add_argument("--out", required=True, help="Output destination for the finalized biomarker repository")
    parser.add_argument("--organism", required=True, help="Name of the organism")
    parser.add_argument("--config_json", required=True, help="Path to organism-specific and biomarker rules configuration JSON file ")
    parser.add_argument("--abricate", required=True, help="Directory containing Abricate output files ")
    parser.add_argument("--chunksize", type=int, default=50000, help="Stream buffer chunk row count (default: 50000)")
    parser.add_argument("--email",required=True,help="NCBI email")
    return parser.parse_args()

###############################################################################
# CONFIG
###############################################################################
def load_config(config_file, organism):
    print("json")

    with open(config_file) as fh:
        config = json.load(fh)

    if organism not in config["organisms"]:
        raise ValueError(
            f"Organism '{organism}' not found in config"
        )

    return config, config["organisms"][organism]

def fetch_contig_genes_batch(contig_accession_pairs):
    """
    Download multiple GenBank records in a single NCBI request.
    """
    rows = []
    try:
        contig_ids = [
            contig_id
            for contig_id, accession
            in contig_accession_pairs
        ]
        accession_lookup = {contig_id: accession
            for contig_id, accession
            in contig_accession_pairs
        }
        logging.info( f"Downloading batch of "
            f"{len(contig_ids)} contigs"
        )
        handle = Entrez.efetch( db="nucleotide",id=",".join(contig_ids),rettype="gbwithparts",retmode="text")
        record_count = 0
        for record in SeqIO.parse(handle, "genbank"):   
            contig_id = record.id.split()[0]
            accession = accession_lookup.get(contig_id, "-")
            cds_count = 0
            for feature in record.features:
                if feature.type != "CDS":
                    continue
                cds_count += 1
                rows.append({
                    "Accession": accession,
                    "Replicon_ID": contig_id,
                    "Gene": feature.qualifiers.get("gene", ["-"])[0],
                    "Locus_Tag": feature.qualifiers.get("locus_tag", ["-"])[0],
                    "Product": feature.qualifiers.get("product", ["-"])[0]
                })
        handle.close()
    except Exception as e:
        print(f"Batch failed: {e}")
    return rows

def write_empty_ncbi_gene_file(output_file):
    """
    Write an empty NCBI gene annotation file with the stable downstream schema.
    """
    pd.DataFrame(columns=NCBI_GENE_COLUMNS).to_csv(output_file, index=False)
    
def extract_ncbi_genes(metadata, mob_dir, email, outdir):
    """
    Extract CDS gene annotations from NCBI GenBank records for
    high-risk genomes identified in the threat classification stage.
    Workflow:
        1. Load genomes
        2. Extract contig IDs from MOB-suite reports
        3. Download GenBank records from NCBI
        4. Extract CDS gene annotations
        5. Export NCBI_GenBank_Genes.csv
    Parameters
    metadata : str -  Path to high-risk genome metadata file.
    mob_dir : str - Root directory containing MOB-suite output folders.
    email : str - NCBI Entrez email address.
    outdir : str - Output directory for generated annotation matrix.
    Returns
        Path to generated NCBI_GenBank_Genes.csv file.
    """

    Entrez.email = email
    df = pd.read_csv(metadata)
    print(f"Major threat classification rows loaded : {len(df)}")
    cat = df.copy()
    print(f"Threat Category genomes identified: {len(cat)}")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    output_file = outdir / "NCBI_GenBank_Genes.csv"
    # -------------------------------------------------------------------------
    # EXTRACT UNIQUE CONTIG IDS FROM MOB-SUITE OUTPUTS
    # -------------------------------------------------------------------------
    contig_accession_pairs = []
    seen_pairs = set()
    print("Reading MOB-suite reports...")
    for row in cat.itertuples(index=False):
        accession = str(row.accession).strip()
        report_file = (Path(mob_dir)/ f"mob_{accession}"/ "contig_report.txt")
        if not report_file.exists():
            continue
        try:
            mob_df = pd.read_csv(report_file, sep="\t")
            if "contig_id" not in mob_df.columns:
                continue
            for contig_id in mob_df["contig_id"]:
                contig_id = str(contig_id).split()[0].strip()
                pair = (contig_id, accession)
                if contig_id and pair not in seen_pairs:
                    contig_accession_pairs.append(pair)
                    seen_pairs.add(pair)
        except Exception as e:
            print(f"Error reading {report_file}: {e}")
    print(f"Unique contig/accession pairs found: {len(contig_accession_pairs)}")
    # logging.info(f"Unique contig/accession pairs identified: {len(contig_accession_pairs)}")
    # -------------------------------------------------------------------------
    # PARALLEL DOWNLOAD OF GENBANK RECORDS
    # -------------------------------------------------------------------------
    rows = []
    print("Downloading GenBank records...")
    print(
    f"Starting parallel GenBank downloads "
    f"for {len(contig_accession_pairs)} contig/accession pairs "
    f"(max_workers=5)"
)
    # Launch multiple download workers simultaneously
    batch_size = 50
    batches = [
        contig_accession_pairs[i:i + batch_size]
        for i in range(0,len(contig_accession_pairs),batch_size)
    ]
    with ThreadPoolExecutor(max_workers=5) as executor:
        futures = {
            executor.submit(
                fetch_contig_genes_batch,
                batch
            ): batch
            for batch in batches
        }
        for future in as_completed(futures):
            result = future.result()
            if result:
                rows.extend(result)
    if rows:
        result_df = pd.DataFrame(rows)
        print(f"Total gene annotations extracted: "f"{len(result_df)}")
        result_df.to_csv(output_file,index=False)
        print(f"Output: {output_file}")
        print(f"Rows: {len(result_df)}")
        return str(output_file)
    else:
        # print("\nNo genes extracted")
        write_empty_ncbi_gene_file(output_file)
        print(f"No gene annotations extracted. Empty file generated: {output_file}")
        return str(output_file)

def safe_load_df(filepath, sep=",", usecols=None):
    """
    Safely load a tabular file into a pandas DataFrame.
    Returns an empty DataFrame if the file does not exist
    or cannot be read.
    """
    if not os.path.exists(filepath):
        return pd.DataFrame()
    try:
        return pd.read_csv(filepath, sep=sep, usecols=usecols)
    except Exception as e:
        print(f"[-] [I/O Warning] Skipping unreadable file target ({filepath}): {e}", file=sys.stderr)
        return pd.DataFrame()
       
def write_empty_convergence_summary(out, biomarker_rules):
    """
    Write and return an empty convergence summary with expected output columns.
    """
    outdir = Path(out)
    outdir.mkdir(parents=True, exist_ok=True)
    result_df = pd.DataFrame(columns=summary_columns(biomarker_rules))
    result_df.to_csv(outdir / "Genomic_Convergence_Summary.csv", index=False)
    return result_df

def normalize_accession_from_file(file_value):
    """
    Extract a genome accession from an ABRicate #FILE path.
    Returns None when the column is absent or empty.
    """
    if pd.isna(file_value):
        return None
    filename = os.path.basename(str(file_value).strip())
    if not filename:
        return None
    return re.sub(r"\.(fna|fa|fasta)$", "", filename, flags=re.IGNORECASE)

def add_scoped_gene_hit(gene_map, accession, contig, gene):
    """
    Store gene hits by accession and contig. A missing accession is kept as a
    wildcard for legacy/minimal ABRicate files that do not include #FILE.
    """
    key = (accession or "*", contig)
    gene_map.setdefault(key, set()).add(gene)

def get_scoped_gene_hits(gene_map, accession, contig):
    """
    Return accession-specific gene hits, falling back to legacy contig-only hits.
    the same contig name in different accessions does not mix gene hits.
    """
    hits = set(gene_map.get((accession, contig), set()))
    hits.update(gene_map.get(("*", contig), set()))
    return hits

def compile_biomarker_rules(biomarker_rules):
    """
    Precompile safe, lower-case regex patterns once before streaming NCBI rows.
    Empty rule lists are represented as None so they cannot match every gene.
    """
    compiled = {}
    for category, rules in biomarker_rules.items():
        product_keywords = [
            str(value).strip().lower()
            for value in rules.get("product_keywords", [])
            if str(value).strip()
        ]
        gene_prefixes = [
            str(value).strip().lower()
            for value in rules.get("gene_prefixes", [])
            if str(value).strip()
        ]
        exact_matches = [
            str(value).strip().lower()
            for value in rules.get("exact_matches", [])
            if str(value).strip()
        ]

        compiled[category] = {
            "product": re.compile("|".join(re.escape(k) for k in product_keywords))
            if product_keywords else None,
            "prefix": re.compile(
                "^(?:" + "|".join(re.escape(p) for p in gene_prefixes) + ")"
            ) if gene_prefixes else None,
            "exact": re.compile(
                "^(?:" + "|".join(re.escape(e) for e in exact_matches) + ")$"
            ) if exact_matches else None
        }
    return compiled

def deduplicate_comma_string(val):
    """
    Remove duplicate entries from a comma-separated string
    while preserving the original order.
    Example:
        "IncFIB,IncFIA,IncFIB"
        -> "IncFIB,IncFIA"
    """
    if pd.isna(val):
        return "-"
    items = [
        i.strip()
        for i in str(val).split(",")
        if i.strip() not in ["", "-", "NaN", "nan", "None"]
    ]
    seen = []
    for i in items:
        if i not in seen:
            seen.append(i)
    return ",".join(seen) if seen else "-"

def summary_columns(biomarker_rules):
    """
    Build the stable convergence summary schema, including dynamic biomarkers.
    """
    return SUMMARY_BASE_COLUMNS + list(biomarker_rules.keys())

def generate_genomic_convergence_summary(metadata,mob,ncbi_gbk,out,config_json,
                                         organism, organism_config,
                                         abricate,chunksize=50000):
    """
    Generate a contig-level genomic convergence summary by
    integrating biomarker, AMR, virulence, mobility, plasmid,
    and mobile genetic element data.

    Workflow:
        1. Load threat classification metadata
        2. Detect genomic biomarkers
        3. Parse virulence genes
        4. Parse AMR genes
        5. Parse MOB-suite outputs
        6. Merge all annotation matrices
        7. Export Genomic_Convergence_Summary.csv
    Returns
        Final genomic convergence summary table.
    """
    # Load biomarker rules from the external JSON file

    BIOMARKER_RULES = config_json.get("mobilome_genes",{})
    # logging.info(f"[-] Fatal Error: Could not load biomarker rules file: {e}")
    # sys.exit(1)
    Path(out).mkdir(parents=True, exist_ok=True)
    # -------------------------------------------------------------------------
    # STEP 1: LOAD METADATA INDEX
    # -------------------------------------------------------------------------
    print("[+] Loading high-threat genomic matrix foundations...")
    # logging.info("[+] Loading high-threat genomic matrix foundations...")
    risk_df = safe_load_df(metadata)
    print(f"Threat Category genomes loaded: {len(risk_df)}")
    if risk_df.empty:
        print("[-] Fatal Error: Master threat classification file is missing or unreadable.", file=sys.stderr)
        # logging.info("[-] Fatal Error: Master threat classification file is missing or unreadable.")
        sys.exit(1)    
    if risk_df.empty:
        print("[!] No Threat Category genomes found. Empty convergence summary generated.")
       
        return write_empty_convergence_summary(out, BIOMARKER_RULES)
    # Load organism-specific rules from config
        # risk_df["accession"] = risk_df["accession"].astype(str).str.strip()

    # -------------------------------------------------------------------------
    # STEP 2: STREAM AND VECTORIZE ANNOTATION SHEETS IN MEMORY-EFFICIENT CHUNKS
    # -------------------------------------------------------------------------
    if not ncbi_gbk or not os.path.exists(str(ncbi_gbk)):
        print(f"[-] Fatal Error: Annotation file path not found: {ncbi_gbk}", file=sys.stderr)
        # logging.info(f"[-] Fatal Error: Annotation file path not found: {ncbi_gbk}")
        sys.exit(1)
    print(f"[+] Initializing streaming vector engine (buffer size: {chunksize} rows)...")
    # logging.info(f"[+] Initializing streaming vector engine (buffer size: {chunksize} rows)...")
    valid_chunks = []
    compiled_biomarker_rules = compile_biomarker_rules(BIOMARKER_RULES)
    
    # # Stream large annotation file in chunks to reduce memory usage
    try:
        chunk_reader = pd.read_csv(
            ncbi_gbk,
            usecols=["Accession","Replicon_ID","Gene", "Product"],
            chunksize=chunksize
        )
    except ValueError as e:
        print(f"[-] Fatal Error: Annotation file is missing required columns: {e}", file=sys.stderr)
        # logging.info(f"[-] Fatal Error: Annotation file is missing required columns: {e}")
        sys.exit(1)

    for chunk in chunk_reader:
        # Clean coordinates instantly across full columns using vectorized string slicing
        chunk["Gene_Clean"] = chunk["Gene"].astype(str).str.strip().str.lower()
        chunk["Product_Clean"] = chunk["Product"].astype(str).str.strip().str.lower()
        
        # Boolean track vector array
        any_match_mask = pd.Series(False, index=chunk.index)
        # Apply biomarker detection rules (gene name, prefix, or product match)
        for category, patterns in compiled_biomarker_rules.items():
            mask_prod = pd.Series(False, index=chunk.index)
            mask_pref = pd.Series(False, index=chunk.index)
            mask_exact = pd.Series(False, index=chunk.index)

            if patterns["product"]:
                mask_prod = chunk["Product_Clean"].str.contains(patterns["product"], na=False)
            if patterns["prefix"]:
                mask_pref = chunk["Gene_Clean"].str.contains(patterns["prefix"], na=False)
            if patterns["exact"]:
                mask_exact = chunk["Gene_Clean"].str.contains(patterns["exact"], na=False)
            
            cat_mask = mask_prod | mask_pref | mask_exact
            
            # Map valid values or populate as None instantly via vectorized mask overlaying
            chunk[category] = chunk["Gene"].where(cat_mask & (chunk["Gene_Clean"] != "-"), None)
            any_match_mask = any_match_mask | cat_mask
            
        # # Keep only rows containing at least one biomarker hit
        compact_chunk = chunk[any_match_mask][["Accession", "Replicon_ID"] + list(BIOMARKER_RULES.keys())].copy()
        if not compact_chunk.empty:
            valid_chunks.append(compact_chunk)

    # Combine data fragments and aggregate vectors seamlessly
    if valid_chunks:
        filtered_master = pd.concat(valid_chunks, ignore_index=True)
        print(f"[+] Compacting features matrix (consolidating rows)...")
        agg_logic = {}
        for category in BIOMARKER_RULES.keys():
            # Vectorized group aggregator
            agg_logic[category] = lambda x: ",".join(sorted(set(str(i).strip() for i in x if pd.notna(i) and str(i).strip() != "-"))) or "-"
        # Aggregate biomarker genes at the contig level
        ncbi_gbk_summary = filtered_master.groupby(["Accession", "Replicon_ID"]).agg(agg_logic).reset_index()
        ncbi_gbk_summary.rename(columns={"Accession": "accession", "Replicon_ID": "contig_id"}, inplace=True)
    else:
        ncbi_gbk_summary = pd.DataFrame(columns=["accession","contig_id"] + list(BIOMARKER_RULES.keys()))
    # -------------------------------------------------------------------------
    # STEP 3: CONSOLIDATE MULTI-FILE STRUCTURAL MOBILOME PROPERTIES
    # -------------------------------------------------------------------------
    abricate_folder = os.path.join(abricate)
    amr_file = os.path.join(abricate_folder,"amr_results.tsv")
    virulence_file = os.path.join( abricate_folder,"virulence_results.tsv")
    #  Build contig -> high-risk virulence gene lookup table
    virulence_map = {}
    if os.path.exists(virulence_file):
        vir_df = pd.read_csv(virulence_file,sep="\t")
        high_risk_stx = [
            g.lower()
            for g in organism_config["virulence_genes"]["high_risk"]
        ]
        for _, vir_row in vir_df.iterrows():
            # Store only configured virulence genes (e.g. stx2A/stx2D)
            contig = str(vir_row.SEQUENCE).split()[0].strip()
            gene = str(vir_row.GENE).strip()
            accession = normalize_accession_from_file(vir_row.get("#FILE"))
            if any(
                target in gene.lower()
                for target in high_risk_stx
            ):
                add_scoped_gene_hit(virulence_map, accession, contig, gene)
    # Build contig -> last-resort AMR gene lookup table
    amr_map = {}

    if os.path.exists(amr_file):
        amr_df = pd.read_csv(amr_file,sep="\t")
        last_resort_patterns = [
            g.lower()
            for g in organism_config["amr_genes"]["last_resort"]
        ]
        for _, amr_row in amr_df.iterrows():
            contig = str(amr_row.SEQUENCE).split()[0].strip()
            gene = str(amr_row.GENE).strip()
            accession = normalize_accession_from_file(amr_row.get("#FILE"))
            # Store only configured last-resort AMR genes (e.g. mcr, blaCTX-M)
            if any(
                target in gene.lower()
                for target in last_resort_patterns
            ):
                add_scoped_gene_hit(amr_map, accession, contig, gene)
    results = []
    for row in risk_df.itertuples(index=False):
        accession = str(row.accession).strip()
        mob_folder = os.path.join(mob, f"mob_{accession}")
        contig_report_path = os.path.join(mob_folder, "contig_report.txt")
        mobtyper_path = os.path.join(mob_folder, "mobtyper_results.txt")
        mge_file = os.path.join(mob_folder,"mge.report.txt")
       # Build cluster ID -> predicted mobility mapping from MOB-suite output
        mobility_map = {}
        if os.path.exists(mobtyper_path):
            m_df = safe_load_df(mobtyper_path, sep="\t")
            if not m_df.empty:
                for _, m_row in m_df.iterrows():
                    m_id = str(m_row.get("sample_id", "")).strip()
                    if ":" in m_id:
                        norm_id = m_id.split(":")[-1].strip()
                    else:
                        norm_id = m_id
                    mobility_map[norm_id] = str(m_row.get("predicted_mobility","-")).strip()
        # Build contig -> MGE type mapping
        mge_map = {}
        if os.path.exists(mge_file):
            mge_df = safe_load_df(mge_file, sep="\t")
            if not mge_df.empty:
                for _, mge_row in mge_df.iterrows():
                    contig = str(mge_row.get("contig_id", "-")).split()[0]
                    mge_type = str(mge_row.get("mge_type", "-")).strip()
                    if mge_type not in ["", "-"]:
                        mge_map.setdefault(contig,set()).add(mge_type)
        
        if os.path.exists(contig_report_path):
            mob_df = safe_load_df(contig_report_path, sep="\t")
            if not mob_df.empty:
                # Process each chromosome/plasmid contig separately
                for _, mob_row in mob_df.iterrows():
                    cluster_id = str(mob_row.get("primary_cluster_id", "")).strip()
                    mobility = mobility_map.get(cluster_id,"-")
                    contig_id = str(mob_row.get("contig_id", "-")).split()[0]
                    mge_value = ",".join(sorted(mge_map.get(contig_id, [])))
                    if not mge_value:
                        mge_value = "-"
                    # Retrieve contig-specific virulence and AMR annotations
                    high_risk_stx = ",".join(
                        sorted(get_scoped_gene_hits(virulence_map, accession, contig_id))
                    ) or "-"
                    last_resort_amr = ",".join(
                        sorted(get_scoped_gene_hits(amr_map, accession, contig_id))
                    ) or "-"
                    mpf_type = deduplicate_comma_string(mob_row.get("mpf_type", "-"))
                    # Create one output row per contig
                    results.append({
                        "accession": accession,
                        "contig_id": str(mob_row.get("contig_id", "-")).split()[0],                       
                        "Contig_type": str(mob_row.get("molecule_type", "-")),
                        "Organism": organism,
                        "Threat_Category": row.Threat_Category,
                        "High_Risk_Stx_Genes":  high_risk_stx,
                        "Last_Resort_AMR_Genes":last_resort_amr,
                        "Plasmid_type(rep)": str(mob_row.get("rep_type(s)", "-")),
                        "Predicted_mobility": str(mobility),
                        "Relaxase_type": str( mob_row.get("relaxase_type(s)", "-")),
                        "Mpf_type":mpf_type,
                        "Mge_types": mge_value
                        
                    })
    result_df = pd.DataFrame(results)
    if result_df.empty:
        print("[!] No MOB-suite contig rows found. Empty convergence summary generated.")
        logging.info("No MOB-suite contig rows found. Empty convergence summary generated.")
        return write_empty_convergence_summary(out, BIOMARKER_RULES)
    # -------------------------------------------------------------------------
    # STEP 4: VECTOR JOIN MERGE MATRIX
    # -------------------------------------------------------------------------
    if not result_df.empty and not ncbi_gbk_summary.empty:
        for df_target in [result_df, ncbi_gbk_summary]:
            df_target["accession"] = df_target["accession"].astype(str).str.strip()
        # Merge functional biomarkers using accession + contig ID
        result_df = result_df.merge(ncbi_gbk_summary, on=["accession", "contig_id"], how="left")
       

    # -------------------------------------------------------------------------
    # STEP 5: FINAL OUTPUT FIELD EXPORT
    # -------------------------------------------------------------------------

    result_df.dropna(subset=["accession"], inplace=True)
    # Rename columns to your preferred display format
    result_df.rename(columns={"accession": "Accession"}, inplace=True)
    result_df.rename(columns={"contig_id": "Contig_id"}, inplace=True)
    # Dynamically build column list based on current JSON contents
    columns_order = summary_columns(BIOMARKER_RULES)
    for column in columns_order:
        if column not in result_df.columns:
            result_df[column] = "-"
    result_df = result_df[columns_order].fillna("-")
    
    summary = os.path.join(out,"Genomic_Convergence_Summary.csv")
    result_df.to_csv(summary, index=False)
    print(f"[SUCCESS] High-throughput dynamic aggregation finished. Output file generated: {out}")
    print(f"[SUCCESS] Total entries cataloged in repository: {len(result_df)}")
    return result_df



def get_amr_family(gene):

    gene = gene.lower().strip()

    if "blactx-m" in gene:
        return "blaCTX-M"

    if "mcr" in gene:
        return "mcr"

    if "blandm" in gene:
        return "blaNDM"

    if "blakpc" in gene:
        return "blaKPC"

    if "blaoxa-48" in gene:
        return "blaOXA-48"

    return None


def split_field(value):

    if pd.isna(value):
        return []

    value = str(value).strip()

    if value in ["", "-", "None", "nan"]:
        return []

    return [
        x.strip()
        for x in value.split(",")
        if x.strip()
    ]


def generate_genomic_convergence_figure(genomic_convergence_df, output_dir):
    """
Generate genomic convergence architecture figures for representative genomes.

This function identifies representative genomes from each threat category,
extracts chromosome- and plasmid-associated genomic features, and generates
publication-quality genomic architecture diagrams illustrating the convergence
of chromosomal virulence factors and plasmid-mediated antimicrobial resistance.

Workflow
--------
1. Load the genomic convergence summary.
2. Group genomes by threat category.
3. Rank and select representative genomes.
4. Identify chromosome-encoded virulence factors.
5. Identify plasmid-encoded AMR determinants and mobility features.
6. Generate genomic architecture diagrams for each representative genome.
7. Save figures to the corresponding category output directory.

Parameters
genomic_convergence_df : str - Path to the genomic convergence summary CSV file.

output_dir : str -  Directory where the generated figures will be saved.

Output
For each representative genome, a publication-quality PNG image is saved as:
    <Category_n>/<Accession>_Genomic_Convergence_Architecture.png
"""
  
    # Load input datasets required for analysis (GTRI metadata and virulence profiles)
    meta_csv = genomic_convergence_df #pd.read_csv(mettacsv)
    categories = sorted(meta_csv["Threat_Category"].dropna().unique())
    for category in categories:
        cat_df = meta_csv[meta_csv["Threat_Category"] == category].copy()
        category_dir = os.path.join(output_dir,f"Category_{category}_Genomic_Convergence_Architecture")
        os.makedirs(category_dir, exist_ok=True)
        representative = (cat_df.groupby("Accession").agg(
                amr_genes=("Last_Resort_AMR_Genes",lambda x: ",".join(
                        str(v) for v in x if str(v) != "-"
                    ).count(",") + 1
                ),
                virulence=(
            "High_Risk_Stx_Genes",
            lambda x: len(x)
        )).reset_index()
        )
        representative["score"] = (representative["amr_genes"] +representative["virulence"])
        representative = (representative.sort_values("score", ascending=False))
        selected_accessions = representative["Accession"].tolist()
        # selected_accessions = cat_df["Accession"].unique().tolist()
        selected  = []
        for accession in selected_accessions:
            acc_df = cat_df[cat_df["Accession"] == accession]
            # chromosome carrying 
            chrom_row = acc_df[
                acc_df["Contig_type"]
                    .astype(str)
                    .str.lower()
                    .eq("chromosome")
            ]
            chrom_virulence  = chrom_row[
                chrom_row["High_Risk_Stx_Genes"]
                    .fillna("-")
                    .astype(str)
                    .ne("-")
            ]
            plasmid_row = acc_df[
                acc_df["Contig_type"]
                    .astype(str)
                    .str.lower()
                    .eq("plasmid")
            ]
            plasmid_amr  = plasmid_row[
                plasmid_row["Last_Resort_AMR_Genes"]
                    .fillna("-")
                    .astype(str)
                    .ne("-")
            ]
            if chrom_row.empty and plasmid_row.empty:
                print(f"Skipping {accession}: No chromosome or plasmid features found")
                continue
            selected.append({
                "Accession": accession,

                "chrom_contig": (
                    chrom_row["Contig_id"].iloc[0]
                    if not chrom_row.empty else "-"
                ),
                "High_Risk_Stx_Genes": (
                    chrom_virulence["High_Risk_Stx_Genes"].iloc[0]
                    if not chrom_virulence.empty else "None"
                ),
                "plasmid_contig": (
                    plasmid_row["Contig_id"].iloc[0]
                    if not plasmid_row.empty else "-"
                ),
                "Last_Resort_AMR_Genes": (
                    plasmid_amr["Last_Resort_AMR_Genes"].iloc[0]
                    if not plasmid_amr.empty else "None"
                ),
                "predicted_mobility": (
                    plasmid_row["Predicted_mobility"].iloc[0]
                    if not plasmid_row.empty else "-"
                ),
                "plasmid_type(rep)": (
                    plasmid_row["Plasmid_type(rep)"].iloc[0]
                    if not plasmid_row.empty else "-"
                ),
                "mpf_type": (
                    plasmid_row["Mpf_type"].iloc[0]
                    if not plasmid_row.empty else "-"
                ),
                "Relaxase_type": (
                    plasmid_row["Relaxase_type"].iloc[0]
                    if not plasmid_row.empty else "-"
                ),
                "mge_types": (
                    plasmid_row["Mge_types"].iloc[0]
                    if not plasmid_row.empty else "-"
                )
            })
        def format_items(text, max_chars=30):
            """
            Format a comma-separated string into readable lines by wrapping
            text based on the maximum characters allowed per line.
            """
            text = str(text)
            if text in ["-", "None", "", "nan"]:
                return ["None"]
            items = [x.strip() for x in text.split(",") if x.strip()]
            lines = []
            current = ""
            for item in items:
                if not current:
                    current = item
                elif len(current) + len(item) + 2 <= max_chars:
                    current += ", " + item
                else:
                    lines.append(current + ",")   # <-- keep comma at line break
                    current = item
            if current:
                lines.append(current)
            return lines
        # =====================================================
        # VISUALIZATION
        # =====================================================
        def draw_cell(ax, cx, cy, row, is_baseline=False):
            BOX_FACE = "#fdf2f2"
            BOX_EDGE = "#b42318"
            ax.add_patch(
            patches.FancyBboxPatch((cx - 4.2, cy - 5.0),10.4,10.5,boxstyle="round,pad=0.6,rounding_size=1.8",
                edgecolor=BOX_EDGE,facecolor=BOX_FACE,lw=2.5))
            ax.text(cx, cy + 5.5, f" {row['Accession']}", ha='center', fontsize=15, weight='bold', color="#2c2c2c")
            theta = np.linspace(0, 2*np.pi, 300)
            r = 2.2 + 0.15*np.sin(6*theta)
            x = cx - 1.8 + r*np.cos(theta)
            y = cy + 2.5 + r*np.sin(theta)
            ax.plot(x, y, color="#7f8c8d", lw=2.5)
            tox = str(row.get("High_Risk_Stx_Genes", "-"))
            if tox not in ["-", "None", "", "nan", "NaN"]:
                idx = (theta > 1.2) & (theta < 2.2)
                ax.plot(x[idx], y[idx], color="#8e44ad", lw=6)
            px, py = cx + 3.8, cy + 2.0
            # plasmid ellipse radii
            a = 1.6
            b = 1.2
            # plasmid backbone
            ax.plot(px + a*np.cos(theta),py + b*np.sin(theta),color="#1f2d3a",lw=2.5)
            amr = str(row.get("Last_Resort_AMR_Genes", "-"))
            if amr not in ["-", "None", "", "nan", "NaN"]:
                t = np.linspace(0, 1.5, 50)
                ax.plot(px + a*np.cos(t),py + b*np.sin(t),color="#e74c3c",lw=7)
            is_elements = str(row.get("mge_types", "-"))
            if is_elements != "-":
                t = np.linspace(1.5, 2.2, 50)
                ax.plot(px + a*np.cos(t),py + b*np.sin(t),color="#3498db",lw=7)
            mob = str(row.get("predicted_mobility", "-")).lower()
            if "conjugative" in mob:
                t = np.linspace(3.0, 4.5, 50)
                ax.plot(px + a*np.cos(t),py + b*np.sin(t),color="#f39c12",lw=7)
            if is_elements != "-":
                is_short = ", ".join(is_elements.split(","))
                # if len(is_elements.split(",")) > 5:
                #     is_short += " ..."
            else:
                is_short = "None"
            amr = str(row.get("Last_Resort_AMR_Genes", "-"))
            tox = str(row.get("High_Risk_Stx_Genes", "-"))
            rep = str(row.get("plasmid_type(rep)", "-"))
            mob = str(row.get("predicted_mobility", "-"))
            mpf = ",".join(
            sorted(set(x.strip()
                    for x in str(row.get("mpf_type", "-")).split(",")
                    if x.strip() not in ["-", "MPF_Unknown"]
                    )))
            relaxase_type = str(row.get("Relaxase_type", "-"))
            rep_short = ", ".join(rep.split(",")[:5])
            chrom_contig = str(row.get("chrom_contig", "-"))
            plasmid_contig = str(row.get("plasmid_contig", "-"))
            # =====================================================
            # INFO BOX
            # ====================================================
            ax.add_patch(patches.FancyBboxPatch((cx - 3.0, cy - 5.0),7.8,4.5,boxstyle="round,pad=0.4",
                    facecolor="#F8F9FA",edgecolor="#2C3E50",linewidth=2)) 
            info_y = cy - 1.2
            # Chromosome section
            ax.text(cx - 2.8,info_y,f"Chromosome ({chrom_contig})",fontsize=11,fontweight="bold")
            info_y -= 0.35
            ax.scatter(cx - 2.5, info_y, s=90, color="#8e44ad")
            ax.text(cx - 2.3,info_y,  rf"Virulence: $\it{{{tox}}}$", fontsize=10,fontweight="bold",va="center")
            # Plasmid section
            info_y -= 0.60
            ax.text(cx - 2.8,info_y,f"Plasmid ({plasmid_contig})",fontsize=11,fontweight="bold")
            left_rows = [
                    ("AMR Determinants", amr, "#e74c3c"),
                    ("IS Elements", is_short, "#3498db"),
                    ("Mobility", mob, "#f39c12"),
                ]
            right_rows = [
                    ("Plasmid Replicon", rep_short, "#1f2d3a"),
                    ("Conjugation Machinery", mpf if mpf else "None", "#1abc9c"),
                    ("Relaxase Type", relaxase_type if relaxase_type != "-" else "None", "#2A7D52"),
                ]
            # ================= LEFT COLUMN =================

            left_x = cx - 2.3
            y = info_y - 0.45
            for label, value, color in left_rows:
                ax.scatter(left_x, y, s=120, color=color, edgecolor="white")
                ax.text(left_x + 0.2,y,label,fontsize=10,fontweight="bold",ha="left",va="center", color="#01060b")
                value_y = y - 0.22
                # for line in str(value).split(","):
                for line in format_items(value, max_chars=30):
                    ax.text(left_x + 0.2,value_y,line.strip(),fontsize=8,style="italic",ha="left",va="top",color="#090909")
                    value_y -= 0.22
                y = value_y - 0.15
            # ================= RIGHT COLUMN =================
            right_x = cx + 1.5
            y = info_y - 0.45
            for label, value, color in right_rows:
                ax.scatter(right_x, y, s=120, color=color, edgecolor="white")
                ax.text(right_x + 0.2, y,label, fontsize=10, fontweight="bold", ha="left", va="center", color="#050d15")
                value_y = y - 0.22
                # for line in str(value).split(","):
                for line in format_items(value, max_chars=30):
                    ax.text(right_x + 0.45,value_y,line.strip(),fontsize=8,style="italic",ha="left",va="top",color="#242222")
                    value_y -= 0.22
                y = value_y - 0.15
            if not is_baseline:
                arrow = patches.FancyArrowPatch(
                    (cx + 0.1, cy + 2.8),      # start
                    (px - 1.6, py + 0.3),      # end
                    connectionstyle="arc3,rad=0.20",
                    arrowstyle="-|>",
                    linestyle="--",
                    color="#5d6d7e",
                    lw=2.9
                )
                ax.add_patch(arrow)
                ax.text(cx + 1.1,cy + 2.8,"Functional Convergence\n→ High-Risk Phenotype", fontsize=9, weight="bold",color="#5d6d7e", rotation=-25, ha="center")
                ax.text(cx - 2.0,cy + 2.1,"Chromosome\n(Virulence)",fontsize=10,color="#8B4513",weight="bold",ha="center")
                ax.text(px,py + 0.1,"Plasmid\n(Last-resort AMR)",fontsize=10,color="#8B4513",weight="bold", ha="center")
        # =====================================================
        # RENDER PLOT
        # =====================================================
        for row in selected:
            fig, ax = plt.subplots(figsize=(18,9))
            ax.axis('off')
            if len(selected) < 1:     
                raise ValueError("Need at least one genomes to generate convergence figure.")  
            draw_cell(ax, 8, 10, row)
            ax.set_xlim(0, 24)
            ax.set_ylim(3,17)
            plt.title("Genomic Convergence Driving High-Risk Virulence–AMR Phenotypes", fontsize=18,weight="bold",y=0.95)
            legend_elements = [
                Line2D([0], [0], color='#e74c3c', lw=6, label='AMR genes (antibiotic resistance)'),
                Line2D([0], [0], color='#3498db', lw=6, label='Insertion sequences (IS elements, e.g. IS26)'),
                Line2D([0], [0], color='#f39c12', lw=6, label='Mobility system (tra operon / conjugation)'),
                Line2D([0], [0], color='#1f2d3a', lw=3, label='Plasmid backbone'),
                Line2D([0], [0], color='#7f8c8d', lw=3, label='Chromosome'),
                Line2D([0], [0], color='#8e44ad', lw=6, label='Virulence factor (stx toxin)')
            ]

            ax.legend(handles=legend_elements,loc="center left",bbox_to_anchor=(0.65,0.45),fontsize=11,frameon=False)
            plt.subplots_adjust(left=0.01,right=0.80,top=0.88,bottom=0.01)
            caption = (
                "Representative genomic architectures highlighting the convergence of chromosomal virulence \n "
                " (prophage-associated toxins) and plasmid-mediated antimicrobial resistance (AMR). \n"
            )
            fig.text(0.4, 0.03, caption, ha='center', fontsize=10, style='italic', color='#2c3e50', wrap=True)
            output_file = os.path.join(
                category_dir,
                f"{row['Accession']}_Genomic_Convergence.png"
            )
            fig.canvas.draw()
            plt.savefig(output_file, dpi=300, bbox_inches="tight", pad_inches=0.05)
            plt.close()

def biomarker_selection(convergence_df, config, output_dir):
    """
    Generate biomarker recommendations for Alignment Prep.

    Input:
        Genomic_Convergence_Summary dataframe

    Output:
        Alignment_Target_Recommendations.json
    """

    print("===== BIOMARKER SELECTION STARTED =====")

    def split_field(value):
        """
        Split comma separated values safely.
        """

        if pd.isna(value):
            return []

        value = str(value).strip()

        if value in ["", "-", "None", "nan"]:
            return []

        return [
            item.strip()
            for item in value.split(",")
            if item.strip()
        ]


    def get_amr_family(gene):
        """
        Collapse AMR alleles into families.
        """

        gene_lower = gene.lower().strip()

        if "blactx-m" in gene_lower:
            return "blaCTX-M"

        elif "mcr" in gene_lower:
            return "mcr"

        elif "blandm" in gene_lower:
            return "blaNDM"

        elif "blakpc" in gene_lower:
            return "blaKPC"

        elif "blaoxa-48" in gene_lower:
            return "blaOXA-48"

        return gene

    print("Loading convergence summary...")

    df = convergence_df #pd.read_csv(convergence_csv)

    print(f"Loaded convergence summary with "
          f"{len(convergence_df):,} records")

    # =====================================================
    # Category 2 & 3 only
    # =====================================================

    df = df[df["Threat_Category"].astype(int).isin([2, 3])].copy()
    print(f"Filtered to {len(df):,} Category high risk records")

    recommendations = {"organisms": {}}

    # =====================================================
    # Process each organism separately
    # =====================================================

    for organism_name, organism_df in df.groupby("Organism"):

        print(f"Processing organism: {organism_name}")
        print(f"High-risk records: {len(organism_df):,}")

        # =================================================
        # VIRULENCE TARGETS
        # =================================================

        virulence_counter = Counter()

        if "High_Risk_Stx_Genes" in organism_df.columns:

            for value in organism_df["High_Risk_Stx_Genes"]:

                genes_seen = set(split_field(value))

                for gene in genes_seen:
                    virulence_counter[gene] += 1

        print(f"{organism_name} | "
                f"Virulence targets identified: "
                f"{len(virulence_counter):,}"
            )

        if virulence_counter:

            print(f"{organism_name} | "
                f"Top virulence target: "
                f"{virulence_counter.most_common(1)[0][0]} "
                f"(n={virulence_counter.most_common(1)[0][1]})"
            )

        # =================================================
        # AMR TARGETS
        # =================================================

        amr_counter = Counter()

        if "Last_Resort_AMR_Genes" in organism_df.columns:

            for value in organism_df["Last_Resort_AMR_Genes"]:

                families_seen = set()

                for gene in split_field(value):

                    family = get_amr_family(gene)

                    families_seen.add(family)

                for family in families_seen:
                    amr_counter[family] += 1

        print(f"{organism_name} | "
            f"AMR targets identified: "
            f"{len(amr_counter):,}"
        )

        if amr_counter:
            print(f"{organism_name} | "
                f"Top AMR target: "
                f"{amr_counter.most_common(1)[0][0]} "
                f"(n={amr_counter.most_common(1)[0][1]})"
            )
        # =================================================
        # PLASMID TARGETS
        # =================================================

        plasmid_counter = Counter()

        if "Plasmid_type(rep)" in organism_df.columns:

            for value in organism_df["Plasmid_type(rep)"]:

                replicons_seen = set(split_field(value))

                for rep in replicons_seen:
                    plasmid_counter[rep] += 1

        print(f"{organism_name} | "
                    f"Plasmid targets identified: "
                    f"{len(plasmid_counter):,}"
                )

        if plasmid_counter:
            print(f"{organism_name} | "
                f"Top plasmid target: "
                f"{plasmid_counter.most_common(1)[0][0]} "
                f"(n={plasmid_counter.most_common(1)[0][1]})"
            )
        # =================================================
        # MOBILOME MARKERS
        # =================================================

        mobilome_markers = {}

        mobilome_column_map = {
            "Conjugation_Genes": "conjugation",
            "Replication_Genes": "replication",
            "Segregation_Genes": "segregation",
            "Toxin_Antitoxin_Genes": "toxin_antitoxin"
        }

        for csv_column, output_name in mobilome_column_map.items():

            marker_set = set()

            if csv_column not in organism_df.columns:
                mobilome_markers[output_name] = []
                continue

            prefixes = tuple(
                p.lower()
                for p in config["mobilome_genes"]
                [csv_column]
                ["gene_prefixes"]
            )

            for value in organism_df[csv_column]:

                for gene in split_field(value):

                    if gene.lower().startswith(prefixes):

                        marker_set.add(gene)

            mobilome_markers[output_name] = sorted(marker_set)

        for group, markers in mobilome_markers.items():
            print(f"{organism_name} | "
                f"{group}: "
                f"{len(markers):,} markers"
            )
        # =================================================
        # BUILD TARGET RECOMMENDATIONS
        # =================================================

        targets = {}

        # Virulence targets

        for gene, count in sorted(
            virulence_counter.items(),
            key=lambda x: x[1],
            reverse=True
        ):

            targets[gene] = {
                "count": count,
                "abricate_type": "virulence",
                "target_mode": "FULL_GENE"
            }

        # AMR targets

        for gene, count in sorted(
            amr_counter.items(),
            key=lambda x: x[1],
            reverse=True
        ):

            targets[gene] = {
                "count": count,
                "abricate_type": "amr",
                "target_mode": "CONSERVED_REGION"
            }


        # =================================================
        # SAVE ORGANISM RESULTS
        # =================================================

        recommendations["organisms"][organism_name] = {

            "targets": targets,

            "plasmid_targets": dict(
                sorted(
                    plasmid_counter.items(),
                    key=lambda x: x[1],
                    reverse=True
                )
            ),

            "mobilome_markers": mobilome_markers
        }

    print(f"Processed {len(recommendations['organisms'])} organisms")
    # =====================================================
    # WRITE JSON
    # =====================================================
    biomarker_json=f"{output_dir}/alignment_target_recommendations.json"
    with open(biomarker_json, "w") as fh:
        json.dump(recommendations, fh, indent=4)

    print(f"Saved target recommendations: {biomarker_json}")

# ==============================================================================
# MAIN PROCESSING CORE
# ==============================================================================
def main():
    args = parse_args()
    Path(args.out).mkdir(parents=True, exist_ok=True)
    # Read config json
    config_json, organism_config = load_config(args.config_json, args.organism)

    ncbi_gbk_df = extract_ncbi_genes(args.hr_metadata,args.mob,args.email,args.out)
    result_df = generate_genomic_convergence_summary(args.hr_metadata, args.mob,
                            ncbi_gbk_df, args.out, config_json, args.organism, 
                            organism_config, args.abricate,args.chunksize)
    generate_genomic_convergence_figure(result_df, args.out)

    biomarker_selection(result_df, config_json, args.out)
    
if __name__ == "__main__":
    main()
