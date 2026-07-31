"""Integration tests for the Feature Risk pipeline module.

These tests build small on-disk fixtures and call the real feature-risk Python
functions together. External command-line tools and network calls are replaced
with local synthetic files so the integration coverage stays deterministic.
"""

import importlib.util
import json
import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(Path("/tmp") / "genomic_dx_matplotlib"))
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import pandas as pd
import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
FEATURE_RISK_ROOT = REPO_ROOT / "pipeline" / "feature_risk"
ORGANISM = "Escherichia coli"


def load_feature_risk_module(script_name, module_name):
    """Load a feature-risk script by path without requiring package metadata."""

    # Feature-risk scripts are standalone CLIs, so tests import them by file path.
    module_path = FEATURE_RISK_ROOT / "src" / script_name
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


metadata_module = load_feature_risk_module(
    "genome_metadata_analysis.py",
    "integration_feature_risk_genome_metadata_analysis",
)
threat_module = load_feature_risk_module(
    "threat_classification.py",
    "integration_feature_risk_threat_classification",
)
convergence_module = load_feature_risk_module(
    "genomic_convergence.py",
    "integration_feature_risk_genomic_convergence",
)


def feature_risk_config():
    """Return compact rules that exercise all feature-risk integration stages."""

    # Keep every downstream config section present because several helpers index it directly.
    return {
        "organisms": {
            ORGANISM: {
                "virulence_genes": {
                    "high_risk": ["stx2a"],
                    "moderate_risk": ["eae"],
                },
                "amr_genes": {
                    "last_resort": ["blaNDM"],
                    "common_amr": ["tetA", "sul1"],
                },
                "categories": {
                    "baseline": {"score": 0},
                    "typical_pathogen": {"score": 1},
                    "high_risk": {"score": 2},
                    "super_hybrid": {"score": 3},
                },
                "mdr_threshold": 2,
            }
        },
        "risk_category": {
            "3": {"selection": "ALL"},
            "2": {"selection": "TOP", "top_amr": 2, "top_virulence": 2},
            "1": {"selection": "NONE"},
            "0": {"selection": "NONE"},
        },
        "scatterplot": {"categories": [2, 3]},
        "global_rules": {
            "amr_prefixes": ["bla"],
            "plasmid_prefixes": ["Inc"],
        },
        "mobilome_heatmap": {"top_n": 10},
        "mobilome_genes": {
            "Conjugation_Genes": {
                "product_keywords": ["conjugation"],
                "gene_prefixes": ["tra"],
                "exact_matches": [],
            },
            "Replication_Genes": {
                "product_keywords": ["replication"],
                "gene_prefixes": ["rep"],
                "exact_matches": [],
            },
            "Segregation_Genes": {
                "product_keywords": ["segregation"],
                "gene_prefixes": ["par"],
                "exact_matches": [],
            },
            "Toxin_Antitoxin_Genes": {
                "product_keywords": ["toxin"],
                "gene_prefixes": ["hip"],
                "exact_matches": [],
            },
        },
    }


def write_table(path, rows, sep=","):
    """Write a tabular fixture while preserving the requested separator."""

    # Pandas keeps the synthetic files aligned with the production CSV/TSV contracts.
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep=sep, index=False)


def write_fasta_inputs(genome_dir):
    """Create small FASTA assemblies for metadata and accession normalization."""

    # Multiple assemblies let metadata aggregation and downstream joins share names.
    genome_dir.mkdir(parents=True, exist_ok=True)
    (genome_dir / "ACC_SUPER.fna").write_text(
        ">chrom1 chromosome\nGCGCGCATAT\n>plasmid1 plasmid\nATATGC\n",
        encoding="utf-8",
    )
    (genome_dir / "ACC_HIGH_MDR.fna").write_text(
        ">high_contig chromosome\nAACCGGTT\n",
        encoding="utf-8",
    )
    (genome_dir / "ACC_TYPICAL.fna").write_text(
        ">typical_contig chromosome\nATGCATGC\n",
        encoding="utf-8",
    )
    (genome_dir / "ACC_BASE.fna").write_text(
        ">base_contig chromosome\nATATATAT\n",
        encoding="utf-8",
    )


def write_abricate_summary_inputs(abricate_dir, genome_dir):
    """Create ABRicate-like summary matrices for threat classification."""

    # Summary matrices intentionally produce category 3, category 2, category 1, and baseline rows.
    virulence_summary = abricate_dir / "virulence_summary.tsv"
    amr_summary = abricate_dir / "amr_summary.tsv"
    plasmid_summary = abricate_dir / "plasmid_summary.tsv"

    write_table(
        virulence_summary,
        [
            {"#FILE": str(genome_dir / "ACC_SUPER.fna"), "NUM_FOUND": 1, "stx2A": "hit", "eae": "."},
            {"#FILE": str(genome_dir / "ACC_HIGH_MDR.fna"), "NUM_FOUND": 1, "stx2A": ".", "eae": "hit"},
            {"#FILE": str(genome_dir / "ACC_TYPICAL.fna"), "NUM_FOUND": 1, "stx2A": ".", "eae": "hit"},
            {"#FILE": str(genome_dir / "ACC_BASE.fna"), "NUM_FOUND": 0, "stx2A": ".", "eae": "."},
        ],
        sep="\t",
    )
    write_table(
        amr_summary,
        [
            {"#FILE": str(genome_dir / "ACC_SUPER.fna"), "NUM_FOUND": 1, "blaNDM": "hit", "tetA": ".", "sul1": "."},
            {"#FILE": str(genome_dir / "ACC_HIGH_MDR.fna"), "NUM_FOUND": 2, "blaNDM": ".", "tetA": "hit", "sul1": "hit"},
            {"#FILE": str(genome_dir / "ACC_TYPICAL.fna"), "NUM_FOUND": 0, "blaNDM": ".", "tetA": ".", "sul1": "."},
            {"#FILE": str(genome_dir / "ACC_BASE.fna"), "NUM_FOUND": 0, "blaNDM": ".", "tetA": ".", "sul1": "."},
        ],
        sep="\t",
    )
    write_table(
        plasmid_summary,
        [
            {"#FILE": str(genome_dir / "ACC_SUPER.fna"), "NUM_FOUND": 2, "IncFIB": "hit", "IncFIA": "hit"},
            {"#FILE": str(genome_dir / "ACC_HIGH_MDR.fna"), "NUM_FOUND": 1, "IncFIB": ".", "IncFIA": "hit"},
            {"#FILE": str(genome_dir / "ACC_TYPICAL.fna"), "NUM_FOUND": 0, "IncFIB": ".", "IncFIA": "."},
            {"#FILE": str(genome_dir / "ACC_BASE.fna"), "NUM_FOUND": 0, "IncFIB": ".", "IncFIA": "."},
        ],
        sep="\t",
    )
    return virulence_summary, amr_summary, plasmid_summary


def assert_nonempty_file(path):
    """Assert that a generated integration artifact exists and has content."""

    # File size checks catch silently skipped plotting or export stages.
    assert path.exists(), f"Missing expected integration artifact: {path}"
    assert path.stat().st_size > 0, f"Empty integration artifact: {path}"


def run_metadata_and_threat_pipeline(tmp_path, render_visuals=True):
    """Run the metadata and threat-classification stages against local files."""

    # Build a feature-risk-only workspace under pytest's temporary directory.
    workspace = tmp_path / "feature_risk_workspace"
    genome_dir = workspace / "input" / "genomes" / "Escherichia_coli"
    metadata_out = workspace / "metadata"
    abricate_out = workspace / "abricate"
    threat_out = workspace / "threat_classification"
    for directory in [metadata_out, abricate_out, threat_out]:
        directory.mkdir(parents=True, exist_ok=True)

    write_fasta_inputs(genome_dir)
    config = feature_risk_config()
    config_path = workspace / "feature_risk_config.json"
    config_path.write_text(json.dumps(config), encoding="utf-8")
    virulence_summary, amr_summary, plasmid_summary = write_abricate_summary_inputs(
        abricate_out,
        genome_dir,
    )

    # Execute metadata generation, statistics, and plots through real module APIs.
    parquet_path = metadata_out / "genome_metadata.parquet"
    total_assemblies, total_contigs = metadata_module.write_parquet(
        str(genome_dir),
        ORGANISM,
        str(parquet_path),
    )
    genome_stats = metadata_module.calculate_genome_statistics(str(parquet_path))
    if render_visuals:
        # Plot generation is covered once because those image exports are comparatively slow.
        metadata_module.plot_genome_length_distribution(genome_stats, str(metadata_out))
        metadata_module.plot_gc_distribution(genome_stats, str(metadata_out))

    # Execute threat classification, registry finalization, selection, and visual summaries.
    organism_config, full_config = threat_module.load_config(str(config_path), ORGANISM)
    classification_df = threat_module.classify_genomes(
        str(virulence_summary),
        str(amr_summary),
        organism_config,
        ORGANISM,
    )
    if render_visuals:
        # Distribution plots are part of the first integration contract only.
        threat_module.visualize_threat_distribution(classification_df, str(threat_out))

    registry_path = threat_out / "Genomic_Threat_Registry.csv"
    registry_df = threat_module.finalize_threat_registry(
        classification_df,
        str(plasmid_summary),
        str(registry_path),
        organism_config,
    )
    if render_visuals:
        # Statistical plots and CSVs are verified once to keep convergence testing focused.
        threat_module.run_statistical_analysis(str(registry_path), str(threat_out))

    selected_path = threat_out / "Selected_Genomic_Threat_Registry.csv"
    threat_module.analyze_high_risk_reservoir(
        str(registry_path),
        str(selected_path),
        full_config,
    )
    if render_visuals:
        # Downstream threat visual summaries are exercised by the first integration test.
        threat_module.generate_scatterplot_selected_category(
            str(registry_path),
            full_config,
            str(threat_out),
        )
        threat_module.generate_high_risk_stacked_bar(str(selected_path), str(threat_out))
        threat_module.build_mobilome_matrix_from_registry(
            str(selected_path),
            full_config,
            str(threat_out),
        )

    return {
        "abricate_out": abricate_out,
        "classification_df": classification_df,
        "config": full_config,
        "genome_dir": genome_dir,
        "metadata_out": metadata_out,
        "organism_config": organism_config,
        "parquet_path": parquet_path,
        "registry_df": registry_df,
        "registry_path": registry_path,
        "selected_path": selected_path,
        "threat_out": threat_out,
        "totals": (total_assemblies, total_contigs),
    }


def write_genomic_convergence_inputs(context, convergence_out):
    """Create local NCBI, MOB-suite, and ABRicate result files for convergence."""

    # The convergence stage reads detailed result files, not the ABRicate summaries.
    abricate_out = context["abricate_out"]
    write_table(
        abricate_out / "virulence_results.tsv",
        [
            {"#FILE": "/synthetic/ACC_SUPER.fna", "SEQUENCE": "chrom1 description", "GENE": "stx2A"},
            {"#FILE": "/synthetic/ACC_HIGH_MDR.fna", "SEQUENCE": "high_contig description", "GENE": "eae"},
        ],
        sep="\t",
    )
    write_table(
        abricate_out / "amr_results.tsv",
        [
            {"#FILE": "/synthetic/ACC_SUPER.fna", "SEQUENCE": "plasmid1 description", "GENE": "blaNDM_1"},
            {"#FILE": "/synthetic/ACC_HIGH_MDR.fna", "SEQUENCE": "plasmid2 description", "GENE": "tetA"},
        ],
        sep="\t",
    )

    mob_root = convergence_out / "mobsuite"
    for accession in ["ACC_SUPER", "ACC_HIGH_MDR"]:
        # Each accession gets the same folder structure produced by MOB-suite.
        (mob_root / f"mob_{accession}").mkdir(parents=True, exist_ok=True)

    write_table(
        mob_root / "mob_ACC_SUPER" / "contig_report.txt",
        [
            {
                "contig_id": "chrom1 description",
                "molecule_type": "chromosome",
                "primary_cluster_id": "chrom_cluster",
                "rep_type(s)": "-",
                "relaxase_type(s)": "-",
                "mpf_type": "MPF_T,MPF_T,MPF_F",
            },
            {
                "contig_id": "plasmid1",
                "molecule_type": "plasmid",
                "primary_cluster_id": "plasmid_cluster",
                "rep_type(s)": "IncFIB,IncFIA",
                "relaxase_type(s)": "MOBP",
                "mpf_type": "MPF_T",
            },
        ],
        sep="\t",
    )
    write_table(
        mob_root / "mob_ACC_SUPER" / "mobtyper_results.txt",
        [{"sample_id": "sample:plasmid_cluster", "predicted_mobility": "conjugative"}],
        sep="\t",
    )
    write_table(
        mob_root / "mob_ACC_SUPER" / "mge.report.txt",
        [{"contig_id": "plasmid1", "mge_type": "IS26"}],
        sep="\t",
    )

    write_table(
        mob_root / "mob_ACC_HIGH_MDR" / "contig_report.txt",
        [
            {
                "contig_id": "high_contig description",
                "molecule_type": "chromosome",
                "primary_cluster_id": "high_chrom_cluster",
                "rep_type(s)": "-",
                "relaxase_type(s)": "-",
                "mpf_type": "-",
            },
            {
                "contig_id": "plasmid2",
                "molecule_type": "plasmid",
                "primary_cluster_id": "high_plasmid_cluster",
                "rep_type(s)": "IncFIA",
                "relaxase_type(s)": "MOBQ",
                "mpf_type": "MPF_F",
            },
        ],
        sep="\t",
    )
    write_table(
        mob_root / "mob_ACC_HIGH_MDR" / "mobtyper_results.txt",
        [{"sample_id": "sample:high_plasmid_cluster", "predicted_mobility": "mobilizable"}],
        sep="\t",
    )

    ncbi_path = convergence_out / "NCBI_GenBank_Genes.csv"
    write_table(
        ncbi_path,
        [
            {"Accession": "ACC_SUPER", "Replicon_ID": "plasmid1", "Gene": "traA", "Product": "conjugation protein"},
            {"Accession": "ACC_SUPER", "Replicon_ID": "plasmid1", "Gene": "repB", "Product": "replication initiator"},
            {"Accession": "ACC_SUPER", "Replicon_ID": "plasmid1", "Gene": "hipA", "Product": "toxin antitoxin protein"},
            {"Accession": "ACC_HIGH_MDR", "Replicon_ID": "plasmid2", "Gene": "parA", "Product": "segregation protein"},
        ],
    )

    return mob_root, ncbi_path


@pytest.mark.contract
def test_01_metadata_and_threat_classification_integrate_through_files(tmp_path):
    """Test 1: metadata and threat stages should integrate through real on-disk artifacts."""

    # Run real Feature Risk functions against synthetic file fixtures.
    context = run_metadata_and_threat_pipeline(tmp_path)

    assert context["totals"] == (4, 5)
    metadata_df = pd.read_parquet(context["parquet_path"])
    assert set(metadata_df["assembly"]) == {
        "ACC_SUPER",
        "ACC_HIGH_MDR",
        "ACC_TYPICAL",
        "ACC_BASE",
    }

    levels = dict(
        zip(
            context["classification_df"]["#FILE"],
            context["classification_df"]["Threat_Level"],
        )
    )
    assert levels == {
        "ACC_SUPER": "super_hybrid",
        "ACC_HIGH_MDR": "high_risk",
        "ACC_TYPICAL": "typical_pathogen",
        "ACC_BASE": "baseline",
    }

    registry = pd.read_csv(context["registry_path"]).set_index("accession")
    assert registry.loc["ACC_SUPER", "High_Risk_Stx_Genes"] == "stx2A"
    assert registry.loc["ACC_SUPER", "Last_Resort_AMR_Genes"] == "blaNDM"
    assert registry.loc["ACC_HIGH_MDR", "Is_MDR"]

    selected = pd.read_csv(context["selected_path"])
    assert set(selected["accession"]) == {"ACC_SUPER", "ACC_HIGH_MDR"}
    assert set(selected["Threat_Category"]) == {2, 3}

    for artifact in [
        context["metadata_out"] / "genome_length_distribution.png",
        context["metadata_out"] / "genome_gc_distribution.png",
        context["threat_out"] / "Genome_Threat_Distribution_Barplot.png",
        context["threat_out"] / "Genome_Threat_Distribution_Piechart.png",
        context["threat_out"] / "Threat_Category_Basic_Statistics.csv",
        context["threat_out"] / "Threat_Category_Burden_Boxplots.png",
        context["threat_out"] / "Category_2_3_Scatterplot.png",
        context["threat_out"] / "High_Risk_Stacked_Barplot.png",
        context["threat_out"] / "Global_Mobilome.png",
    ]:
        assert_nonempty_file(artifact)


@pytest.mark.contract
def test_02_genomic_convergence_integrates_selected_registry_mob_and_annotations(tmp_path):
    """Test 2: convergence should merge selected genomes, MOB reports, ABRicate hits, and annotations."""

    # Reuse the upstream integration fixture so convergence consumes realistic selected metadata.
    context = run_metadata_and_threat_pipeline(tmp_path, render_visuals=False)
    convergence_out = tmp_path / "feature_risk_workspace" / "genomic_convergence"
    convergence_out.mkdir(parents=True, exist_ok=True)
    mob_root, ncbi_path = write_genomic_convergence_inputs(context, convergence_out)

    convergence_df = convergence_module.generate_genomic_convergence_summary(
        str(context["selected_path"]),
        str(mob_root),
        str(ncbi_path),
        str(convergence_out),
        context["config"],
        ORGANISM,
        context["organism_config"],
        str(context["abricate_out"]),
        chunksize=2,
    )
    convergence_module.generate_genomic_convergence_figure(
        convergence_df,
        str(convergence_out),
    )
    convergence_module.biomarker_selection(
        convergence_df,
        context["config"],
        str(convergence_out),
    )

    by_contig = convergence_df.set_index(["Accession", "Contig_id"])
    assert by_contig.loc[("ACC_SUPER", "chrom1"), "High_Risk_Stx_Genes"] == "stx2A"
    assert by_contig.loc[("ACC_SUPER", "plasmid1"), "Last_Resort_AMR_Genes"] == "blaNDM_1"
    assert by_contig.loc[("ACC_SUPER", "plasmid1"), "Predicted_mobility"] == "conjugative"
    assert by_contig.loc[("ACC_SUPER", "plasmid1"), "Mge_types"] == "IS26"
    assert by_contig.loc[("ACC_SUPER", "plasmid1"), "Conjugation_Genes"] == "traA"
    assert by_contig.loc[("ACC_SUPER", "plasmid1"), "Replication_Genes"] == "repB"
    assert by_contig.loc[("ACC_SUPER", "plasmid1"), "Toxin_Antitoxin_Genes"] == "hipA"
    assert by_contig.loc[("ACC_HIGH_MDR", "plasmid2"), "Segregation_Genes"] == "parA"

    recommendations = json.loads(
        (convergence_out / "alignment_target_recommendations.json").read_text(
            encoding="utf-8"
        )
    )
    organism_recommendations = recommendations["organisms"][ORGANISM]
    assert organism_recommendations["targets"]["stx2A"]["abricate_type"] == "virulence"
    assert organism_recommendations["targets"]["blaNDM"]["abricate_type"] == "amr"
    assert organism_recommendations["mobilome_markers"]["conjugation"] == ["traA"]

    for artifact in [
        convergence_out / "Genomic_Convergence_Summary.csv",
        convergence_out
        / "Category_3_Genomic_Convergence_Architecture"
        / "ACC_SUPER_Genomic_Convergence.png",
        convergence_out / "alignment_target_recommendations.json",
    ]:
        assert_nonempty_file(artifact)
