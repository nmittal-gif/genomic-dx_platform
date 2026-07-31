#!/usr/bin/env python3

"""
prepare_assay_inputs.py

Collect Alignment Prep outputs from all organisms and
prepare combined inputs for Assay Design.

Outputs
-------
combined_metadata.csv
combined_sequences.fasta

Features
--------
- Recursive discovery across organisms
- Metadata streamed to disk (low memory)
- Conserved-region filtering
- Unique assembly FASTA merging
- Contig counting
- Detailed logging
"""

import argparse
import glob
import os
import shutil
import pandas as pd
from Bio import AlignIO


REQUIRED_METADATA_COLUMNS = [
    "panel_name",
    "query",
    "assembly",
    "sequence",
    "organism_name",
    "target",
    "description",
    "gene",
    "conserved_start",
    "conserved_end",
    "aln_sequence",
    "fasta_path" 
]


def get_alignment_sequence(alignment_dir, target, query):
    """
    Return the aligned sequence corresponding to the query
    from target.aln (CLUSTAL format).
    """

    aln_file = os.path.join(
        alignment_dir,
        f"{target}.aln"
    )

    if not os.path.exists(aln_file):
        return None

    try:
        alignment = AlignIO.read(aln_file, "clustal")

        for record in alignment:
            if record.id == query:
                return str(record.seq)

    except Exception:
        return None

    return None

def prepare_assay_inputs(results_dir, output_dir, output_fasta, panel_name, alignment_dir):

    output_metadata = (f"{output_dir}/combined_metadata.csv")

    print("=" * 60)
    print("ASSAY DESIGN PREP")
    print("=" * 60)

    metadata_files = sorted(
        glob.glob(
            os.path.join(
                results_dir,
                "*",
                "alignment_prep",
                "*",
                "*_metadata.csv"
            )
        )
    )

    if not metadata_files:
        raise FileNotFoundError("No metadata files found")

    print(f"Metadata files discovered : {len(metadata_files):,}")

    if os.path.exists(output_metadata):
        os.remove(output_metadata)

    if os.path.exists(output_fasta):
        os.remove(output_fasta)

    first_file = True

    metadata_files_used = 0
    metadata_rows_written = 0

    organisms = set()

    assembly_to_fasta = {}

    print()
    print("Processing metadata files...")

    for metadata_file in metadata_files:

        try:

            df = pd.read_csv(metadata_file)

        except Exception as e:

            print(
                f"Skipping "
                f"{metadata_file}: {e}"
            )

            continue

        organism_name = (
            os.path.basename(
                os.path.dirname(
                    os.path.dirname(
                        metadata_file
                    )
                )
            )
        )

        organisms.add(
            organism_name
        )

        required_columns = [
            "conserved_start",
            "conserved_end"
        ]

        if not all(
            col in df.columns
            for col in required_columns
        ):

            print(
                f"Skipping "
                f"{os.path.basename(metadata_file)} "
                f"(missing conserved columns)"
            )

            continue

        df = df.dropna(
            subset=[
                "conserved_start",
                "conserved_end"
            ]
        )

        if df.empty:

            print(
                f"Skipping "
                f"{os.path.basename(metadata_file)} "
                f"(no conserved regions)"
            )

            continue

        if "gene_id" not in df.columns:
            print(
                f"Skipping "
                f"{os.path.basename(metadata_file)} "
                f"(missing gene_id column)"
            )

            continue

        df["target"] = (
            df["gene_id"]
            .astype(str)
            .str.rsplit("_", n=1)
            .str[0]
        )

        df["aln_sequence"] = df.apply(
            lambda row: get_alignment_sequence(alignment_dir, 
                            row["target"],row["query"]),axis=1)

        df["panel_name"] = panel_name

        available_columns = [
            col
            for col in REQUIRED_METADATA_COLUMNS
            if col in df.columns
        ]

        df = df[available_columns]

        if df.empty:
            continue
        # Rename columns for assay design metadata
        df = df.rename(
            columns={
                "sequence": "Chromosome",
                "conserved_start": "Start",
                "conserved_end": "End"
            }
        )
        if {"assembly","fasta_path"}.issubset(df.columns):

            for assembly, fasta_path in zip(
                df["assembly"],
                df["fasta_path"]
            ):

                assembly = (str(assembly).strip())

                fasta_path = (str(fasta_path).strip())

                if (assembly not in assembly_to_fasta):

                    assembly_to_fasta[assembly] = fasta_path

        df.to_csv(
            output_metadata,
            mode="w" if first_file else "a",
            header=first_file,
            index=False
        )

        first_file = False

        metadata_rows_written += len(df)
        metadata_files_used += 1

        print(
            f"Added "
            f"{os.path.basename(metadata_file)} "
            f"({len(df):,} rows)"
        )

    print()
    print("=" * 60)
    print("METADATA SUMMARY")
    print("=" * 60)

    print(
        f"Organisms processed      : "
        f"{len(organisms):,}"
    )

    print(
        f"Metadata files merged    : "
        f"{metadata_files_used:,}"
    )

    print(
        f"Metadata rows written    : "
        f"{metadata_rows_written:,}"
    )

    print(
        f"Unique assemblies        : "
        f"{len(assembly_to_fasta):,}"
    )

    print(f"Metadata saved           : {output_metadata}")

    print()
    print("Merging FASTA files...")

    fasta_files_merged = 0
    total_contigs = 0

    with open(output_fasta, "wb") as fasta_out:

        for assembly, fasta_file in sorted(assembly_to_fasta.items()):

            if not os.path.exists(
                fasta_file
            ):

                print(
                    f"Missing FASTA: "
                    f"{fasta_file}"
                )

                continue

            try:

                with open(fasta_file,"rb") as fh:
                    for line in fh:
                        if line.startswith(b">"):
                            total_contigs += 1

                    fh.seek(0)

                    shutil.copyfileobj(fh, fasta_out)
                    fasta_out.write(b"\n")

                fasta_files_merged += 1

            except Exception as e:

                print(
                    f"Failed FASTA "
                    f"{fasta_file}: {e}"
                )

    print()
    print("=" * 60)
    print("FASTA SUMMARY")
    print("=" * 60)

    print(f"Genome FASTA merged      : {fasta_files_merged:,}")

    print(f"Total contigs merged     : {total_contigs:,}")

    print(f"Combined FASTA           : {output_fasta}")

    print()
    print("=" * 60)
    print("ASSAY DESIGN PREP COMPLETED")
    print("=" * 60)


def main():

    parser = argparse.ArgumentParser(description="Prepare assay design inputs")

    parser.add_argument("--results_dir", required=True,
                        help="Results directory")

    parser.add_argument("--output_dir", required=True,
                        help="Output directory")

    parser.add_argument("--output_fasta", required=True,
                        help="Output combined fasta path"),

    parser.add_argument("--panel_name", required=True, help="Panel name"),

    parser.add_argument("--alignment_dir", required=True,
                        help="Directory containing alignment (.aln) files")

    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    prepare_assay_inputs(
        results_dir=args.results_dir,
        output_dir=args.output_dir,
        output_fasta=args.output_fasta,
        panel_name=args.panel_name,
        alignment_dir=args.alignment_dir
    )


if __name__ == "__main__":
    main()