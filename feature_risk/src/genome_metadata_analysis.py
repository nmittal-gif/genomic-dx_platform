#!/usr/bin/env python3

from Bio import SeqIO
import pyarrow as pa
import pyarrow.parquet as pq
import argparse
import glob
import os
import duckdb
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import sys

def parse_arguments():
    """Parse command line arguments."""

    parser = argparse.ArgumentParser(description="Create metadata parquet from genome FASTA files")

    parser.add_argument("--genome_dir", required=True, help="Directory containing genome FASTA files")
    parser.add_argument("--organism", default="unknown", help="Organism name")
    parser.add_argument("--output_dir", required=True, help="Directory to save output files")

    return parser.parse_args()


def calculate_gc_count(sequence):
    """
    Calculate GC nucleotide count.
    """

    sequence = sequence.upper()

    return (
        sequence.count("G")
        + sequence.count("C")
    )


def create_metadata_record(record, assembly, organism, fasta_path):
    """
    Create metadata dictionary for a single FASTA record.
    """

    sequence = str(record.seq)

    description = (record.description.replace(record.id, "", 1).strip())

    return {
        "assembly": assembly,
        "sequence": record.id,
        "organism_name": organism,
        "description": description,
        "fasta_path": os.path.abspath(fasta_path),
        "length": len(sequence),
        "gc_count": calculate_gc_count(sequence)
    }


def process_genome_file(fasta_path, organism):
    """
    Process a single genome FASTA file.

    Returns
    -------
    list
        Metadata rows for all contigs.
    """

    assembly = os.path.basename(fasta_path).replace(".fna", "")

    rows = []

    for record in SeqIO.parse(fasta_path, "fasta"):

        if len(record.seq) == 0:
            continue

        rows.append(
            create_metadata_record(
                record,
                assembly,
                organism,
                fasta_path
            )
        )

    return rows


def write_parquet(genome_dir, organism, output_file):
    """
    Create metadata parquet file.
    """

    fasta_files = sorted(glob.glob(os.path.join(genome_dir, "*.fna")))

    writer = None

    total_assemblies = 0
    total_contigs = 0

    for fasta_file in fasta_files:

        rows = process_genome_file(fasta_file,organism)

        if not rows:
            print(f"Skipping empty fasta file {fasta_file}")
            continue

        total_assemblies += 1
        total_contigs += len(rows)

        table = pa.Table.from_pylist(rows)

        if writer is None:

            writer = pq.ParquetWriter(
                output_file,
                table.schema,
                compression="snappy"
            )

        writer.write_table(table)

    if writer:
        writer.close()

    return (
        total_assemblies,
        total_contigs
    )


def print_summary(output_file, total_assemblies, total_contigs):
    """
    Print run summary.
    """

    parquet_size_mb = (
        os.path.getsize(output_file)
        / 1024
        / 1024
    )

    print()
    print("======================================================")
    print("METADATA PARQUET CREATED")
    print("======================================================")

    print(f"Assemblies Processed : {total_assemblies:,}")
    print(f"Contigs Processed    : {total_contigs:,}")
    print(f"Parquet Size (MB)    : {parquet_size_mb:.2f}")
    print(f"Output File          : {output_file}")

    print("======================================================")
    print()


def calculate_genome_statistics(metadata_parquet):
    """
    Aggregate contig-level metadata to genome-level statistics.
    """

    query = """
    SELECT
        assembly,
        organism_name,
        SUM(length) AS genome_length,
        SUM(gc_count) AS genome_gc_count,
        100.0 * SUM(gc_count) / SUM(length) AS genome_gc_percent
    FROM read_parquet(?)
    GROUP BY assembly, organism_name
    ORDER BY assembly
    """

    return duckdb.execute(query,[metadata_parquet]).df()


def plot_genome_length_distribution(genome_stats_df, output_dir):
    """
    Generate genome length distribution plot.
    """
    output_png = f"{output_dir}/genome_length_distribution.png"
    
    genome_lengths = genome_stats_df["genome_length"]

    mean_length = genome_lengths.mean()
    median_length = genome_lengths.median()

    plt.figure(figsize=(12, 7))
    sns.histplot(genome_lengths, bins=30, color="skyblue", edgecolor="black",alpha=0.7)

    plt.axvline(mean_length, color="red", linestyle="--", linewidth=2, label=f"Mean: {mean_length:.0f}")
    plt.axvline(median_length, color="green", linestyle="-.", linewidth=2, label=f"Median: {median_length:.0f}")

    plt.title("Genome Length Distribution", fontsize=22, fontweight="bold")
    plt.xlabel("Genome Length (bp)", fontsize=18, fontweight="bold")
    plt.ylabel("Frequency", fontsize=18, fontweight="bold")

    plt.grid(True, alpha=0.4)
    plt.legend(fontsize=14)
    plt.tight_layout()
    plt.savefig(output_png, dpi=300, bbox_inches="tight")
    plt.close()

def plot_gc_distribution(genome_stats_df, output_dir):
    """
    Generate genome length distribution plot.
    """
    output_png = f"{output_dir}/genome_gc_distribution.png"

    print(genome_stats_df["genome_gc_percent"].describe())
    gc_values = genome_stats_df["genome_gc_percent"]

    mean_gc = gc_values.mean()
    median_gc = gc_values.median()

    plt.figure(figsize=(12, 7))
    sns.histplot(gc_values, bins=30, color="lightgreen", edgecolor="black", alpha=0.7)

    plt.axvline(mean_gc, color="red", linestyle="--", linewidth=2, label=f"Mean: {mean_gc:.2f}%")
    plt.axvline( median_gc, color="green", linestyle="-.", linewidth=2, label=f"Median: {median_gc:.2f}%")

    plt.title("Genome GC Content Distribution", fontsize=22,fontweight="bold")
    plt.xlabel("GC Content (%)", fontsize=18, fontweight="bold")
    plt.ylabel("Frequency", fontsize=18, fontweight="bold")

    plt.grid(True, alpha=0.4)
    plt.legend(fontsize=14)
    plt.tight_layout()
    plt.savefig(output_png, dpi=300, bbox_inches="tight")
    plt.close()

def main():

    args = parse_arguments()

    parquet_file = f"{args.output_dir}/genome_metadata.parquet"
    total_assemblies, total_contigs = write_parquet(
                                            genome_dir=args.genome_dir,
                                            organism=args.organism,
                                            output_file=parquet_file,
                                        )
    if total_assemblies == 0:
        print("No valid assemblies found. Exiting.")
        sys.exit(1)

    print_summary(parquet_file, total_assemblies, total_contigs)

    genome_stats_df = calculate_genome_statistics(parquet_file)

    plot_genome_length_distribution(genome_stats_df, args.output_dir)

    plot_gc_distribution(genome_stats_df, args.output_dir)

if __name__ == "__main__":
    main()