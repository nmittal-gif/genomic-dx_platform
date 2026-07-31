"""
===============================================================================
CREATE TARGET GENE METADATA
===============================================================================

Purpose
-------
Create target-specific metadata by combining:

1. Genome metadata parquet
2. ABRicate result TSV

Workflow
--------
Metadata Parquet
        +
ABRicate TSV
        ↓
Filter Target Gene
        ↓
Join on Contig
        ↓
Target Metadata CSV

Memory Strategy
---------------
- Uses DuckDB
- Filters target gene BEFORE join
- No pandas dataframe loading
- No full TSV loading into memory
- Suitable for large datasets

===============================================================================
"""

import argparse
import duckdb
import os
import sys


###############################################################################
# ARGUMENT PARSING
###############################################################################
def parse_arguments():
    """
    Parse command-line arguments.

    Returns
    -------
    argparse.Namespace
        Parsed command-line arguments.
    """

    parser = argparse.ArgumentParser(description="Create target gene metadata")

    parser.add_argument("--metadata", required=True, help="Genome metadata parquet file")

    parser.add_argument("--abricate_result", required=True, help="ABRicate result TSV file")

    parser.add_argument("--gene", required=True, help="Target gene name")

    parser.add_argument("--output", required=True, help="Output metadata CSV")

    return parser.parse_args()


###############################################################################
# CREATE TARGET HITS TABLE
###############################################################################
def create_target_hits_table(con, abricate_file, gene):
    """
    Create a temporary table containing only the target gene hits.

    Why?
    ----
    Filtering the ABRicate results before joining significantly reduces
    memory consumption and improves join performance.

    Parameters
    ----------
    con : duckdb.DuckDBPyConnection
        Active DuckDB connection.

    abricate_file : str
        Path to ABRicate TSV file.

    gene : str
        Target gene name.
    """

    con.execute(f"""
        CREATE TEMP TABLE target_hits AS
        SELECT
            SEQUENCE AS sequence,
            START AS start,
            "END" AS end,
            STRAND AS strand,
            GENE AS gene,
            DATABASE AS database
        FROM read_csv_auto(
            '{abricate_file}',
            delim='\t'
        )
        WHERE LOWER(GENE) LIKE '{gene.lower()}%'
    """)


###############################################################################
# CREATE GENE METADATA TABLE
###############################################################################
def create_gene_metadata_table(con, metadata_file, gene):
    """
    Join genome metadata with filtered target gene hits.

    Generates a unique gene identifier for every hit.

    Parameters
    ----------
    con : duckdb.DuckDBPyConnection
        Active DuckDB connection.

    metadata_file : str
        Metadata parquet file.

    gene : str
        Target gene name.
    """

    con.execute(f"""
        CREATE TEMP TABLE gene_metadata AS
        SELECT
            CONCAT(
                '{gene}',
                '_',
                ROW_NUMBER() OVER (
                    ORDER BY
                        m.assembly,
                        m.sequence,
                        h.start
                )
            ) AS gene_id,

            m.assembly,
            m.sequence,
            m.organism_name,
            m.description,
            m.fasta_path,

            h.start,
            h.end,
            h.strand,
            h.gene,
            h.database

        FROM read_parquet('{metadata_file}') m
        INNER JOIN target_hits h
            ON m.sequence = h.sequence
    """)


###############################################################################
# COLLECT SUMMARY STATISTICS
###############################################################################
def collect_statistics(con):
    """
    Collect summary statistics for the generated metadata.

    Parameters
    ----------
    con : duckdb.DuckDBPyConnection

    Returns
    -------
    tuple
        (
            total_hits,
            unique_sequences,
            unique_assemblies
        )
    """

    return con.execute("""
        SELECT
            COUNT(*) AS total_hits,
            COUNT(DISTINCT sequence) AS unique_sequences,
            COUNT(DISTINCT assembly) AS unique_assemblies
        FROM gene_metadata
    """).fetchone()


###############################################################################
# EXPORT METADATA
###############################################################################
def export_metadata(con, output_file):
    """
    Export gene metadata table to CSV.

    Parameters
    ----------
    con : duckdb.DuckDBPyConnection

    output_file : str
        Output CSV file path.
    """

    con.execute(f"""
        COPY gene_metadata
        TO '{output_file}'
        WITH (
            HEADER,
            DELIMITER ','
        )
    """)


###############################################################################
# REPORT NO HITS
###############################################################################
def report_no_hits(gene):
    """
    Print a message when no target gene is found.

    Parameters
    ----------
    gene : str
        Target gene name.
    """

    print()
    print("=" * 60)
    print("NO GENE HITS FOUND")
    print("=" * 60)
    print(f"Target Gene : {gene}")
    print("No matching genes were found in the ABRicate results.")
    print("=" * 60)
    print()


###############################################################################
# REPORT SUCCESS
###############################################################################
def report_success(gene, stats, output_file):
    """
    Print run summary after successful metadata generation.

    Parameters
    ----------
    gene : str
        Target gene name.

    stats : tuple
        Summary statistics.

    output_file : str
        Output CSV path.
    """

    print()
    print("=" * 60)
    print("GENE METADATA CREATED")
    print("=" * 60)

    print(f"Target Gene         : {gene}")
    print(f"Total Hits          : {stats[0]:,}")
    print(f"Unique Contigs      : {stats[1]:,}")
    print(f"Unique Assemblies   : {stats[2]:,}")
    print(f"Output File         : {output_file}")

    output_size_mb = os.path.getsize(output_file) / 1024 / 1024
    print(f"Output Size (MB)    : {output_size_mb:.2f}")

    print("=" * 60)
    print()


###############################################################################
# MAIN WORKFLOW
###############################################################################
def main():
    """
    Execute the complete target metadata creation workflow.

    Workflow
    --------
    1. Parse arguments
    2. Connect to DuckDB
    3. Filter target gene hits
    4. Join with metadata
    5. Collect statistics
    6. Export CSV
    7. Report results
    """

    args = parse_arguments()

    con = duckdb.connect()

    try:
        # Step 1: Filter ABRicate results for target gene
        create_target_hits_table(
            con,
            args.abricate_result,
            args.gene
        )

        # Step 2: Join metadata with target hits
        create_gene_metadata_table(
            con,
            args.metadata,
            args.gene
        )

        # Step 3: Collect statistics
        stats = collect_statistics(con)

        # Step 4: Check for empty result
        if stats[0] == 0:
            report_no_hits(args.gene)
            sys.exit(1)

        # Step 5: Export metadata
        export_metadata(
            con,
            args.output
        )

        # Step 6: Report success
        report_success(
            args.gene,
            stats,
            args.output
        )

    finally:
        con.close()


###############################################################################
# ENTRY POINT
###############################################################################
if __name__ == "__main__":
    main()