#!/usr/bin/env python3

from Bio import SeqIO
import pandas as pd
import argparse
import os

###############################################################################
# ARGUMENTS
###############################################################################
def parse_arguments():
    
    parser = argparse.ArgumentParser()

    parser.add_argument("--metadata", required=True,
                        help="Gene metadata CSV")

    parser.add_argument("--nr_fasta", required=True,
                        help="NR FASTA used for target creation")

    parser.add_argument("--clstr", required=True, help="CD-HIT cluster file")

    parser.add_argument("--gene", required=True, help="Gene name")

    parser.add_argument("--mode", choices=["FULL_GENE", "CONSERVED_REGION"], required=True,
                        help="Target generation mode")

    parser.add_argument("--output_fasta", required=True,
                        help="Output target FASTA")

    parser.add_argument("--original_clstr",
                    help="Original full-length cluster file (required for conserved_region)")

    return parser.parse_args()

###############################################################################
# HELPERS
###############################################################################

def parse_cd_hit_cluster(clstr_file):
    """
    Returns:
        representatives : dict
            representative -> member list

        populations : dict
            representative -> population size
    """

    representatives = {}
    populations = {}

    cluster_members = []
    representative = None

    with open(clstr_file) as fh:

        for line in fh:

            line = line.strip()

            if line.startswith(">Cluster"):

                if cluster_members and representative:

                    representatives[representative] = (cluster_members.copy())

                    populations[representative] = (len(cluster_members))

                cluster_members = []
                representative = None

            else:

                seq_id = (line.split(">")[1].split("...")[0])

                cluster_members.append(seq_id)

                if "*" in line:
                    representative = seq_id

    if cluster_members and representative:

        representatives[representative] = (cluster_members.copy())

        populations[representative] = (len(cluster_members))

    return representatives, populations


###############################################################################
# BUILD FULL GENE CLUSTERS
###############################################################################

def build_full_gene_clusters(clstr_file, gene):

    original_members, original_population = parse_cd_hit_cluster(clstr_file)

    cluster_lookup = {}
    representative_lookup = {}

    cluster_number = 0

    for representative in original_members:

        cluster_number += 1

        population = original_population[representative]
        cluster_id = (f"{gene}_{cluster_number}_{population}")
        representative_lookup[representative] = cluster_id

        for member in original_members[representative]:
            cluster_lookup[member] = cluster_id

    return (
        cluster_lookup,
        representative_lookup,
        cluster_number
    )


###############################################################################
# BUILD CONSERVED REGION CLUSTERS
###############################################################################

def build_conserved_region_clusters(conserved_clstr, original_clstr, gene):

    original_members, _ = (parse_cd_hit_cluster(original_clstr))

    conserved_members, _ = (parse_cd_hit_cluster(conserved_clstr))

    cluster_lookup = {}
    representative_lookup = {}

    cluster_number = 0

    for conserved_rep in conserved_members:

        cluster_number += 1

        expanded_members = []

        for raw_rep in conserved_members[conserved_rep]:

            expanded_members.extend(original_members.get(raw_rep,[raw_rep]))

        population = len(expanded_members)

        cluster_id = (f"{gene}_{cluster_number}_{population}")

        representative_lookup[conserved_rep] = cluster_id

        for member in expanded_members:
            cluster_lookup[member] = cluster_id

    return (
        cluster_lookup,
        representative_lookup,
        cluster_number
    )


###############################################################################
# UPDATE METADATA
###############################################################################
# ------------------------------------------------------------------
# Create conserved_start / conserved_end if missing (for FULL_GENE mode)
# conserved coordinates will be filled with original start/end values for FULL_GENE mode with start and end columns, 
# and will be updated with actual conserved region coordinates for CONSERVED_REGION mode
# conserve_start is the minimum of start and end, conserve_end is the maximum of start and end
# conserve start is always less than conserve end, even if start and end are reversed in the original metadata 
# ------------------------------------------------------------------

def update_metadata(metadata_file, cluster_lookup):

    metadata_df = pd.read_csv(metadata_file)

    metadata_df["conserved_start"] = metadata_df.get("conserved_start",pd.NA)

    metadata_df["conserved_end"] = metadata_df.get("conserved_end",pd.NA)

    missing_mask = (metadata_df["conserved_start"].isna() &
                    metadata_df["conserved_end"].isna())

    if missing_mask.any():

        coords = metadata_df.loc[missing_mask,["start", "end"]]

        metadata_df.loc[missing_mask, "conserved_start"] = coords.min(axis=1)

        metadata_df.loc[missing_mask, "conserved_end"] = coords.max(axis=1)

        print(f"Filled conserved coordinates for "f"{missing_mask.sum():,} rows")

    metadata_df["query"] = (metadata_df["gene_id"].map(cluster_lookup))

    metadata_df.to_csv(metadata_file,index=False)

    return metadata_df


###############################################################################
# CREATE TARGET FASTA
###############################################################################

def create_target_fasta_seq(nr_fasta, output_fasta, representative_lookup):

    representative_count = 0

    with open(output_fasta, "w") as out:

        for record in SeqIO.parse(nr_fasta, "fasta"):

            if (record.id not in representative_lookup):
                continue

            record.id = (representative_lookup[record.id])

            record.description = ""

            SeqIO.write(record, out, "fasta")

            representative_count += 1

    return representative_count


###############################################################################
# CALCULATE STATS
###############################################################################

def calculate_stats(cluster_lookup, output_fasta):

    cluster_sizes = [
        int(x.split("_")[-1])
        for x in set(
            cluster_lookup.values()
        )
    ]

    largest_cluster = (max(cluster_sizes) if cluster_sizes else 0)

    singleton_clusters = sum(1 for x in cluster_sizes if x == 1)

    fasta_size_mb = (
        os.path.getsize(output_fasta)
        / 1024
        / 1024
    )

    return (
        largest_cluster,
        singleton_clusters,
        fasta_size_mb
    )


###############################################################################
# MAIN
###############################################################################

def main():
    args = parse_arguments()

    if args.mode == "FULL_GENE":

        print("\nRunning FULL GENE mode...")

        (cluster_lookup, representative_lookup, cluster_number) = \
                            build_full_gene_clusters(args.clstr,args.gene)

    else:

        if not args.original_clstr:

            raise ValueError(
                "--original_clstr required "
                "for CONSERVED_REGION mode"
            )

        print("\nRunning CONSERVED REGION mode...")

        (cluster_lookup,representative_lookup,cluster_number) = \
                         build_conserved_region_clusters(args.clstr, 
                                                         args.original_clstr, 
                                                         args.gene)

    print("\nUpdating metadata...")

    update_metadata(args.metadata,cluster_lookup)

    print("Creating target FASTA...")

    representative_count = (
        create_target_fasta_seq(
            args.nr_fasta,
            args.output_fasta,
            representative_lookup
        )
    )

    (largest_cluster, singleton_clusters,fasta_size_mb) = calculate_stats(
                                                                cluster_lookup,
                                                                args.output_fasta
                                                            )

    print()
    print("====================================================")
    print("CLUSTER PROCESSING COMPLETED")
    print("====================================================")
    print(f"Mode                : {args.mode}")
    print(f"Clusters Created    : {cluster_number:,}")
    print(f"Representatives     : {representative_count:,}")
    print(f"Largest Cluster     : {largest_cluster:,}")
    print(f"Singleton Clusters  : {singleton_clusters:,}")
    print(f"Metadata Updated    : {args.metadata}")
    print(f"Output FASTA        : {args.output_fasta}")
    print(f"FASTA Size (MB)     : {fasta_size_mb:.2f}")
    print("====================================================")
    print()


###############################################################################
# ENTRY POINT
###############################################################################

if __name__ == "__main__":
    main()