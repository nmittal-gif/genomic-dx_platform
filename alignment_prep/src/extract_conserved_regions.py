#!/usr/bin/env python3

import argparse
import csv
import sys
import pandas as pd
from Bio import AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO


###############################################################################
# READ SELECTED REGION
###############################################################################

def get_region_coordinates(region_file, rank):

    with open(region_file) as handle:

        reader = csv.DictReader(handle)

        for row in reader:

            if int(row["rank"]) == rank:

                return (
                    int(row["start"]),
                    int(row["end"])
                )

    print(f"\n❌ Rank {rank} not found in {region_file}")
    sys.exit(1)

###############################################################################
# EXTRACT REGION FROM ALIGNMENT
###############################################################################

def extract_region(alignment, start, end):

    records = []

    for record in alignment:

        seq = str(record.seq)[start - 1:end]

        # remove gaps from extracted sequence
        seq = seq.replace("-", "")

        records.append(SeqRecord(Seq(seq), id=record.id, description=""))

    return records


###############################################################################
# PARSE CD-HIT CLUSTER FILE
###############################################################################

def parse_cdhit_clstr(clstr_file):
    """
    Parses a CD-HIT .clstr file and maps every sequence ID to its representative ID.
    """
    cluster_map = {}
    current_rep = None
    cluster_members = []
    
    with open(clstr_file, 'r') as handle:
        for line in handle:
            if line.startswith('>Cluster'):
                # Map previous cluster members to their representative
                if current_rep and cluster_members:
                    for member in cluster_members:
                        cluster_map[member] = current_rep
                cluster_members = []
                current_rep = None
            else:
                # Line example: "0\t933nt, >gene_id_1... *" or "1\t933nt, >gene_id_2... at 100.00%"
                parts = line.split('>')
                if len(parts) > 1:
                    seq_id = parts[1].split('...')[0].strip()
                    cluster_members.append(seq_id)
                    if line.strip().endswith('*'):
                        current_rep = seq_id
                        
        # Save the final cluster in the file
        if current_rep and cluster_members:
            for member in cluster_members:
                cluster_map[member] = current_rep
                
    return cluster_map

###############################################################################
# MAP ALIGNMENT COORDINATES TO GENE COORDINATES 
###############################################################################

def compute_all_rep_coords(alignment, aln_start, aln_end):
    """
    Computes local gene coordinates for ALL representatives at once.
    Instead of looping base-by-base multiple times, it relies on fast string operations.
    """
    rep_coords = {}
    
    # 0-based indexing for slicing
    start_idx = aln_start - 1
    end_idx = aln_end - 1
    
    for record in alignment:
        seq_str = str(record.seq)
        
        # Fast gap-counting using string slicing and replacing
        # local_start = total characters before aln_start that aren't gaps + 1
        local_start = len(seq_str[:start_idx].replace('-', '')) + 1
        
        # local_end = total characters up to aln_end that aren't gaps
        local_end = len(seq_str[:end_idx + 1].replace('-', ''))
        
        rep_coords[record.id] = (local_start, local_end)
        
    return rep_coords


##############################################################################
# OPTIMIZED: UPDATE METADATA (NO NUMPY, NO ITERROWS)
###############################################################################

def update_metadata(alignment, metadata_file, clstr_file, aln_start, aln_end):

    # 1. Read metadata and parse CD-HIT cluster map
    metadata = pd.read_csv(metadata_file)
    cluster_map = parse_cdhit_clstr(clstr_file)

    # 2. Pre-calculate relative positions only once per unique alignment record
    print("Pre-calculating alignment coordinates...")
    rep_coords = compute_all_rep_coords(alignment, aln_start, aln_end)

    # 3. Create vectorized lookup maps using standard Python/Pandas functions
    print("Mapping coordinates across clusters...")
    
    # Fallback to the gene_id itself if it wasn't clustered
    rep_ids = metadata["gene_id"].map(lambda x: cluster_map.get(x, x))
    
    # Map the localized start and end positions to every row instantly using Python's None as fallback
    metadata["local_start"] = rep_ids.map(lambda x: rep_coords[x][0] if x in rep_coords else None)
    metadata["local_end"] = rep_ids.map(lambda x: rep_coords[x][1] if x in rep_coords else None)

    # Create masks using native pandas .notna()
    valid_mask = metadata["local_start"].notna() & metadata["local_end"].notna()

    # 4. Vectorized Genomic Coordinate Calculation
    print("Computing genomic coordinates via vectorized arrays...")

    # Create boolean masks for strand filtering
    plus_strand = valid_mask & (metadata["strand"].astype(str).str.strip() == "+")
    minus_strand = valid_mask & (metadata["strand"].astype(str).str.strip() == "-")

    # Positive strand calculation (Pandas initializes missing values automatically here)
    if plus_strand.any():
        metadata.loc[plus_strand, "conserved_start"] = (
            metadata.loc[plus_strand, "start"] + metadata.loc[plus_strand, "local_start"] - 1
        )
        metadata.loc[plus_strand, "conserved_end"] = (
            metadata.loc[plus_strand, "start"] + metadata.loc[plus_strand, "local_end"] - 1
        )

    # Negative strand calculation
    if minus_strand.any():
        metadata.loc[minus_strand, "conserved_start"] = (
            metadata.loc[minus_strand, "end"] - metadata.loc[minus_strand, "local_end"] + 1
        )
        metadata.loc[minus_strand, "conserved_end"] = (
            metadata.loc[minus_strand, "end"] - metadata.loc[minus_strand, "local_start"] + 1
        )

    # Clean up intermediate tracking columns
    metadata.drop(columns=["local_start", "local_end"], inplace=True)

    # 5. Write out the final CSV
    metadata.to_csv(metadata_file, index=False)
    print(f"Updated metadata saved efficiently: {metadata_file}")
       
###############################################################################
# MAIN
###############################################################################

def main():

    parser = argparse.ArgumentParser(
        description="Extract conserved region from alignment"
    )

    parser.add_argument("--alignment", required=True, help="Input alignment")

    parser.add_argument("--regions", required=True, help="Conserved regions CSV")

    parser.add_argument("--rank", type=int, default=1, help="Region rank to extract")

    parser.add_argument("--output", required=True, help="Output FASTA")
    
    parser.add_argument("--metadata", required=True, help="Gene metadata CSV")
    
    parser.add_argument("--clstr", required=True, help="CD-HIT .clstr cluster map file")

    args = parser.parse_args()

    print(f"Reading alignment: {args.alignment}")

    alignment = AlignIO.read(args.alignment, "clustal")

    start, end = get_region_coordinates(args.regions, args.rank)

    print(f"Selected region: {start}-{end}")

    records = extract_region(alignment, start, end)

    SeqIO.write(records, args.output, "fasta")

    print(f"Extracted {len(records)} sequences")

    print(f"Saved: {args.output}")
    
    update_metadata(
        alignment=alignment,
        metadata_file=args.metadata,
        clstr_file=args.clstr,
        aln_start=start,
        aln_end=end
    )


if __name__ == "__main__":
    main()