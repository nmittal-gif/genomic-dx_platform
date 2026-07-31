import argparse
import csv
from email import parser
import sys
from Bio import AlignIO

###############################################################################
# PURPOSE
#
# Identify the most conserved non-overlapping regions from a multiple
# sequence alignment using highly optimized prefix-sum math.
#
# Coordinates reported by this script are ALIGNMENT coordinates (1-based).
###############################################################################

def calculate_column_metrics(alignment):
    """
    Calculates conservation and gap percentage for each alignment position.
    Fixes the bug where gaps were treated as conserved nucleotides.
    """
    nseqs = len(alignment)
    aln_len = alignment.get_alignment_length()
    print(f"Calculating conservation and gap metrics for {aln_len} alignment positions across {nseqs} sequences...")
    conservation = []
    gaps = []

    for pos in range(aln_len):
        column = alignment[:, pos]

        counts = {}
        gap_count = 0

        for base in column:
            if base == "-":
                gap_count += 1
            else:
                # Normalize case to ensure 'a' and 'A' match together
                clean_base = base.upper()
                counts[clean_base] = counts.get(clean_base, 0) + 1

        # Calculate gap percentage for this specific column
        gap_pct = (gap_count / nseqs) * 100
        gaps.append(gap_pct)

        # If the entire column is gaps, real conservation is zero
        if not counts:
            conservation.append(0.0)
            continue

        # Real conservation must maximize only true nucleotide frequencies (A, C, G, T)
        most_common_base_count = max(counts.values())
        conservation_pct = (most_common_base_count / nseqs) * 100
        conservation.append(conservation_pct)

    return conservation, gaps


#to be used for optimized sliding window mean calculations across conservation and gap arrays
def build_prefix(values):
    """
    Builds a prefix sum array to allow constant time O(1) sliding window lookups.
    """
    prefix = [0.0]
    for value in values:
        prefix.append(prefix[-1] + value)
    return prefix


def get_mean(prefix, start, end):
    """
    Extracts the mean value for any given chunk range in O(1) time.
    """
    return (prefix[end] - prefix[start]) / (end - start)


def find_conserved_regions(conservation, gaps, min_len, max_len, min_mean, max_gap):
    """
    Searches every window size between min_len and max_len across the MSA.
    """
    aln_len = len(conservation)

    cons_prefix = build_prefix(conservation)
    gap_prefix = build_prefix(gaps)

    regions = []

    for idx, length in enumerate(range(min_len, max_len + 1), start=1):

        for start in range(aln_len - length + 1):
            end = start + length

            mean_cons = get_mean(cons_prefix, start, end)

            if mean_cons < min_mean:
                continue

            mean_gap = get_mean(gap_prefix, start, end)
            
            # Skip highly gappy regions
            if mean_gap > max_gap:
                continue

            regions.append({
                "start": start + 1, # Biologically native 1-based index
                "end": end,
                "length": length,
                "mean_conservation": round(mean_cons, 2),
                "gap_percent": round(mean_gap, 2)
            })
            
    sys.stdout.write("\n")
    return regions


def remove_overlaps(regions):
    """
    Greedy overlap removal strategy prioritizing Conservation score, 
    then maximum length, and penalizing high gap densities.
    """
    regions.sort(
        key=lambda x: (
            x["mean_conservation"],
            x["length"],
            -x["gap_percent"]
        ),
        reverse=True
    )

    selected = []

    for region in regions:
        overlap = False
        for chosen in selected:
            # Overlap criteria boundary window matching check
            if region["start"] <= chosen["end"] and region["end"] >= chosen["start"]:
                overlap = True
                break

        if not overlap:
            selected.append(region)

    return selected


def write_csv(regions, output_file):
    """
    Outputs the final discoveries to a clean CSV data spreadsheet.
    """
    with open(output_file, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "rank",
            "start",
            "end",
            "length",
            "mean_conservation",
            "gap_percent"
        ])

        for rank, region in enumerate(regions, start=1):
            writer.writerow([
                rank,
                region["start"],
                region["end"],
                region["length"],
                region["mean_conservation"],
                region["gap_percent"]
            ])


def main():
    parser = argparse.ArgumentParser(
        description="Find optimized conserved core target footprints from an MSA."
    )
    parser.add_argument("--alignment", required=True, help="Input Clustal alignment (.aln)")
    parser.add_argument("--output", required=True, help="Output tracking file path (.csv)")
    parser.add_argument("--min_len", type=int, default=400, help="Minimum target window limit (default: 400)")
    parser.add_argument("--max_len", type=int, default=600, help="Maximum target window limit (default: 600)")
    parser.add_argument("--min_mean", type=float, default=90.0, help="Minimum acceptable conservation percentage (default: 90.0)")
    parser.add_argument("--max_gap", type=float, default=10.0, help="Maximum average gap percentage allowed")
    parser.add_argument("--top", type=int, default=20, help="Max ranked outputs to append to file")
    

    args = parser.parse_args()

    print(f"\nParsing alignment: {args.alignment}")
    try:
        alignment = AlignIO.read(args.alignment, "clustal")
    except Exception as e:
        print(f"❌ Error reading file: {e}")
        sys.exit(1)

    print(f"Loaded {len(alignment)} sequences across a total span of {alignment.get_alignment_length()} positions.")
    print(f"Filtering parameters: Length {args.min_len}-{args.max_len} bp | Conservation >= {args.min_mean}% | Gap <= {args.max_gap}%")

    print("\nProcessing matrix metrics...")
    conservation, gaps = calculate_column_metrics(alignment)

    print("Running optimized discovery loops...")
    regions = find_conserved_regions(
        conservation,
        gaps,
        args.min_len,
        args.max_len,
        args.min_mean,
        args.max_gap
    )

    print(f"Total passing window segments found: {len(regions)}")
    
    if not regions:
        print("\n❌ No conserved regions found that satisfy the criteria: \n- Adjust parameters and try again.")
        sys.exit(1)

    print("Executing greedy non-overlapping consensus selections...")
    regions = remove_overlaps(regions)
    final_output_set = regions[:args.top]

    write_csv(final_output_set, args.output)
    print(f"✨ Saved structural discovery file to: {args.output}")

    if final_output_set:
        best = final_output_set[0]
        print("\n==================================================")
        print("⭐ HIGHEST RANKED CONSERVED TARGET CORE")
        print("==================================================")
        print(f"Start Coordinates : Position {best['start']}")
        print(f"End Coordinates   : Position {best['end']}")
        print(f"Window Span       : {best['length']} base pairs")
        # True biological letter match rate
        print(f"True Conservation : {best['mean_conservation']}% identity")
        print(f"Total Gap Footprint: {best['gap_percent']}% missing data")
        print("==================================================\n")


if __name__ == "__main__":
    main()