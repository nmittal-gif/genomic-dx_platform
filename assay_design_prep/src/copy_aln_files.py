#!/usr/bin/env python3

import argparse
import shutil
from pathlib import Path


def copy_alignment_files(base_results_dir: Path, alignment_dir: Path):
    alignment_dir.mkdir(parents=True, exist_ok=True)

    # Remove existing .aln files
    for aln in alignment_dir.glob("*.aln"):
        aln.unlink()

    copied_count = 0
    missing_count = 0

    processed_dirs = sorted(
        base_results_dir.glob("**/alignment_prep/*/processed")
    )

    for processed_dir in processed_dirs:

        aln_files = list(processed_dir.glob("*.aln"))

        organism_name = processed_dir.parents[2].name
        target_name = processed_dir.parent.name

        if not aln_files:
            print()
            print("WARNING:")
            print(f"  Organism : {organism_name}")
            print(f"  Target   : {target_name}")
            print("  Reason   : No .aln file found in processed directory")
            print()

            missing_count += 1
            continue

        for aln_file in aln_files:
            destination = alignment_dir / aln_file.name

            if destination.exists():
                print(f"WARNING: {destination.name} already exists. Overwriting.")

            shutil.copy2(aln_file, destination)

            print(f"Copied alignment: {organism_name}/{target_name}")
            copied_count += 1

    print()
    print(f"Alignment files copied : {copied_count}")
    print(f"Missing targets        : {missing_count}")


def main():
    parser = argparse.ArgumentParser(
        description="Collect alignment (.aln) files from processed directories."
    )

    parser.add_argument(
        "--base_results_dir",
        required=True,
        type=Path,
        help="Base results directory."
    )

    parser.add_argument(
        "--output_dir",
        required=True,
        type=Path,
        help="Directory where alignment files will be copied."
    )

    args = parser.parse_args()

    copy_alignment_files(
        base_results_dir=args.base_results_dir,
        alignment_dir=args.output_dir,
    )


if __name__ == "__main__":
    main()