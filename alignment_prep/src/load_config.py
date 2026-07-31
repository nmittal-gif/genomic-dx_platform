#!/usr/bin/env python3

import json
import sys

def main():

    if len(sys.argv) != 5:
        print(
            "Usage: load_config.py "
            "<alignment_config_json> "
            "<recommendation_json> "
            "<organism> "
            "<target|--list-targets>",
            file=sys.stderr
        )
        sys.exit(1)

    alignment_config_file = sys.argv[1]
    recommendation_file = sys.argv[2]
    organism = sys.argv[3]
    target = sys.argv[4]

    try:

        # =====================================================
        # LOAD CONFIG FILES
        # =====================================================

        with open(alignment_config_file) as fh:
            alignment_config = json.load(fh)

        with open(recommendation_file) as fh:
            recommendations = json.load(fh)

        # =====================================================
        # ORGANISM LOOKUP
        # =====================================================

        organisms = recommendations.get(
            "organisms",
            {}
        )

        organism_lookup = {
            org.lower(): org
            for org in organisms
        }

        organism_key = organism_lookup.get(
            organism.lower()
        )

        if organism_key is None:
            raise KeyError(
                f"Organism '{organism}' not found"
            )

        organism_cfg = organisms[
            organism_key
        ]

        # =====================================================
        # LIST TARGETS
        # =====================================================

        if target == "--list-targets":

            for target_name in organism_cfg.get(
                "targets",
                {}
            ):
                print(target_name)

            sys.exit(0)

        # =====================================================
        # TARGET LOOKUP
        # =====================================================

        targets = organism_cfg.get(
            "targets",
            {}
        )

        target_lookup = {
            t.lower(): t
            for t in targets
        }

        target_key = target_lookup.get(
            target.lower()
        )

        if target_key is None:
            raise KeyError(
                f"Target '{target}' not found "
                f"for organism '{organism_key}'"
            )

        target_cfg = targets[
            target_key
        ]

        # =====================================================
        # GLOBAL SETTINGS
        # =====================================================

        threads = alignment_config.get(
            "threads",
            8
        )

        memory_mb = alignment_config.get(
            "memory_mb",
            16000
        )

        # =====================================================
        # TARGET SETTINGS
        # =====================================================

        target_mode = target_cfg.get(
            "target_mode",
            "FULL_GENE"
        )

        abricate_type = target_cfg.get(
            "abricate_type",
            "virulence"
        )

        rank = target_cfg.get(
            "rank",
            1
        )

        # =====================================================
        # TARGET OVERRIDES
        # =====================================================

        overrides = (
            alignment_config
            .get("overrides", {})
            .get(target_key, {})
        )

        # =====================================================
        # EXPORT VARIABLES
        # =====================================================

        print(f"THREADS={threads}")
        print(f"MEMORY_MB={memory_mb}")

        print(
            f'ORGANISM_NAME="{organism_key}"'
        )

        print(
            f'GENE_NAME="{target_key}"'
        )

        print(
            f'TARGET_MODE="{target_mode}"'
        )

        print(
            f'ABRICATE_TYPE="{abricate_type}"'
        )

        print(
            f"RANK={rank}"
        )

        # =====================================================
        # CONSERVED REGION SETTINGS
        # =====================================================

        if target_mode == "CONSERVED_REGION":

            conserved_region = {
                "min_length": 400,
                "max_length": 800,
                "min_conservation": 90,
                "max_gap_percent": 1,
                "top_regions": 20
            }

            conserved_region.update(
                alignment_config
                .get("defaults", {})
                .get(
                    "conserved_region",
                    {}
                )
            )

            conserved_region.update(
                overrides.get(
                    "conserved_region",
                    {}
                )
            )

            print(
                f"MIN_CONSERVED_LENGTH="
                f"{conserved_region['min_length']}"
            )

            print(
                f"MAX_CONSERVED_LENGTH="
                f"{conserved_region['max_length']}"
            )

            print(
                f"MIN_CONSERVATION="
                f"{conserved_region['min_conservation']}"
            )

            print(
                f"MAX_GAP_PERCENT="
                f"{conserved_region['max_gap_percent']}"
            )

            print(
                f"TOP_CONSERVED_REGIONS="
                f"{conserved_region['top_regions']}"
            )

    except KeyError as e:

        print(
            f"Configuration error: {e}",
            file=sys.stderr
        )

        sys.exit(1)

    except json.JSONDecodeError as e:

        print(
            f"Invalid JSON: {e}",
            file=sys.stderr
        )

        sys.exit(1)

    except Exception as e:

        print(
            f"Unexpected error: {e}",
            file=sys.stderr
        )

        sys.exit(1)


if __name__ == "__main__":
    main()
