#!/usr/bin/env python3
import argparse

from _medgen_mapping import (
    DEFAULT_MEDGEN_ID_MAPPINGS,
    DEFAULT_MEDGEN_ID_MAPPINGS_URL,
    ensure_medgen_id_mappings,
)


def main():
    parser = argparse.ArgumentParser(
        description="Download NCBI's weekly MedGen identifier mapping report atomically."
    )
    parser.add_argument("--output", default=DEFAULT_MEDGEN_ID_MAPPINGS)
    parser.add_argument("--url", default=DEFAULT_MEDGEN_ID_MAPPINGS_URL)
    args = parser.parse_args()
    path = ensure_medgen_id_mappings(args.output, args.url, refresh=True)
    print(f"Downloaded {path}")


if __name__ == "__main__":
    main()
