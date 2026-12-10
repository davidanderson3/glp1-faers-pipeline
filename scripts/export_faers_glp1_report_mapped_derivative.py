#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

from _paths import repo_path


OUTPUT_COLUMNS = [
    "effect_name",
    "effect_meddra_id",
    "ingredient_name",
    "role_codes",
    "preferred_mapping_strings",
    "preferred_mapping_codes",
]


def detect_delimiter(path):
    if path.suffix.lower() == ".tsv":
        return "\t"
    if path.suffix.lower() == ".csv":
        return ","
    try:
        sample = path.read_text(encoding="utf-8", errors="ignore")[:4096]
    except OSError:
        return ","
    if "\t" in sample and sample.count("\t") >= sample.count(","):
        return "\t"
    return ","


def parse_args():
    parser = argparse.ArgumentParser(
        description="Export a reduced FAERS GLP-1 mapped file with review-oriented columns."
    )
    parser.add_argument(
        "--in",
        dest="in_path",
        default=repo_path("outputs", "tables", "faers_glp1_report_mapped.csv"),
        help="Input mapped CSV/TSV path.",
    )
    parser.add_argument(
        "--out",
        dest="out_path",
        default=repo_path("outputs", "tables", "faers_glp1_report_mapped_core.csv"),
        help="Output derivative CSV path.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    in_path = Path(args.in_path).expanduser()
    out_path = Path(args.out_path).expanduser()
    delimiter = detect_delimiter(in_path)

    with in_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        rows = list(reader)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "effect_name": (row.get("effect_name") or "").strip(),
                    "effect_meddra_id": (row.get("effect_meddra_id") or "").strip(),
                    "ingredient_name": (
                        row.get("ingredient_name")
                        or row.get("ingredient_names")
                        or ""
                    ).strip(),
                    "role_codes": (row.get("role_codes") or "").strip(),
                    "preferred_mapping_strings": (row.get("preferred_mapping_strings") or "").strip(),
                    "preferred_mapping_codes": (row.get("preferred_mapping_codes") or "").strip(),
                }
            )

    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
