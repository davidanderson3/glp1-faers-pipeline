#!/usr/bin/env python3
import argparse
import csv
import re
import time
from collections import defaultdict
from pathlib import Path

from export_glp1_faers_pairs_from_source_csv import (
    as_int,
    first_present,
    load_source_rows,
    load_target_drugs,
)


FIELDNAMES = [
    "ingredient_rxcui",
    "ingredient_name",
    "adverse_event_meddra_id",
    "adverse_event_name",
    "adverse_event_snomed_codes",
    "adverse_event_snomed_names",
    "ingredient_adverse_event_report_count",
    "faers_adverse_event_report_count",
]


def norm_text(value):
    return " ".join("".join(char.lower() if char.isalnum() else " " for char in (value or "")).split())


def case_key(primaryid, caseid):
    return (caseid or "").strip() or (primaryid or "").strip()


def prefixed_case_key(primaryid, caseid, prefix=""):
    key = case_key(primaryid, caseid)
    prefix = (prefix or "").strip()
    if not prefix or not key:
        return key
    return f"{prefix}:{key}"


def quarter_prefix_from_path(path):
    match = re.search(r"faers_ascii_(\d{4}q[1-4])", str(path), flags=re.IGNORECASE)
    if match:
        return match.group(1).lower()
    match = re.search(r"(?:DEMO|DRUG|REAC|INDI|OUTC|RPSR|THER)(\d{2})Q([1-4])", str(path), flags=re.IGNORECASE)
    if match:
        return f"20{match.group(1)}q{match.group(2)}"
    return ""


def normalize_paths(paths):
    if isinstance(paths, (str, Path)):
        return [paths]
    return list(paths)


def load_event_names(source_rows):
    event_names = {}
    for row in source_rows:
        event_name = first_present(row, "effect_name")
        normalized = norm_text(event_name)
        if normalized:
            event_names[normalized] = event_name
    return event_names


def scan_faers_reaction_report_counts(reac_paths, event_names):
    event_cases = defaultdict(set)
    total_scanned = 0

    for reac_path in normalize_paths(reac_paths):
        scanned = 0
        last_log = time.time()
        prefix = quarter_prefix_from_path(reac_path)

        with open(reac_path, "r", encoding="latin-1", errors="replace", newline="") as handle:
            reader = csv.reader(handle, delimiter="$")
            header = next(reader)
            idx_primaryid = header.index("primaryid")
            idx_caseid = header.index("caseid")
            idx_pt = header.index("pt")

            for row in reader:
                if not row:
                    continue
                scanned += 1
                total_scanned += 1
                if total_scanned % 1_000_000 == 0 and time.time() - last_log >= 2:
                    print(f"[progress] REAC rows scanned: {total_scanned:,}")
                    last_log = time.time()
                event_norm = norm_text(row[idx_pt] if idx_pt < len(row) else "")
                if event_norm not in event_names:
                    continue
                current_case = prefixed_case_key(row[idx_primaryid], row[idx_caseid], prefix)
                if current_case:
                    event_cases[event_norm].add(current_case)

    return {event_norm: len(cases) for event_norm, cases in event_cases.items()}


def output_row(row, target_names, faers_event_report_counts):
    rxcui = (row.get("rxcui") or "").strip()
    event_name = first_present(row, "effect_name")
    event_norm = norm_text(event_name)
    return {
        "ingredient_rxcui": rxcui,
        "ingredient_name": first_present(row, "ingredient_names") or target_names.get(rxcui, ""),
        "adverse_event_meddra_id": (row.get("effect_meddra_id") or "").strip(),
        "adverse_event_name": event_name,
        "adverse_event_snomed_codes": first_present(row, "preferred_mapping_codes", "snomed_codes", "any_codes"),
        "adverse_event_snomed_names": first_present(row, "preferred_mapping_strings", "snomed_strings", "any_strings"),
        "ingredient_adverse_event_report_count": as_int(row.get("faers_case_count")),
        "faers_adverse_event_report_count": faers_event_report_counts.get(event_norm, 0),
    }


def export_report_counts(input_csv, drug_list, reac_path, output_tsv):
    target_names = load_target_drugs(drug_list)
    if not target_names:
        raise SystemExit(f"No target RxCUIs found in drug list: {drug_list}")

    source_rows = load_source_rows(input_csv, set(target_names))
    event_names = load_event_names(source_rows)
    faers_event_report_counts = scan_faers_reaction_report_counts(reac_path, event_names)
    rows = [output_row(row, target_names, faers_event_report_counts) for row in source_rows]
    rows.sort(
        key=lambda row: (
            -int(row["ingredient_adverse_event_report_count"]),
            row["adverse_event_name"].lower(),
            row["ingredient_rxcui"],
        )
    )

    output_path = Path(output_tsv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    return {
        "rows": len(rows),
        "tracked_event_names": len(event_names),
        "matched_event_names": sum(1 for event_norm in event_names if faers_event_report_counts.get(event_norm)),
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Write minimal GLP-1 FAERS report counts: target ingredient/event report counts and total FAERS event "
            "report counts. No disproportionality, rates, comparator cells, or utilization assumptions."
        )
    )
    parser.add_argument("--input-csv", required=True, help="Pair-level source CSV, such as glp1_target_faers.csv.")
    parser.add_argument("--drug-list", required=True, help="CSV with target ingredient RxCUIs.")
    parser.add_argument("--reac", action="append", required=True, help="Raw FAERS REAC ASCII file. Repeat for multiple quarters.")
    parser.add_argument("--output", required=True, help="Output TSV path.")
    args = parser.parse_args()

    summary = export_report_counts(args.input_csv, args.drug_list, args.reac, args.output)
    print(f"Exported unique ingredient/adverse-event pairs: {summary['rows']}")
    print(f"Tracked target adverse-event names: {summary['tracked_event_names']:,}")
    print(f"Matched target adverse-event names in all FAERS REAC: {summary['matched_event_names']:,}")
    print(f"Wrote: {args.output}")


if __name__ == "__main__":
    main()
