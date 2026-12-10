#!/usr/bin/env python3
import argparse
import csv
from collections import defaultdict
from pathlib import Path

from export_glp1_faers_event_report_counts import (
    norm_text,
    scan_faers_reaction_report_counts,
)
from export_glp1_faers_pairs_from_source_csv import (
    as_int,
    first_present,
    load_target_drugs,
)

REPO_ROOT = Path(__file__).resolve().parents[1]

DEFAULT_MONDO_MEDDRA_PATHS = [
    REPO_ROOT / "outputs" / "reports" / "mondo_meddra_umls_xref_bridge_2026aa_paths.csv",
    REPO_ROOT / "outputs" / "reports" / "mondo_meddra_umls_xref_bridge_paths.csv",
]

SUPPORTED_MONDO_PATH_KINDS = {
    "direct_mondo_meddra",
    "indirect_umls_source_xref",
}


FIELDNAMES = [
    "ingredient_name",
    "ingredient_rxcui",
    "adverse_event_name",
    "adverse_event_meddra_id",
    "ingredient_adverse_event_case_count",
    "adverse_event_snomed_ct_names",
    "adverse_event_snomed_ct_ids",
    "adverse_event_mondo_names",
    "adverse_event_mondo_ids",
    "faers_adverse_event_case_count",
]


def join_values(values):
    return " | ".join(str(value) for value in values if value)


def default_mondo_meddra_paths():
    for path in DEFAULT_MONDO_MEDDRA_PATHS:
        if path.exists():
            return path
    return DEFAULT_MONDO_MEDDRA_PATHS[0]


def load_mondo_meddra_bridge(paths_csv):
    if not paths_csv:
        return {}

    path = Path(paths_csv)
    if not path.exists():
        return {}

    mondo_by_meddra = defaultdict(
        lambda: {
            "names_by_id": defaultdict(set),
        }
    )

    with path.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            meddra_code = (row.get("meddra_code") or "").strip()
            mondo_id = (row.get("mondo_id") or "").strip()
            path_kind = (row.get("path_kind") or "").strip()
            if not meddra_code or not mondo_id or path_kind not in SUPPORTED_MONDO_PATH_KINDS:
                continue
            entry = mondo_by_meddra[meddra_code]
            entry["names_by_id"][mondo_id]
            mondo_name = (row.get("mondo_name") or "").strip()
            if mondo_name:
                entry["names_by_id"][mondo_id].add(mondo_name)

    return dict(mondo_by_meddra)


def format_mondo_mapping(entry):
    if not entry:
        return {
            "adverse_event_mondo_names": "",
            "adverse_event_mondo_ids": "",
        }

    mondo_ids = sorted(entry["names_by_id"])
    names = []
    seen_names = set()

    for mondo_id in mondo_ids:
        for name in sorted(entry["names_by_id"].get(mondo_id, set())):
            if name not in seen_names:
                names.append(name)
                seen_names.add(name)

    return {
        "adverse_event_mondo_names": join_values(names),
        "adverse_event_mondo_ids": join_values(mondo_ids),
    }


def load_mapped_rows(input_csv, allowed_rxcuis):
    rows = []
    with open(input_csv, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            rxcui = (row.get("rxcui") or "").strip()
            effect_code = (row.get("effect_meddra_id") or "").strip()
            if rxcui in allowed_rxcuis and effect_code:
                rows.append(row)
    return rows


def load_event_names(rows):
    event_names = {}
    for row in rows:
        event_name = first_present(row, "effect_name")
        normalized = norm_text(event_name)
        if normalized:
            event_names[normalized] = event_name
    return event_names


def output_row(row, target_names, faers_event_report_counts, mondo_by_meddra=None):
    rxcui = (row.get("rxcui") or "").strip()
    event_name = first_present(row, "effect_name")
    event_norm = norm_text(event_name)
    effect_code = (row.get("effect_meddra_id") or "").strip()
    mondo_mapping = format_mondo_mapping((mondo_by_meddra or {}).get(effect_code))
    return {
        "ingredient_name": first_present(row, "ingredient_names") or target_names.get(rxcui, ""),
        "ingredient_rxcui": rxcui,
        "adverse_event_name": event_name,
        "adverse_event_meddra_id": effect_code,
        "ingredient_adverse_event_case_count": as_int(row.get("faers_case_count")),
        "adverse_event_snomed_ct_names": first_present(row, "preferred_mapping_strings"),
        "adverse_event_snomed_ct_ids": first_present(row, "preferred_mapping_codes"),
        **mondo_mapping,
        "faers_adverse_event_case_count": faers_event_report_counts.get(event_norm, 0),
    }


def sort_rows(rows, target_order):
    order_by_rxcui = {rxcui: index for index, rxcui in enumerate(target_order)}
    rows.sort(
        key=lambda row: (
            order_by_rxcui.get(row["ingredient_rxcui"], len(order_by_rxcui)),
            -int(row["ingredient_adverse_event_case_count"]),
            row["adverse_event_name"].lower(),
            row["adverse_event_meddra_id"],
        )
    )


def export_report(input_csv, drug_list, reac_paths, output_csv, mondo_meddra_paths=None):
    target_names = load_target_drugs(drug_list)
    if not target_names:
        raise SystemExit(f"No target RxCUIs found in drug list: {drug_list}")

    source_rows = load_mapped_rows(input_csv, set(target_names))
    event_names = load_event_names(source_rows)
    faers_event_report_counts = scan_faers_reaction_report_counts(reac_paths, event_names)
    mondo_by_meddra = load_mondo_meddra_bridge(mondo_meddra_paths)
    rows = [
        output_row(row, target_names, faers_event_report_counts, mondo_by_meddra)
        for row in source_rows
    ]
    sort_rows(rows, list(target_names))

    output_path = Path(output_csv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)

    return {
        "rows": len(rows),
        "tracked_event_names": len(event_names),
        "matched_event_names": sum(1 for event_norm in event_names if faers_event_report_counts.get(event_norm)),
        "mondo_bridge_rows": len(mondo_by_meddra),
        "rows_with_mondo": sum(1 for row in rows if row["adverse_event_mondo_ids"]),
        "unique_meddra_with_mondo": len(
            {row["adverse_event_meddra_id"] for row in rows if row["adverse_event_mondo_ids"]}
        ),
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Export the four-ingredient GLP-1 FAERS adverse-event report-count CSV with MedDRA and SNOMED IDs."
        )
    )
    parser.add_argument("--input-csv", required=True, help="Mapped GLP-1 FAERS report CSV.")
    parser.add_argument("--drug-list", required=True, help="CSV with target ingredient RxCUIs.")
    parser.add_argument("--reac", action="append", required=True, help="Raw FAERS REAC ASCII file. Repeat for multiple quarters.")
    parser.add_argument("--output", required=True, help="Output CSV path.")
    parser.add_argument(
        "--mondo-meddra-paths",
        default=None,
        help=(
            "MONDO-to-MedDRA bridge detail CSV. Defaults to the 2026AA bridge report "
            "under outputs/reports when available."
        ),
    )
    args = parser.parse_args()

    mondo_meddra_paths = args.mondo_meddra_paths or default_mondo_meddra_paths()
    summary = export_report(args.input_csv, args.drug_list, args.reac, args.output, mondo_meddra_paths)
    print(f"Exported ingredient/adverse-event rows: {summary['rows']}")
    print(f"Tracked target adverse-event names: {summary['tracked_event_names']:,}")
    print(f"Matched target adverse-event names in all FAERS REAC: {summary['matched_event_names']:,}")
    print(f"Loaded MONDO MedDRA bridge rows: {summary['mondo_bridge_rows']:,}")
    print(
        "Rows with MONDO IDs: "
        f"{summary['rows_with_mondo']:,} "
        f"({summary['unique_meddra_with_mondo']:,} unique MedDRA IDs)"
    )
    print(f"Wrote: {args.output}")


if __name__ == "__main__":
    main()
