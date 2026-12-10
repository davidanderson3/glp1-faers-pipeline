#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

from _paths import repo_path


REPORT_FIELDNAMES = [
    "rxcui",
    "ingredient_id",
    "ingredient_names",
    "effect_meddra_id",
    "effect_name",
    "faers_case_count",
    "faers_exposed_case_count",
    "max_incidence_per_1000",
    "avg_incidence_per_1000",
    "max_multiple_of_avg",
    "raw_export_snomed_codes",
    "raw_export_snomed_strings",
    "drug_labels",
    "source_rxcuis",
    "source_combo_drug_labels",
    "source_co_ingredient_rxcuis",
    "source_co_ingredient_names",
    "expanded_brand_names",
    "matched_faers_drugnames",
    "matched_faers_prod_ai",
    "role_codes",
    "role_case_counts",
    "supporting_drug_rows",
    "source_period",
]


def first_present(row, *fieldnames):
    for fieldname in fieldnames:
        value = (row.get(fieldname) or "").strip()
        if value:
            return value
    return ""


def adapt_row(row, source_period):
    codes = first_present(row, "adverse_event_snomed_codes")
    names = first_present(row, "adverse_event_snomed_names")
    return {
        "rxcui": first_present(row, "ingredient_rxcui"),
        "ingredient_id": first_present(row, "ingredient_rxcui"),
        "ingredient_names": first_present(row, "ingredient_name"),
        "effect_meddra_id": first_present(row, "adverse_event_meddra_id"),
        "effect_name": first_present(row, "adverse_event_name"),
        "faers_case_count": first_present(row, "faers_case_count", "ingredient_adverse_event_case_count"),
        "faers_exposed_case_count": first_present(row, "faers_exposed_case_count", "ingredient_case_count"),
        "max_incidence_per_1000": first_present(row, "max_incidence_per_1000"),
        "avg_incidence_per_1000": first_present(row, "avg_incidence_per_1000"),
        "max_multiple_of_avg": first_present(row, "max_multiple_of_avg"),
        "raw_export_snomed_codes": codes,
        "raw_export_snomed_strings": names,
        "drug_labels": first_present(row, "drug_labels"),
        "source_rxcuis": first_present(row, "source_rxcuis"),
        "source_combo_drug_labels": first_present(row, "source_combo_drug_labels"),
        "source_co_ingredient_rxcuis": first_present(row, "source_co_ingredient_rxcuis"),
        "source_co_ingredient_names": first_present(row, "source_co_ingredient_names"),
        "expanded_brand_names": first_present(row, "expanded_brand_names"),
        "matched_faers_drugnames": first_present(row, "matched_faers_drugnames"),
        "matched_faers_prod_ai": first_present(row, "matched_faers_prod_ai"),
        "role_codes": first_present(row, "role_codes"),
        "role_case_counts": first_present(row, "role_case_counts"),
        "supporting_drug_rows": first_present(row, "supporting_drug_rows"),
        "source_period": source_period,
    }


def export_report_input(input_tsv, output_csv, source_period):
    rows = []
    with open(input_tsv, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rows.append(adapt_row(row, source_period))

    output_path = Path(output_csv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=REPORT_FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main():
    parser = argparse.ArgumentParser(
        description="Adapt the raw GLP-1 FAERS pair TSV into the base schema consumed by the SNOMED mapper."
    )
    parser.add_argument("--input", default=repo_path("outputs", "tables", "faers_glp1_ingredient_adverse_event_pairs.tsv"))
    parser.add_argument("--output", default=repo_path("outputs", "tables", "faers_glp1_2025q2_2026q1_report_input.csv"))
    parser.add_argument("--source-period", default="2025Q2-2026Q1")
    args = parser.parse_args()
    rows = export_report_input(args.input, args.output, args.source_period)
    print(f"Exported report input rows: {rows}")
    print(f"Wrote: {args.output}")


if __name__ == "__main__":
    main()
