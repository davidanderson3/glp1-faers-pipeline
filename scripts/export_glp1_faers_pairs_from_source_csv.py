#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path

from export_faers_rxcui_meddra_snomed_pairs import (
    EDGE_WEIGHT_METHOD,
    OUTPUT_FIELDNAMES,
    compute_disproportionality_stats,
    format_float,
)


COUNT_ONLY_FIELDNAMES = [
    "ingredient_rxcui",
    "ingredient_name",
    "adverse_event_meddra_id",
    "adverse_event_name",
    "adverse_event_snomed_codes",
    "adverse_event_snomed_names",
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
    "supporting_drug_row_count",
    "ingredient_adverse_event_case_count",
    "ingredient_case_count",
    "ingredient_without_adverse_event_case_count",
    "target_universe_case_count",
    "target_universe_adverse_event_case_count",
    "comparator_case_count",
    "comparator_adverse_event_case_count",
    "comparator_without_adverse_event_case_count",
]


def as_int(value):
    value = (value or "").strip()
    if not value:
        return 0
    return int(float(value))


def first_present(row, *fieldnames):
    for fieldname in fieldnames:
        value = (row.get(fieldname) or "").strip()
        if value:
            return value
    return ""


def load_target_drugs(path):
    targets = {}
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            rxcui = first_present(row, "RxCUI", "rxcui", "ingredient_rxcui")
            if not rxcui:
                continue
            targets[rxcui] = first_present(row, "Ingredient", "ingredient", "Drug", "drug", "Title")
    return targets


def load_source_rows(input_csv, allowed_rxcuis):
    rows = []
    with open(input_csv, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            rxcui = (row.get("rxcui") or "").strip()
            effect_code = (row.get("effect_meddra_id") or "").strip()
            if rxcui in allowed_rxcuis and effect_code:
                rows.append(row)
    return rows


def compute_universe_counts(rows):
    ingredient_exposure_counts = {}
    reaction_case_counts = {}
    for row in rows:
        rxcui = (row.get("rxcui") or "").strip()
        effect_code = (row.get("effect_meddra_id") or "").strip()
        exposed_count = as_int(row.get("faers_exposed_case_count"))
        case_count = as_int(row.get("faers_case_count"))
        ingredient_exposure_counts[rxcui] = max(
            ingredient_exposure_counts.get(rxcui, 0),
            exposed_count,
        )
        reaction_case_counts[effect_code] = reaction_case_counts.get(effect_code, 0) + case_count
    return ingredient_exposure_counts, reaction_case_counts, sum(ingredient_exposure_counts.values())


def output_row(row, target_names, ingredient_exposure_counts, reaction_case_counts, total_exposed_case_count):
    rxcui = (row.get("rxcui") or "").strip()
    effect_code = (row.get("effect_meddra_id") or "").strip()
    pair_case_count = as_int(row.get("faers_case_count"))
    ingredient_exposed_case_count = ingredient_exposure_counts.get(rxcui, 0)
    reaction_case_count = reaction_case_counts.get(effect_code, 0)
    comparator_exposed_case_count = max(total_exposed_case_count - ingredient_exposed_case_count, 0)
    comparator_reaction_case_count = max(reaction_case_count - pair_case_count, 0)
    a = pair_case_count
    b = max(ingredient_exposed_case_count - pair_case_count, 0)
    c = comparator_reaction_case_count
    d = max(comparator_exposed_case_count - comparator_reaction_case_count, 0)
    disproportionality = compute_disproportionality_stats(a, b, c, d)
    expected_case_count = (
        (ingredient_exposed_case_count * reaction_case_count / total_exposed_case_count)
        if total_exposed_case_count > 0
        else None
    )
    observed_expected_ratio = (
        (pair_case_count / expected_case_count)
        if expected_case_count and expected_case_count > 0
        else None
    )

    return {
        "ingredient_rxcui": rxcui,
        "ingredient_name": first_present(row, "ingredient_names") or target_names.get(rxcui, ""),
        "adverse_event_meddra_id": effect_code,
        "adverse_event_name": first_present(row, "effect_name"),
        "adverse_event_snomed_codes": first_present(row, "preferred_mapping_codes", "snomed_codes", "any_codes"),
        "adverse_event_snomed_names": first_present(row, "preferred_mapping_strings", "snomed_strings", "any_strings"),
        "signal_weight": format_float(disproportionality["signal_weight"], digits=6),
        "signal_weight_method": EDGE_WEIGHT_METHOD,
        "scd_rxcuis": "",
        "sbd_rxcuis": "",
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
        "supporting_drug_rows": as_int(row.get("supporting_drug_rows")),
        "faers_case_count": pair_case_count,
        "faers_exposed_case_count": as_int(row.get("faers_exposed_case_count")),
        "max_incidence_per_1000": first_present(row, "max_incidence_per_1000"),
        "avg_incidence_per_1000": first_present(row, "avg_incidence_per_1000"),
        "max_multiple_of_avg": first_present(row, "max_multiple_of_avg"),
        "target_universe_total_exposed_case_count": total_exposed_case_count,
        "target_universe_ingredient_exposed_case_count": ingredient_exposed_case_count,
        "target_universe_comparator_exposed_case_count": comparator_exposed_case_count,
        "target_universe_reaction_case_count": reaction_case_count,
        "target_universe_comparator_reaction_case_count": comparator_reaction_case_count,
        "target_universe_expected_case_count": format_float(expected_case_count, digits=6),
        "target_universe_observed_expected_ratio": format_float(observed_expected_ratio, digits=6),
        "A": a,
        "B": b,
        "C": c,
        "D": d,
        "PRR": format_float(disproportionality["PRR"], digits=6),
        "PRR_error": format_float(disproportionality["PRR_error"], digits=6),
        "PRR_lcl_95": format_float(disproportionality["PRR_lcl_95"], digits=6),
        "ROR": format_float(disproportionality["ROR"], digits=6),
        "mean_reporting_frequency": format_float(disproportionality["mean_reporting_frequency"], digits=8),
        "comparator_reporting_frequency": format_float(disproportionality["comparator_reporting_frequency"], digits=8),
        "PRR_haldane": format_float(disproportionality["PRR_haldane"], digits=6),
        "PRR_haldane_error": format_float(disproportionality["PRR_haldane_error"], digits=6),
        "PRR_haldane_lcl_95": format_float(disproportionality["PRR_haldane_lcl_95"], digits=6),
    }


def count_output_row(row, target_names, ingredient_exposure_counts, reaction_case_counts, total_exposed_case_count):
    rxcui = (row.get("rxcui") or "").strip()
    effect_code = (row.get("effect_meddra_id") or "").strip()
    pair_case_count = as_int(row.get("faers_case_count"))
    ingredient_case_count = ingredient_exposure_counts.get(rxcui, 0)
    adverse_event_case_count = reaction_case_counts.get(effect_code, 0)
    comparator_case_count = max(total_exposed_case_count - ingredient_case_count, 0)
    comparator_adverse_event_case_count = max(adverse_event_case_count - pair_case_count, 0)

    return {
        "ingredient_rxcui": rxcui,
        "ingredient_name": first_present(row, "ingredient_names") or target_names.get(rxcui, ""),
        "adverse_event_meddra_id": effect_code,
        "adverse_event_name": first_present(row, "effect_name"),
        "adverse_event_snomed_codes": first_present(row, "preferred_mapping_codes", "snomed_codes", "any_codes"),
        "adverse_event_snomed_names": first_present(row, "preferred_mapping_strings", "snomed_strings", "any_strings"),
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
        "supporting_drug_row_count": as_int(row.get("supporting_drug_rows")),
        "ingredient_adverse_event_case_count": pair_case_count,
        "ingredient_case_count": ingredient_case_count,
        "ingredient_without_adverse_event_case_count": max(ingredient_case_count - pair_case_count, 0),
        "target_universe_case_count": total_exposed_case_count,
        "target_universe_adverse_event_case_count": adverse_event_case_count,
        "comparator_case_count": comparator_case_count,
        "comparator_adverse_event_case_count": comparator_adverse_event_case_count,
        "comparator_without_adverse_event_case_count": max(
            comparator_case_count - comparator_adverse_event_case_count,
            0,
        ),
    }


def sort_rows(rows):
    rows.sort(
        key=lambda row: (
            -int(
                row.get("faers_case_count")
                or row.get("ingredient_adverse_event_case_count")
                or 0
            ),
            (row.get("adverse_event_name") or "").lower(),
            row.get("ingredient_rxcui") or "",
        )
    )


def export_pairs(input_csv, drug_list, output_tsv, counts_only=False):
    target_names = load_target_drugs(drug_list)
    if not target_names:
        raise SystemExit(f"No target RxCUIs found in drug list: {drug_list}")
    source_rows = load_source_rows(input_csv, set(target_names))
    ingredient_exposure_counts, reaction_case_counts, total_exposed_case_count = compute_universe_counts(source_rows)
    row_builder = count_output_row if counts_only else output_row
    rows = [row_builder(row, target_names, ingredient_exposure_counts, reaction_case_counts, total_exposed_case_count)
            for row in source_rows]
    sort_rows(rows)

    output_path = Path(output_tsv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = COUNT_ONLY_FIELDNAMES if counts_only else OUTPUT_FIELDNAMES
    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main():
    csv.field_size_limit(10 * 1024 * 1024)
    parser = argparse.ArgumentParser(
        description="Filter the copied GLP-1 FAERS pair CSV to target ingredients and write the plain pair TSV."
    )
    parser.add_argument("--input-csv", required=True, help="Pair-level source CSV, such as glp1_target_faers.csv.")
    parser.add_argument("--drug-list", required=True, help="CSV with target ingredient RxCUIs.")
    parser.add_argument("--output", required=True, help="Output TSV path.")
    parser.add_argument(
        "--counts-only",
        action="store_true",
        help="Write only identifiers, mapping evidence, and FAERS count columns. Excludes weights, ratios, rates, and expected values.",
    )
    args = parser.parse_args()

    count = export_pairs(args.input_csv, args.drug_list, args.output, counts_only=args.counts_only)
    print(f"Exported unique ingredient/adverse-event pairs: {count}")
    print(f"Wrote: {args.output}")


if __name__ == "__main__":
    main()
