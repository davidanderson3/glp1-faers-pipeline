#!/usr/bin/env python3
import argparse
import json
import sys
import time
from collections import defaultdict

from _drug_matching import (
    resolve_drug_list_to_ingredients,
    resolve_drug_row_ingredient_ids,
)
from _paths import repo_path
from _source_requirements import require_sources


ROLE_SORT_ORDER = {
    "PS": 0,
    "SS": 1,
}


def norm_key(value):
    return " ".join("".join(c.lower() if c.isalnum() else " " for c in value).split())


def normalize_role(value):
    role = (value or "").strip().upper()
    return role or "UNK"


def sort_roles(values):
    return sorted(values, key=lambda value: (ROLE_SORT_ORDER.get(value, 99), value))


def case_key(item):
    caseid = (item.get("caseid") or "").strip()
    primaryid = (item.get("primaryid") or "").strip()
    return caseid or primaryid


def collect_ingredient_rxcuis(item):
    codes = set()
    rxnorm = item.get("rxnorm") or {}
    for entry in rxnorm.get("prod_ai", []):
        if entry.get("tty") != "IN":
            continue
        code = (entry.get("code") or "").strip()
        if code:
            codes.add(code)
    return sorted(codes)


def select_drug_list_rxcuis(
    item,
    allowed_ingredient_ids,
    ingredient_name,
    ingredient_name_index,
    brand_name_index,
    canonical_output_ids_by_member,
):
    drug = item.get("drug") or {}
    drug_label = (drug.get("drugname") or "").strip()
    ingredient_label = (drug.get("prod_ai") or "").strip()
    return resolve_drug_row_ingredient_ids(
        drug_label,
        ingredient_label,
        collect_ingredient_rxcuis(item),
        allowed_ingredient_ids,
        ingredient_name,
        ingredient_name_index,
        brand_name_index=brand_name_index,
        canonical_output_ids_by_member=canonical_output_ids_by_member,
    )


def select_drug_group(item, preferred_rxcuis=None):
    drug = item.get("drug") or {}
    drug_label = (drug.get("drugname") or "").strip()
    ingredient_label = (drug.get("prod_ai") or "").strip()
    rxcuis = sorted(preferred_rxcuis) if preferred_rxcuis is not None else collect_ingredient_rxcuis(item)

    if rxcuis:
        return f"rxcui:{'|'.join(rxcuis)}", drug_label or ingredient_label, ingredient_label, rxcuis

    ingredient_key = norm_key(ingredient_label)
    if ingredient_key:
        return f"ingredient:{ingredient_key}", drug_label or ingredient_label, ingredient_label, []

    drug_key = norm_key(drug_label)
    if drug_key:
        return f"drug:{drug_key}", drug_label, ingredient_label, []

    return None, "", "", []


MEDDRA_DISPLAY_NAME_OVERRIDES = {
    "10083622": "Attention deficit hyperactivity disorder",
}


def reaction_display_code(reaction):
    matches = reaction.get("meddra_matches") or []
    reaction_term = norm_key(reaction.get("pt") or "")

    def rank(match):
        exact_text = norm_key(match.get("str") or "") == reaction_term
        tty = (match.get("tty") or "").strip()
        code = (match.get("code") or "").strip()
        return (
            0 if exact_text else 1,
            {"PT": 0, "LLT": 1}.get(tty, 2),
            not code.isdigit(),
            code,
        )

    ranked = sorted(
        (match for match in matches if (match.get("code") or "").strip()),
        key=rank,
    )
    return (ranked[0].get("code") or "").strip() if ranked else ""


def reaction_display_label(reaction, code):
    return MEDDRA_DISPLAY_NAME_OVERRIDES.get(
        code,
        (reaction.get("pt") or "").strip(),
    )


def snomed_codes(reaction):
    codes = []
    for match in reaction.get("snomed_matches") or []:
        code = match.get("code")
        if code and code not in codes:
            codes.append(code)
    return codes


def incidence_per_thousand(count, patients):
    if not patients:
        return ""
    return f"{(count / patients) * 1000:.4f}"


def pick_display_value(counts):
    if not counts:
        return ""
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))[0][0]


def canonical_output_labels(rxcuis, output_labels_by_id, ingredient_name):
    labels = []
    seen = set()
    for rxcui in sorted(rxcuis):
        added = False
        for value in output_labels_by_id.get(rxcui, []):
            if value and value not in seen:
                seen.add(value)
                labels.append(value)
                added = True
                break
        if added:
            continue
        fallback = (ingredient_name.get(rxcui) or "").strip()
        if fallback and fallback not in seen:
            seen.add(fallback)
            labels.append(fallback)
    return labels


def role_case_counts(role_sets):
    return {
        role: len(case_ids)
        for role, case_ids in sorted(role_sets.items(), key=lambda item: (ROLE_SORT_ORDER.get(item[0], 99), item[0]))
        if case_ids
    }


def main():
    parser = argparse.ArgumentParser(description="Precompute FAERS distribution tables.")
    parser.add_argument(
        "--jsonl",
        default=repo_path("outputs", "json", "faers_drug_reac_2025q3_with_codes.jsonl"),
        help="Path to FAERS JSONL output",
    )
    parser.add_argument(
        "--exposure",
        default=repo_path("data", "reference", "exposure_2023.json"),
        help="Deprecated and ignored. Incidence is derived from FAERS primary-suspect row counts.",
    )
    parser.add_argument(
        "--out-drug",
        default=repo_path("outputs", "json", "precomputed_drug_reaction.jsonl"),
        help="Output path for drug->reaction table",
    )
    parser.add_argument(
        "--out-reaction",
        default=repo_path("outputs", "json", "precomputed_reaction_drug.jsonl"),
        help="Output path for reaction->drug table",
    )
    parser.add_argument(
        "--drug-list",
        default=repo_path("nSIDES for REAL-KG", "drugs.csv"),
        help="Drug list CSV used to prefilter processing to matching RxCUIs.",
    )
    parser.add_argument(
        "--no-drug-list-filter",
        action="store_true",
        help="Disable the default drugs.csv prefilter and process all drugs in the JSONL input.",
    )
    parser.add_argument(
        "--all-roles",
        action="store_true",
        help="Include all role_cod values. By default only primary suspect rows are aggregated.",
    )
    parser.add_argument(
        "--ingredient-vocab",
        default=repo_path("nSIDES for REAL-KG", "vocab_rxnorm_ingredient.csv"),
        help="Ingredient vocabulary CSV used to resolve drug-list rows to ingredient RxCUIs.",
    )
    parser.add_argument(
        "--ingredient-to-product",
        default=repo_path("nSIDES for REAL-KG", "vocab_rxnorm_ingredient_to_product.csv"),
        help="Ingredient-to-product CSV used to resolve product RxCUIs to ingredients.",
    )
    parser.add_argument(
        "--product-vocab",
        default=repo_path("nSIDES for REAL-KG", "vocab_rxnorm_product.csv"),
        help="RxNorm product vocabulary CSV used for brand-name expansion.",
    )
    args = parser.parse_args()
    require_sources(
        "scripts/precompute_tables.py",
        [
            {"path": args.jsonl, "label": "FAERS coded JSONL", "source_key": "derived_precomputed_faers", "flag": "--jsonl", "note": "Generate this with scripts/extract_drug_reac_json.py first."},
        ],
    )

    allowed_ingredient_ids = None
    ingredient_name = None
    ingredient_name_index = None
    brand_name_index = None
    canonical_output_ids_by_member = {}
    output_labels_by_id = {}
    if not args.no_drug_list_filter:
        require_sources(
            "scripts/precompute_tables.py",
            [
                {"path": args.drug_list, "label": "nSIDES drugs.csv", "source_key": "nsides_bundle", "flag": "--drug-list"},
                {
                    "path": args.ingredient_vocab,
                    "label": "RxNorm ingredient vocabulary CSV",
                    "source_key": "nsides_bundle",
                    "flag": "--ingredient-vocab",
                },
                {
                    "path": args.ingredient_to_product,
                    "label": "RxNorm ingredient-to-product CSV",
                    "source_key": "nsides_bundle",
                    "flag": "--ingredient-to-product",
                },
                {
                    "path": args.product_vocab,
                    "label": "RxNorm product vocabulary CSV",
                    "source_key": "nsides_bundle",
                    "flag": "--product-vocab",
                },
            ],
        )
        drug_list_resolution = resolve_drug_list_to_ingredients(
            args.drug_list,
            ingredient_vocab_path=args.ingredient_vocab,
            ingredient_to_product_path=args.ingredient_to_product,
            product_vocab_path=args.product_vocab,
        )
        allowed_ingredient_ids = drug_list_resolution["selected_ingredient_ids"]
        ingredient_name = drug_list_resolution["ingredient_name"]
        ingredient_name_index = drug_list_resolution["ingredient_name_index"]
        brand_name_index = drug_list_resolution["brand_name_index"]
        canonical_output_ids_by_member = drug_list_resolution["canonical_output_ids_by_member"]
        output_labels_by_id = drug_list_resolution["output_labels_by_id"]
        print(
            (
                f"[info] Loaded {len(drug_list_resolution['allowed_input_rxcuis']):,} numeric drug-list RxCUIs "
                f"and resolved them to {len(allowed_ingredient_ids):,} ingredient RxCUIs from: {args.drug_list}"
            ),
            file=sys.stderr,
        )

    drug_reaction_case_sets = defaultdict(lambda: defaultdict(set))
    reaction_drug_case_sets = defaultdict(lambda: defaultdict(set))
    total_reaction_case_sets = defaultdict(set)
    reaction_drug_row_counts = defaultdict(lambda: defaultdict(int))
    drug_reaction_row_counts = defaultdict(lambda: defaultdict(int))
    snomed_by_reaction = {}
    drug_ingredient_counts = {}
    drug_label_counts = {}
    drug_rxcui = {}
    drug_case_sets = defaultdict(set)
    drug_row_totals = defaultdict(int)
    drug_role_case_sets = defaultdict(lambda: defaultdict(set))
    reaction_drug_role_case_sets = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    total_drug_case_pairs = set()
    filtered_out_drug_rows = 0

    count = 0
    last_log = time.time()
    with open(args.jsonl, "r", encoding="utf-8") as f:
        for line in f:
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] JSONL lines: {count:,}", file=sys.stderr)
                last_log = time.time()
            line = line.strip()
            if not line:
                continue
            item = json.loads(line)
            drug = item.get("drug") or {}
            role = normalize_role(drug.get("role_cod"))
            if not args.all_roles and role != "PS":
                continue
            if allowed_ingredient_ids is not None:
                matched_rxcuis = select_drug_list_rxcuis(
                    item,
                    allowed_ingredient_ids,
                    ingredient_name,
                    ingredient_name_index,
                    brand_name_index,
                    canonical_output_ids_by_member,
                )
                if not matched_rxcuis:
                    filtered_out_drug_rows += 1
                    continue
            drug_key, drug_label, ingredient_label, rxcuis = select_drug_group(
                item,
                preferred_rxcuis=matched_rxcuis if allowed_ingredient_ids is not None else None,
            )
            if not drug_key:
                continue

            drug_ingredient_counts.setdefault(drug_key, {})
            drug_label_counts.setdefault(drug_key, {})
            drug_rxcui.setdefault(drug_key, set())

            current_case = case_key(item)
            if not current_case:
                continue

            drug_row_totals[drug_key] += 1
            drug_case_sets[drug_key].add(current_case)
            drug_role_case_sets[drug_key][role].add(current_case)
            total_drug_case_pairs.add((drug_key, current_case))
            if drug_label:
                label_counts = drug_label_counts[drug_key]
                label_counts[drug_label] = label_counts.get(drug_label, 0) + 1

            if ingredient_label:
                ingredient_counts = drug_ingredient_counts[drug_key]
                ingredient_counts[ingredient_label] = ingredient_counts.get(ingredient_label, 0) + 1

            for code in (matched_rxcuis if allowed_ingredient_ids is not None else rxcuis):
                drug_rxcui[drug_key].add(code)

            indication_text = {
                (ind.get("pt") or "").strip().lower()
                for ind in (item.get("indications") or [])
                if ind.get("pt")
            }
            indication_codes = {
                reaction_display_code(ind)
                for ind in (item.get("indications") or [])
                if ind
            }
            indication_codes.discard("")

            seen = set()
            for reaction in item.get("reactions") or []:
                pt = reaction.get("pt") if reaction else ""
                if not pt:
                    continue
                code = reaction_display_code(reaction)
                reaction_label = reaction_display_label(reaction, code)
                if code and code in indication_codes:
                    continue
                if pt.strip().lower() in indication_text:
                    continue
                key = f"{reaction_label or pt}||{code}"
                if key in seen:
                    continue
                seen.add(key)

                total_reaction_case_sets[key].add((drug_key, current_case))
                snomed_by_reaction.setdefault(key, set()).update(snomed_codes(reaction))

                drug_reaction_case_sets[drug_key][key].add(current_case)
                reaction_drug_case_sets[key][drug_key].add(current_case)
                drug_reaction_row_counts[drug_key][key] += 1
                reaction_drug_row_counts[key][drug_key] += 1
                reaction_drug_role_case_sets[key][drug_key][role].add(current_case)

    total_drug_case_count = len(total_drug_case_pairs)

    drug_records = []
    for drug_key, reaction_case_map in drug_reaction_case_sets.items():
        patients = len(drug_case_sets.get(drug_key, set()))
        rxcuis = sorted(drug_rxcui.get(drug_key, set()))
        canonical_labels = canonical_output_labels(rxcuis, output_labels_by_id, ingredient_name or {})
        drug_label = " | ".join(canonical_labels) if canonical_labels else pick_display_value(drug_label_counts.get(drug_key, {}))
        reactions = []
        for key, case_ids in reaction_case_map.items():
            count = len(case_ids)
            reaction_label, code = key.split("||", 1)
            avg_rate = incidence_per_thousand(len(total_reaction_case_sets.get(key, set())), total_drug_case_count)
            inc = incidence_per_thousand(count, patients)
            multiple = ""
            if inc and avg_rate and float(avg_rate) > 0:
                multiple = f"{float(inc) / float(avg_rate):.2f}"
            reactions.append(
                {
                    "label": reaction_label,
                    "code": code,
                    "snomed_codes": sorted(snomed_by_reaction.get(key, set())),
                    "count": count,
                    "supporting_drug_rows": drug_reaction_row_counts.get(drug_key, {}).get(key, 0),
                    "incidence_per_1000": inc,
                    "avg_incidence_per_1000": avg_rate,
                    "ratio": multiple,
                }
            )
        reactions.sort(key=lambda r: (float(r["ratio"] or 0), r["count"]), reverse=True)
        drug_records.append(
            {
                "key": drug_key,
                "label": drug_label,
                "patients": patients,
                "supporting_drug_rows": drug_row_totals.get(drug_key, 0),
                "role_codes": sort_roles(drug_role_case_sets.get(drug_key, {}).keys()),
                "role_case_counts": role_case_counts(drug_role_case_sets.get(drug_key, {})),
                "reactions": reactions,
            }
        )

    reaction_records = []
    for reaction_key, drug_case_map in reaction_drug_case_sets.items():
        label, code = reaction_key.split("||", 1)
        avg_rate = incidence_per_thousand(len(total_reaction_case_sets.get(reaction_key, set())), total_drug_case_count)
        snomed_list = sorted(snomed_by_reaction.get(reaction_key, set()))
        drugs = []
        for drug_key, case_ids in drug_case_map.items():
            count = len(case_ids)
            patients = len(drug_case_sets.get(drug_key, set()))
            inc = incidence_per_thousand(count, patients)
            multiple = ""
            if inc and avg_rate and float(avg_rate) > 0:
                multiple = f"{float(inc) / float(avg_rate):.2f}"
            rxcuis = sorted(drug_rxcui.get(drug_key, set()))
            canonical_labels = canonical_output_labels(rxcuis, output_labels_by_id, ingredient_name or {})
            ingredient = " | ".join(canonical_labels)
            drug_label = ingredient or pick_display_value(drug_label_counts.get(drug_key, {}))
            ingredient_counts = drug_ingredient_counts.get(drug_key, {})
            matched_faers_drugnames = sorted(drug_label_counts.get(drug_key, {}))
            matched_faers_prod_ai = sorted(ingredient_counts)
            pair_role_case_counts = role_case_counts(reaction_drug_role_case_sets.get(reaction_key, {}).get(drug_key, {}))
            drugs.append(
                {
                    "label": drug_label,
                    "ingredient": ingredient,
                    "matched_faers_drugnames": matched_faers_drugnames,
                    "matched_faers_prod_ai": matched_faers_prod_ai,
                    "rxcui": rxcuis,
                    "count": count,
                    "supporting_drug_rows": reaction_drug_row_counts.get(reaction_key, {}).get(drug_key, 0),
                    "exposed_case_count": patients,
                    "role_codes": sort_roles(pair_role_case_counts.keys()),
                    "role_case_counts": pair_role_case_counts,
                    "incidence_per_1000": inc,
                    "avg_incidence_per_1000": avg_rate,
                    "multiple_of_avg": multiple,
                }
            )
        drugs.sort(key=lambda d: (float(d["multiple_of_avg"] or 0), d["count"]), reverse=True)
        reaction_records.append(
            {
                "key": reaction_key,
                "label": label,
                "code": code,
                "snomed_codes": snomed_list,
                "avg_incidence_per_1000": avg_rate,
                "drugs": drugs,
            }
        )

    with open(args.out_drug, "w", encoding="utf-8") as f:
        for record in drug_records:
            json.dump(record, f, ensure_ascii=True)
            f.write("\n")
    with open(args.out_reaction, "w", encoding="utf-8") as f:
        for record in reaction_records:
            json.dump(record, f, ensure_ascii=True)
            f.write("\n")

    if allowed_ingredient_ids is not None:
        print(
            f"[info] Filtered out drug rows outside drug list: {filtered_out_drug_rows:,}",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
