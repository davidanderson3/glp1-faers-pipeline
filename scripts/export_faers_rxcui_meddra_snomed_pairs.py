#!/usr/bin/env python3
import argparse
import csv
import json
import math
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

from _drug_matching import (
    default_rxnorm_release_dir,
    load_rxnorm_release_index,
    load_product_vocab,
    resolve_drug_list_to_ingredients,
    resolve_drug_row_ingredient_ids,
)
from _paths import default_mrconso_path, repo_path
from _source_requirements import require_sources


RXNAV_PRODUCT_TTYS = {"SCD", "SBD", "GPCK", "BPCK"}
PRODUCT_TTY_BUCKETS = ("SCD", "SBD")
PRODUCT_LOOKUP_SOURCES = {"release", "api", "product-vocab"}
EDGE_WEIGHT_METHOD = (
    "OFFSIDES-style PRR 95% lower confidence bound on log scale, "
    "mapped from PRR lower bound 1..10 to signal_weight 0..1; "
    "counts use the selected target-ingredient universe"
)
OUTPUT_FIELDNAMES = [
    "ingredient_rxcui",
    "ingredient_name",
    "adverse_event_meddra_id",
    "adverse_event_name",
    "adverse_event_snomed_codes",
    "adverse_event_snomed_names",
    "signal_weight",
    "signal_weight_method",
    "scd_rxcuis",
    "sbd_rxcuis",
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
    "faers_case_count",
    "faers_exposed_case_count",
    "max_incidence_per_1000",
    "avg_incidence_per_1000",
    "max_multiple_of_avg",
    "target_universe_total_exposed_case_count",
    "target_universe_ingredient_exposed_case_count",
    "target_universe_comparator_exposed_case_count",
    "target_universe_reaction_case_count",
    "target_universe_comparator_reaction_case_count",
    "target_universe_expected_case_count",
    "target_universe_observed_expected_ratio",
    "A",
    "B",
    "C",
    "D",
    "PRR",
    "PRR_error",
    "PRR_lcl_95",
    "ROR",
    "mean_reporting_frequency",
    "comparator_reporting_frequency",
    "PRR_haldane",
    "PRR_haldane_error",
    "PRR_haldane_lcl_95",
]


def as_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def format_float(value, digits=6):
    if value is None:
        return ""
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return f"{value:.{digits}f}"


def clamp(value, lower=0.0, upper=1.0):
    return max(lower, min(upper, value))


def reporting_frequency(event_count, exposed_count):
    if exposed_count <= 0:
        return None
    return event_count / exposed_count


def proportional_reporting_ratio(a, b, c, d):
    exposed_total = a + b
    comparator_total = c + d
    if exposed_total <= 0 or comparator_total <= 0:
        return None
    exposed_rate = a / exposed_total
    comparator_rate = c / comparator_total
    if comparator_rate == 0:
        return math.inf if exposed_rate > 0 else None
    return exposed_rate / comparator_rate


def prr_log_error(a, b, c, d):
    exposed_total = a + b
    comparator_total = c + d
    if a <= 0 or c <= 0 or exposed_total <= 0 or comparator_total <= 0:
        return None
    variance = (1 / a) - (1 / exposed_total) + (1 / c) - (1 / comparator_total)
    return math.sqrt(max(variance, 0.0))


def reporting_odds_ratio(a, b, c, d):
    if b == 0 or c == 0:
        return math.inf if a > 0 and d > 0 else None
    if a == 0 or d == 0:
        return 0.0
    return (a * d) / (b * c)


def ratio_lcl_95(ratio, error):
    if ratio is None or error is None or ratio <= 0 or math.isinf(ratio):
        return None
    return math.exp(math.log(ratio) - (1.96 * error))


def compute_signal_weight(prr, prr_error):
    """
    Match the repo's OFFSIDES confidence transform: use the 95% lower
    confidence bound of PRR, with lower bound 1 -> 0 and 10 -> 1.
    """
    if prr is None or prr <= 1.0 or prr_error is None:
        return 0.0
    log_lcl = math.log(prr) - (1.96 * prr_error)
    if log_lcl <= 0:
        return 0.0
    return clamp(log_lcl / math.log(10.0))


def continuity_corrected_counts(a, b, c, d):
    counts = (a, b, c, d)
    if all(value > 0 for value in counts):
        return counts
    return tuple(value + 0.5 for value in counts)


def compute_disproportionality_stats(a, b, c, d):
    prr = proportional_reporting_ratio(a, b, c, d)
    prr_error = prr_log_error(a, b, c, d)
    prr_lcl = ratio_lcl_95(prr, prr_error)
    ror = reporting_odds_ratio(a, b, c, d)

    cc_a, cc_b, cc_c, cc_d = continuity_corrected_counts(a, b, c, d)
    prr_cc = proportional_reporting_ratio(cc_a, cc_b, cc_c, cc_d)
    prr_cc_error = prr_log_error(cc_a, cc_b, cc_c, cc_d)
    prr_cc_lcl = ratio_lcl_95(prr_cc, prr_cc_error)

    return {
        "mean_reporting_frequency": reporting_frequency(a, a + b),
        "comparator_reporting_frequency": reporting_frequency(c, c + d),
        "PRR": prr,
        "PRR_error": prr_error,
        "PRR_lcl_95": prr_lcl,
        "ROR": ror,
        "PRR_haldane": prr_cc,
        "PRR_haldane_error": prr_cc_error,
        "PRR_haldane_lcl_95": prr_cc_lcl,
        "signal_weight": compute_signal_weight(prr_cc, prr_cc_error),
    }


def load_snomed_names_from_mrconso(mrconso_path, target_codes, existing_names=None):
    if not target_codes:
        return dict(existing_names or {})

    tty_rank = {
        "PT": 0,
        "FN": 1,
    }
    ranked = {
        code: (name, (-1, len(name), name))
        for code, name in (existing_names or {}).items()
        if name
    }
    with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        for line in f:
            row = line.rstrip("\n").split("|")
            if len(row) < 17:
                continue
            sab = (row[11] or "").strip()
            lang = (row[1] or "").strip()
            tty = (row[12] or "").strip()
            code = (row[13] or "").strip()
            name = (row[14] or "").strip()
            suppress = (row[16] or "").strip()
            if code not in target_codes or not name:
                continue
            if sab not in {"SNOMEDCT_US", "SNOMEDCT"} or lang != "ENG":
                continue
            if suppress and suppress != "N":
                continue
            candidate_rank = (tty_rank.get(tty, 2), len(name), name)
            current = ranked.get(code)
            if current is None or candidate_rank < current[1]:
                ranked[code] = (name, candidate_rank)
    return {code: value[0] for code, value in ranked.items()}


def sorted_join(values):
    return " | ".join(sorted(value for value in values if value))


def sorted_code_join(values):
    return " | ".join(sorted((value for value in values if value), key=lambda value: (not value.isdigit(), value)))


def sort_roles(values):
    role_order = {"PS": 0, "SS": 1}
    return sorted(values, key=lambda value: (role_order.get(value, 99), value))


def format_role_case_counts(role_case_counts):
    parts = []
    for role in sort_roles(role_case_counts):
        count = role_case_counts.get(role)
        if count:
            parts.append(f"{role}:{count}")
    return " | ".join(parts)


def norm_text(value):
    return " ".join("".join(char.lower() if char.isalnum() else " " for char in (value or "")).split())


def fetch_json(url, timeout):
    request = Request(url, headers={"User-Agent": "faers-product-rxcui-export"})
    with urlopen(request, timeout=timeout) as response:
        return json.load(response)


def product_name_allowed(product_name, ingredient_name, known_ingredient_names):
    normalized_name = norm_text(product_name)
    normalized_ingredient = norm_text(ingredient_name)
    if not normalized_name or not normalized_ingredient:
        return False
    if normalized_ingredient not in normalized_name:
        return False
    if " insulin " in f" {normalized_name} ":
        return False
    for other_name in known_ingredient_names:
        if other_name == normalized_ingredient:
            continue
        if other_name and other_name in normalized_name:
            return False
    return True


def empty_product_bucket_map():
    return {tty: set() for tty in PRODUCT_TTY_BUCKETS} | {"all": set()}


def add_product_bucket(bucket_map, product_rxcui, tty):
    if not product_rxcui:
        return
    bucket_map["all"].add(product_rxcui)
    if tty in PRODUCT_TTY_BUCKETS:
        bucket_map[tty].add(product_rxcui)


def rxnav_product_ids_for_ingredient(ingredient_rxcui, ingredient_name, known_ingredient_names, timeout):
    payload = fetch_json(
        f"https://rxnav.nlm.nih.gov/REST/rxcui/{quote(ingredient_rxcui)}/allrelated.json",
        timeout,
    )
    bucket_map = empty_product_bucket_map()
    for group in payload.get("allRelatedGroup", {}).get("conceptGroup", []):
        tty = (group.get("tty") or "").strip()
        if tty not in RXNAV_PRODUCT_TTYS:
            continue
        for concept in group.get("conceptProperties") or []:
            product_rxcui = (concept.get("rxcui") or "").strip()
            product_name = (concept.get("name") or "").strip()
            if not product_rxcui or not product_name:
                continue
            if product_name_allowed(product_name, ingredient_name, known_ingredient_names):
                add_product_bucket(bucket_map, product_rxcui, tty)
    return bucket_map


def local_product_ids_for_ingredient(
    ingredient_rxcui,
    ingredient_name,
    known_ingredient_names,
    product_name_by_id,
    product_term_type_by_id,
    product_ids_by_ingredient=None,
):
    bucket_map = empty_product_bucket_map()
    product_ids = product_ids_by_ingredient.get(ingredient_rxcui) if product_ids_by_ingredient else None
    if product_ids is None:
        product_ids = product_name_by_id.keys()
    for product_id in product_ids:
        product_name = product_name_by_id.get(product_id, "")
        tty = product_term_type_by_id.get(product_id)
        if tty not in RXNAV_PRODUCT_TTYS:
            continue
        if product_name_allowed(product_name, ingredient_name, known_ingredient_names):
            add_product_bucket(bucket_map, product_id, tty)
    return bucket_map


def fail_missing_data(message):
    raise SystemExit(message)


def main():
    csv.field_size_limit(10 * 1024 * 1024)
    parser = argparse.ArgumentParser(
        description="Export FAERS-derived RXCUI/MedDRA/SNOMED pairs as a TSV."
    )
    parser.add_argument(
        "--input",
        default=repo_path("outputs", "json", "precomputed_reaction_drug.jsonl"),
        help="Path to precomputed reaction->drug JSONL",
    )
    parser.add_argument(
        "--concept",
        default=repo_path("data", "reference", "ohdsi", "CONCEPT.csv"),
        help="Legacy OHDSI CONCEPT.csv path. SNOMED names are loaded from --mrconso for this export.",
    )
    parser.add_argument(
        "--mrconso",
        default=default_mrconso_path(),
        help="Path to UMLS MRCONSO.RRF used to fill SNOMED names missing from OHDSI CONCEPT.csv.",
    )
    parser.add_argument(
        "--output",
        default=repo_path("outputs", "tables", "faers_rxcui_meddra_snomed_pairs.tsv"),
        help="Output TSV path",
    )
    parser.add_argument(
        "--drug-list",
        default=repo_path("nSIDES for REAL-KG", "drugs.csv"),
        help="Drug list CSV used to filter allowed RxCUIs",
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
        "--rxnorm-release-dir",
        default=default_rxnorm_release_dir(),
        help="Local RxNorm release directory containing RXNCONSO.RRF and RXNREL.RRF. Defaults to the detected workspace release if available.",
    )
    parser.add_argument(
        "--product-vocab",
        default="",
        help="Optional compatibility fallback for legacy product vocabulary CSV. Leave empty to use the local RxNorm release instead.",
    )
    parser.add_argument(
        "--product-lookup-source",
        choices=sorted(PRODUCT_LOOKUP_SOURCES),
        default="release",
        help="Authoritative source for ingredient->product lookup. No fallback is attempted if the chosen source is missing data.",
    )
    parser.add_argument(
        "--rxnav-timeout",
        type=float,
        default=20.0,
        help="Timeout in seconds for RxNorm API product lookups.",
    )
    args = parser.parse_args()
    requirements = [
            {
                "path": args.input,
                "label": "Precomputed FAERS reaction->drug JSONL",
                "source_key": "derived_precomputed_faers",
                "flag": "--input",
            },
            {"path": args.mrconso, "label": "UMLS MRCONSO.RRF", "source_key": "umls_mrconso", "flag": "--mrconso"},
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
        ]
    if args.product_lookup_source == "release":
        requirements.append(
            {
                "path": args.rxnorm_release_dir,
                "label": "RxNorm release directory",
                "source_key": "nsides_bundle",
                "flag": "--rxnorm-release-dir",
                "note": "Must contain RXNCONSO.RRF and RXNREL.RRF.",
            }
        )
    elif args.product_lookup_source == "product-vocab":
        requirements.append(
            {
                "path": args.product_vocab,
                "label": "RxNorm product vocabulary CSV",
                "source_key": "nsides_bundle",
                "flag": "--product-vocab",
            }
        )
    require_sources("scripts/export_faers_rxcui_meddra_snomed_pairs.py", requirements)
    if args.product_lookup_source == "release" and not args.rxnorm_release_dir:
        fail_missing_data("Product lookup source 'release' requires --rxnorm-release-dir.")
    if args.product_lookup_source == "product-vocab" and not args.product_vocab:
        fail_missing_data("Product lookup source 'product-vocab' requires --product-vocab.")

    drug_list_resolution = resolve_drug_list_to_ingredients(
        args.drug_list,
        ingredient_vocab_path=args.ingredient_vocab,
        ingredient_to_product_path=args.ingredient_to_product,
        product_vocab_path=(args.product_vocab or None) if args.product_lookup_source == "product-vocab" else None,
        rxnorm_release_dir=args.rxnorm_release_dir if args.product_lookup_source == "release" else "",
    )
    allowed_rxcuis = drug_list_resolution["selected_ingredient_ids"]
    ingredient_name = drug_list_resolution["ingredient_name"]
    ingredient_name_index = drug_list_resolution["ingredient_name_index"]
    brand_name_index = drug_list_resolution["brand_name_index"]
    ingredient_brand_names = drug_list_resolution["ingredient_brand_names"]
    canonical_output_ids_by_member = drug_list_resolution["canonical_output_ids_by_member"]
    output_labels_by_id = drug_list_resolution["output_labels_by_id"]
    if args.product_lookup_source == "product-vocab":
        product_name_by_id, product_term_type_by_id = load_product_vocab(args.product_vocab)
        product_ids_by_ingredient = {}
    elif args.product_lookup_source == "release":
        release_index = load_rxnorm_release_index(args.rxnorm_release_dir)
        product_name_by_id, product_term_type_by_id = (
            release_index["product_name"],
            release_index["product_term_type"],
        )
        product_ids_by_ingredient = release_index["product_ids_by_ingredient"]
    else:
        product_name_by_id, product_term_type_by_id = {}, {}
        product_ids_by_ingredient = {}
    known_ingredient_names = {
        norm_text(name)
        for name in drug_list_resolution["ingredient_name"].values()
        if norm_text(name)
    }
    ingredient_product_rxcuis = {}
    pair_rows = {}
    snomed_codes_needed = set()
    input_reactions = 0
    skipped_no_meddra = 0
    skipped_no_rxcui = 0
    skipped_filtered_rxcui = 0
    recovered_missing_rxcui = 0
    recovered_filtered_rxcui = 0
    exploded_combo_rows = 0
    missing_snomed_name_codes = set()

    def resolve_product_rxcuis(ingredient_rxcui):
        cached = ingredient_product_rxcuis.get(ingredient_rxcui)
        if cached is not None:
            return cached
        ingredient_label = (drug_list_resolution["ingredient_name"].get(ingredient_rxcui) or "").strip()
        if not ingredient_label:
            fail_missing_data(
                f"Missing ingredient label for ingredient RxCUI {ingredient_rxcui} while resolving product RxCUIs."
            )
        if args.product_lookup_source == "api":
            try:
                product_buckets = rxnav_product_ids_for_ingredient(
                    ingredient_rxcui,
                    ingredient_label,
                    known_ingredient_names,
                    args.rxnav_timeout,
                )
            except (HTTPError, URLError, TimeoutError, ValueError, json.JSONDecodeError):
                fail_missing_data(
                    f"RxNorm API lookup failed for ingredient RxCUI {ingredient_rxcui} ({ingredient_label})."
                )
        else:
            product_buckets = local_product_ids_for_ingredient(
                ingredient_rxcui,
                ingredient_label,
                known_ingredient_names,
                product_name_by_id,
                product_term_type_by_id,
                product_ids_by_ingredient=product_ids_by_ingredient,
            )
        if not product_buckets["all"]:
            fail_missing_data(
                f"No product RxCUIs found for ingredient RxCUI {ingredient_rxcui} ({ingredient_label}) using source '{args.product_lookup_source}'."
            )
        ingredient_product_rxcuis[ingredient_rxcui] = {
            key: sorted(values, key=lambda value: (not value.isdigit(), value))
            for key, values in product_buckets.items()
        }
        return ingredient_product_rxcuis[ingredient_rxcui]

    with open(args.input, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            input_reactions += 1
            record = json.loads(line)

            effect_code = (record.get("code") or "").strip()
            effect_name = (record.get("label") or "").strip()
            if not effect_code:
                skipped_no_meddra += 1
                continue
            reaction_snomed_codes = [code for code in record.get("snomed_codes") or [] if code]
            for code in reaction_snomed_codes:
                snomed_codes_needed.add(code)

            avg_incidence = as_float(record.get("avg_incidence_per_1000"))

            for drug in record.get("drugs") or []:
                drug_label = (drug.get("label") or "").strip()
                ingredient_name = (drug.get("ingredient") or "").strip()
                source_rxcuis = [code for code in drug.get("rxcui") or [] if code]
                had_source_rxcui = bool(source_rxcuis)
                filtered_source_rxcuis = [code for code in source_rxcuis if code in allowed_rxcuis]
                rxcuis = resolve_drug_row_ingredient_ids(
                    drug_label,
                    ingredient_name,
                    source_rxcuis,
                    allowed_rxcuis,
                    drug_list_resolution["ingredient_name"],
                    ingredient_name_index,
                    brand_name_index=brand_name_index,
                    canonical_output_ids_by_member=canonical_output_ids_by_member,
                )
                matched_faers_drugnames = [value for value in drug.get("matched_faers_drugnames") or [] if value]
                matched_faers_prod_ai = [value for value in drug.get("matched_faers_prod_ai") or [] if value]
                if not rxcuis and not had_source_rxcui:
                    fail_missing_data(
                        f"Could not resolve ingredient RxCUI for drug '{drug_label or ingredient_name or '[blank]'}' in reaction {effect_code}."
                    )
                if not rxcuis:
                    fail_missing_data(
                        f"Resolved ingredient RxCUIs for drug '{drug_label or ingredient_name or '[blank]'}' did not survive filtering in reaction {effect_code}."
                    )
                if had_source_rxcui and not filtered_source_rxcuis:
                    if len(source_rxcuis) > 1:
                        exploded_combo_rows += 1
                    else:
                        recovered_filtered_rxcui += 1
                elif not had_source_rxcui:
                    recovered_missing_rxcui += 1

                count = int(drug.get("count") or 0)
                supporting_drug_rows = int(drug.get("supporting_drug_rows") or 0)
                exposed_case_count = int(drug.get("exposed_case_count") or 0)
                incidence = as_float(drug.get("incidence_per_1000"))
                multiple = as_float(drug.get("multiple_of_avg"))
                role_codes = [value for value in drug.get("role_codes") or [] if value]
                role_case_counts = {
                    (role or "").strip(): int(value)
                    for role, value in (drug.get("role_case_counts") or {}).items()
                    if role and value
                }

                for rxcui in rxcuis:
                    canonical_drug_labels = output_labels_by_id.get(rxcui) or []
                    canonical_ingredient_name = (drug_list_resolution["ingredient_name"].get(rxcui) or "").strip()
                    key = (rxcui, effect_code)
                    row = pair_rows.setdefault(
                        key,
                        {
                            "rxcui": rxcui,
                            "scd_rxcuis": set(),
                            "sbd_rxcuis": set(),
                            "effect_meddra_id": effect_code,
                            "effect_name": effect_name,
                            "drug_labels": set(),
                            "source_rxcuis": set(),
                            "source_combo_drug_labels": set(),
                            "source_co_ingredient_rxcuis": set(),
                            "ingredient_names": set(),
                            "expanded_brand_names": set(),
                            "matched_faers_drugnames": set(),
                            "matched_faers_prod_ai": set(),
                            "role_codes": set(),
                            "role_case_counts": {},
                            "supporting_drug_rows": 0,
                            "faers_case_count": 0,
                            "faers_exposed_case_count": 0,
                            "max_incidence_per_1000": None,
                            "avg_incidence_per_1000": avg_incidence,
                            "max_multiple_of_avg": None,
                            "snomed_codes": set(),
                        },
                    )
                    if canonical_drug_labels:
                        row["drug_labels"].update(canonical_drug_labels)
                    elif drug_label:
                        row["drug_labels"].add(drug_label)
                    product_buckets = resolve_product_rxcuis(rxcui)
                    row["scd_rxcuis"].update(product_buckets["SCD"])
                    row["sbd_rxcuis"].update(product_buckets["SBD"])
                    row["source_rxcuis"].update(source_rxcuis)
                    if len(rxcuis) > 1:
                        if drug_label:
                            row["source_combo_drug_labels"].add(drug_label)
                        row["source_co_ingredient_rxcuis"].update(code for code in rxcuis if code != rxcui)
                    if canonical_ingredient_name:
                        row["ingredient_names"].add(canonical_ingredient_name)
                    elif ingredient_name:
                        row["ingredient_names"].add(ingredient_name)
                    row["expanded_brand_names"].update(ingredient_brand_names.get(rxcui, []))
                    row["matched_faers_drugnames"].update(matched_faers_drugnames)
                    row["matched_faers_prod_ai"].update(matched_faers_prod_ai)
                    row["role_codes"].update(role_codes)
                    for role, role_count in role_case_counts.items():
                        row["role_case_counts"][role] = row["role_case_counts"].get(role, 0) + role_count
                    row["supporting_drug_rows"] += supporting_drug_rows or 1
                    row["faers_case_count"] += count
                    row["faers_exposed_case_count"] = max(row["faers_exposed_case_count"], exposed_case_count)
                    row["snomed_codes"].update(reaction_snomed_codes)

                    if incidence is not None and (
                        row["max_incidence_per_1000"] is None or incidence > row["max_incidence_per_1000"]
                    ):
                        row["max_incidence_per_1000"] = incidence

                    if multiple is not None and (
                        row["max_multiple_of_avg"] is None or multiple > row["max_multiple_of_avg"]
                    ):
                        row["max_multiple_of_avg"] = multiple

    snomed_name_map = load_snomed_names_from_mrconso(args.mrconso, snomed_codes_needed)

    ingredient_exposure_counts = {}
    reaction_case_counts = {}
    for row in pair_rows.values():
        rxcui = row["rxcui"]
        ingredient_exposure_counts[rxcui] = max(
            ingredient_exposure_counts.get(rxcui, 0),
            int(row["faers_exposed_case_count"] or 0),
        )
        effect_code = row["effect_meddra_id"]
        reaction_case_counts[effect_code] = reaction_case_counts.get(effect_code, 0) + int(row["faers_case_count"] or 0)
    total_exposed_case_count = sum(ingredient_exposure_counts.values())

    rows = []
    for row in pair_rows.values():
        snomed_codes = sorted(code for code in row["snomed_codes"] if code)
        snomed_strings = []
        seen_snomed_strings = set()
        for code in snomed_codes:
            name = snomed_name_map.get(code, "")
            if not name:
                missing_snomed_name_codes.add(code)
                continue
            if not name or name in seen_snomed_strings:
                continue
            seen_snomed_strings.add(name)
            snomed_strings.append(name)

        ingredient_exposed_case_count = ingredient_exposure_counts.get(row["rxcui"], 0)
        pair_case_count = int(row["faers_case_count"] or 0)
        reaction_case_count = reaction_case_counts.get(row["effect_meddra_id"], 0)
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
        ingredient_names = sorted_join(row["ingredient_names"])
        rows.append(
            {
                "ingredient_rxcui": row["rxcui"],
                "ingredient_name": ingredient_names,
                "adverse_event_meddra_id": row["effect_meddra_id"],
                "adverse_event_name": row["effect_name"],
                "adverse_event_snomed_codes": ", ".join(snomed_codes),
                "adverse_event_snomed_names": ", ".join(name for name in snomed_strings if name),
                "signal_weight": format_float(disproportionality["signal_weight"], digits=6),
                "signal_weight_method": EDGE_WEIGHT_METHOD,
                "scd_rxcuis": sorted_code_join(row["scd_rxcuis"]),
                "sbd_rxcuis": sorted_code_join(row["sbd_rxcuis"]),
                "drug_labels": sorted_join(row["drug_labels"]),
                "source_rxcuis": sorted_code_join(row["source_rxcuis"]),
                "source_combo_drug_labels": sorted_join(row["source_combo_drug_labels"]),
                "source_co_ingredient_rxcuis": sorted_code_join(row["source_co_ingredient_rxcuis"]),
                "source_co_ingredient_names": sorted_join(
                    drug_list_resolution["ingredient_name"].get(code, "") for code in row["source_co_ingredient_rxcuis"]
                ),
                "expanded_brand_names": sorted_join(row["expanded_brand_names"]),
                "matched_faers_drugnames": sorted_join(row["matched_faers_drugnames"]),
                "matched_faers_prod_ai": sorted_join(row["matched_faers_prod_ai"]),
                "role_codes": ", ".join(sort_roles(row["role_codes"])),
                "role_case_counts": format_role_case_counts(row["role_case_counts"]),
                "supporting_drug_rows": row["supporting_drug_rows"],
                "faers_case_count": row["faers_case_count"],
                "faers_exposed_case_count": row["faers_exposed_case_count"],
                "max_incidence_per_1000": (
                    f"{row['max_incidence_per_1000']:.4f}" if row["max_incidence_per_1000"] is not None else ""
                ),
                "avg_incidence_per_1000": (
                    f"{row['avg_incidence_per_1000']:.4f}" if row["avg_incidence_per_1000"] is not None else ""
                ),
                "max_multiple_of_avg": (
                    f"{row['max_multiple_of_avg']:.2f}" if row["max_multiple_of_avg"] is not None else ""
                ),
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
                "mean_reporting_frequency": format_float(
                    disproportionality["mean_reporting_frequency"], digits=8
                ),
                "comparator_reporting_frequency": format_float(
                    disproportionality["comparator_reporting_frequency"], digits=8
                ),
                "PRR_haldane": format_float(disproportionality["PRR_haldane"], digits=6),
                "PRR_haldane_error": format_float(disproportionality["PRR_haldane_error"], digits=6),
                "PRR_haldane_lcl_95": format_float(disproportionality["PRR_haldane_lcl_95"], digits=6),
            }
        )

    rows.sort(
        key=lambda row: (
            -int(row["faers_case_count"]),
            row["adverse_event_name"].lower(),
            row["ingredient_rxcui"],
        )
    )

    with open(args.output, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=OUTPUT_FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Input reaction rows: {input_reactions}")
    print(f"Product lookup source: {args.product_lookup_source}")
    print(f"Allowed ingredient RxCUIs resolved from drug list: {len(allowed_rxcuis)}")
    print(f"Exploded combo drug rows to ingredient RxCUIs: {exploded_combo_rows}")
    print(f"Skipped reaction rows without MedDRA code: {skipped_no_meddra}")
    print(f"SNOMED codes missing names in MRCONSO: {len(missing_snomed_name_codes)}")
    print(f"Exported unique RXCUI/MedDRA pairs: {len(rows)}")
    print(f"Wrote: {args.output}")


if __name__ == "__main__":
    main()
