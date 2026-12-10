#!/usr/bin/env python3
import argparse
import csv
import difflib
import gzip
import json
import os
import pickle
import sys
import time
from pathlib import Path

from _drug_matching import (
    TARGET_ALIAS_FUZZY_CUTOFF,
    TARGET_ALIAS_FUZZY_MIN_LEN,
    compact_drug_name,
    iter_rxnorm_lookup_terms,
    normalize_drug_name,
    resolve_drug_list_to_ingredients,
    resolve_drug_row_ingredient_ids,
)
from _paths import default_mrconso_path, repo_path
from _source_requirements import require_sources, warn_missing_sources


def norm_text(value):
    return " ".join(value.strip().lower().split())


def prefixed_identifier(prefix, value):
    value = (value or "").strip()
    prefix = (prefix or "").strip()
    if not prefix or not value:
        return value
    return f"{prefix}:{value}"


def build_target_match_aliases(allowed_ingredient_ids, ingredient_name, ingredient_brand_names=None):
    aliases = set()
    for ingredient_id in allowed_ingredient_ids:
        name = ingredient_name.get(ingredient_id)
        if name:
            aliases.add(normalize_drug_name(name))
        for brand_name in (ingredient_brand_names or {}).get(ingredient_id, []):
            aliases.add(normalize_drug_name(brand_name))
    expanded = set()
    for alias in aliases:
        normalized = normalize_drug_name(alias)
        if len(normalized) >= 3:
            expanded.add(normalized)
        compact = compact_drug_name(normalized)
        if compact.endswith("e") and len(compact) >= 8:
            expanded.add(compact[:-1])
    return tuple(sorted({alias for alias in expanded if len(alias) >= 3}))


def plausible_target_alias_fuzzy_token(token, alias_compact):
    if len(alias_compact) < TARGET_ALIAS_FUZZY_MIN_LEN:
        return False
    if len(token) < TARGET_ALIAS_FUZZY_MIN_LEN:
        return False
    if token[0] != alias_compact[0]:
        return False
    if abs(len(token) - len(alias_compact)) > 3:
        return False
    if not (token.startswith(alias_compact[:3]) or alias_compact.startswith(token[:3])):
        return False
    return True


def row_may_match_target_alias(drugname, prod_ai, target_aliases):
    if not target_aliases:
        return True
    text = normalize_drug_name(f"{drugname or ''} {prod_ai or ''}")
    if not text:
        return False
    padded_text = f" {text} "
    compact_text = compact_drug_name(text)
    tokens = [
        token
        for token in text.replace("-", " ").replace("/", " ").replace(",", " ").split()
        if token
    ]
    for alias in target_aliases:
        alias_compact = compact_drug_name(alias)
        if f" {alias} " in padded_text:
            return True
        if alias_compact and alias_compact in compact_text:
            return True
        for token in tokens:
            if not plausible_target_alias_fuzzy_token(token, alias_compact):
                continue
            if difflib.SequenceMatcher(None, token, alias_compact).ratio() >= TARGET_ALIAS_FUZZY_CUTOFF:
                return True
    return False


def read_reactions(path, allowed_case_keys=None):
    reactions_by_key = {}
    count = 0
    kept = 0
    last_log = time.time()
    with open(path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="$")
        header = next(reader)
        idx_primaryid = header.index("primaryid")
        idx_caseid = header.index("caseid")
        idx_pt = header.index("pt")
        for row in reader:
            if not row:
                continue
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] REAC rows: {count:,}", file=sys.stderr)
                last_log = time.time()
            key = (row[idx_primaryid], row[idx_caseid])
            if allowed_case_keys is not None and key not in allowed_case_keys:
                continue
            kept += 1
            reactions_by_key.setdefault(key, []).append(row[idx_pt])
    if allowed_case_keys is not None:
        print(
            f"[info] Retained REAC rows after drug-list filter: {kept:,}",
            file=sys.stderr,
        )
    return reactions_by_key


def read_indications(path, allowed_indication_keys=None):
    indications_by_key = {}
    count = 0
    kept = 0
    last_log = time.time()
    with open(path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="$")
        header = next(reader)
        idx_primaryid = header.index("primaryid")
        idx_caseid = header.index("caseid")
        idx_seq = header.index("indi_drug_seq")
        idx_pt = header.index("indi_pt")
        for row in reader:
            if not row:
                continue
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] INDI rows: {count:,}", file=sys.stderr)
                last_log = time.time()
            key = (row[idx_primaryid], row[idx_caseid], row[idx_seq])
            if allowed_indication_keys is not None and key not in allowed_indication_keys:
                continue
            kept += 1
            indications_by_key.setdefault(key, []).append(row[idx_pt])
    if allowed_indication_keys is not None:
        print(
            f"[info] Retained INDI rows after drug-list filter: {kept:,}",
            file=sys.stderr,
        )
    return indications_by_key


def collect_meddra_terms(reactions_by_key, indications_by_key):
    meddra_terms = set()
    for _key, reactions in reactions_by_key.items():
        for reaction in reactions:
            if reaction:
                meddra_terms.add(norm_text(reaction))

    for _key, indications in indications_by_key.items():
        for indication in indications:
            if indication:
                meddra_terms.add(norm_text(indication))

    return meddra_terms


def collect_drug_rxnorm_terms(drug_path, allowed_indication_keys=None):
    rxnorm_terms = set()
    ingredient_terms = set()
    count = 0
    last_log = time.time()
    with open(drug_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="$")
        header = next(reader)
        idx_primaryid = header.index("primaryid")
        idx_caseid = header.index("caseid")
        idx_drug_seq = header.index("drug_seq")
        idx_drugname = header.index("drugname")
        idx_prod_ai = header.index("prod_ai")
        for row in reader:
            if not row:
                continue
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] DRUG rows scanned: {count:,}", file=sys.stderr)
                last_log = time.time()
            if allowed_indication_keys is not None:
                drug_key = (
                    row[idx_primaryid],
                    row[idx_caseid],
                    row[idx_drug_seq] if idx_drug_seq < len(row) else "",
                )
                if drug_key not in allowed_indication_keys:
                    continue
            if idx_drugname < len(row) and row[idx_drugname]:
                drugname = row[idx_drugname]
                rxnorm_terms.update(iter_rxnorm_lookup_terms(drugname))
            if idx_prod_ai < len(row) and row[idx_prod_ai]:
                prod_ai = row[idx_prod_ai]
                ingredient_terms.update(iter_rxnorm_lookup_terms(prod_ai))

    rxnorm_terms |= ingredient_terms
    return rxnorm_terms


def load_or_build_mrconso_index(mrconso_path, cache_path, rebuild_cache):
    if cache_path and os.path.exists(cache_path) and not rebuild_cache:
        with gzip.open(cache_path, "rb") as f:
            return pickle.load(f)

    term_to_cuis = {}
    mdr_by_cui = {}
    snomed_by_cui = {}
    rxnorm_by_term = {}

    count = 0
    last_log = time.time()
    with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="|")
        for row in reader:
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] MRCONSO lines: {count:,}", file=sys.stderr)
                last_log = time.time()
            if len(row) < 17:
                continue
            cui = row[0]
            sab = row[11]
            tty = row[12]
            code = row[13]
            string = row[14]
            suppress = row[16]
            if suppress and suppress != "N":
                continue
            if not string:
                continue
            norm = norm_text(string)
            term_to_cuis.setdefault(norm, set()).add(cui)
            if sab == "RXNORM":
                rxnorm_by_term.setdefault(norm, []).append(
                    {"cui": cui, "code": code, "tty": tty, "str": string}
                )
            elif sab == "MDR":
                mdr_by_cui.setdefault(cui, []).append(
                    {"cui": cui, "code": code, "tty": tty, "str": string}
                )
            elif sab == "SNOMEDCT_US":
                snomed_by_cui.setdefault(cui, []).append(
                    {"cui": cui, "code": code, "tty": tty, "str": string}
                )

    index = {
        "term_to_cuis": term_to_cuis,
        "mdr_by_cui": mdr_by_cui,
        "snomed_by_cui": snomed_by_cui,
        "rxnorm_by_term": rxnorm_by_term,
    }
    if cache_path:
        with gzip.open(cache_path, "wb") as f:
            pickle.dump(index, f, protocol=pickle.HIGHEST_PROTOCOL)
    return index


def load_mrconso_matches(mrconso_path, rxnorm_terms, meddra_terms, cache_path, rebuild_cache):
    index = load_or_build_mrconso_index(mrconso_path, cache_path, rebuild_cache)
    mdr_by_cui = index["mdr_by_cui"]
    snomed_by_cui = index["snomed_by_cui"]
    rxnorm_index = index["rxnorm_by_term"]

    rxnorm_by_term = {term: rxnorm_index.get(term, []) for term in rxnorm_terms}
    target_terms = set(meddra_terms)
    meddra_by_term = {term: [] for term in target_terms}
    snomed_by_term = {term: [] for term in target_terms}
    exact_mdr_terms_by_cui = {}

    # A FAERS REAC value is already a MedDRA term. Resolve its MedDRA code
    # only from an active MDR atom with the same normalized text. Expanding
    # the text through every UMLS source can pull an unrelated MDR concept
    # from an acronym or cross-vocabulary homonym (for example, "Coma").
    for cui, entries in mdr_by_cui.items():
        for entry in entries:
            normalized = norm_text(entry.get("str") or "")
            if normalized not in target_terms:
                continue
            meddra_by_term[normalized].append(entry)
            exact_mdr_terms_by_cui.setdefault(cui, set()).add(normalized)

    # SNOMED evidence may come from the exact SNOMED text or from the CUI of
    # the exact MedDRA atom, but never from a CUI found only through another
    # vocabulary's text atom.
    for cui, entries in snomed_by_cui.items():
        exact_terms = exact_mdr_terms_by_cui.get(cui, set())
        for entry in entries:
            direct_term = norm_text(entry.get("str") or "")
            related_terms = set(exact_terms)
            if direct_term in target_terms:
                related_terms.add(direct_term)
            for normalized in related_terms:
                snomed_by_term[normalized].append(entry)

    def dedupe(mapping):
        for norm, entries in list(mapping.items()):
            seen = set()
            deduped = []
            for entry in entries:
                key = (entry.get("cui"), entry.get("code"), entry.get("tty"), entry.get("str"))
                if key in seen:
                    continue
                seen.add(key)
                deduped.append(entry)
            mapping[norm] = deduped

    dedupe(rxnorm_by_term)
    dedupe(meddra_by_term)
    dedupe(snomed_by_term)
    return rxnorm_by_term, meddra_by_term, snomed_by_term


def stream_mrconso_matches(mrconso_path, rxnorm_terms, meddra_terms):
    rxnorm_terms = set(rxnorm_terms)
    meddra_terms = set(meddra_terms)
    rxnorm_by_term = {term: [] for term in rxnorm_terms}
    exact_mdr_terms_by_cui = {}
    needed_cuis = set()
    meddra_by_term = {term: [] for term in meddra_terms}
    exact_snomed_by_term = {term: [] for term in meddra_terms}

    count = 0
    last_log = time.time()
    with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="|")
        for row in reader:
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] MRCONSO pass 1 lines: {count:,}", file=sys.stderr)
                last_log = time.time()
            if len(row) < 17:
                continue
            cui = row[0]
            sab = row[11]
            tty = row[12]
            code = row[13]
            string = row[14]
            suppress = row[16]
            if suppress and suppress != "N":
                continue
            if not string:
                continue

            norm = norm_text(string)
            if sab == "RXNORM" and norm in rxnorm_terms:
                rxnorm_by_term[norm].append(
                    {"cui": cui, "code": code, "tty": tty, "str": string}
                )
            if sab == "MDR" and norm in meddra_terms:
                meddra_by_term[norm].append(
                    {"cui": cui, "code": code, "tty": tty, "str": string}
                )
                exact_mdr_terms_by_cui.setdefault(cui, set()).add(norm)
                needed_cuis.add(cui)
            elif sab == "SNOMEDCT_US" and norm in meddra_terms:
                exact_snomed_by_term[norm].append(
                    {"cui": cui, "code": code, "tty": tty, "str": string}
                )

    snomed_by_cui = {}
    count = 0
    last_log = time.time()
    with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="|")
        for row in reader:
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] MRCONSO pass 2 lines: {count:,}", file=sys.stderr)
                last_log = time.time()
            if len(row) < 17:
                continue
            cui = row[0]
            if cui not in needed_cuis:
                continue
            sab = row[11]
            tty = row[12]
            code = row[13]
            string = row[14]
            suppress = row[16]
            if suppress and suppress != "N":
                continue
            if not string:
                continue
            if sab == "SNOMEDCT_US":
                snomed_by_cui.setdefault(cui, []).append(
                    {"cui": cui, "code": code, "tty": tty, "str": string}
                )

    snomed_by_term = exact_snomed_by_term
    for cui, terms in exact_mdr_terms_by_cui.items():
        for normalized in terms:
            snomed_by_term[normalized].extend(snomed_by_cui.get(cui, []))

    def dedupe(mapping):
        for norm, entries in list(mapping.items()):
            seen = set()
            deduped = []
            for entry in entries:
                key = (entry.get("cui"), entry.get("code"), entry.get("tty"), entry.get("str"))
                if key in seen:
                    continue
                seen.add(key)
                deduped.append(entry)
            mapping[norm] = deduped

    dedupe(rxnorm_by_term)
    dedupe(meddra_by_term)
    dedupe(snomed_by_term)
    return rxnorm_by_term, meddra_by_term, snomed_by_term


def scan_relevant_drug_rows(
    drug_path,
    allowed_ingredient_ids,
    ingredient_name,
    ingredient_name_index,
    brand_name_index,
    ingredient_brand_names=None,
):
    case_keys = set()
    indication_keys = set()
    rxnorm_terms = set()
    scanned = 0
    matched_rows = 0
    last_log = time.time()
    target_aliases = build_target_match_aliases(
        allowed_ingredient_ids,
        ingredient_name,
        ingredient_brand_names=ingredient_brand_names,
    )
    print(
        f"[info] Using {len(target_aliases):,} target drug-name aliases for fast FAERS prefilter",
        file=sys.stderr,
    )

    with open(drug_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="$")
        header = next(reader)
        idx_primaryid = header.index("primaryid")
        idx_caseid = header.index("caseid")
        idx_drug_seq = header.index("drug_seq")
        idx_drugname = header.index("drugname")
        idx_prod_ai = header.index("prod_ai")

        for row in reader:
            if not row:
                continue
            scanned += 1
            if scanned % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(
                    f"[progress] DRUG rows prefiltered: {scanned:,}",
                    file=sys.stderr,
                )
                last_log = time.time()

            drugname = row[idx_drugname] if idx_drugname < len(row) else ""
            prod_ai = row[idx_prod_ai] if idx_prod_ai < len(row) else ""
            if not row_may_match_target_alias(drugname, prod_ai, target_aliases):
                continue
            matched_ingredient_ids = resolve_drug_row_ingredient_ids(
                drugname,
                prod_ai,
                [],
                allowed_ingredient_ids,
                ingredient_name,
                ingredient_name_index,
                brand_name_index=brand_name_index,
            )
            if not matched_ingredient_ids:
                continue

            matched_rows += 1
            case_keys.add((row[idx_primaryid], row[idx_caseid]))
            indication_keys.add(
                (
                    row[idx_primaryid],
                    row[idx_caseid],
                    row[idx_drug_seq] if idx_drug_seq < len(row) else "",
                )
            )
            if drugname:
                rxnorm_terms.update(iter_rxnorm_lookup_terms(drugname))
            if prod_ai:
                rxnorm_terms.update(iter_rxnorm_lookup_terms(prod_ai))

    print(
        (
            f"[info] Drug-list prefilter matched {matched_rows:,} DRUG rows "
            f"across {len(case_keys):,} cases and {len(rxnorm_terms):,} RxNorm terms"
        ),
        file=sys.stderr,
    )
    return case_keys, indication_keys, rxnorm_terms


def build_term_details(terms, meddra_by_term, snomed_by_term):
    details = []
    for term in terms:
        norm = norm_text(term)
        details.append(
            {
                "pt": term,
                "meddra_matches": meddra_by_term.get(norm, []),
                "snomed_matches": snomed_by_term.get(norm, []),
            }
        )
    return details


def merge_rxnorm_matches(value, rxnorm_by_term, allowed_tty=None):
    matches = []
    seen = set()
    if not value:
        return matches
    for norm in iter_rxnorm_lookup_terms(value):
        for entry in rxnorm_by_term.get(norm, []):
            if allowed_tty and entry.get("tty") not in allowed_tty:
                continue
            key = (entry.get("cui"), entry.get("code"), entry.get("tty"), entry.get("str"))
            if key in seen:
                continue
            seen.add(key)
            matches.append(entry)
    return matches


def load_csv_maps(mdr_to_snomed_path, snomed_to_mdr_path):
    mdr_term_to_mdr_codes = {}
    mdr_term_to_snomed_codes = {}
    if mdr_to_snomed_path and os.path.exists(mdr_to_snomed_path):
        with open(mdr_to_snomed_path, "r", encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                term = norm_text(row.get("MedDRA LLT", "") or "")
                mdr_code = (row.get("MedDRA Code") or "").strip()
                snomed_code = (row.get("SNOMED CT Code") or "").strip()
                if not term:
                    continue
                if mdr_code:
                    mdr_term_to_mdr_codes.setdefault(term, set()).add(mdr_code)
                if snomed_code:
                    mdr_term_to_snomed_codes.setdefault(term, set()).add(snomed_code)
    if snomed_to_mdr_path and os.path.exists(snomed_to_mdr_path):
        with open(snomed_to_mdr_path, "r", encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                term = norm_text(row.get("MedDRA LLT", "") or "")
                mdr_code = (row.get("MedDRA Code") or "").strip()
                snomed_code = (row.get("SNOMED CT Code") or "").strip()
                if not term:
                    continue
                if mdr_code:
                    mdr_term_to_mdr_codes.setdefault(term, set()).add(mdr_code)
                if snomed_code:
                    mdr_term_to_snomed_codes.setdefault(term, set()).add(snomed_code)
    return mdr_term_to_mdr_codes, mdr_term_to_snomed_codes


def merge_map_codes(term, mdr_codes, snomed_codes, meddra_matches, snomed_matches):
    existing_mdr = {entry.get("code") for entry in meddra_matches}
    existing_snomed = {entry.get("code") for entry in snomed_matches}
    for code in sorted(mdr_codes):
        if code in existing_mdr:
            continue
        meddra_matches.append({"cui": "", "code": code, "tty": "LLT", "str": term})
    for code in sorted(snomed_codes):
        if code in existing_snomed:
            continue
        snomed_matches.append({"cui": "", "code": code, "tty": "MAP", "str": term})


def write_drug_reactions(
    drug_path,
    reactions_by_key,
    indications_by_key,
    rxnorm_by_term,
    meddra_by_term,
    snomed_by_term,
    mdr_term_to_mdr_codes,
    mdr_term_to_snomed_codes,
    output_path,
    output_format,
    allowed_indication_keys=None,
    case_key_prefix="",
):
    with open(drug_path, "r", encoding="latin-1", errors="replace", newline="") as f_in, open(
        output_path, "w", encoding="utf-8"
    ) as f_out:
        reader = csv.reader(f_in, delimiter="$")
        header = next(reader)
        idx_primaryid = header.index("primaryid")
        idx_caseid = header.index("caseid")
        idx_drug_seq = header.index("drug_seq")
        idx_drugname = header.index("drugname")
        idx_prod_ai = header.index("prod_ai")

        if output_format == "json":
            f_out.write("[\n")
        first = True
        count = 0
        last_log = time.time()
        for row in reader:
            if not row:
                continue
            count += 1
            if count % 1_000_000 == 0 and time.time() - last_log >= 2:
                print(f"[progress] DRUG rows written: {count:,}", file=sys.stderr)
                last_log = time.time()
            indication_key = (
                row[idx_primaryid],
                row[idx_caseid],
                row[idx_drug_seq] if idx_drug_seq < len(row) else "",
            )
            if allowed_indication_keys is not None and indication_key not in allowed_indication_keys:
                continue
            drug = {header[i]: row[i] if i < len(row) else "" for i in range(len(header))}
            key = (row[idx_primaryid], row[idx_caseid])
            drugname = row[idx_drugname] if idx_drugname < len(row) else ""
            prod_ai = row[idx_prod_ai] if idx_prod_ai < len(row) else ""
            rxnorm_drugname = merge_rxnorm_matches(drugname, rxnorm_by_term)
            rxnorm_ingredient = merge_rxnorm_matches(prod_ai, rxnorm_by_term, allowed_tty={"IN"})
            obj = {
                "caseid": prefixed_identifier(case_key_prefix, row[idx_caseid]),
                "primaryid": prefixed_identifier(case_key_prefix, row[idx_primaryid]),
                "source_caseid": row[idx_caseid],
                "source_primaryid": row[idx_primaryid],
                "source_case_key_prefix": case_key_prefix,
                "drug": drug,
                "rxnorm": {
                    "drugname": rxnorm_drugname,
                    "prod_ai": rxnorm_ingredient,
                },
                "reactions": build_term_details(
                    reactions_by_key.get(key, []), meddra_by_term, snomed_by_term
                ),
                "indications": build_term_details(
                    indications_by_key.get(indication_key, []),
                    meddra_by_term,
                    snomed_by_term,
                ),
            }
            # Merge CSV map codes for reactions/indications
            for field in ("reactions", "indications"):
                for entry in obj[field]:
                    term_norm = norm_text(entry.get("pt") or "")
                    mdr_codes = mdr_term_to_mdr_codes.get(term_norm, set())
                    snomed_codes = mdr_term_to_snomed_codes.get(term_norm, set())
                    if mdr_codes:
                        merge_map_codes(
                            entry["pt"], mdr_codes, set(), entry["meddra_matches"], []
                        )
                    if snomed_codes:
                        merge_map_codes(
                            entry["pt"], set(), snomed_codes, [], entry["snomed_matches"]
                        )
            if output_format == "json":
                if not first:
                    f_out.write(",\n")
                json.dump(obj, f_out, ensure_ascii=True)
            else:
                json.dump(obj, f_out, ensure_ascii=True)
                f_out.write("\n")
            first = False
        if output_format == "json":
            f_out.write("\n]\n")


def main():
    csv.field_size_limit(10 * 1024 * 1024)
    parser = argparse.ArgumentParser(
        description="Join FAERS DRUG and REAC tables and emit JSON with reactions per drug record."
    )
    parser.add_argument(
        "--drug",
        default=repo_path("data", "raw", "faers_ascii_2025q3", "ASCII", "DRUG25Q3.txt"),
        help="Path to DRUG file",
    )
    parser.add_argument(
        "--reac",
        default=repo_path("data", "raw", "faers_ascii_2025q3", "ASCII", "REAC25Q3.txt"),
        help="Path to REAC file",
    )
    parser.add_argument(
        "--indi",
        default=repo_path("data", "raw", "faers_ascii_2025q3", "ASCII", "INDI25Q3.txt"),
        help="Path to INDI file",
    )
    parser.add_argument(
        "--out",
        default=repo_path("outputs", "json", "faers_drug_reac_2025q3.json"),
        help="Output JSON path",
    )
    parser.add_argument(
        "--mrconso",
        default=default_mrconso_path(),
        help="Path to UMLS MRCONSO.RRF",
    )
    parser.add_argument(
        "--mrconso-cache",
        default=repo_path("outputs", "cache", "mrconso_cache.pkl.gz"),
        help="Path to cached MRCONSO index",
    )
    parser.add_argument(
        "--rebuild-mrconso-cache",
        action="store_true",
        help="Rebuild the MRCONSO cache",
    )
    parser.add_argument(
        "--mdr-to-snomed",
        default=repo_path("data", "reference", "mappings", "MedDRA - SNOMED Map.csv"),
        help="Path to MedDRA to SNOMED map CSV",
    )
    parser.add_argument(
        "--snomed-to-mdr",
        default=repo_path("data", "reference", "mappings", "SNOMED - MedDRA Map.csv"),
        help="Path to SNOMED to MedDRA map CSV",
    )
    parser.add_argument(
        "--format",
        choices=("json", "jsonl"),
        default="json",
        help="Output format",
    )
    parser.add_argument(
        "--drug-list",
        default=repo_path("nSIDES for REAL-KG", "drugs.csv"),
        help="Drug list CSV used to prefilter FAERS processing to matching drugs.",
    )
    parser.add_argument(
        "--no-drug-list-filter",
        action="store_true",
        help="Disable the default drugs.csv prefilter and process the full FAERS quarter.",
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
    parser.add_argument(
        "--case-key-prefix",
        default="",
        help=(
            "Optional prefix added to emitted top-level caseid and primaryid values. "
            "Use this when concatenating non-cumulative quarterly extracts so case "
            "counts cannot collide across quarters."
        ),
    )
    args = parser.parse_args()
    require_sources(
        "scripts/extract_drug_reac_json.py",
        [
            {"path": args.drug, "label": "FAERS DRUG file", "source_key": "faers_ascii", "flag": "--drug"},
            {"path": args.reac, "label": "FAERS REAC file", "source_key": "faers_ascii", "flag": "--reac"},
            {"path": args.indi, "label": "FAERS INDI file", "source_key": "faers_ascii", "flag": "--indi"},
            {"path": args.mrconso, "label": "UMLS MRCONSO.RRF", "source_key": "umls_mrconso", "flag": "--mrconso"},
        ],
    )
    warn_missing_sources(
        "scripts/extract_drug_reac_json.py",
        [
            {
                "path": args.mdr_to_snomed,
                "label": "MedDRA -> SNOMED map CSV",
                "source_key": "meddra_snomed_map",
                "flag": "--mdr-to-snomed",
                "note": "This script can still run without the mapping CSV, but direct mapping coverage will be lower.",
            },
            {
                "path": args.snomed_to_mdr,
                "label": "SNOMED -> MedDRA map CSV",
                "source_key": "snomed_meddra_map",
                "flag": "--snomed-to-mdr",
                "note": "This script can still run without the reverse mapping CSV, but direct mapping coverage will be lower.",
            },
        ],
    )
    if not args.no_drug_list_filter:
        require_sources(
            "scripts/extract_drug_reac_json.py",
            [
                {
                    "path": args.drug_list,
                    "label": "nSIDES drugs.csv filter list",
                    "source_key": "nsides_bundle",
                    "flag": "--drug-list",
                },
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

    allowed_case_keys = None
    allowed_indication_keys = None
    filtered_rxnorm_terms = None
    if not args.no_drug_list_filter:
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
        ingredient_brand_names = drug_list_resolution["ingredient_brand_names"]
        print(
            (
                f"[info] Loaded {len(drug_list_resolution['allowed_input_rxcuis']):,} numeric drug-list RxCUIs "
                f"and resolved them to {len(allowed_ingredient_ids):,} ingredient RxCUIs from: {args.drug_list}"
            ),
            file=sys.stderr,
        )
        (
            allowed_case_keys,
            allowed_indication_keys,
            filtered_rxnorm_terms,
        ) = scan_relevant_drug_rows(
            args.drug,
            allowed_ingredient_ids,
            ingredient_name,
            ingredient_name_index,
            brand_name_index,
            ingredient_brand_names=ingredient_brand_names,
        )

    reactions_by_key = read_reactions(args.reac, allowed_case_keys=allowed_case_keys)
    indications_by_key = read_indications(args.indi, allowed_indication_keys=allowed_indication_keys)
    meddra_terms = collect_meddra_terms(reactions_by_key, indications_by_key)
    rxnorm_terms = filtered_rxnorm_terms
    if rxnorm_terms is None:
        rxnorm_terms = collect_drug_rxnorm_terms(args.drug)
    use_mrconso_cache = (
        allowed_indication_keys is None
        or (args.mrconso_cache and os.path.exists(args.mrconso_cache) and not args.rebuild_mrconso_cache)
    )
    if use_mrconso_cache:
        if allowed_indication_keys is not None:
            print(
                f"[info] Using cached MRCONSO index for the drug-list-filtered subset: {args.mrconso_cache}",
                file=sys.stderr,
            )
        rxnorm_by_term, meddra_by_term, snomed_by_term = load_mrconso_matches(
            args.mrconso,
            rxnorm_terms,
            meddra_terms,
            args.mrconso_cache,
            args.rebuild_mrconso_cache,
        )
    else:
        print(
            "[info] Using streaming MRCONSO matching for the drug-list-filtered subset",
            file=sys.stderr,
        )
        rxnorm_by_term, meddra_by_term, snomed_by_term = stream_mrconso_matches(
            args.mrconso,
            rxnorm_terms,
            meddra_terms,
        )
    mdr_term_to_mdr_codes, mdr_term_to_snomed_codes = load_csv_maps(
        args.mdr_to_snomed, args.snomed_to_mdr
    )
    write_drug_reactions(
        args.drug,
        reactions_by_key,
        indications_by_key,
        rxnorm_by_term,
        meddra_by_term,
        snomed_by_term,
        mdr_term_to_mdr_codes,
        mdr_term_to_snomed_codes,
        args.out,
        args.format,
        allowed_indication_keys=allowed_indication_keys,
        case_key_prefix=args.case_key_prefix,
    )


if __name__ == "__main__":
    main()
