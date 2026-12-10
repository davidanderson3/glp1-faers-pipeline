#!/usr/bin/env python3
import argparse
import csv
import gzip
import os
import pickle
import re
import sys
import time
from difflib import SequenceMatcher
from pathlib import Path

from _cache_utils import cache_is_fresh, load_or_build_gzip_pickle
from _light_stemming import light_stem_token
from _paths import default_mrconso_path, repo_path


def norm_text(value):
    return " ".join(value.strip().lower().split())


LEXICAL_REPLACEMENTS = {
    "haemorrhage": "hemorrhage",
    "haemorrhagic": "hemorrhagic",
    "haematoma": "hematoma",
    "haemoglobin": "hemoglobin",
    "haemolysis": "hemolysis",
    "ischaemia": "ischemia",
    "ischaemic": "ischemic",
    "faeces": "feces",
    "faecal": "fecal",
    "discoloured": "discolored",
    "discolouration": "discoloration",
    "oedema": "edema",
    "oedematous": "edematous",
    "tumour": "tumor",
    "foetal": "fetal",
    "paediatric": "pediatric",
    "anaesthesia": "anesthesia",
    "anaesthetic": "anesthetic",
    "anaemia": "anemia",
    "behaviour": "behavior",
    "colour": "color",
    "'": "",
}
LEXICAL_PHRASE_REPLACEMENTS = {
    "large intestinal": "large intestine",
    "small intestinal": "small intestine",
    "cell type unspecified": "unspecified cell type",
}
LEXICAL_TOKEN_CANONICAL = {
    "intestinal": "intestine",
    "colonic": "colon",
    "pleural": "pleura",
    "hepatic": "liver",
    "renal": "kidney",
    "pulmonary": "lung",
    "cardiac": "heart",
    "extremity": "limb",
    "infective": "infectious",
    "infected": "infectious",
    "fibrotic": "fibrosis",
    "ulceration": "ulcer",
    "died": "dead",
}
LEXICAL_NO_STEM_TOKENS = {
    "fibrosis",
}
LEXICAL_SEMANTIC_SIGNAL_WEIGHTS = {
    "fibrosis": 4,
    "ulcer": 4,
    "thrombosis": 4,
    "necrosis": 4,
    "hemorrhage": 4,
    "pruritus": 3,
}
LEXICAL_BROAD_PREFERRED_TOKENS = {
    "thickening",
    "change",
    "abnormality",
}
LEXICAL_STOP_TOKENS = {
    "of",
    "the",
    "and",
    "or",
    "due",
    "to",
    "in",
    "on",
    "at",
    "by",
    "from",
    "for",
    "with",
    "without",
    "finding",
    "disorder",
    "disease",
    "procedure",
    "event",
    "situation",
    "syndrome",
    "patient",
    "nos",
    "unspecified",
}
LEXICAL_FORM_PREFERRED = "preferred"
LEXICAL_FORM_SYNONYM = "synonym"
CONDITION_LIKE_DOMAIN = "Condition"
CONDITION_LIKE_CLASSES = {
    "Disorder",
    "Clinical Finding",
}
NON_CLINICAL_ARTIFACT_CLASSES = {
    "Morph Abnormality",
    "Observable Entity",
    "Qualifier Value",
    "Body Structure",
    "Specimen",
}
NON_CLINICAL_ARTIFACT_DOMAINS = {
    "Spec Anatomic Site",
    "Specimen",
    "Unit",
}
GENERIC_WRAPPER_PATTERNS = (
    "disorder of ",
    "finding of ",
    "abnormal ",
    "mass of ",
    "disease of ",
    "event of ",
    "procedure of ",
)
SUBTYPE_AXIS_TOKENS = {
    "left",
    "right",
    "upper",
    "lower",
    "small",
    "large",
    "proximal",
    "distal",
    "anterior",
    "posterior",
}


def normalize_lexical_text(value):
    text = norm_text(value)
    for source, target in LEXICAL_REPLACEMENTS.items():
        text = text.replace(source, target)
    for source, target in LEXICAL_PHRASE_REPLACEMENTS.items():
        text = re.sub(rf"\b{re.escape(source)}\b", target, text)
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return " ".join(text.split())


def stem_lexical_token(token):
    token = LEXICAL_TOKEN_CANONICAL.get(token, token)
    if token.isdigit():
        return token
    return light_stem_token(token, no_stem_tokens=LEXICAL_NO_STEM_TOKENS)


def lexical_tokens(value):
    tokens = []
    for token in normalize_lexical_text(value).split():
        if token in LEXICAL_STOP_TOKENS:
            continue
        if len(token) == 1 and not token.isdigit():
            continue
        tokens.append(stem_lexical_token(token))
    return tokens


def lexical_lookup_key(value):
    return " ".join(lexical_tokens(value))


def lexical_token_set_key(value):
    tokens = sorted(set(lexical_tokens(value)))
    return " ".join(tokens)


def load_cache(cache_path):
    with gzip.open(cache_path, "rb") as f:
        index = pickle.load(f)
    term_to_cuis = index.get("term_to_cuis", {})
    snomed_by_cui = index.get("snomed_by_cui", {})
    if not term_to_cuis or not snomed_by_cui:
        raise SystemExit("term_to_cuis/snomed_by_cui not found in cache")
    return term_to_cuis, snomed_by_cui


def load_active_snomedct_us_codes_from_mrconso(mrconso_path, progress_every=0):
    csv.field_size_limit(max(csv.field_size_limit(), 10_000_000))
    non_obsolete_by_code = {}
    count = 0
    last_log = time.time()
    with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="|")
        for row in reader:
            count += 1
            if progress_every and count % progress_every == 0:
                if time.time() - last_log >= 2:
                    print(f"[progress] SNOMEDCT_US MRCONSO lines: {count:,}", file=sys.stderr)
                    last_log = time.time()
            if len(row) < 17:
                continue
            if row[11] != "SNOMEDCT_US":
                continue
            code = row[13].strip()
            suppress = row[16].strip()
            if not code:
                continue
            current = non_obsolete_by_code.get(code, False)
            non_obsolete_by_code[code] = current or suppress != "O"
    active_codes = {code for code, is_active in non_obsolete_by_code.items() if is_active}
    if not active_codes:
        raise SystemExit("No active SNOMEDCT_US codes found in MRCONSO.")
    return active_codes


def load_active_snomedct_us_codes_cached(mrconso_path, cache_path, progress_every=0):
    if not cache_is_fresh(cache_path, [mrconso_path]) and not os.path.exists(mrconso_path):
        raise SystemExit(
            "MRCONSO.RRF is required to build the active SNOMEDCT_US cache, "
            f"but was not found at: {mrconso_path}"
        )
    payload = load_or_build_gzip_pickle(
        cache_path,
        [mrconso_path],
        lambda: {
            "active_snomedct_us_codes": load_active_snomedct_us_codes_from_mrconso(
                mrconso_path, progress_every
            ),
        },
    )
    active_codes = payload.get("active_snomedct_us_codes", set())
    if not active_codes:
        raise SystemExit("No active SNOMEDCT_US codes loaded from cached MRCONSO index.")
    return active_codes


def parse_concept_raw_line(line):
    line = line.rstrip("\n")
    if "\t" not in line:
        return None
    concept_id, rest = line.split("\t", 1)
    parts = rest.rsplit("\t", 8)
    if len(parts) != 9:
        return None
    return {
        "concept_id": concept_id.strip(),
        "concept_name": parts[0].strip(),
        "domain_id": parts[1].strip(),
        "vocabulary_id": parts[2].strip(),
        "concept_class_id": parts[3].strip(),
        "standard_concept": parts[4].strip(),
        "concept_code": parts[5].strip(),
        "valid_start_date": parts[6].strip(),
        "valid_end_date": parts[7].strip(),
        "invalid_reason": parts[8].strip(),
    }


def load_allowed_snomed_codes(concept_path):
    allowed = set()
    with open(concept_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        next(f, None)
        for line in f:
            row = parse_concept_raw_line(line)
            if row is None:
                continue
            if row["vocabulary_id"] != "SNOMED":
                continue
            if row["standard_concept"] != "S":
                continue
            if row["invalid_reason"]:
                continue
            code = row["concept_code"]
            if code:
                allowed.add(code)
    if not allowed:
        raise SystemExit("No valid standard SNOMED codes found in OHDSI CONCEPT.csv.")
    return allowed


def load_snomed_lexical_forms(concept_path, snomed_by_cui, allowed_snomed_codes):
    forms_by_code = {}

    with open(concept_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        next(f, None)
        for line in f:
            row = parse_concept_raw_line(line)
            if row is None or row["vocabulary_id"] != "SNOMED":
                continue
            code = row["concept_code"]
            name = row["concept_name"]
            if code not in allowed_snomed_codes or not name:
                continue
            forms_by_code.setdefault(code, {})[name] = LEXICAL_FORM_PREFERRED

    for entries in snomed_by_cui.values():
        for entry in entries:
            code = entry.get("code")
            string = entry.get("str") or ""
            if code not in allowed_snomed_codes or not string:
                continue
            forms_by_code.setdefault(code, {}).setdefault(string, LEXICAL_FORM_SYNONYM)

    return {
        code: tuple(form_map.items())
        for code, form_map in forms_by_code.items()
    }


def load_snomed_concept_metadata(concept_path):
    metadata_by_code = {}

    with open(concept_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        next(f, None)
        for line in f:
            row = parse_concept_raw_line(line)
            if row is None or row["vocabulary_id"] != "SNOMED":
                continue
            code = row["concept_code"]
            if not code:
                continue
            current = metadata_by_code.get(code)
            current_is_standard = (
                current is not None
                and current["standard_concept"] == "S"
                and not current["invalid_reason"]
            )
            row_is_standard = row["standard_concept"] == "S" and not row["invalid_reason"]
            if current is None or (row_is_standard and not current_is_standard):
                metadata_by_code[code] = {
                    "domain_id": row["domain_id"],
                    "concept_class_id": row["concept_class_id"],
                    "concept_name": row["concept_name"],
                    "standard_concept": row["standard_concept"],
                    "invalid_reason": row["invalid_reason"],
                }

    return metadata_by_code


def load_snomed_standard_replacement_map(
    concept_path,
    relationship_path,
    concept_metadata_by_code=None,
):
    csv.field_size_limit(max(csv.field_size_limit(), 10_000_000))
    concept_meta_by_id = {}
    with open(concept_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if (row.get("vocabulary_id") or "").strip() != "SNOMED":
                continue
            concept_id = (row.get("concept_id") or "").strip()
            concept_code = (row.get("concept_code") or "").strip()
            if not concept_id or not concept_code:
                continue
            concept_meta_by_id[concept_id] = {
                "code": concept_code,
                "standard_concept": (row.get("standard_concept") or "").strip(),
                "invalid_reason": (row.get("invalid_reason") or "").strip(),
            }

    replacements = {}
    with open(relationship_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if (row.get("relationship_id") or "").strip() != "Maps to":
                continue
            if (row.get("invalid_reason") or "").strip():
                continue
            source = concept_meta_by_id.get((row.get("concept_id_1") or "").strip())
            target = concept_meta_by_id.get((row.get("concept_id_2") or "").strip())
            if not source or not target:
                continue

            target_code = target["code"]
            target_meta = (concept_metadata_by_code or {}).get(target_code, {})
            target_is_active_standard = (
                (target_meta.get("standard_concept") or target.get("standard_concept") or "").strip() == "S"
                and not (target_meta.get("invalid_reason") or target.get("invalid_reason") or "").strip()
            )
            if not target_is_active_standard:
                continue

            source_is_active_standard = (
                (source.get("standard_concept") or "").strip() == "S"
                and not (source.get("invalid_reason") or "").strip()
            )
            if source_is_active_standard:
                continue

            source_code = source["code"]
            if source_code and source_code != target_code:
                replacements[source_code] = target_code
    return replacements


def normalize_snomed_by_cui_entries(
    snomed_by_cui,
    allowed_snomed_codes,
    replacement_by_code=None,
):
    replacement_by_code = replacement_by_code or {}
    normalized = {}
    for cui, entries in snomed_by_cui.items():
        seen = set()
        normalized_entries = []
        for entry in entries:
            code = (entry.get("code") or "").strip()
            target_code = replacement_by_code.get(code, code)
            if target_code not in allowed_snomed_codes:
                continue
            normalized_entry = dict(entry)
            normalized_entry["code"] = target_code
            dedupe_key = (
                normalized_entry.get("code"),
                normalized_entry.get("tty"),
                normalized_entry.get("str"),
            )
            if dedupe_key in seen:
                continue
            seen.add(dedupe_key)
            normalized_entries.append(normalized_entry)
        if normalized_entries:
            normalized[cui] = normalized_entries
    return normalized


def load_ohdsi_snomed_metadata_cached(concept_path, cache_path):
    payload = load_or_build_gzip_pickle(
        cache_path,
        [concept_path],
        lambda: {
            "allowed_snomed_codes": load_allowed_snomed_codes(concept_path),
            "concept_metadata_by_code": load_snomed_concept_metadata(concept_path),
        },
    )
    allowed_codes = payload.get("allowed_snomed_codes", set())
    concept_metadata_by_code = payload.get("concept_metadata_by_code", {})
    if not allowed_codes:
        raise SystemExit("No valid standard SNOMED codes found in cached OHDSI metadata.")
    if not concept_metadata_by_code:
        raise SystemExit("No SNOMED concept metadata found in cached OHDSI metadata.")
    return set(allowed_codes), concept_metadata_by_code


def load_snomed_terms_from_cache(snomed_by_cui):
    terms = set()
    for entries in snomed_by_cui.values():
        for entry in entries:
            string = entry.get("str") or ""
            if string:
                terms.add(norm_text(string))
    return terms


def load_mrconso_mdr_codes(mrconso_path, progress_every):
    csv.field_size_limit(max(csv.field_size_limit(), 10_000_000))
    term_to_codes = {}
    count = 0
    last_log = time.time()
    with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="|")
        for row in reader:
            count += 1
            if progress_every and count % progress_every == 0:
                if time.time() - last_log >= 2:
                    print(f"[progress] MRCONSO lines: {count:,}", file=sys.stderr)
                    last_log = time.time()
            if len(row) < 17:
                continue
            sab = row[11]
            code = row[13]
            string = row[14]
            suppress = row[16]
            if sab != "MDR" or not code or not string:
                continue
            if suppress and suppress != "N":
                continue
            norm = norm_text(string)
            term_to_codes.setdefault(norm, set()).add(code)
    if not term_to_codes:
        raise SystemExit("No MedDRA terms loaded from MRCONSO.")
    return term_to_codes


def load_mrconso_mdr_codes_cached(mrconso_path, cache_path, progress_every):
    payload = load_or_build_gzip_pickle(
        cache_path,
        [mrconso_path],
        lambda: {
            "term_to_codes": load_mrconso_mdr_codes(mrconso_path, progress_every),
        },
    )
    term_to_codes = payload.get("term_to_codes", {})
    if not term_to_codes:
        raise SystemExit("No MedDRA terms loaded from cached MRCONSO index.")
    return term_to_codes


def scan_terms(path, field_name, progress_every):
    unique_terms = set()
    count = 0
    last_log = time.time()
    with open(path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="$")
        header = next(reader)
        idx_field = header.index(field_name)
        for row in reader:
            if not row:
                continue
            count += 1
            if progress_every and count % progress_every == 0:
                if time.time() - last_log >= 2:
                    print(f"[progress] {field_name} rows: {count:,}", file=sys.stderr)
                    last_log = time.time()
            term = row[idx_field] if idx_field < len(row) else ""
            if term:
                unique_terms.add(term)
    return unique_terms


def build_snomed_string_codes(term_to_cuis, snomed_by_cui, allowed_snomed_codes=None):
    term_to_codes = {}
    for entries in snomed_by_cui.values():
        for entry in entries:
            string = entry.get("str") or ""
            code = entry.get("code")
            if not string or not code:
                continue
            if allowed_snomed_codes is not None and code not in allowed_snomed_codes:
                continue
            norm = norm_text(string)
            term_to_codes.setdefault(norm, set()).add(code)

    for norm_term, cuis in term_to_cuis.items():
        if not norm_term:
            continue
        codes = set()
        for cui in cuis:
            for entry in snomed_by_cui.get(cui, []):
                code = entry.get("code")
                if not code:
                    continue
                if allowed_snomed_codes is not None and code not in allowed_snomed_codes:
                    continue
                codes.add(code)
        if codes:
            term_to_codes.setdefault(norm_term, set()).update(codes)
    return term_to_codes


def load_mdr_to_snomed_from_meddra_map(map_path):
    mdr_to_snomed = {}
    with open(map_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.reader(f)
        header = next(reader, [])
        if header and header[0].startswith("\ufeff"):
            header[0] = header[0].lstrip("\ufeff")
        for row in reader:
            if len(row) < 3:
                continue
            mdr_code = row[0].strip()
            snomed_code = row[2].strip()
            if mdr_code and snomed_code:
                mdr_to_snomed.setdefault(mdr_code, set()).add(snomed_code)
    return mdr_to_snomed


def load_mdr_to_snomed_from_snomed_map(map_path):
    mdr_to_snomed = {}
    with open(map_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.reader(f)
        header = next(reader, [])
        if header and header[0].startswith("\ufeff"):
            header[0] = header[0].lstrip("\ufeff")
        for row in reader:
            if len(row) < 3:
                continue
            snomed_code = row[0].strip()
            mdr_code = row[2].strip()
            if mdr_code and snomed_code:
                mdr_to_snomed.setdefault(mdr_code, set()).add(snomed_code)
    return mdr_to_snomed


def empty_ohdsi_relationship_sets():
    return {
        "maps_to": set(),
        "subsumes": set(),
    }


def load_mdr_to_snomed_from_ohdsi(concept_path, relationship_path):
    csv.field_size_limit(max(csv.field_size_limit(), 10_000_000))

    concept_meta = {}
    with open(concept_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            vocabulary_id = row.get("vocabulary_id", "")
            if vocabulary_id not in {"MedDRA", "SNOMED"}:
                continue
            concept_id = row.get("concept_id", "").strip()
            concept_code = row.get("concept_code", "").strip()
            if concept_id and concept_code:
                concept_meta[concept_id] = (vocabulary_id, concept_code)

    if not concept_meta:
        raise SystemExit("No MedDRA/SNOMED concepts loaded from OHDSI CONCEPT.csv.")

    mdr_to_snomed = {}
    relationship_labels = {
        "Maps to": "maps_to",
        "Mapped from": "maps_to",
        "MedDRA - SNOMED eq": "maps_to",
        "SNOMED - MedDRA eq": "maps_to",
        "Subsumes": "subsumes",
        "Is a": "subsumes",
    }
    with open(
        relationship_path, "r", encoding="utf-8", errors="replace", newline=""
    ) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            relationship_id = row.get("relationship_id")
            relationship_label = relationship_labels.get(relationship_id)
            if relationship_label is None:
                continue
            if row.get("invalid_reason"):
                continue

            concept_1 = concept_meta.get(row.get("concept_id_1", "").strip())
            concept_2 = concept_meta.get(row.get("concept_id_2", "").strip())
            if not concept_1 or not concept_2:
                continue

            if concept_1[0] == "MedDRA" and concept_2[0] == "SNOMED":
                mdr_code, snomed_code = concept_1[1], concept_2[1]
            elif concept_1[0] == "SNOMED" and concept_2[0] == "MedDRA":
                mdr_code, snomed_code = concept_2[1], concept_1[1]
            else:
                continue

            if mdr_code and snomed_code:
                entry = mdr_to_snomed.setdefault(
                    mdr_code, empty_ohdsi_relationship_sets()
                )
                entry[relationship_label].add(snomed_code)

    return mdr_to_snomed


def load_mdr_to_snomed_from_ohdsi_cached(concept_path, relationship_path, cache_path):
    payload = load_or_build_gzip_pickle(
        cache_path,
        [concept_path, relationship_path],
        lambda: {
            "mdr_to_snomed": load_mdr_to_snomed_from_ohdsi(
                concept_path, relationship_path
            )
        },
    )
    mdr_to_snomed = payload.get("mdr_to_snomed", {})
    if not mdr_to_snomed:
        raise SystemExit("No OHDSI MedDRA/SNOMED mappings loaded from cache.")
    return mdr_to_snomed


def union_ohdsi_codes(relationship_codes):
    return relationship_codes["maps_to"] | relationship_codes["subsumes"]


def build_term_method_codes(
    terms,
    term_to_cuis,
    snomed_by_cui,
    snomed_string_codes,
    term_to_mdr_codes,
    mdr_to_snomed_meddra_map,
    mdr_to_snomed_snomed_map,
    mdr_to_snomed_ohdsi,
    allowed_snomed_codes,
):
    method_codes = {}
    for term in terms:
        norm = norm_text(term)
        entry = {
            "string": set(snomed_string_codes.get(norm, set())),
            "cui": set(),
            "meddra_map": set(),
            "snomed_map": set(),
            "ohdsi_maps_to": set(),
            "ohdsi_subsumes": set(),
            "ohdsi": set(),
        }
        for cui in term_to_cuis.get(norm, set()):
            for snomed_entry in snomed_by_cui.get(cui, []):
                code = snomed_entry.get("code")
                if code:
                    entry["cui"].add(code)
        for mdr_code in term_to_mdr_codes.get(norm, set()):
            entry["meddra_map"].update(mdr_to_snomed_meddra_map.get(mdr_code, set()))
            entry["snomed_map"].update(mdr_to_snomed_snomed_map.get(mdr_code, set()))
            ohdsi_relationship_codes = mdr_to_snomed_ohdsi.get(
                mdr_code, empty_ohdsi_relationship_sets()
            )
            entry["ohdsi_maps_to"].update(ohdsi_relationship_codes["maps_to"])
            entry["ohdsi_subsumes"].update(ohdsi_relationship_codes["subsumes"])
        entry["ohdsi"] = union_ohdsi_codes(
            {
                "maps_to": entry["ohdsi_maps_to"],
                "subsumes": entry["ohdsi_subsumes"],
            }
        )
        for method_name in ("string", "cui", "meddra_map", "snomed_map", "ohdsi_maps_to", "ohdsi_subsumes", "ohdsi"):
            entry[method_name] = {
                code for code in entry[method_name] if code in allowed_snomed_codes
            }
        entry["any"] = (
            entry["string"]
            | entry["cui"]
            | entry["meddra_map"]
            | entry["snomed_map"]
            | entry["ohdsi"]
        )
        method_codes[term] = entry
    return method_codes


def evaluate_terms(method_codes):
    matched_any = set()
    matched_string = set()
    matched_cui = set()
    matched_meddra_map = set()
    matched_snomed_map = set()
    matched_ohdsi = set()
    unmatched = []

    for term, codes in method_codes.items():
        string_match = bool(codes["string"])
        cui_match = bool(codes["cui"])
        meddra_map_match = bool(codes["meddra_map"])
        snomed_map_match = bool(codes["snomed_map"])
        ohdsi_match = bool(codes["ohdsi"])

        if string_match:
            matched_string.add(term)
        if cui_match:
            matched_cui.add(term)
        if meddra_map_match:
            matched_meddra_map.add(term)
        if snomed_map_match:
            matched_snomed_map.add(term)
        if ohdsi_match:
            matched_ohdsi.add(term)

        if (
            string_match
            or cui_match
            or meddra_map_match
            or snomed_map_match
            or ohdsi_match
        ):
            matched_any.add(term)
        else:
            unmatched.append(term)

    return {
        "matched_any": matched_any,
        "matched_string": matched_string,
        "matched_cui": matched_cui,
        "matched_meddra_map": matched_meddra_map,
        "matched_snomed_map": matched_snomed_map,
        "matched_ohdsi": matched_ohdsi,
        "unmatched": sorted(unmatched),
    }


def snomed_code_histogram(method_codes, method_name, include_terms):
    counts = {}
    for term in include_terms:
        codes = method_codes[term][method_name]
        counts[term] = len(codes)
    histogram = {}
    for count in counts.values():
        histogram[count] = histogram.get(count, 0) + 1
    return counts, histogram


def format_codes(codes):
    if not codes:
        return ""
    return ", ".join(sorted(codes, key=lambda code: (len(code), code)))

CORE_CODE_COLUMNS = [
    "type",
    "term",
    "meddra_codes",
    "string_codes",
    "cui_codes",
    "meddra_map_codes",
    "snomed_map_codes",
    "ohdsi_codes",
    "preferred_mapping_codes",
    "any_codes",
]

DEPRECATED_EXTRA_COLUMNS = {
    "ohdsi_maps_to_codes",
    "ohdsi_subsumes_codes",
    "llm_suggested_snomed_code",
    "llm_suggested_snomed_string",
    "llm_suggested_snomed_confidence",
    "llm_suggested_snomed_reason",
}


def build_output_fieldnames(existing_fieldnames):
    if not existing_fieldnames:
        return list(CORE_CODE_COLUMNS)

    fieldnames = [
        name
        for name in existing_fieldnames
        if name != "ohdsi_codes" and name not in DEPRECATED_EXTRA_COLUMNS
    ]
    for name in ("ohdsi_maps_to_codes", "ohdsi_subsumes_codes", "ohdsi_labeled_codes"):
        fieldnames = [field for field in fieldnames if field != name]
    if "preferred_mapping_codes" in fieldnames:
        insert_at = fieldnames.index("preferred_mapping_codes")
    elif "any_codes" in fieldnames:
        insert_at = fieldnames.index("any_codes")
    else:
        insert_at = len(fieldnames)
    fieldnames.insert(insert_at, "ohdsi_codes")

    for name in CORE_CODE_COLUMNS:
        if name in fieldnames:
            continue
        if name == "preferred_mapping_codes" and "any_codes" in fieldnames:
            insert_at = fieldnames.index("any_codes")
        else:
            insert_at = len(fieldnames)
        fieldnames.insert(insert_at, name)
    return fieldnames


def load_existing_extra_columns(path):
    if not os.path.exists(path):
        return [], {}

    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        extra_columns = [
            name
            for name in fieldnames
            if name not in CORE_CODE_COLUMNS and name not in DEPRECATED_EXTRA_COLUMNS
        ]
        extra_by_key = {}
        for row in reader:
            key = ((row.get("type") or "").strip(), row.get("term") or "")
            extra_by_key[key] = {name: row.get(name, "") for name in extra_columns}
    return fieldnames, extra_by_key


def lexical_candidate_score(term, candidate_forms):
    term_norm = normalize_lexical_text(term)
    term_tokens = lexical_tokens(term)
    term_token_set = set(term_tokens)
    best = None

    for form_entry in candidate_forms:
        if isinstance(form_entry, tuple):
            form, form_kind = form_entry
        else:
            form, form_kind = form_entry, LEXICAL_FORM_SYNONYM
        form_norm = normalize_lexical_text(form)
        form_tokens = lexical_tokens(form)
        form_token_set = set(form_tokens)
        overlap = len(term_token_set & form_token_set)
        missing = len(term_token_set - form_token_set)
        extra = len(form_token_set - term_token_set)

        if term_token_set or form_token_set:
            precision = overlap / len(form_token_set) if form_token_set else 0.0
            recall = overlap / len(term_token_set) if term_token_set else 0.0
            f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0
        else:
            f1 = 1.0 if form_norm == term_norm else 0.0

        score = {
            "preferred_exact_text": form_kind == LEXICAL_FORM_PREFERRED and form_norm == term_norm and bool(form_norm),
            "exact_text": form_norm == term_norm and bool(form_norm),
            "preferred_exact_tokens": (
                form_kind == LEXICAL_FORM_PREFERRED
                and form_token_set == term_token_set
                and bool(term_token_set)
            ),
            "exact_tokens": form_token_set == term_token_set and bool(term_token_set),
            "f1": f1,
            "sequence": SequenceMatcher(None, term_norm, form_norm).ratio() if term_norm and form_norm else 0.0,
            "missing": missing,
            "extra": extra,
            "token_overlap": overlap,
            "preferred_form": form_kind == LEXICAL_FORM_PREFERRED,
        }
        score["rank"] = (
            1 if score["preferred_exact_text"] else 0,
            1 if score["exact_text"] else 0,
            1 if score["preferred_exact_tokens"] else 0,
            1 if score["exact_tokens"] else 0,
            round(score["f1"], 6),
            -score["missing"],
            -score["extra"],
            round(score["sequence"], 6),
            score["token_overlap"],
            1 if score["preferred_form"] else 0,
            -len(form_norm),
        )
        if best is None or score["rank"] > best["rank"]:
            best = score

    return best or {
        "preferred_exact_text": False,
        "exact_text": False,
        "preferred_exact_tokens": False,
        "exact_tokens": False,
        "f1": 0.0,
        "sequence": 0.0,
        "missing": 0,
        "extra": 0,
        "token_overlap": 0,
        "preferred_form": False,
        "rank": (0, 0, 0, 0, 0.0, 0, 0, 0.0, 0, 0, 0),
    }


def preferred_label_semantic_rank(term, preferred_forms):
    term_token_set = set(lexical_tokens(term))
    best = None

    for form_entry in preferred_forms:
        if isinstance(form_entry, tuple):
            form = form_entry[0]
        else:
            form = form_entry
        form_token_set = set(lexical_tokens(form))
        signal_overlap = sum(
            weight
            for token, weight in LEXICAL_SEMANTIC_SIGNAL_WEIGHTS.items()
            if token in term_token_set and token in form_token_set
        )
        signal_missing = sum(
            weight
            for token, weight in LEXICAL_SEMANTIC_SIGNAL_WEIGHTS.items()
            if token in term_token_set and token not in form_token_set
        )
        broad_penalty = sum(
            1
            for token in form_token_set
            if token in LEXICAL_BROAD_PREFERRED_TOKENS and token not in term_token_set
        )
        rank = (
            signal_overlap,
            -signal_missing,
            -broad_penalty,
            len(term_token_set & form_token_set),
            -len(form_token_set - term_token_set),
        )
        if best is None or rank > best:
            best = rank

    return best or (0, 0, 0, 0, 0)


def code_type_preference_rank(concept_meta):
    if not concept_meta:
        return (9, 9, 9)
    concept_class = (concept_meta.get("concept_class_id") or "").strip()
    domain = (concept_meta.get("domain_id") or "").strip()
    class_rank = {
        "Disorder": 0,
        "Clinical Finding": 1,
        "Observable Entity": 4,
        "Morph Abnormality": 5,
        "Qualifier Value": 6,
        "Body Structure": 7,
        "Specimen": 8,
    }.get(concept_class, 3 if domain == CONDITION_LIKE_DOMAIN else 9)
    domain_rank = {
        "Condition": 0,
        "Observation": 1,
        "Measurement": 2,
        "Procedure": 3,
    }.get(domain, 9)
    standard_rank = 0 if concept_meta.get("standard_concept") == "S" else 1
    return (class_rank, domain_rank, standard_rank)


def canonical_code_display_key(code, lexical_forms_by_code, concept_metadata_by_code):
    concept_name = ""
    if concept_metadata_by_code:
        concept_name = (concept_metadata_by_code.get(code, {}).get("concept_name") or "").strip()
    candidate_forms = []
    if concept_name:
        candidate_forms.append(concept_name)
    for form_entry in lexical_forms_by_code.get(code, ()):
        if isinstance(form_entry, tuple):
            candidate_forms.append(form_entry[0])
        else:
            candidate_forms.append(form_entry)
    normalized_forms = [
        normalize_lexical_text(form)
        for form in candidate_forms
        if normalize_lexical_text(form)
    ]
    if not normalized_forms:
        return ""
    return min(normalized_forms, key=lambda value: (len(value), value))


def semantic_family_display_key(code, lexical_forms_by_code, concept_metadata_by_code):
    concept_name = ""
    if concept_metadata_by_code:
        concept_name = (concept_metadata_by_code.get(code, {}).get("concept_name") or "").strip()
    if concept_name:
        family_key = lexical_token_set_key(concept_name)
        if family_key:
            return family_key
    for form_entry in lexical_forms_by_code.get(code, ()):
        form = form_entry[0] if isinstance(form_entry, tuple) else form_entry
        family_key = lexical_token_set_key(form)
        if family_key:
            return family_key
    return ""


def collapse_semantic_family_preferred_codes(preferred_codes, lexical_forms_by_code, concept_metadata_by_code):
    if len(preferred_codes) <= 1:
        return preferred_codes

    grouped_codes = {}
    for code in preferred_codes:
        key = semantic_family_display_key(code, lexical_forms_by_code, concept_metadata_by_code)
        if not key:
            continue
        grouped_codes.setdefault(key, []).append(code)

    if not grouped_codes or all(len(codes) == 1 for codes in grouped_codes.values()):
        return preferred_codes

    collapsed = set(preferred_codes)
    for codes in grouped_codes.values():
        if len(codes) <= 1:
            continue
        representative = min(
            codes,
            key=lambda code: (
                code_type_preference_rank((concept_metadata_by_code or {}).get(code)),
                canonical_code_display_key(code, lexical_forms_by_code, concept_metadata_by_code),
                code,
            ),
        )
        collapsed.difference_update(codes)
        collapsed.add(representative)
    return collapsed


def preferred_label_forms(code, lexical_forms_by_code, concept_metadata_by_code=None):
    forms = []
    concept_name = ""
    if concept_metadata_by_code:
        concept_name = (concept_metadata_by_code.get(code, {}).get("concept_name") or "").strip()
    if concept_name:
        forms.append(concept_name)
    for form_entry in lexical_forms_by_code.get(code, ()):
        if isinstance(form_entry, tuple):
            form, form_kind = form_entry
            if form_kind != LEXICAL_FORM_PREFERRED:
                continue
        else:
            form = form_entry
        if form and form not in forms:
            forms.append(form)
    return tuple(forms)


def exact_preferred_label_codes(term, codes, lexical_forms_by_code, concept_metadata_by_code=None):
    if not codes:
        return set()

    term_norm = normalize_lexical_text(term)
    term_tokens = set(lexical_tokens(term))
    exact_codes = set()
    for code in codes:
        for form in preferred_label_forms(code, lexical_forms_by_code, concept_metadata_by_code):
            form_norm = normalize_lexical_text(form)
            form_tokens = set(lexical_tokens(form))
            if form_norm and form_norm == term_norm:
                exact_codes.add(code)
                break
            if term_tokens and form_tokens == term_tokens:
                exact_codes.add(code)
                break
    return exact_codes


def wrapper_specificity_rank(term, code, lexical_forms_by_code, concept_metadata_by_code):
    concept_name = ""
    if concept_metadata_by_code:
        concept_name = (concept_metadata_by_code.get(code, {}).get("concept_name") or "").strip()
    if not concept_name:
        for form_entry in lexical_forms_by_code.get(code, ()):
            concept_name = form_entry[0] if isinstance(form_entry, tuple) else form_entry
            if concept_name:
                break
    concept_norm = normalize_lexical_text(concept_name)
    term_token_set = set(lexical_tokens(term))
    concept_token_set = set(lexical_tokens(concept_name))
    wrapper_penalty = sum(1 for pattern in GENERIC_WRAPPER_PATTERNS if concept_norm.startswith(pattern))
    broad_penalty = sum(
        1
        for token in concept_token_set
        if token in {"disorder", "finding", "abnormal", "change", "reaction"}
        and token not in term_token_set
    )
    overlap = len(term_token_set & concept_token_set)
    extra = len(concept_token_set - term_token_set)
    return (-wrapper_penalty, -broad_penalty, overlap, -extra, -len(concept_norm), concept_norm)


def keep_well_fit_umls_api_codes(term, preferred_codes, lexical_forms_by_code):
    kept = set()
    for code in preferred_codes:
        forms = lexical_forms_by_code.get(code, ())
        score = lexical_candidate_score(term, forms)
        if (
            score["preferred_exact_text"]
            or score["exact_text"]
            or score["preferred_exact_tokens"]
            or score["exact_tokens"]
            or score["token_overlap"] >= 2
            or score["f1"] >= 0.5
            or (score["token_overlap"] >= 1 and score["sequence"] >= 0.75)
        ):
            kept.add(code)
    return kept


def is_specific_subtype_axis_ambiguity(term, preferred_codes, lexical_forms_by_code, concept_metadata_by_code):
    if len(preferred_codes) <= 1:
        return False
    term_tokens = set(lexical_tokens(term))
    if term_tokens & SUBTYPE_AXIS_TOKENS:
        return False

    family_keys = set()
    subtype_signatures = set()
    for code in preferred_codes:
        family_key = semantic_family_display_key(code, lexical_forms_by_code, concept_metadata_by_code)
        if not family_key:
            return False
        family_tokens = set(family_key.split())
        subtype_tokens = tuple(sorted(family_tokens & SUBTYPE_AXIS_TOKENS))
        if not subtype_tokens:
            return False
        family_keys.add(tuple(sorted(family_tokens - SUBTYPE_AXIS_TOKENS)))
        subtype_signatures.add(subtype_tokens)
    return len(family_keys) == 1 and len(subtype_signatures) == len(preferred_codes)


def collapse_duplicate_preferred_codes(preferred_codes, lexical_forms_by_code, concept_metadata_by_code):
    if len(preferred_codes) <= 1:
        return preferred_codes

    grouped_codes = {}
    for code in preferred_codes:
        key = canonical_code_display_key(code, lexical_forms_by_code, concept_metadata_by_code)
        if not key:
            continue
        grouped_codes.setdefault(key, []).append(code)

    if not grouped_codes or all(len(codes) == 1 for codes in grouped_codes.values()):
        return preferred_codes

    collapsed = set(preferred_codes)
    for codes in grouped_codes.values():
        if len(codes) <= 1:
            continue
        representative = min(
            codes,
            key=lambda code: (
                code_type_preference_rank((concept_metadata_by_code or {}).get(code)),
                canonical_code_display_key(code, lexical_forms_by_code, concept_metadata_by_code),
                code,
            ),
        )
        collapsed.difference_update(codes)
        collapsed.add(representative)
    return collapsed


def lexical_tie_break_preferred_codes(term, preferred_codes, lexical_forms_by_code, concept_metadata_by_code=None):
    if len(preferred_codes) <= 1:
        return preferred_codes

    scored = []
    for code in sorted(preferred_codes):
        forms = lexical_forms_by_code.get(code, ())
        score = lexical_candidate_score(term, forms)
        preferred_forms = [
            form_entry
            for form_entry in forms
            if isinstance(form_entry, tuple) and form_entry[1] == LEXICAL_FORM_PREFERRED
        ]
        preferred_score = lexical_candidate_score(term, preferred_forms)
        semantic_rank = preferred_label_semantic_rank(term, preferred_forms)
        wrapper_rank = wrapper_specificity_rank(
            term,
            code,
            lexical_forms_by_code,
            concept_metadata_by_code,
        )
        composite_rank = (score["rank"], semantic_rank, preferred_score["rank"], wrapper_rank)
        scored.append((code, score, preferred_score, semantic_rank, composite_rank))

    scored.sort(key=lambda item: (item[4], item[0]), reverse=True)
    best_code, best_score, best_preferred_score, best_semantic_rank, best_composite_rank = scored[0]
    runner_up = scored[1] if len(scored) > 1 else None

    if not (
        best_score["preferred_exact_text"]
        or best_score["exact_text"]
        or best_score["preferred_exact_tokens"]
        or best_score["exact_tokens"]
        or best_preferred_score["preferred_exact_text"]
        or best_preferred_score["preferred_exact_tokens"]
        or best_score["f1"] >= 0.85
        or (best_score["f1"] >= 0.7 and best_score["sequence"] >= 0.9)
    ):
        return preferred_codes

    if runner_up is not None:
        (
            _runner_up_code,
            runner_up_score,
            runner_up_preferred_score,
            runner_up_semantic_rank,
            runner_up_composite_rank,
        ) = runner_up
        if best_composite_rank == runner_up_composite_rank:
            return preferred_codes
        f1_gap = best_score["f1"] - runner_up_score["f1"]
        seq_gap = best_score["sequence"] - runner_up_score["sequence"]
        if not (
            best_score["preferred_exact_text"]
            or best_score["exact_text"]
            or best_score["preferred_exact_tokens"]
            or best_score["exact_tokens"]
            or best_preferred_score["preferred_exact_text"]
            or best_preferred_score["preferred_exact_tokens"]
            or best_semantic_rank > runner_up_semantic_rank
        ) and f1_gap < 0.05 and seq_gap < 0.05:
            return preferred_codes

    return {best_code}


def is_condition_like_concept(concept_meta):
    if not concept_meta:
        return False
    return (
        concept_meta.get("domain_id") == CONDITION_LIKE_DOMAIN
        and concept_meta.get("concept_class_id") in CONDITION_LIKE_CLASSES
    )


def is_non_clinical_artifact_concept(concept_meta):
    if not concept_meta:
        return False
    return (
        concept_meta.get("concept_class_id") in NON_CLINICAL_ARTIFACT_CLASSES
        or concept_meta.get("domain_id") in NON_CLINICAL_ARTIFACT_DOMAINS
    )


def concept_type_tie_break_preferred_codes(preferred_codes, concept_metadata_by_code):
    if len(preferred_codes) <= 1 or not concept_metadata_by_code:
        return preferred_codes

    ranked_codes = {
        code: code_type_preference_rank(concept_metadata_by_code.get(code))
        for code in preferred_codes
    }
    best_rank = min(ranked_codes.values())
    best_codes = {code for code, rank in ranked_codes.items() if rank == best_rank}
    if len(best_codes) == len(preferred_codes):
        return preferred_codes
    return best_codes


def deterministic_single_preferred_code(preferred_codes, concept_metadata_by_code):
    if len(preferred_codes) <= 1:
        return preferred_codes

    return {
        min(
            preferred_codes,
            key=lambda code: (
                code_type_preference_rank((concept_metadata_by_code or {}).get(code)),
                code,
            ),
        )
    }


def active_standard_preferred_codes(preferred_codes, concept_metadata_by_code):
    if len(preferred_codes) <= 1 or not concept_metadata_by_code:
        return preferred_codes

    active_standard_codes = {
        code
        for code in preferred_codes
        if (
            (concept_metadata_by_code.get(code) or {}).get("standard_concept") == "S"
            and not (concept_metadata_by_code.get(code) or {}).get("invalid_reason")
        )
    }
    return active_standard_codes or preferred_codes


def finalize_preferred_codes(term, preferred_codes, lexical_forms_by_code, concept_metadata_by_code=None):
    preferred = active_standard_preferred_codes(preferred_codes, concept_metadata_by_code)
    preferred = collapse_duplicate_preferred_codes(
        preferred,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )
    preferred = collapse_semantic_family_preferred_codes(
        preferred,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )
    preferred = lexical_tie_break_preferred_codes(
        term,
        preferred,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )
    concept_filtered = concept_type_tie_break_preferred_codes(
        preferred,
        concept_metadata_by_code,
    )
    concept_filtered = collapse_duplicate_preferred_codes(
        concept_filtered,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )
    if concept_filtered != preferred and len(concept_filtered) > 1:
        concept_filtered = lexical_tie_break_preferred_codes(
            term,
            concept_filtered,
            lexical_forms_by_code,
            concept_metadata_by_code,
        )
    if len(concept_filtered) > 1:
        concept_filtered = deterministic_single_preferred_code(
            concept_filtered,
            concept_metadata_by_code,
        )
    return concept_filtered


def preferred_mapping_codes(term, method_codes, lexical_forms_by_code, concept_metadata_by_code=None):
    normalized_method_codes = {
        "cui": set(method_codes.get("cui", ()) or ()),
        "string": set(method_codes.get("string", ()) or ()),
        "meddra_map": set(method_codes.get("meddra_map", ()) or ()),
        "snomed_map": set(method_codes.get("snomed_map", ()) or ()),
        "ohdsi": set(method_codes.get("ohdsi", ()) or ()),
        "medgen": set(method_codes.get("medgen", ()) or ()),
        "mondo": set(method_codes.get("mondo", ()) or ()),
        "umls_api": set(method_codes.get("umls_api", ()) or ()),
    }
    if concept_metadata_by_code:
        normalized_method_codes = {
            method_name: active_standard_preferred_codes(codes, concept_metadata_by_code)
            for method_name, codes in normalized_method_codes.items()
        }
    all_codes = set()
    for codes in normalized_method_codes.values():
        all_codes.update(codes)
    exact_codes = exact_preferred_label_codes(
        term,
        all_codes,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )
    if exact_codes:
        return finalize_preferred_codes(
            term,
            exact_codes,
            lexical_forms_by_code,
            concept_metadata_by_code,
        )

    priorities = [
        "meddra_map",
        "snomed_map",
        "medgen",
        "cui",
        "string",
        "ohdsi",
        "mondo",
        "umls_api",
    ]
    best_method = None
    for method_name in priorities:
        codes = normalized_method_codes[method_name]
        if not codes:
            continue
        best_method = method_name
        break

    if best_method is None:
        return set()

    preferred = set(normalized_method_codes[best_method])
    if len(preferred) <= 1:
        return preferred

    preferred = active_standard_preferred_codes(preferred, concept_metadata_by_code)
    if len(preferred) <= 1:
        return preferred

    string_overlap = preferred & normalized_method_codes["string"]
    if string_overlap:
        if len(string_overlap) == 1:
            return string_overlap
        preferred = string_overlap

    code_counts = {}
    for codes in (
        normalized_method_codes["meddra_map"],
        normalized_method_codes["snomed_map"],
        normalized_method_codes["medgen"],
        normalized_method_codes["ohdsi"],
        normalized_method_codes["mondo"],
        normalized_method_codes["umls_api"],
        normalized_method_codes["cui"],
        normalized_method_codes["string"],
    ):
        for code in codes:
            code_counts[code] = code_counts.get(code, 0) + 1

    best_count = max(code_counts.get(code, 0) for code in preferred)
    preferred = {code for code in preferred if code_counts.get(code, 0) == best_count}
    preferred = collapse_duplicate_preferred_codes(
        preferred,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )
    preferred = collapse_semantic_family_preferred_codes(
        preferred,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )
    if best_method == "umls_api":
        umls_fit_codes = keep_well_fit_umls_api_codes(term, preferred, lexical_forms_by_code)
        if umls_fit_codes:
            preferred = umls_fit_codes
        else:
            return set()
    return finalize_preferred_codes(
        term,
        preferred,
        lexical_forms_by_code,
        concept_metadata_by_code,
    )


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Report combined SNOMED matches using UMLS CUI synonymy, string matching, "
            "MedDRA->SNOMED map, SNOMED->MedDRA map, and OHDSI MedDRA/SNOMED mappings "
            "and hierarchy."
        )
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
        "--mrconso-cache",
        default=repo_path("outputs", "cache", "mrconso_cache.pkl.gz"),
        help="Path to cached MRCONSO index",
    )
    parser.add_argument(
        "--meddra-map",
        default=repo_path("data", "reference", "mappings", "MedDRA - SNOMED Map.csv"),
        help="Path to MedDRA -> SNOMED map CSV",
    )
    parser.add_argument(
        "--snomed-map",
        default=repo_path("data", "reference", "mappings", "SNOMED - MedDRA Map.csv"),
        help="Path to SNOMED -> MedDRA map CSV",
    )
    parser.add_argument(
        "--mrconso",
        default=default_mrconso_path(),
        help="Path to MRCONSO.RRF",
    )
    parser.add_argument(
        "--ohdsi-concept",
        default=repo_path("data", "reference", "ohdsi", "CONCEPT.csv"),
        help="Path to OHDSI CONCEPT.csv",
    )
    parser.add_argument(
        "--ohdsi-relationship",
        default=repo_path("data", "reference", "ohdsi", "CONCEPT_RELATIONSHIP.csv"),
        help="Path to OHDSI CONCEPT_RELATIONSHIP.csv",
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=1_000_000,
        help="Progress interval (rows)",
    )
    parser.add_argument(
        "--out",
        default=repo_path("outputs", "reports", "snomed_combined_coverage_report.txt"),
        help="Output report path",
    )
    parser.add_argument(
        "--codes-out",
        default=repo_path("outputs", "tables", "snomed_combined_codes.tsv"),
        help="Output TSV for term -> SNOMED codes by method",
    )
    parser.add_argument(
        "--mrconso-meddra-cache",
        default=repo_path("outputs", "cache", "mrconso_meddra_terms.pkl.gz"),
        help="Cache path for MRCONSO MedDRA term -> code index",
    )
    parser.add_argument(
        "--ohdsi-map-cache",
        default=repo_path("outputs", "cache", "ohdsi_meddra_snomed_map.pkl.gz"),
        help="Cache path for OHDSI MedDRA/SNOMED relationship index",
    )
    args = parser.parse_args()

    if not args.progress_every or args.progress_every < 0:
        args.progress_every = 0

    term_to_cuis, snomed_by_cui = load_cache(args.mrconso_cache)
    allowed_snomed_codes = load_allowed_snomed_codes(args.ohdsi_concept)
    concept_metadata_by_code = load_snomed_concept_metadata(args.ohdsi_concept)
    standard_replacement_by_code = load_snomed_standard_replacement_map(
        args.ohdsi_concept,
        args.ohdsi_relationship,
        concept_metadata_by_code,
    )
    snomed_by_cui = normalize_snomed_by_cui_entries(
        snomed_by_cui,
        allowed_snomed_codes,
        standard_replacement_by_code,
    )
    snomed_strings = load_snomed_terms_from_cache(snomed_by_cui)
    snomed_string_codes = build_snomed_string_codes(
        term_to_cuis,
        snomed_by_cui,
        allowed_snomed_codes,
    )
    mdr_to_snomed_meddra_map = load_mdr_to_snomed_from_meddra_map(args.meddra_map)
    mdr_to_snomed_snomed_map = load_mdr_to_snomed_from_snomed_map(args.snomed_map)
    mdr_to_snomed_ohdsi = load_mdr_to_snomed_from_ohdsi_cached(
        args.ohdsi_concept,
        args.ohdsi_relationship,
        args.ohdsi_map_cache,
    )
    lexical_forms_by_code = load_snomed_lexical_forms(
        args.ohdsi_concept,
        snomed_by_cui,
        allowed_snomed_codes,
    )
    term_to_mdr_codes = load_mrconso_mdr_codes_cached(
        args.mrconso,
        args.mrconso_meddra_cache,
        args.progress_every,
    )

    reac_terms = scan_terms(args.reac, "pt", args.progress_every)
    indi_terms = scan_terms(args.indi, "indi_pt", args.progress_every)

    reac_method_codes = build_term_method_codes(
        reac_terms,
        term_to_cuis,
        snomed_by_cui,
        snomed_string_codes,
        term_to_mdr_codes,
        mdr_to_snomed_meddra_map,
        mdr_to_snomed_snomed_map,
        mdr_to_snomed_ohdsi,
        allowed_snomed_codes,
    )
    indi_method_codes = build_term_method_codes(
        indi_terms,
        term_to_cuis,
        snomed_by_cui,
        snomed_string_codes,
        term_to_mdr_codes,
        mdr_to_snomed_meddra_map,
        mdr_to_snomed_snomed_map,
        mdr_to_snomed_ohdsi,
        allowed_snomed_codes,
    )
    reac_eval = evaluate_terms(reac_method_codes)
    indi_eval = evaluate_terms(indi_method_codes)

    reac_string_counts, reac_string_hist = snomed_code_histogram(
        reac_method_codes, "string", reac_eval["matched_string"]
    )
    reac_cui_counts, reac_cui_hist = snomed_code_histogram(
        reac_method_codes, "cui", reac_eval["matched_cui"]
    )
    reac_meddra_counts, reac_meddra_hist = snomed_code_histogram(
        reac_method_codes, "meddra_map", reac_eval["matched_meddra_map"]
    )
    reac_snomed_counts, reac_snomed_hist = snomed_code_histogram(
        reac_method_codes, "snomed_map", reac_eval["matched_snomed_map"]
    )
    reac_ohdsi_counts, reac_ohdsi_hist = snomed_code_histogram(
        reac_method_codes, "ohdsi", reac_eval["matched_ohdsi"]
    )
    reac_any_counts, reac_any_hist = snomed_code_histogram(
        reac_method_codes, "any", reac_eval["matched_any"]
    )

    indi_string_counts, indi_string_hist = snomed_code_histogram(
        indi_method_codes, "string", indi_eval["matched_string"]
    )
    indi_cui_counts, indi_cui_hist = snomed_code_histogram(
        indi_method_codes, "cui", indi_eval["matched_cui"]
    )
    indi_meddra_counts, indi_meddra_hist = snomed_code_histogram(
        indi_method_codes, "meddra_map", indi_eval["matched_meddra_map"]
    )
    indi_snomed_counts, indi_snomed_hist = snomed_code_histogram(
        indi_method_codes, "snomed_map", indi_eval["matched_snomed_map"]
    )
    indi_ohdsi_counts, indi_ohdsi_hist = snomed_code_histogram(
        indi_method_codes, "ohdsi", indi_eval["matched_ohdsi"]
    )
    indi_any_counts, indi_any_hist = snomed_code_histogram(
        indi_method_codes, "any", indi_eval["matched_any"]
    )

    report = [
        f"unique REAC pt: {len(reac_terms)}",
        f"REAC pt matched (any SNOMED method): {len(reac_eval['matched_any'])}",
        f"REAC pt matched by string (SNOMED terms): {len(reac_eval['matched_string'])}",
        f"REAC pt matched by CUI synonymy: {len(reac_eval['matched_cui'])}",
        f"REAC pt matched via MedDRA->SNOMED map: {len(reac_eval['matched_meddra_map'])}",
        f"REAC pt matched via SNOMED->MedDRA map: {len(reac_eval['matched_snomed_map'])}",
        f"REAC pt matched via OHDSI: {len(reac_eval['matched_ohdsi'])}",
        f"REAC pt unmatched: {len(reac_eval['unmatched'])}",
        "",
        "unmatched REAC pt:",
        *reac_eval["unmatched"],
        "",
        "REAC SNOMED code count distribution (string match only):",
        *[f"{count}: {reac_string_hist[count]}" for count in sorted(reac_string_hist)],
        "",
        "REAC SNOMED code count distribution (CUI synonymy):",
        *[f"{count}: {reac_cui_hist[count]}" for count in sorted(reac_cui_hist)],
        "",
        "REAC SNOMED code count distribution (MedDRA->SNOMED map):",
        *[f"{count}: {reac_meddra_hist[count]}" for count in sorted(reac_meddra_hist)],
        "",
        "REAC SNOMED code count distribution (SNOMED->MedDRA map):",
        *[f"{count}: {reac_snomed_hist[count]}" for count in sorted(reac_snomed_hist)],
        "",
        "REAC SNOMED code count distribution (OHDSI map):",
        *[f"{count}: {reac_ohdsi_hist[count]}" for count in sorted(reac_ohdsi_hist)],
        "",
        "REAC SNOMED code count distribution (matched any, union):",
        *[f"{count}: {reac_any_hist[count]}" for count in sorted(reac_any_hist)],
        "",
        "REAC matched term SNOMED code counts (string match only) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                reac_string_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "REAC matched term SNOMED code counts (CUI synonymy) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                reac_cui_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "REAC matched term SNOMED code counts (MedDRA->SNOMED map) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                reac_meddra_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "REAC matched term SNOMED code counts (SNOMED->MedDRA map) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                reac_snomed_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "REAC matched term SNOMED code counts (OHDSI map) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                reac_ohdsi_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "REAC matched term SNOMED code counts (matched any, union) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                reac_any_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "REAC matched SNOMED codes by method (term\\tstring\\tcui\\tmeddra_map\\tsnomed_map\\tohdsi\\tany):",
        *[
            "\t".join(
                [
                    term,
                    format_codes(reac_method_codes[term]["string"]),
                    format_codes(reac_method_codes[term]["cui"]),
                    format_codes(reac_method_codes[term]["meddra_map"]),
                    format_codes(reac_method_codes[term]["snomed_map"]),
                    format_codes(reac_method_codes[term]["ohdsi"]),
                    format_codes(reac_method_codes[term]["any"]),
                ]
            )
            for term in sorted(reac_eval["matched_any"], key=lambda item: item.lower())
        ],
        "",
        f"unique INDI pt: {len(indi_terms)}",
        f"INDI pt matched (any SNOMED method): {len(indi_eval['matched_any'])}",
        f"INDI pt matched by string (SNOMED terms): {len(indi_eval['matched_string'])}",
        f"INDI pt matched by CUI synonymy: {len(indi_eval['matched_cui'])}",
        f"INDI pt matched via MedDRA->SNOMED map: {len(indi_eval['matched_meddra_map'])}",
        f"INDI pt matched via SNOMED->MedDRA map: {len(indi_eval['matched_snomed_map'])}",
        f"INDI pt matched via OHDSI: {len(indi_eval['matched_ohdsi'])}",
        f"INDI pt unmatched: {len(indi_eval['unmatched'])}",
        "",
        "unmatched INDI pt:",
        *indi_eval["unmatched"],
        "",
        "INDI SNOMED code count distribution (string match only):",
        *[f"{count}: {indi_string_hist[count]}" for count in sorted(indi_string_hist)],
        "",
        "INDI SNOMED code count distribution (CUI synonymy):",
        *[f"{count}: {indi_cui_hist[count]}" for count in sorted(indi_cui_hist)],
        "",
        "INDI SNOMED code count distribution (MedDRA->SNOMED map):",
        *[f"{count}: {indi_meddra_hist[count]}" for count in sorted(indi_meddra_hist)],
        "",
        "INDI SNOMED code count distribution (SNOMED->MedDRA map):",
        *[f"{count}: {indi_snomed_hist[count]}" for count in sorted(indi_snomed_hist)],
        "",
        "INDI SNOMED code count distribution (OHDSI map):",
        *[f"{count}: {indi_ohdsi_hist[count]}" for count in sorted(indi_ohdsi_hist)],
        "",
        "INDI SNOMED code count distribution (matched any, union):",
        *[f"{count}: {indi_any_hist[count]}" for count in sorted(indi_any_hist)],
        "",
        "INDI matched term SNOMED code counts (string match only) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                indi_string_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "INDI matched term SNOMED code counts (CUI synonymy) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                indi_cui_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "INDI matched term SNOMED code counts (MedDRA->SNOMED map) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                indi_meddra_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "INDI matched term SNOMED code counts (SNOMED->MedDRA map) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                indi_snomed_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "INDI matched term SNOMED code counts (OHDSI map) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                indi_ohdsi_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "INDI matched term SNOMED code counts (matched any, union) (term\\tcount):",
        *[
            f"{term}\t{count}"
            for term, count in sorted(
                indi_any_counts.items(), key=lambda item: (-item[1], item[0].lower())
            )
        ],
        "",
        "INDI matched SNOMED codes by method (term\\tstring\\tcui\\tmeddra_map\\tsnomed_map\\tohdsi\\tany):",
        *[
            "\t".join(
                [
                    term,
                    format_codes(indi_method_codes[term]["string"]),
                    format_codes(indi_method_codes[term]["cui"]),
                    format_codes(indi_method_codes[term]["meddra_map"]),
                    format_codes(indi_method_codes[term]["snomed_map"]),
                    format_codes(indi_method_codes[term]["ohdsi"]),
                    format_codes(indi_method_codes[term]["any"]),
                ]
            )
            for term in sorted(indi_eval["matched_any"], key=lambda item: item.lower())
        ],
    ]

    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(report) + "\n")
    print("\n".join(report))

    existing_fieldnames, extra_by_key = load_existing_extra_columns(args.codes_out)
    output_fieldnames = build_output_fieldnames(existing_fieldnames)

    with open(args.codes_out, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=output_fieldnames, delimiter="\t")
        writer.writeheader()
        for term in sorted(reac_terms, key=lambda item: item.lower()):
            codes = reac_method_codes[term]
            row = {
                "type": "REAC",
                "term": term,
                "meddra_codes": format_codes(term_to_mdr_codes.get(norm_text(term), set())),
                "string_codes": format_codes(codes["string"]),
                "cui_codes": format_codes(codes["cui"]),
                "meddra_map_codes": format_codes(codes["meddra_map"]),
                "snomed_map_codes": format_codes(codes["snomed_map"]),
                "ohdsi_codes": format_codes(codes["ohdsi"]),
                "preferred_mapping_codes": format_codes(
                    preferred_mapping_codes(
                        term,
                        codes,
                        lexical_forms_by_code,
                        concept_metadata_by_code,
                    )
                ),
                "any_codes": format_codes(codes["any"]),
            }
            row.update(extra_by_key.get(("REAC", term), {}))
            writer.writerow(row)
        for term in sorted(indi_terms, key=lambda item: item.lower()):
            codes = indi_method_codes[term]
            row = {
                "type": "INDI",
                "term": term,
                "meddra_codes": format_codes(term_to_mdr_codes.get(norm_text(term), set())),
                "string_codes": format_codes(codes["string"]),
                "cui_codes": format_codes(codes["cui"]),
                "meddra_map_codes": format_codes(codes["meddra_map"]),
                "snomed_map_codes": format_codes(codes["snomed_map"]),
                "ohdsi_codes": format_codes(codes["ohdsi"]),
                "preferred_mapping_codes": format_codes(
                    preferred_mapping_codes(
                        term,
                        codes,
                        lexical_forms_by_code,
                        concept_metadata_by_code,
                    )
                ),
                "any_codes": format_codes(codes["any"]),
            }
            row.update(extra_by_key.get(("INDI", term), {}))
            writer.writerow(row)


if __name__ == "__main__":
    main()
