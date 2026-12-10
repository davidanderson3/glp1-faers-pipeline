#!/usr/bin/env python3
import argparse
import csv
import gzip
import hashlib
import math
import os
import pickle
import re
import sys
from collections import Counter, defaultdict
from difflib import SequenceMatcher
from pathlib import Path

from _light_stemming import light_stem_token

from _cache_utils import load_or_build_gzip_pickle
from _paths import default_mrrel_path, default_snomed_snapshot_root, repo_path


STOP_TOKENS = {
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
    "after",
    "before",
    "finding",
    "disorder",
    "procedure",
    "situation",
    "event",
    "disease",
    "structure",
    "entire",
    "part",
    "nos",
    "using",
    "guidance",
}

WEAK_TOKENS = {
    "abdominal",
    "site",
}

STRICT_TOKENS = {
    "left",
    "right",
    "upper",
    "lower",
    "anterior",
    "posterior",
    "acute",
    "chronic",
    "benign",
    "malignant",
    "increased",
    "decreased",
    "positive",
    "negative",
    "with",
    "without",
    "primary",
    "secondary",
    "congenital",
    "acquired",
    "complete",
    "partial",
    "overdose",
    "underdose",
}

ROMAN_TOKENS = {"i", "v", "x"}
ALLOWED_DOMAINS = {"Condition", "Observation", "Procedure", "Measurement"}
MDR_PARENT_CODE_COLUMN = "mdr_parent_snomed_code"
MDR_PARENT_STRING_COLUMN = "mdr_parent_snomed_string"
MDR_PARENT_CONFIDENCE_COLUMN = "mdr_parent_snomed_confidence"
MDR_PARENT_REASON_COLUMN = "mdr_parent_snomed_reason"
MDR_PARENT_PARENT_CODE_COLUMN = "mdr_parent_meddra_code"
MDR_PARENT_PARENT_TERM_COLUMN = "mdr_parent_meddra_term"
MDR_PARENT_PARENT_TTY_COLUMN = "mdr_parent_meddra_tty"
MDR_PARENT_REASON = "MDR_PARENT_FALLBACK"
MDR_PARENT_REASON_CUI = "MDR_PARENT_FALLBACK_CUI_MATCH"
MDR_PARENT_REASON_STRING = "MDR_PARENT_FALLBACK_STRING_MATCH"
MDR_PARENT_REASON_CUI_AND_STRING = "MDR_PARENT_FALLBACK_CUI_AND_STRING_MATCH"
SNOMED_BROADER_REASON = "SNOMED_BROADER_FALLBACK"
SNOMED_BROADER_CODE_COLUMN = "snomed_broader_codes"
SNOMED_BROADER_STRING_COLUMN = "snomed_broader_strings"
SNOMED_BROADER_CONFIDENCE_COLUMN = "snomed_broader_confidence"
SNOMED_BROADER_REASON_COLUMN = "snomed_broader_reason"
SNOMED_BROADER_CHILD_CODE_COLUMN = "snomed_broader_child_codes"
SNOMED_BROADER_CHILD_STRING_COLUMN = "snomed_broader_child_strings"
MDR_TTY_RANK = {
    "PT": 0,
    "LLT": 1,
    "HT": 2,
    "HG": 3,
    "OS": 4,
    "OL": 5,
}
SNOMED_IS_A_TYPE_ID = "116680003"
MDR_PARENT_LEVEL_PENALTY = {
    "PT": 0.0,
    "LLT": 0.02,
    "HT": 0.05,
    "HG": 0.09,
    "OS": 0.12,
    "OL": 0.12,
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Emit MedDRA-parent SNOMED fallback suggestions for rows without preferred mappings."
    )
    parser.add_argument(
        "--in",
        dest="in_path",
        default=repo_path("outputs", "tables", "snomed_combined_codes.tsv"),
        help="Input TSV path",
    )
    parser.add_argument(
        "--out",
        dest="out_path",
        default=repo_path("outputs", "tables", "snomed_combined_codes.tsv"),
        help="Output TSV path",
    )
    parser.add_argument(
        "--snapshot-root",
        default=default_snomed_snapshot_root(),
        help="SNOMED CT RF2 Snapshot root directory",
    )
    parser.add_argument(
        "--mrconso",
        default="",
        help="Optional MRCONSO.RRF path for extra SNOMED synonyms by code",
    )
    parser.add_argument(
        "--mrrel",
        default=default_mrrel_path(),
        help="Optional MRREL.RRF path for MedDRA parent fallback on unmapped rows",
    )
    parser.add_argument(
        "--concept",
        default=repo_path("data", "reference", "ohdsi", "CONCEPT.csv"),
        help="OHDSI CONCEPT.csv path",
    )
    parser.add_argument(
        "--concept-synonym",
        default=repo_path("data", "reference", "ohdsi", "CONCEPT_SYNONYM.csv"),
        help="OHDSI CONCEPT_SYNONYM.csv path",
    )
    parser.add_argument(
        "--offset-unmapped",
        type=int,
        default=0,
        help="Skip this many unmapped rows before suggesting",
    )
    parser.add_argument(
        "--limit-unmapped",
        type=int,
        default=500,
        help="Maximum unmapped rows to process in this batch; 0 means no limit",
    )
    parser.add_argument(
        "--mdr-parent-min-score",
        type=float,
        default=0.75,
        help="Minimum score required to retain a MedDRA-parent fallback suggestion",
    )
    parser.add_argument(
        "--candidate-cache",
        default=repo_path("outputs", "cache", "snomed_suggestion_candidates.pkl.gz"),
        help="Cache path for SNOMED candidate index",
    )
    parser.add_argument(
        "--mdr-parent-cache-dir",
        default=repo_path("outputs", "cache"),
        help="Directory for cached MedDRA parent indexes",
    )
    return parser.parse_args()


def normalize_text(text):
    text = (text or "").lower().strip()
    replacements = {
        "haemorrhage": "hemorrhage",
        "haemorrhagic": "hemorrhagic",
        "haematoma": "hematoma",
        "haemoglobin": "hemoglobin",
        "haemolysis": "hemolysis",
        "oedema": "edema",
        "tumour": "tumor",
        "foetal": "fetal",
        "paediatric": "pediatric",
        "behaviour": "behavior",
        "colour": "color",
        "17-hydroxy": "17 hydroxy",
        "'": "",
    }
    for source, target in replacements.items():
        text = text.replace(source, target)
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return " ".join(text.split())


def stem_token(token):
    if token in ROMAN_TOKENS or token.isdigit():
        return token
    return light_stem_token(token)


def tokenize(text):
    tokens = []
    for token in normalize_text(text).split():
        if token in STOP_TOKENS:
            continue
        if len(token) == 1 and token not in ROMAN_TOKENS and not token.isdigit():
            continue
        tokens.append(stem_token(token))
    return tokens


def configure_csv_limits():
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            return
        except OverflowError:
            limit //= 10


def strip_semantic_tag(term):
    if term.endswith(")") and " (" in term:
        return term.rsplit(" (", 1)[0]
    return term


def rf2_search_roots(snapshot_root):
    if not snapshot_root:
        return []
    base_path = Path(snapshot_root).expanduser()
    candidates = []
    seen = set()

    def add(path):
        normalized = Path(path).expanduser()
        if normalized in seen or not normalized.exists():
            return
        seen.add(normalized)
        candidates.append(normalized)

    add(base_path)
    if base_path.name in {"Snapshot", "Full"}:
        add(base_path.parent)
        add(base_path.parent / "Snapshot")
        add(base_path.parent / "Full")
    else:
        add(base_path / "Snapshot")
        add(base_path / "Full")
    return candidates


def rf2_release_rank(name):
    lowered = name.lower()
    if "_snapshot" in lowered:
        return 0
    if "_full" in lowered:
        return 1
    return 2


def discover_rf2_file(directory, prefixes, contains=(), skip_prefixes=()):
    if not os.path.isdir(directory):
        return ""

    matches = []
    for name in os.listdir(directory):
        if not name.endswith(".txt"):
            continue
        if prefixes and not any(name.startswith(prefix) for prefix in prefixes):
            continue
        if skip_prefixes and any(name.startswith(prefix) for prefix in skip_prefixes):
            continue
        lowered = name.lower()
        if contains and not all(token.lower() in lowered for token in contains):
            continue
        matches.append(name)
    if not matches:
        return ""
    matches.sort(key=lambda name: (rf2_release_rank(name), name))
    return os.path.join(directory, matches[0])


def discover_rf2_files(snapshot_root):
    description_path = ""
    concept_path = ""
    language_path = ""
    searched_roots = rf2_search_roots(snapshot_root)

    for root in searched_roots:
        terminology_dir = root / "Terminology"
        description_path = description_path or discover_rf2_file(
            terminology_dir,
            prefixes=("sct2_Description_",),
        )
        concept_path = concept_path or discover_rf2_file(
            terminology_dir,
            prefixes=("sct2_Concept_",),
        )
        if description_path and concept_path:
            break

    for root in searched_roots:
        language_dir = root / "Refset" / "Language"
        language_path = discover_rf2_file(
            language_dir,
            prefixes=(),
            contains=("language",),
        )
        if language_path:
            break

    if not description_path or not concept_path:
        searched = ", ".join(str(path) for path in searched_roots) or str(snapshot_root)
        raise SystemExit(f"Could not find RF2 Description/Concept files under: {searched}")
    return description_path, concept_path, language_path


def discover_rf2_relationship_file(snapshot_root):
    relationship_path = ""
    searched_roots = rf2_search_roots(snapshot_root)

    for root in searched_roots:
        terminology_dir = root / "Terminology"
        relationship_path = discover_rf2_file(
            terminology_dir,
            prefixes=("sct2_Relationship_",),
            skip_prefixes=("sct2_sRefset_OWLExpression",),
        )
        if relationship_path:
            break
        relationship_path = discover_rf2_file(
            terminology_dir,
            prefixes=("sct2_StatedRelationship_",),
        )
        if relationship_path:
            break

    if not relationship_path:
        searched = ", ".join(str(path) for path in searched_roots) or str(snapshot_root)
        raise SystemExit(f"Could not find RF2 Relationship file under: {searched}")
    return relationship_path


def load_rf2_candidates(snapshot_root, mrconso_path=""):
    configure_csv_limits()
    description_path, concept_path, language_path = discover_rf2_files(snapshot_root)
    concepts = {}
    token_df = Counter()
    preferred_description_ids = set()

    with open(concept_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["active"] != "1":
                continue
            concept_id = row["id"]
            concepts[concept_id] = {
                "code": concept_id,
                "name": "",
                "names": [],
                "preferred_name": "",
                "synonyms": set(),
            }

    if language_path:
        with open(language_path, "r", encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                if row["active"] != "1":
                    continue
                if row["acceptabilityId"] != "900000000000548007":
                    continue
                preferred_description_ids.add(row["referencedComponentId"])

    with open(description_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["active"] != "1":
                continue
            concept_id = row["conceptId"]
            concept = concepts.get(concept_id)
            if concept is None:
                continue

            term = row["term"]
            type_id = row["typeId"]
            desc_id = row["id"]

            if type_id == "900000000000003001":
                if not concept["name"]:
                    concept["name"] = strip_semantic_tag(term)
            else:
                concept["synonyms"].add(term)
                if desc_id in preferred_description_ids and not concept["preferred_name"]:
                    concept["preferred_name"] = term

    for concept in concepts.values():
        preferred_name = concept["preferred_name"] or concept["name"]
        if preferred_name:
            concept["names"].append(preferred_name)
        if concept["name"] and concept["name"] != preferred_name:
            concept["names"].append(concept["name"])
        for synonym in sorted(concept["synonyms"]):
            if synonym not in concept["names"]:
                concept["names"].append(synonym)
        concept["name"] = preferred_name or concept["name"]

    if mrconso_path:
        with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
            reader = csv.reader(f, delimiter="|")
            for row in reader:
                if len(row) < 17:
                    continue
                if row[1] != "ENG":
                    continue
                if row[11] not in {"SNOMEDCT_US", "SNOMEDCT"}:
                    continue
                if row[16] and row[16] != "N":
                    continue
                code = row[13]
                term = row[14]
                concept = concepts.get(code)
                if concept is None or not term:
                    continue
                if term not in concept["names"]:
                    concept["names"].append(term)

    by_token = defaultdict(set)
    for concept_id, concept in concepts.items():
        deduped = []
        seen_names = set()
        for name in concept["names"]:
            if not name or name in seen_names:
                continue
            seen_names.add(name)
            deduped.append(name)
            for token in set(tokenize(name)):
                token_df[token] += 1
        concept["names"] = deduped[:12]

    concept_count = len(concepts)
    idf = {
        token: math.log((concept_count + 1) / (df + 1)) + 1.0
        for token, df in token_df.items()
    }
    for concept_id, concept in concepts.items():
        token_union = set()
        for name in concept["names"]:
            token_union.update(tokenize(name))
        concept["token_union"] = token_union
        for token in token_union:
            by_token[token].add(concept_id)
    return concepts, idf, by_token


def load_ohdsi_candidates(concept_path, synonym_path):
    configure_csv_limits()
    concepts = {}
    token_df = Counter()

    with open(concept_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["vocabulary_id"] != "SNOMED":
                continue
            if row["standard_concept"] != "S":
                continue
            if row["invalid_reason"]:
                continue
            if row["domain_id"] not in ALLOWED_DOMAINS:
                continue
            concept_id = row["concept_id"]
            name = row["concept_name"]
            concepts[concept_id] = {
                "code": row["concept_code"],
                "name": name,
                "names": [name],
            }
            for token in set(tokenize(name)):
                token_df[token] += 1

    with open(synonym_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            concept_id = row["concept_id"]
            if concept_id not in concepts:
                continue
            if row["language_concept_id"] != "4180186":
                continue
            name = row["concept_synonym_name"]
            concepts[concept_id]["names"].append(name)
            for token in set(tokenize(name)):
                token_df[token] += 1

    concept_count = len(concepts)
    idf = {
        token: math.log((concept_count + 1) / (df + 1)) + 1.0
        for token, df in token_df.items()
    }
    by_token = defaultdict(set)
    for concept_id, concept in concepts.items():
        token_union = set()
        for name in concept["names"][:8]:
            token_union.update(tokenize(name))
        concept["token_union"] = token_union
        for token in token_union:
            by_token[token].add(concept_id)
    return concepts, idf, by_token


def load_snomed_candidates(snapshot_root, concept_path, synonym_path, mrconso_path=""):
    if not snapshot_root:
        raise SystemExit("SNOMED RF2 Snapshot root is required; no OHDSI fallback is allowed.")
    return load_rf2_candidates(snapshot_root, mrconso_path)


def candidate_cache_dependencies(snapshot_root, concept_path, synonym_path, mrconso_path):
    if not snapshot_root:
        raise SystemExit("SNOMED RF2 Snapshot root is required; no OHDSI fallback is allowed.")
    description_path, rf2_concept_path, language_path = discover_rf2_files(snapshot_root)
    relationship_path = discover_rf2_relationship_file(snapshot_root)
    deps = [
        description_path,
        rf2_concept_path,
        relationship_path,
        Path(__file__).resolve(),
        repo_path("scripts", "_light_stemming.py"),
    ]
    if language_path:
        deps.append(language_path)
    if mrconso_path:
        deps.append(mrconso_path)
    return deps


def load_snomed_candidates_cached(
    snapshot_root,
    concept_path,
    synonym_path,
    mrconso_path,
    cache_path,
):
    try:
        dependencies = candidate_cache_dependencies(
            snapshot_root, concept_path, synonym_path, mrconso_path
        )
    except (FileNotFoundError, SystemExit):
        if not os.path.exists(cache_path):
            raise
        with gzip.open(cache_path, "rb") as f:
            payload = pickle.load(f)
    else:
        payload = load_or_build_gzip_pickle(
            cache_path,
            dependencies,
            lambda: {
                "candidates": load_snomed_candidates(
                    snapshot_root, concept_path, synonym_path, mrconso_path
                )
            },
        )
    candidates = payload.get("candidates")
    if not candidates:
        raise SystemExit("Cached SNOMED candidate index is empty.")
    return candidates


def build_concepts_by_code(concepts):
    return {concept["code"]: concept for concept in concepts.values() if concept.get("code")}


def parse_code_list(value):
    if not value:
        return []
    return [part for part in re.split(r"[^0-9A-Za-z]+", value) if part]


def load_meddra_parent_index(mrconso_path, mrrel_path, target_codes, concepts_by_code):
    if not mrconso_path or not mrrel_path:
        return {}
    if not os.path.exists(mrconso_path) or not os.path.exists(mrrel_path):
        return {}
    configure_csv_limits()
    target_codes = {code for code in target_codes if code}
    if not target_codes:
        return {}

    mdr_cuis_by_code = defaultdict(set)
    mdr_best_by_cui = {}
    snomed_codes_by_cui = defaultdict(set)

    with open(mrconso_path, "r", encoding="latin-1", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="|")
        for row in reader:
            if len(row) < 15:
                continue
            cui = row[0]
            lang = row[1]
            sab = row[11]
            tty = row[12]
            code = row[13]
            term = row[14]
            if sab == "MDR" and lang == "ENG" and code:
                if code in target_codes:
                    mdr_cuis_by_code[code].add(cui)
                if tty in MDR_TTY_RANK and term:
                    current = mdr_best_by_cui.get(cui)
                    rank = MDR_TTY_RANK[tty]
                    if current is None or rank < current["rank"]:
                        mdr_best_by_cui[cui] = {
                            "rank": rank,
                            "code": code,
                            "term": term,
                            "tty": tty,
                        }
            elif sab in {"SNOMEDCT_US", "SNOMEDCT"} and lang == "ENG" and tty in {"FN", "PT"}:
                if code and code in concepts_by_code:
                    snomed_codes_by_cui[cui].add(code)

    target_cuis = set()
    for cuis in mdr_cuis_by_code.values():
        target_cuis.update(cuis)
    if not target_cuis:
        return {}

    parents_by_child_cui = defaultdict(set)
    with open(mrrel_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.reader(f, delimiter="|")
        for row in reader:
            if len(row) < 11:
                continue
            child_cui = row[0]
            rel = row[3]
            parent_cui = row[4]
            sab = row[10]
            if sab != "MDR" or rel != "PAR":
                continue
            if child_cui not in target_cuis or not parent_cui:
                continue
            parents_by_child_cui[child_cui].add(parent_cui)

    parent_index = defaultdict(list)
    for child_code, child_cuis in mdr_cuis_by_code.items():
        seen = set()
        for child_cui in child_cuis:
            for parent_cui in parents_by_child_cui.get(child_cui, ()):
                parent = mdr_best_by_cui.get(parent_cui)
                if parent is None:
                    continue
                snomed_codes = sorted(snomed_codes_by_cui.get(parent_cui, ()))
                if not snomed_codes:
                    continue
                key = (parent["code"], parent["term"], parent["tty"], tuple(snomed_codes))
                if key in seen:
                    continue
                seen.add(key)
                parent_index[child_code].append(
                    {
                        "parent_code": parent["code"],
                        "parent_term": parent["term"],
                        "parent_tty": parent["tty"],
                        "snomed_codes": snomed_codes,
                    }
                )
        parent_index[child_code].sort(
            key=lambda entry: (
                MDR_TTY_RANK.get(entry["parent_tty"], 99),
                entry["parent_term"],
                entry["parent_code"],
            )
        )
    return parent_index


def load_meddra_parent_index_cached(
    mrconso_path,
    mrrel_path,
    target_codes,
    concepts_by_code,
    cache_dir,
    dependency_paths,
):
    if not mrconso_path or not mrrel_path:
        return {}
    if not os.path.exists(mrconso_path) or not os.path.exists(mrrel_path):
        return {}
    target_codes = sorted({code for code in target_codes if code})
    if not target_codes:
        return {}

    digest = hashlib.sha256("\n".join(target_codes).encode("utf-8")).hexdigest()[:16]
    cache_path = os.path.join(cache_dir, f"meddra_parent_index_{digest}.pkl.gz")
    payload = load_or_build_gzip_pickle(
        cache_path,
        [mrconso_path, mrrel_path, *dependency_paths],
        lambda: {
            "parent_index": load_meddra_parent_index(
                mrconso_path,
                mrrel_path,
                target_codes,
                concepts_by_code,
            )
        },
    )
    return payload.get("parent_index", {})


def load_snomed_parent_index(snapshot_root, target_codes, concepts_by_code):
    target_codes = {code for code in target_codes if code and code in concepts_by_code}
    if not target_codes:
        return {}

    relationship_path = discover_rf2_relationship_file(snapshot_root)
    parent_index = defaultdict(list)
    seen = defaultdict(set)
    with open(relationship_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row.get("active") != "1":
                continue
            if row.get("typeId") != SNOMED_IS_A_TYPE_ID:
                continue
            child_code = (row.get("sourceId") or "").strip()
            parent_code = (row.get("destinationId") or "").strip()
            if child_code not in target_codes or not parent_code or parent_code not in concepts_by_code:
                continue
            if parent_code in seen[child_code]:
                continue
            seen[child_code].add(parent_code)
            parent_index[child_code].append(parent_code)

    for child_code in parent_index:
        parent_index[child_code].sort(
            key=lambda code: (
                strip_semantic_tag(concepts_by_code.get(code, {}).get("name", "")).lower(),
                code,
            )
        )
    return parent_index


def load_snomed_parent_index_cached(
    snapshot_root,
    target_codes,
    concepts_by_code,
    cache_dir,
    dependency_paths,
):
    target_codes = sorted({code for code in target_codes if code})
    if not target_codes:
        return {}

    digest = hashlib.sha256("\n".join(target_codes).encode("utf-8")).hexdigest()[:16]
    cache_path = os.path.join(cache_dir, f"snomed_parent_index_{digest}.pkl.gz")
    try:
        payload = load_or_build_gzip_pickle(
            cache_path,
            dependency_paths,
            lambda: {
                "parent_index": load_snomed_parent_index(
                    snapshot_root,
                    target_codes,
                    concepts_by_code,
                )
            },
        )
    except (FileNotFoundError, SystemExit):
        if not os.path.exists(cache_path):
            return {}
        with gzip.open(cache_path, "rb") as f:
            payload = pickle.load(f)
    return payload.get("parent_index", {})


def score_candidate(
    term,
    candidate_name,
    term_tokens,
    strong_tokens,
    anchor_tokens,
    idf,
    mode,
    require_strict,
):
    candidate_tokens = set(tokenize(candidate_name))
    strict = {
        token
        for token in strong_tokens
        if token in STRICT_TOKENS or token in ROMAN_TOKENS or token.isdigit()
    }
    strict_missing = len(strict - candidate_tokens)
    if require_strict and strict_missing:
        return None

    missing_strong = len(strong_tokens - candidate_tokens)
    extra_strong = len({token for token in candidate_tokens if token not in WEAK_TOKENS} - strong_tokens)
    if mode == "conservative" and (missing_strong > 0 or extra_strong > 0):
        return None

    common_tokens = term_tokens & candidate_tokens
    term_weight = sum(idf.get(token, 1.0) for token in term_tokens) or 1.0
    candidate_weight = sum(idf.get(token, 1.0) for token in candidate_tokens) or 1.0
    common_weight = sum(idf.get(token, 1.0) for token in common_tokens)
    recall = common_weight / term_weight
    precision = common_weight / candidate_weight
    if not recall or not precision:
        return None

    f1 = (2 * recall * precision) / (recall + precision)
    anchor_ratio = (
        sum(1 for token in anchor_tokens if token in candidate_tokens) / max(len(anchor_tokens), 1)
    )
    seq_ratio = SequenceMatcher(
        None,
        normalize_text(" ".join(sorted(term_tokens))),
        normalize_text(" ".join(sorted(candidate_tokens))),
    ).ratio()
    text_ratio = SequenceMatcher(
        None,
        normalize_text(" ".join(term_tokens)),
        normalize_text(candidate_name),
    ).ratio()
    score = 0.55 * f1 + 0.2 * anchor_ratio + 0.15 * seq_ratio + 0.1 * text_ratio
    if mode == "best_effort":
        score -= 0.08 * missing_strong
        score -= 0.04 * extra_strong
        score -= 0.15 * strict_missing
    return {
        "score": score,
        "strict_missing": strict_missing,
        "missing_strong": missing_strong,
        "extra_strong": extra_strong,
    }


def confidence_level(score_data):
    if score_data["strict_missing"] > 0:
        return "low"
    if score_data["missing_strong"] > 0 or score_data["extra_strong"] > 1:
        return "low"
    if score_data["score"] >= 0.85:
        return "high"
    if score_data["score"] >= 0.65:
        return "medium"
    return "low"


def reason_code(score_data):
    confidence = confidence_level(score_data)
    if confidence == "high":
        return ""
    if score_data["strict_missing"] > 0:
        return "STRICT_QUALIFIER_MISMATCH"
    if score_data["missing_strong"] > 0 and score_data["extra_strong"] > 0:
        return "PARTIAL_TERM_OVERLAP"
    if score_data["missing_strong"] > 0:
        return "KEY_TERM_MISSING_IN_MATCH"
    if score_data["extra_strong"] > 0:
        return "MATCH_ADDS_EXTRA_CONTEXT"
    return "WEAK_LEXICAL_MATCH"


def score_broader_candidate(
    term,
    parent_term,
    parent_tty,
    candidate_name,
    term_tokens,
    strong_tokens,
    anchor_tokens,
    idf,
):
    parent_tokens = set(tokenize(parent_term))
    candidate_tokens = set(tokenize(candidate_name))
    combined_tokens = parent_tokens | candidate_tokens
    if not combined_tokens:
        return None

    strict = {
        token
        for token in strong_tokens
        if token in STRICT_TOKENS or token in ROMAN_TOKENS or token.isdigit()
    }
    strict_missing = len(strict - combined_tokens)
    if strict_missing:
        return None

    retained_strong = strong_tokens & combined_tokens
    if not retained_strong:
        return None

    anchor_hits = sum(1 for token in anchor_tokens if token in combined_tokens)
    if anchor_tokens and anchor_hits == 0:
        return None

    term_weight = sum(idf.get(token, 1.0) for token in strong_tokens) or 1.0
    retained_weight = sum(idf.get(token, 1.0) for token in retained_strong)
    retained_ratio = retained_weight / term_weight
    if retained_ratio < 0.45:
        return None

    extra_tokens = {
        token
        for token in combined_tokens
        if token not in strong_tokens and token not in WEAK_TOKENS
    }
    anchor_ratio = anchor_hits / max(len(anchor_tokens), 1)
    parent_seq = SequenceMatcher(
        None,
        normalize_text(" ".join(term_tokens)),
        normalize_text(parent_term),
    ).ratio()
    candidate_seq = SequenceMatcher(
        None,
        normalize_text(" ".join(term_tokens)),
        normalize_text(candidate_name),
    ).ratio()
    score = (
        0.55 * retained_ratio
        + 0.2 * anchor_ratio
        + 0.15 * parent_seq
        + 0.1 * candidate_seq
        - 0.03 * len(extra_tokens)
        - MDR_PARENT_LEVEL_PENALTY.get(parent_tty, 0.12)
    )
    return {
        "score": score,
        "strict_missing": strict_missing,
        "missing_strong": len(strong_tokens - retained_strong),
        "extra_strong": len(extra_tokens),
    }


def suggest_for_term(term, concepts, idf, by_token, mode):
    candidates = collect_term_candidates(term, concepts, idf, by_token, mode)
    if not candidates:
        return None
    best = candidates[0]
    return {
        "score": best["lexical_score"],
        "code": best["code"],
        "name": best["name"],
        "confidence": best["confidence"],
        "reason": best["reason"],
    }


def collect_term_candidates(term, concepts, idf, by_token, mode, limit=600):
    term_tokens = set(tokenize(term))
    if not term_tokens:
        return []
    strong_tokens = {token for token in term_tokens if token not in WEAK_TOKENS}
    if not strong_tokens:
        strong_tokens = set(term_tokens)
    anchor_tokens = sorted(
        strong_tokens,
        key=lambda token: (idf.get(token, 0.0), token),
        reverse=True,
    )[:2]

    candidate_counts = Counter()
    for token in term_tokens:
        weight = 3 if token in anchor_tokens else 1
        for concept_id in by_token.get(token, ()):
            candidate_counts[concept_id] += weight

    if not candidate_counts:
        return []

    def collect(require_strict):
        matches = []
        for concept_id, _count in candidate_counts.most_common(limit):
            concept = concepts[concept_id]
            best_for_concept = None
            for candidate_name in concept["names"][:8]:
                score_data = score_candidate(
                    term,
                    candidate_name,
                    term_tokens,
                    strong_tokens,
                    anchor_tokens,
                    idf,
                    mode,
                    require_strict=require_strict,
                )
                if score_data is None:
                    continue
                candidate = {
                    "lexical_score": score_data["score"],
                    "score": score_data["score"],
                    "code": concept["code"],
                    "name": candidate_name,
                    "confidence": confidence_level(score_data),
                    "reason": reason_code(score_data),
                }
                if best_for_concept is None or candidate["lexical_score"] > best_for_concept["lexical_score"]:
                    best_for_concept = candidate
            if best_for_concept is not None:
                matches.append(best_for_concept)
        matches.sort(
            key=lambda item: (-item["lexical_score"], item["name"], item["code"])
        )
        return matches

    candidates = collect(require_strict=True)
    if not candidates and mode == "best_effort":
        candidates = collect(require_strict=False)
    return candidates


def hierarchy_confidence(score):
    if score >= 0.75:
        return "medium"
    return "low"


def broader_confidence(score):
    if score >= 0.82:
        return "medium"
    return "low"


def permissive_parent_reason(matches_cui, matches_string):
    if matches_cui and matches_string:
        return MDR_PARENT_REASON_CUI_AND_STRING
    if matches_string:
        return MDR_PARENT_REASON_STRING
    return MDR_PARENT_REASON_CUI


def parent_string_match(parent_term, candidate_name):
    return normalize_text(parent_term) == normalize_text(strip_semantic_tag(candidate_name))


def suggest_from_meddra_parents(
    term,
    meddra_codes,
    parent_index,
    concepts_by_code,
    idf,
    row_cui_codes=None,
    row_string_codes=None,
):
    term_tokens = set(tokenize(term))
    if not term_tokens:
        return None
    strong_tokens = {token for token in term_tokens if token not in WEAK_TOKENS}
    if not strong_tokens:
        strong_tokens = set(term_tokens)
    row_cui_codes = set(row_cui_codes or ())
    row_string_codes = set(row_string_codes or ())
    anchor_tokens = sorted(
        strong_tokens,
        key=lambda token: (idf.get(token, 0.0), token),
        reverse=True,
    )[:2]

    best = None
    best_permissive = None
    seen_codes = set()
    for meddra_code in meddra_codes:
        for parent in parent_index.get(meddra_code, ()):
            for snomed_code in parent["snomed_codes"]:
                if (parent["parent_code"], snomed_code) in seen_codes:
                    continue
                seen_codes.add((parent["parent_code"], snomed_code))
                concept = concepts_by_code.get(snomed_code)
                if concept is None:
                    continue
                for candidate_name in concept["names"][:8]:
                    score_data = score_broader_candidate(
                        term,
                        parent["parent_term"],
                        parent["parent_tty"],
                        candidate_name,
                        term_tokens,
                        strong_tokens,
                        anchor_tokens,
                        idf,
                    )
                    matches_cui = True
                    matches_string = (
                        parent_string_match(parent["parent_term"], candidate_name)
                        or snomed_code in row_string_codes
                    )

                    if score_data is not None:
                        if best is None or score_data["score"] > best["score"]:
                            best = {
                                "score": score_data["score"],
                                "code": snomed_code,
                                "name": candidate_name,
                                "confidence": hierarchy_confidence(score_data["score"]),
                                "reason": MDR_PARENT_REASON,
                                "source": "mdr_parent",
                                "parent_code": parent["parent_code"],
                                "parent_term": parent["parent_term"],
                                "parent_tty": parent["parent_tty"],
                            }

                    if matches_cui or matches_string:
                        match_strength = 2 if (matches_cui and matches_string) else (1 if matches_string else 0)
                        tie_score = score_data["score"] if score_data is not None else -1.0
                        rank = (
                            match_strength,
                            -MDR_TTY_RANK.get(parent["parent_tty"], 99),
                            tie_score,
                        )
                        if best_permissive is None or rank > best_permissive["_rank"]:
                            best_permissive = {
                                "score": score_data["score"] if score_data is not None else 0.0,
                                "code": snomed_code,
                                "name": candidate_name,
                                "confidence": "medium" if matches_string else "low",
                                "reason": permissive_parent_reason(matches_cui, matches_string),
                                "source": "mdr_parent",
                                "parent_code": parent["parent_code"],
                                "parent_term": parent["parent_term"],
                                "parent_tty": parent["parent_tty"],
                                "_rank": rank,
                            }

    if best_permissive is not None:
        best_permissive.pop("_rank", None)
        return best_permissive
    return best


def suggest_from_snomed_broader(
    term,
    candidate_matches,
    snomed_parent_index,
    concepts_by_code,
    idf,
):
    term_tokens = set(tokenize(term))
    if not term_tokens:
        return None
    strong_tokens = {token for token in term_tokens if token not in WEAK_TOKENS}
    if not strong_tokens:
        strong_tokens = set(term_tokens)
    anchor_tokens = sorted(
        strong_tokens,
        key=lambda token: (idf.get(token, 0.0), token),
        reverse=True,
    )[:2]

    best = None
    seen = set()
    for candidate in candidate_matches:
        child_code = (candidate.get("code") or "").strip()
        child_name = (candidate.get("name") or "").strip()
        child_score = float(candidate.get("lexical_score") or 0.0)
        if not child_code or not child_name:
            continue
        child_tokens = set(tokenize(child_name))
        if not child_tokens:
            continue
        if any(token not in child_tokens for token in anchor_tokens):
            continue
        child_extra_tokens = {
            token
            for token in child_tokens
            if token not in strong_tokens and token not in WEAK_TOKENS
        }
        if len(child_extra_tokens) > 1:
            continue
        for parent_code in snomed_parent_index.get(child_code, ()):
            if (child_code, parent_code) in seen:
                continue
            seen.add((child_code, parent_code))
            parent_concept = concepts_by_code.get(parent_code)
            if parent_concept is None:
                continue
            for parent_name in parent_concept.get("names", ())[:6]:
                parent_tokens = set(tokenize(parent_name))
                if not parent_tokens:
                    continue
                parent_retained = strong_tokens & parent_tokens
                parent_retained_weight = sum(idf.get(token, 1.0) for token in parent_retained)
                parent_term_weight = sum(idf.get(token, 1.0) for token in strong_tokens) or 1.0
                parent_retained_ratio = parent_retained_weight / parent_term_weight
                if parent_retained_ratio < 0.45:
                    continue
                if anchor_tokens and not any(token in parent_tokens for token in anchor_tokens):
                    continue
                score_data = score_broader_candidate(
                    term,
                    child_name,
                    "PT",
                    parent_name,
                    term_tokens,
                    strong_tokens,
                    anchor_tokens,
                    idf,
                )
                if score_data is None:
                    continue
                score = score_data["score"] + 0.08 * min(child_score, 1.0)
                rank = (
                    score,
                    child_score,
                    -len(tokenize(parent_name)),
                    parent_name,
                    parent_code,
                )
                if best is None or rank > best["_rank"]:
                    best = {
                        "score": score,
                        "code": parent_code,
                        "name": parent_name,
                        "confidence": broader_confidence(score),
                        "reason": SNOMED_BROADER_REASON,
                        "source": "snomed_broader",
                        "child_code": child_code,
                        "child_name": child_name,
                        "_rank": rank,
                    }

    if best is None:
        return None
    best.pop("_rank", None)
    return best


def upsert_columns(fieldnames):
    for column_name in (
        MDR_PARENT_CODE_COLUMN,
        MDR_PARENT_STRING_COLUMN,
        MDR_PARENT_CONFIDENCE_COLUMN,
        MDR_PARENT_REASON_COLUMN,
        MDR_PARENT_PARENT_CODE_COLUMN,
        MDR_PARENT_PARENT_TERM_COLUMN,
        MDR_PARENT_PARENT_TTY_COLUMN,
    ):
        if column_name not in fieldnames:
            insert_at = fieldnames.index("any_codes") if "any_codes" in fieldnames else len(fieldnames)
            fieldnames.insert(insert_at, column_name)
    return fieldnames


def main():
    args = parse_args()

    with open(args.in_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        fieldnames = list(reader.fieldnames or [])
    if not rows:
        raise SystemExit("Input TSV is empty.")

    concepts, idf, by_token = load_snomed_candidates_cached(
        args.snapshot_root,
        args.concept,
        args.concept_synonym,
        args.mrconso,
        args.candidate_cache,
    )
    concepts_by_code = build_concepts_by_code(concepts)
    hierarchy_target_codes = set()
    if args.mrrel and args.mrconso:
        for row in rows:
            if (row.get("preferred_mapping_codes") or "").strip():
                continue
            hierarchy_target_codes.update(parse_code_list(row.get("meddra_codes", "")))
    mdr_parent_index = load_meddra_parent_index_cached(
        args.mrconso,
        args.mrrel,
        hierarchy_target_codes,
        concepts_by_code,
        args.mdr_parent_cache_dir,
        candidate_cache_dependencies(
            args.snapshot_root,
            args.concept,
            args.concept_synonym,
            args.mrconso,
        ),
    )

    fieldnames = upsert_columns(fieldnames)
    unmapped_seen = 0
    processed = 0
    suggested = 0

    for row in rows:
        row.setdefault(MDR_PARENT_CODE_COLUMN, "")
        row.setdefault(MDR_PARENT_STRING_COLUMN, "")
        row.setdefault(MDR_PARENT_CONFIDENCE_COLUMN, "")
        row.setdefault(MDR_PARENT_REASON_COLUMN, "")
        row.setdefault(MDR_PARENT_PARENT_CODE_COLUMN, "")
        row.setdefault(MDR_PARENT_PARENT_TERM_COLUMN, "")
        row.setdefault(MDR_PARENT_PARENT_TTY_COLUMN, "")
        if (row.get("preferred_mapping_codes") or "").strip():
            continue

        if unmapped_seen < args.offset_unmapped:
            unmapped_seen += 1
            continue
        if args.limit_unmapped and processed >= args.limit_unmapped:
            break

        unmapped_seen += 1
        processed += 1
        if processed % 100 == 0:
            print(f"[progress] processed unmapped rows: {processed}", file=sys.stderr)

        row[MDR_PARENT_CODE_COLUMN] = ""
        row[MDR_PARENT_STRING_COLUMN] = ""
        row[MDR_PARENT_CONFIDENCE_COLUMN] = ""
        row[MDR_PARENT_REASON_COLUMN] = ""
        row[MDR_PARENT_PARENT_CODE_COLUMN] = ""
        row[MDR_PARENT_PARENT_TERM_COLUMN] = ""
        row[MDR_PARENT_PARENT_TTY_COLUMN] = ""

        suggestion = None
        if mdr_parent_index:
            suggestion = suggest_from_meddra_parents(
                row.get("term", ""),
                parse_code_list(row.get("meddra_codes", "")),
                mdr_parent_index,
                concepts_by_code,
                idf,
                row_cui_codes=parse_code_list(row.get("cui_codes", "")),
                row_string_codes=parse_code_list(row.get("string_codes", "")),
            )

        if (
            suggestion
            and suggestion.get("source") == "mdr_parent"
            and suggestion["score"] >= args.mdr_parent_min_score
        ):
            row[MDR_PARENT_CODE_COLUMN] = suggestion["code"]
            row[MDR_PARENT_STRING_COLUMN] = suggestion["name"]
            row[MDR_PARENT_CONFIDENCE_COLUMN] = suggestion["confidence"]
            row[MDR_PARENT_REASON_COLUMN] = suggestion["reason"]
            row[MDR_PARENT_PARENT_CODE_COLUMN] = suggestion.get("parent_code", "")
            row[MDR_PARENT_PARENT_TERM_COLUMN] = suggestion.get("parent_term", "")
            row[MDR_PARENT_PARENT_TTY_COLUMN] = suggestion.get("parent_tty", "")
            suggested += 1

    with open(args.out_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(
        f"Processed {processed} unmapped rows; wrote {suggested} suggestions to {args.out_path}.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
