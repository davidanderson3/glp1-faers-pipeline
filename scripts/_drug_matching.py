#!/usr/bin/env python3

import csv
import difflib
import hashlib
import os
import re
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from _cache_utils import load_or_build_gzip_pickle
from _paths import repo_path


COMPONENT_SEPARATOR_RE = re.compile(r"[\\/;,]+|\s+\+\s+", re.IGNORECASE)
DRUG_SPLIT_RE = re.compile(r"\s*(?:\+|/|\band\b|\bwith\b|\bplus\b)\s*", re.IGNORECASE)
COMMON_RXNORM_SUFFIX_TOKENS = {
    "acetate",
    "aspartate",
    "besylate",
    "bitartrate",
    "citrate",
    "dihydrochloride",
    "edisylate",
    "fumarate",
    "glubionate",
    "hydrobromide",
    "hydrochlorid",
    "hydrochloride",
    "hydrocholride",
    "maleate",
    "mesylate",
    "oxalate",
    "palmitate",
    "pamoate",
    "phosphate",
    "propanediol",
    "propionate",
    "saccharate",
    "succinate",
    "sulfate",
    "tartrate",
    "tosylate",
    "xinafoate",
}
DASH_TRANSLATION = str.maketrans({"-": "-", "\u2013": "-", "\u2014": "-", "\u2011": "-"})
NON_INGREDIENT_PATTERNS = [
    r"\bfor injection\b",
    r"\binjection\b",
    r"\bemergency kit\b",
    r"\bextended[- ]release\b",
    r"\bdelayed[- ]release\b",
    r"\boral glucose tolerance test\b",
    r"\bogtt\b",
    r"\bglucose load\b",
    r"\busp\b",
    r"\bgenerics?\b",
    r"\banalog\b",
]
DOSAGE_FORM_TOKENS = {
    "actuation",
    "amp",
    "ampule",
    "ampules",
    "auto",
    "cap",
    "caps",
    "capsule",
    "capsules",
    "cream",
    "device",
    "dose",
    "drops",
    "daily",
    "er",
    "extended",
    "film",
    "filmtabletten",
    "for",
    "hour",
    "hours",
    "hc",
    "hcl",
    "im",
    "inj",
    "inhaler",
    "inject",
    "injected",
    "injection",
    "injector",
    "ir",
    "iv",
    "kwikpen",
    "mg",
    "mcg",
    "mgs",
    "mgml",
    "ml",
    "neb",
    "oral",
    "patch",
    "pen",
    "pens",
    "prn",
    "qam",
    "qday",
    "qhs",
    "qid",
    "qpm",
    "qweek",
    "qweekly",
    "release",
    "solution",
    "solostar",
    "sr",
    "subcutaneous",
    "suspension",
    "tab",
    "tabs",
    "tablet",
    "tablets",
    "tid",
    "top",
    "topical",
    "units",
    "unit",
    "usp",
    "vial",
    "vials",
    "weekly",
    "xr",
}
KNOWN_TOKEN_ALIASES = {
    "glpid": "glp1",
    "mounjano": "mounjaro",
    "flasp": "fiasp",
    "tirzep": "tirzepatide",
    "zepbound": "mounjaro",
}
GENERIC_DESCRIPTOR_TOKENS = {
    "analog",
    "analogs",
    "analogue",
    "analogues",
    "drug",
    "ingredient",
    "med",
    "medication",
    "medications",
    "medicine",
    "medicines",
    "therapy",
    "unspecified",
}
APPROXIMATE_MATCH_MIN_LEN = 8
APPROXIMATE_MATCH_CUTOFF = 0.93
TARGET_ALIAS_FUZZY_MIN_LEN = 7
TARGET_ALIAS_FUZZY_CUTOFF = 0.89
BRAND_TERM_TYPES = {"BN", "Brand Name"}
RXNORM_PRODUCT_TTYS = {"BN", "BPCK", "GPCK", "SBD", "SBDC", "SCD", "SCDC"}
RXNORM_RELEASE_GRAPH_TTYS = RXNORM_PRODUCT_TTYS | {"SCDG", "SCDF"}
RXNORM_INGREDIENT_TTYS = {"IN", "MIN", "PIN"}
RXNORM_PRODUCT_GRAPH_RELATIONS = {
    "consists_of",
    "constitutes",
    "contains",
    "contained_in",
    "dose_form_of",
    "form_of",
    "has_dose_form",
    "has_form",
    "has_member",
    "has_quantified_form",
    "included_in",
    "inverse_isa",
    "isa",
    "member_of",
    "quantified_form_of",
    "reformulated_to",
    "reformulation_of",
    "tradename_of",
    "has_tradename",
}
RXNORM_DIRECT_INGREDIENT_RELATIONS = {
    "has_active_ingredient",
    "has_active_moiety",
    "has_ingredient",
    "has_precise_active_ingredient",
}
RXNORM_INVERSE_INGREDIENT_RELATIONS = {
    "active_ingredient_of",
    "active_moiety_of",
    "ingredient_of",
    "precise_active_ingredient_of",
}
GLP1_FAMILY_INGREDIENTS = {
    "dulaglutide",
    "exenatide",
    "liraglutide",
    "lixisenatide",
    "semaglutide",
    "tirzepatide",
}
EXPLICIT_MULTI_INGREDIENT_METHODS = {
    "drug_name_component_split",
    "drug_name_component_split_partial",
    "drug_name_combo_split",
    "drug_name_combo_split_partial",
    "drug_name_multi_phrase_exact",
}
IGNORABLE_B12_COMPONENT_TERMS = {
    "adenosylcobalamin",
    "b12",
    "cobamamide",
    "cobalamin",
    "cyanocobalamin",
    "hydroxocobalamin",
    "mecobalamin",
    "methylcobalamin",
    "vitamin b12",
}
IGNORABLE_CONTEXT_TOKENS = {
    "accord",
    "acting",
    "accedo",
    "axapharm",
    "arrow",
    "bacteria",
    "bs",
    "cinfa",
    "coli",
    "coated",
    "correction",
    "dualdose",
    "escheri",
    "escherichia",
    "flextouch",
    "fixdose",
    "ga",
    "gastric",
    "genetical",
    "glucophage",
    "h",
    "hu",
    "kit",
    "lab",
    "lilly",
    "long",
    "meem",
    "milliopen",
    "mixed",
    "novo",
    "osmotic",
    "per",
    "protamine",
    "pro",
    "rec",
    "recombinant",
    "recombination",
    "samjin",
    "sanofi",
    "short",
    "soa",
    "sop",
    "ssip",
    "synthroid",
    "zinc",
    "yuhan",
    "50r",
    "human",
}
IGNORABLE_INGREDIENT_SUFFIX_TOKENS = {
    "human",
}
_APPROXIMATE_MATCH_CACHE = {}
_INDEX_KEYS_CACHE = {}
_TOKEN_PHRASE_INDEX_CACHE = {}
_RESOLVE_NAME_CACHE = {}
_TARGET_ALIAS_RECORDS_CACHE = {}
DEFAULT_RXNORM_RELEASE_CANDIDATES = [
    *(
        [Path(os.environ["RXNORM_RELEASE_DIR"])]
        if os.environ.get("RXNORM_RELEASE_DIR")
        else []
    ),
    Path(repo_path("data", "external", "rxnorm", "rrf")),
]


def norm_key(value):
    return " ".join("".join(c.lower() if c.isalnum() else " " for c in value).split())


def split_components(value):
    if not value:
        return []
    cleaned = COMPONENT_SEPARATOR_RE.sub(",", value)
    parts = [part.strip() for part in cleaned.split(",")]
    return [part for part in parts if part]


def strip_common_rxnorm_suffixes(value):
    tokens = norm_key(value).split()
    if len(tokens) < 2:
        return ""
    original_len = len(tokens)
    while len(tokens) > 1 and tokens[-1] in COMMON_RXNORM_SUFFIX_TOKENS:
        tokens.pop()
    if len(tokens) == original_len:
        return ""
    return " ".join(tokens)


def strip_trailing_biologic_suffix(value):
    normalized = normalize_drug_name(value)
    if "-" not in normalized:
        return ""

    head, tail = normalized.rsplit("-", 1)
    tail = tail.strip()
    if len(tail) == 4 and tail.isalpha() and head.strip():
        return head.strip()
    return ""


def normalized_component_key(value, strip_suffixes=False):
    parts = split_components(value)
    if len(parts) < 2:
        return ()

    normalized_parts = []
    for part in parts:
        key = ""
        if strip_suffixes:
            key = strip_common_rxnorm_suffixes(part)
        if not key:
            key = norm_key(part)
        if key:
            normalized_parts.append(key)

    normalized_parts = sorted(dict.fromkeys(normalized_parts))
    if len(normalized_parts) < 2:
        return ()
    return tuple(normalized_parts)


def iter_rxnorm_lookup_terms(value):
    seen = set()
    raw_terms = []
    if value:
        raw_terms.append(value)
        raw_terms.extend(split_components(value))

    for raw_term in raw_terms:
        candidates = [norm_key(raw_term)]
        if len(split_components(raw_term)) <= 1:
            candidates.append(strip_common_rxnorm_suffixes(raw_term))
        for candidate in candidates:
            if not candidate or candidate in seen:
                continue
            seen.add(candidate)
            yield candidate


def iter_label_match_keys(value):
    seen = set()
    candidates = [norm_key(value or "")]
    if len(split_components(value or "")) <= 1:
        candidates.append(strip_common_rxnorm_suffixes(value or ""))
    for candidate in candidates:
        if not candidate or candidate in seen:
            continue
        seen.add(candidate)
        yield candidate


def normalize_drug_name(text):
    normalized = (text or "").lower().translate(DASH_TRANSLATION).strip()
    normalized = normalized.replace("&", " and ")
    normalized = re.sub(r"[^a-z0-9+\-/, ]+", " ", normalized)
    normalized = re.sub(r"\s+", " ", normalized).strip(" ,")
    return normalized


def compact_drug_name(text):
    return re.sub(r"[^a-z0-9]+", "", normalize_drug_name(text))


def apply_known_token_aliases(value):
    tokens = normalized_word_tokens(value)
    if not tokens:
        return ""
    aliased = [KNOWN_TOKEN_ALIASES.get(token, token) for token in tokens]
    return " ".join(aliased)


def normalized_word_tokens(value):
    normalized = normalize_drug_name(value).replace("-", " ")
    return re.findall(r"[a-z0-9]+", normalized)


def is_numeric_token(token):
    return bool(token) and token.replace(".", "", 1).isdigit()


def is_strength_token(token):
    return bool(
        token
        and re.fullmatch(r"\d+(?:\.\d+)?(?:mg|mcg|g|kg|ml|u|unt|iu|units?)", token)
    )


def strip_non_ingredient_tokens(value):
    tokens = normalized_word_tokens(value)
    if not tokens:
        return ""

    filtered = []
    for token in tokens:
        if is_numeric_token(token):
            continue
        if is_strength_token(token):
            continue
        if token in DOSAGE_FORM_TOKENS:
            continue
        if token in GENERIC_DESCRIPTOR_TOKENS:
            continue
        filtered.append(token)

    return " ".join(filtered)


def ingredient_like_fragments(value):
    tokens = normalized_word_tokens(value)
    if not tokens:
        return []

    fragments = []
    prefix = []
    for token in tokens:
        if is_numeric_token(token) or is_strength_token(token) or token in DOSAGE_FORM_TOKENS:
            break
        if token in GENERIC_DESCRIPTOR_TOKENS:
            continue
        prefix.append(token)
    if prefix:
        fragments.append(" ".join(prefix))

    cleaned = strip_non_ingredient_tokens(value)
    if cleaned:
        fragments.append(cleaned)

    if "glp" in tokens and "1" in tokens:
        fragments.append("glp 1")
    for i in range(len(tokens) - 3):
        if tokens[i : i + 4] == ["glucagon", "like", "peptide", "1"]:
            fragments.append("glucagon like peptide 1")
            break

    out = []
    seen = set()
    for fragment in fragments:
        normalized = norm_key(fragment)
        if not normalized or normalized in seen:
            continue
        seen.add(normalized)
        out.append(normalized)
    return out


def family_rule_name(normalized_variant):
    compact = norm_key(normalized_variant)
    tokens = normalized_word_tokens(normalized_variant)
    if compact == "insulin":
        return "insulin"
    if "insulin" in tokens:
        other_tokens = [token for token in tokens if token != "insulin"]
        if other_tokens and all(is_ignorable_context_token(token) for token in other_tokens):
            return "insulin"
    if compact in {"glpid", "glp1", "glp 1", "glp1 ra", "glp 1 ra", "glucagon like peptide 1"}:
        return "glp1"
    if "glp1" in tokens:
        return "glp1"
    return ""


def family_member_matches(rule_name, normalized_name):
    compact_name = norm_key(normalized_name)
    if rule_name == "insulin":
        return compact_name.startswith("insulin ")
    if rule_name == "glp1":
        return compact_name in GLP1_FAMILY_INGREDIENTS
    return False


def is_ignorable_b12_component(value):
    normalized = norm_key(value)
    if not normalized:
        return False
    if normalized in IGNORABLE_B12_COMPONENT_TERMS:
        return True
    if "cobalamin" in normalized:
        return True
    return False


def index_keys(index):
    cache_key = id(index)
    cached = _INDEX_KEYS_CACHE.get(cache_key)
    if cached and cached[0] is index:
        return cached[1]
    keys = tuple(index.keys())
    _INDEX_KEYS_CACHE[cache_key] = (index, keys)
    return keys


def ingredient_token_phrase_index(ingredient_name_index):
    cache_key = id(ingredient_name_index)
    cached = _TOKEN_PHRASE_INDEX_CACHE.get(cache_key)
    if cached and cached[0] is ingredient_name_index:
        return cached[1]

    phrase_index = defaultdict(set)
    token_lengths = set()
    for phrase, ids in ingredient_name_index.items():
        if len(ids) != 1:
            continue
        tokens = tuple(normalized_word_tokens(phrase))
        if not tokens:
            continue
        phrase_index[tokens].update(ids)
        token_lengths.add(len(tokens))

    compiled = (phrase_index, tuple(sorted(token_lengths, reverse=True)))
    _TOKEN_PHRASE_INDEX_CACHE[cache_key] = (ingredient_name_index, compiled)
    return compiled


def exact_multi_ingredient_phrase_ids(candidate, ingredient_name_index):
    tokens = tuple(normalized_word_tokens(candidate))
    if len(tokens) < 2:
        return set()

    phrase_index, token_lengths = ingredient_token_phrase_index(ingredient_name_index)
    if not token_lengths:
        return set()

    results = set()

    def search(start, chosen):
        if len(results) > 1:
            return
        if start == len(tokens):
            if len(chosen) > 1:
                results.add(tuple(sorted(chosen)))
            return
        for span_len in token_lengths:
            end = start + span_len
            if end > len(tokens):
                continue
            ids = phrase_index.get(tokens[start:end], set())
            if len(ids) != 1:
                continue
            ingredient_id = next(iter(ids))
            search(end, chosen + (ingredient_id,))

    search(0, ())
    if len(results) != 1:
        return set()
    return set(next(iter(results)))


def insulin_suffix_ingredient_ids(candidate, ingredient_name_index):
    tokens = [
        token
        for token in normalized_word_tokens(candidate)
        if not is_ignorable_context_token(token)
    ]
    if not tokens:
        return set()

    if tokens[0] == "insulin":
        tokens = tokens[1:]
    if not tokens:
        return set()

    matches = set()
    for phrase, ids in ingredient_name_index.items():
        if len(ids) != 1:
            continue
        phrase_tokens = tuple(normalized_word_tokens(phrase))
        if not phrase_tokens or phrase_tokens[0] != "insulin":
            continue
        suffix_tokens = tuple(
            token for token in phrase_tokens[1:] if token not in IGNORABLE_INGREDIENT_SUFFIX_TOKENS
        )
        if tuple(tokens) == suffix_tokens:
            matches.update(ids)

    return matches if len(matches) == 1 else set()


def brand_with_insulin_context_ids(candidate, brand_name_index):
    if brand_name_index is None:
        return set()

    tokens = normalized_word_tokens(candidate)
    if "insulin" not in tokens:
        return set()

    core_tokens = [
        token
        for token in tokens
        if token != "insulin" and not is_ignorable_context_token(token)
    ]
    if not core_tokens:
        return set()

    core = " ".join(core_tokens)
    ids = brand_name_index.get(core, set())
    if len(ids) == 1:
        return ids
    return set()


def leading_brand_prefix_ids(candidate, brand_name_index, ingredient_name_index=None):
    if brand_name_index is None:
        return set()

    normalized = normalize_drug_name(candidate)
    if not normalized:
        return set()
    if "glp" in normalized or "glucagon like peptide" in normalized:
        return set()

    for brand, ids in brand_name_index.items():
        if len(ids) != 1:
            continue
        if ingredient_name_index is not None and brand in ingredient_name_index:
            continue
        if normalized == brand or normalized.startswith(f"{brand} "):
            return set(ids)
    return set()


def target_alias_records(allowed_ingredient_ids, ingredient_name, brand_name_index=None):
    allowed_key = tuple(sorted(allowed_ingredient_ids or ()))
    cache_key = (allowed_key, id(ingredient_name), id(brand_name_index))
    cached = _TARGET_ALIAS_RECORDS_CACHE.get(cache_key)
    if cached is not None:
        return cached

    aliases_by_id = defaultdict(set)
    for ingredient_id in allowed_key:
        name = ingredient_name.get(ingredient_id)
        if name:
            aliases_by_id[ingredient_id].add(name)

    if brand_name_index is not None:
        allowed_set = set(allowed_key)
        for brand, ids in brand_name_index.items():
            matched = set(ids) & allowed_set
            if len(matched) == 1:
                aliases_by_id[next(iter(matched))].add(brand)

    records = []
    for ingredient_id, aliases in aliases_by_id.items():
        for alias in aliases:
            normalized = normalize_drug_name(alias)
            compact = compact_drug_name(alias)
            if len(compact) < 3:
                continue
            records.append(
                {
                    "ingredient_id": ingredient_id,
                    "alias": normalized,
                    "compact": compact,
                    "first": compact[0],
                    "prefix3": compact[:3],
                }
            )
            if compact.endswith("e") and len(compact) >= 8:
                records.append(
                    {
                        "ingredient_id": ingredient_id,
                        "alias": normalized[:-1].strip(),
                        "compact": compact[:-1],
                        "first": compact[0],
                        "prefix3": compact[:3],
                    }
                )

    deduped = []
    seen = set()
    for record in records:
        key = (record["ingredient_id"], record["compact"])
        if key in seen:
            continue
        seen.add(key)
        deduped.append(record)
    _TARGET_ALIAS_RECORDS_CACHE[cache_key] = tuple(deduped)
    return _TARGET_ALIAS_RECORDS_CACHE[cache_key]


def plausible_target_alias_fuzzy_token(token, record):
    alias_compact = record["compact"]
    if len(alias_compact) < TARGET_ALIAS_FUZZY_MIN_LEN:
        return False
    if len(token) < TARGET_ALIAS_FUZZY_MIN_LEN:
        return False
    if token[0] != record["first"]:
        return False
    if abs(len(token) - len(alias_compact)) > 3:
        return False
    if not (token.startswith(record["prefix3"]) or alias_compact.startswith(token[:3])):
        return False
    return True


def target_alias_embedded_ids(
    drug_label,
    ingredient_label,
    allowed_ingredient_ids,
    ingredient_name,
    brand_name_index=None,
):
    records = target_alias_records(
        allowed_ingredient_ids,
        ingredient_name,
        brand_name_index=brand_name_index,
    )
    if not records:
        return set()

    text = normalize_drug_name(f"{drug_label or ''} {ingredient_label or ''}")
    if not text:
        return set()
    token_set = set(text.split())
    compact_text = compact_drug_name(text)
    tokens = [token for token in normalized_word_tokens(text) if len(token) >= TARGET_ALIAS_FUZZY_MIN_LEN]

    matched = set()
    for record in records:
        alias = record["alias"]
        alias_compact = record["compact"]
        if alias and alias in token_set:
            matched.add(record["ingredient_id"])
            continue
        if alias_compact and alias_compact in compact_text:
            matched.add(record["ingredient_id"])
            continue
        for token in tokens:
            if not plausible_target_alias_fuzzy_token(token, record):
                continue
            if difflib.SequenceMatcher(None, token, alias_compact).ratio() >= TARGET_ALIAS_FUZZY_CUTOFF:
                matched.add(record["ingredient_id"])
                break
    return matched


def component_resolution_with_ignorable_b12(candidate, ingredient_name_index, brand_name_index=None):
    parts = split_components(candidate)
    if len(parts) < 2:
        return set()

    resolved_ids = set()
    saw_ignorable_b12 = False
    unresolved_non_b12 = False
    for part in parts:
        ids, _method = resolve_name_to_ingredients(
            part,
            ingredient_name_index,
            brand_name_index=brand_name_index,
        )
        if ids:
            resolved_ids.update(ids)
            continue
        if is_ignorable_b12_component(part):
            saw_ignorable_b12 = True
            continue
        unresolved_non_b12 = True
        break

    if saw_ignorable_b12 and resolved_ids and not unresolved_non_b12:
        return resolved_ids
    return set()


def explicit_component_split_ids(candidate, ingredient_name_index, brand_name_index=None):
    parts = split_components(candidate)
    if len(parts) < 2:
        return set()

    resolved_ids = set()
    for part in parts:
        ids, _method = resolve_name_to_ingredients(
            part,
            ingredient_name_index,
            brand_name_index=brand_name_index,
        )
        if len(ids) != 1:
            return set()
        resolved_ids.update(ids)

    return resolved_ids if len(resolved_ids) > 1 else set()


def partial_component_split_ids(candidate, ingredient_name_index, brand_name_index=None):
    parts = split_components(candidate)
    if len(parts) < 2:
        return set()

    resolved_ids = set()
    for part in parts:
        ids, _method = resolve_name_to_ingredients(
            part,
            ingredient_name_index,
            brand_name_index=brand_name_index,
        )
        if ids:
            resolved_ids.update(ids)

    return resolved_ids


def partial_combo_split_ids(candidate, ingredient_name_index, brand_name_index=None):
    parts = split_combo_variant(candidate)
    if not parts:
        return set()

    resolved_ids = set()
    for part in parts:
        ids, _method = resolve_name_to_ingredients(
            part,
            ingredient_name_index,
            brand_name_index=brand_name_index,
        )
        if ids:
            resolved_ids.update(ids)

    return resolved_ids


def is_ignorable_context_token(token):
    if not token:
        return False
    if is_numeric_token(token) or is_strength_token(token):
        return True
    if token in DOSAGE_FORM_TOKENS:
        return True
    if token in GENERIC_DESCRIPTOR_TOKENS:
        return True
    if token in IGNORABLE_CONTEXT_TOKENS:
        return True
    if token.isalpha() and len(token) <= 2:
        return True
    return False


def exact_ingredient_with_ignorable_context(candidate, ingredient_name_index):
    tokens = tuple(normalized_word_tokens(candidate))
    if not tokens:
        return set()

    phrase_index, token_lengths = ingredient_token_phrase_index(ingredient_name_index)
    matches = set()
    for start in range(len(tokens)):
        for span_len in token_lengths:
            end = start + span_len
            if end > len(tokens):
                continue
            ids = phrase_index.get(tokens[start:end], set())
            if len(ids) != 1:
                continue
            outside = tokens[:start] + tokens[end:]
            if outside and all(is_ignorable_context_token(token) for token in outside):
                matches.update(ids)

    return matches if len(matches) == 1 else set()


def repeated_exact_ingredient_with_ignorable_context(candidate, ingredient_name_index):
    tokens = tuple(normalized_word_tokens(candidate))
    if not tokens:
        return set()

    phrase_index, token_lengths = ingredient_token_phrase_index(ingredient_name_index)
    covered_by_id = defaultdict(set)

    for start in range(len(tokens)):
        for span_len in token_lengths:
            end = start + span_len
            if end > len(tokens):
                continue
            ids = phrase_index.get(tokens[start:end], set())
            if len(ids) != 1:
                continue
            ingredient_id = next(iter(ids))
            covered_by_id[ingredient_id].update(range(start, end))

    for ingredient_id, covered in covered_by_id.items():
        if not covered:
            continue
        if all(
            index in covered or is_ignorable_context_token(tokens[index])
            for index in range(len(tokens))
        ):
            return {ingredient_id}

    return set()


def exact_ingredient_core_with_ignorable_context(candidate, ingredient_name_index):
    tokens = tuple(normalized_word_tokens(candidate))
    if not tokens:
        return set()

    phrase_index, token_lengths = ingredient_token_phrase_index(ingredient_name_index)
    matches = set()
    for phrase_tokens, ids in phrase_index.items():
        if len(ids) != 1:
            continue
        core_tokens = list(phrase_tokens)
        while core_tokens and core_tokens[-1] in IGNORABLE_INGREDIENT_SUFFIX_TOKENS:
            core_tokens.pop()
        core_tokens = tuple(core_tokens)
        if not core_tokens:
            continue

        for start in range(len(tokens) - len(core_tokens) + 1):
            end = start + len(core_tokens)
            if tokens[start:end] != core_tokens:
                continue
            outside = tokens[:start] + tokens[end:]
            if outside and not all(is_ignorable_context_token(token) for token in outside):
                continue
            matches.update(ids)

    return matches if len(matches) == 1 else set()


def approximate_match_ids(candidate, index):
    normalized_candidate = norm_key(candidate)
    if len(normalized_candidate.replace(" ", "")) < APPROXIMATE_MATCH_MIN_LEN or " " in normalized_candidate:
        return set()

    cache_key = (id(index), normalized_candidate)
    cached = _APPROXIMATE_MATCH_CACHE.get(cache_key)
    if cached is not None:
        return set(cached)

    resolved = set()
    direct_trim_candidates = []
    if len(normalized_candidate) > APPROXIMATE_MATCH_MIN_LEN:
        direct_trim_candidates.extend(
            [normalized_candidate[1:], normalized_candidate[:-1]]
        )
    for trimmed in direct_trim_candidates:
        ids = index.get(trimmed, set())
        if len(ids) == 1:
            resolved = set(ids)
            break

    if not resolved:
        close_keys = difflib.get_close_matches(
            normalized_candidate,
            index_keys(index),
            n=2,
            cutoff=APPROXIMATE_MATCH_CUTOFF,
        )
        close_ids = {ingredient_id for key in close_keys for ingredient_id in index.get(key, set())}
        if len(close_ids) == 1:
            resolved = close_ids

    _APPROXIMATE_MATCH_CACHE[cache_key] = tuple(sorted(resolved))
    return resolved


def candidate_drug_name_variants(drug_name):
    raw = (drug_name or "").strip()
    parenthetical_contents = re.findall(r"\(([^)]*)\)", raw)
    bracket_contents = re.findall(r"\[([^\]]*)\]", raw)
    if "[" in raw and "]" not in raw:
        bracket_contents.append(raw.split("[", 1)[1].strip())
    no_parenthetical = re.sub(r"\([^)]*\)", " ", raw)
    no_brackets = re.sub(r"\[[^\]]*\]", " ", raw)
    without_brackets_or_parenthetical = re.sub(r"\[[^\]]*\]", " ", no_parenthetical)
    simplified = no_parenthetical
    for pattern in NON_INGREDIENT_PATTERNS:
        simplified = re.sub(pattern, " ", simplified, flags=re.IGNORECASE)

    candidates = [
        raw,
        no_parenthetical,
        no_brackets,
        without_brackets_or_parenthetical,
        no_parenthetical.split(",")[0],
        simplified,
        simplified.split(",")[0],
    ]
    candidates.extend(parenthetical_contents)
    candidates.extend(bracket_contents)
    candidates.extend(ingredient_like_fragments(raw))
    candidates.extend(ingredient_like_fragments(no_parenthetical))
    candidates.extend(ingredient_like_fragments(no_brackets))
    candidates.extend(ingredient_like_fragments(simplified))

    variants = []
    seen = set()
    for candidate in candidates:
        normalized_candidates = [normalize_drug_name(candidate)]
        stripped = strip_common_rxnorm_suffixes(candidate)
        if stripped:
            normalized_candidates.append(normalize_drug_name(stripped))
        stripped_biologic_suffix = strip_trailing_biologic_suffix(candidate)
        if stripped_biologic_suffix:
            normalized_candidates.append(normalize_drug_name(stripped_biologic_suffix))
        aliased = apply_known_token_aliases(candidate)
        if aliased:
            normalized_candidates.append(normalize_drug_name(aliased))
        for norm in normalized_candidates:
            if norm and norm not in seen:
                seen.add(norm)
                variants.append(norm)
    return variants


def split_combo_variant(normalized_variant):
    parts = DRUG_SPLIT_RE.split(normalized_variant)
    if len(parts) <= 1 and " - " in normalized_variant:
        parts = [part.strip() for part in normalized_variant.split(" - ")]
    if len(parts) <= 1 and "-" in normalized_variant and " " not in normalized_variant:
        parts = [part.strip() for part in normalized_variant.split("-")]

    cleaned_parts = []
    for part in parts:
        cleaned = part.strip(" ,")
        if not cleaned:
            continue
        tokens = normalized_word_tokens(cleaned)
        if tokens and all(is_ignorable_context_token(token) for token in tokens):
            continue
        cleaned_parts.append(cleaned)
    return cleaned_parts if len(cleaned_parts) > 1 else []


def load_ingredient_vocab(path):
    ingredient_name = {}
    ingredient_name_index = defaultdict(set)

    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            ingredient_id = (row.get("rxnorm_id", "") or "").strip()
            name = (row.get("rxnorm_name", "") or "").strip()
            if not ingredient_id or not ingredient_id.isdigit() or not name:
                continue
            ingredient_name[ingredient_id] = name
            ingredient_name_index[normalize_drug_name(name)].add(ingredient_id)

    return ingredient_name, ingredient_name_index


def load_product_to_ingredients(path):
    product_to_ingredients = defaultdict(set)
    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            product_id = (row.get("product_id", "") or "").strip()
            ingredient_id = (row.get("ingredient_id", "") or "").strip()
            if product_id and ingredient_id and ingredient_id.isdigit():
                product_to_ingredients[product_id].add(ingredient_id)
    return product_to_ingredients


def load_product_vocab(path):
    product_name = {}
    product_term_type = {}
    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            product_id = (row.get("rxnorm_id", "") or "").strip()
            name = (row.get("rxnorm_name", "") or "").strip()
            term_type = (row.get("rxnorm_term_type", "") or "").strip()
            if not product_id or not name:
                continue
            product_name[product_id] = name
            product_term_type[product_id] = term_type
    return product_name, product_term_type


def default_rxnorm_release_dir():
    for candidate in DEFAULT_RXNORM_RELEASE_CANDIDATES:
        if candidate.exists():
            return str(candidate)
    return ""


def resolve_rxnorm_release_paths(rxnorm_release_dir):
    base_dir = os.path.abspath(rxnorm_release_dir)
    if os.path.isdir(os.path.join(base_dir, "rrf")):
        base_dir = os.path.join(base_dir, "rrf")
    conso_path = os.path.join(base_dir, "RXNCONSO.RRF")
    rel_path = os.path.join(base_dir, "RXNREL.RRF")
    if not os.path.exists(conso_path) or not os.path.exists(rel_path):
        raise FileNotFoundError(
            f"Could not find RXNCONSO.RRF and RXNREL.RRF under {rxnorm_release_dir}"
        )
    return conso_path, rel_path


def rxnorm_release_index_cache_path(rxnorm_release_dir):
    conso_path, rel_path = resolve_rxnorm_release_paths(rxnorm_release_dir)
    digest = hashlib.sha256(f"{conso_path}\n{rel_path}".encode("utf-8")).hexdigest()[:16]
    return repo_path("outputs", "cache", f"rxnorm_release_index_{digest}.pkl.gz")


def _union_find_find(parents, item):
    root = parents.setdefault(item, item)
    while parents[root] != root:
        root = parents[root]
    while item != root:
        parent = parents[item]
        parents[item] = root
        item = parent
    return root


def _union_find_union(parents, left, right):
    left_root = _union_find_find(parents, left)
    right_root = _union_find_find(parents, right)
    if left_root != right_root:
        parents[right_root] = left_root


@lru_cache(maxsize=4)
def load_rxnorm_release_index(rxnorm_release_dir):
    conso_path, rel_path = resolve_rxnorm_release_paths(rxnorm_release_dir)
    cache_path = rxnorm_release_index_cache_path(rxnorm_release_dir)

    def build_index():
        product_name = {}
        product_term_type = {}
        concept_is_pref = {}
        graph_concept_ids = set()
        ingredient_ids = set()
        min_name = {}
        min_is_pref = {}
        direct_ingredients_by_concept = defaultdict(set)
        union_find_parents = {}
        min_to_ingredients = defaultdict(set)

        with open(conso_path, "r", encoding="utf-8", errors="replace", newline="") as f:
            reader = csv.reader(f, delimiter="|")
            for row in reader:
                if len(row) < 15 or row[11] != "RXNORM":
                    continue
                rxcui = (row[0] or "").strip()
                tty = (row[12] or "").strip()
                name = (row[14] or "").strip()
                is_pref = (row[6] or "").strip() == "Y"
                if not rxcui:
                    continue
                if tty in RXNORM_INGREDIENT_TTYS:
                    ingredient_ids.add(rxcui)
                if tty in RXNORM_RELEASE_GRAPH_TTYS:
                    graph_concept_ids.add(rxcui)
                if tty == "MIN" and name:
                    current_pref = min_is_pref.get(rxcui, False)
                    if rxcui not in min_name or (is_pref and not current_pref):
                        min_name[rxcui] = name
                        min_is_pref[rxcui] = is_pref
                if tty not in RXNORM_PRODUCT_TTYS or not name:
                    continue
                current_pref = concept_is_pref.get(rxcui, False)
                if rxcui not in product_name or (is_pref and not current_pref):
                    product_name[rxcui] = name
                    product_term_type[rxcui] = tty
                    concept_is_pref[rxcui] = is_pref

        with open(rel_path, "r", encoding="utf-8", errors="replace", newline="") as f:
            reader = csv.reader(f, delimiter="|")
            for row in reader:
                if len(row) < 11 or row[10] != "RXNORM":
                    continue
                rxcui1 = (row[0] or "").strip()
                rxcui2 = (row[4] or "").strip()
                rela = (row[7] or "").strip()
                if not rxcui1 or not rxcui2 or not rela:
                    continue
                if rela == "part_of" and rxcui1 in min_name and rxcui2 in ingredient_ids:
                    min_to_ingredients[rxcui1].add(rxcui2)
                if rela in RXNORM_DIRECT_INGREDIENT_RELATIONS and rxcui1 in ingredient_ids and rxcui2 in graph_concept_ids:
                    direct_ingredients_by_concept[rxcui2].add(rxcui1)
                    continue
                if rela in RXNORM_INVERSE_INGREDIENT_RELATIONS and rxcui2 in ingredient_ids and rxcui1 in graph_concept_ids:
                    direct_ingredients_by_concept[rxcui1].add(rxcui2)
                    continue
                if rela in RXNORM_PRODUCT_GRAPH_RELATIONS and rxcui1 in graph_concept_ids and rxcui2 in graph_concept_ids:
                    _union_find_union(union_find_parents, rxcui1, rxcui2)

        component_ingredient_ids = defaultdict(set)
        for concept_id, concept_ingredient_ids in direct_ingredients_by_concept.items():
            component_root = _union_find_find(union_find_parents, concept_id)
            component_ingredient_ids[component_root].update(concept_ingredient_ids)

        product_ids_by_ingredient = defaultdict(set)
        for product_id in product_name:
            component_root = _union_find_find(union_find_parents, product_id)
            ingredient_set = set(component_ingredient_ids.get(component_root, set()))
            ingredient_set.update(direct_ingredients_by_concept.get(product_id, set()))
            for ingredient_id in ingredient_set:
                product_ids_by_ingredient[ingredient_id].add(product_id)

        min_index = defaultdict(set)
        for min_rxcui, ingredient_set in min_to_ingredients.items():
            if len(ingredient_set) < 2:
                continue
            min_index[tuple(sorted(ingredient_set))].add(min_rxcui)

        return {
            "product_name": product_name,
            "product_term_type": product_term_type,
            "product_ids_by_ingredient": {
                ingredient_id: tuple(sorted(product_ids))
                for ingredient_id, product_ids in product_ids_by_ingredient.items()
            },
            "min_name": min_name,
            "min_index": {
                ingredient_key: tuple(sorted(min_ids))
                for ingredient_key, min_ids in min_index.items()
            },
        }

    payload = load_or_build_gzip_pickle(cache_path, [conso_path, rel_path], build_index)
    return {
        "product_name": payload["product_name"],
        "product_term_type": payload["product_term_type"],
        "product_ids_by_ingredient": {
            ingredient_id: frozenset(product_ids)
            for ingredient_id, product_ids in payload["product_ids_by_ingredient"].items()
        },
        "min_name": payload["min_name"],
        "min_index": payload["min_index"],
    }


def load_product_vocab_from_rxnorm_release(rxnorm_release_dir):
    release_index = load_rxnorm_release_index(rxnorm_release_dir)
    return release_index["product_name"], release_index["product_term_type"]


def load_rxnorm_release_min_index(rxnorm_release_dir):
    release_index = load_rxnorm_release_index(rxnorm_release_dir)
    return {
        "min_name": release_index["min_name"],
        "min_index": {
            ingredient_key: list(min_ids)
            for ingredient_key, min_ids in release_index["min_index"].items()
        },
    }


def lookup_rxnorm_min_rxcuis(ingredient_ids, rxnorm_min_index):
    if not rxnorm_min_index:
        return []
    key = tuple(sorted({code for code in ingredient_ids if code}))
    if len(key) < 2:
        return []
    return list((rxnorm_min_index.get("min_index") or {}).get(key, []))


def retain_only_one_to_one(ids):
    unique_ids = sorted({code for code in ids if code})
    return unique_ids if len(unique_ids) == 1 else []


def allow_multi_mapping(values):
    for value in values:
        tokens = normalized_word_tokens(value)
        compact = norm_key(value)
        if compact == "insulin":
            return True
        if "insulin" in tokens and "nos" in tokens:
            return True
        if "insulin" in tokens:
            other_tokens = [token for token in tokens if token != "insulin"]
            if other_tokens and all(is_ignorable_context_token(token) for token in other_tokens):
                return True
        if compact in {"glpid", "glp1", "glp 1", "glp1 ra", "glp 1 ra", "glucagon like peptide 1"}:
            return True
        if "glp1" in tokens:
            return True
        if "glp" in tokens and "1" in tokens:
            return True
        if tokens[:4] == ["glucagon", "like", "peptide", "1"]:
            return True
    return False


def preserve_explicit_multi_mapping(methods, family_expanded=False):
    if family_expanded:
        return False
    return any(method in EXPLICIT_MULTI_INGREDIENT_METHODS for method in methods)


def build_brand_name_index(product_to_ingredients, product_name, product_term_type):
    brand_name_index = defaultdict(set)
    ingredient_brand_names = defaultdict(set)

    for product_id, ingredient_ids in product_to_ingredients.items():
        names = iter_product_brand_aliases(
            (product_name.get(product_id) or "").strip(),
            product_term_type.get(product_id),
        )
        if not names:
            continue
        for ingredient_id in ingredient_ids:
            for name in names:
                normalized = normalize_drug_name(name)
                if not normalized:
                    continue
                brand_name_index[normalized].add(ingredient_id)
                ingredient_brand_names[ingredient_id].add(name)

    return brand_name_index, ingredient_brand_names


def iter_product_brand_aliases(name, term_type):
    aliases = set()
    cleaned = (name or "").strip()
    if not cleaned:
        return []

    if term_type in BRAND_TERM_TYPES:
        aliases.add(cleaned)

    for bracketed in re.findall(r"\[([^\]]+)\]", cleaned):
        bracketed = bracketed.strip()
        if bracketed:
            aliases.add(bracketed)

    if term_type not in BRAND_TERM_TYPES:
        tokens = cleaned.split()
        prefix = []
        for token in tokens:
            if any(char.isdigit() for char in token):
                break
            prefix.append(token)
        candidate = " ".join(prefix).strip(" ,-/")
        if candidate and normalize_drug_name(candidate) != normalize_drug_name(cleaned):
            aliases.add(candidate)

    return sorted(aliases)


def expand_family_ingredient_ids(ingredient_ids, drug_name, ingredient_name):
    if ingredient_ids:
        return set(ingredient_ids)
    expanded = set(ingredient_ids)
    for variant in candidate_drug_name_variants(drug_name):
        rule_name = family_rule_name(variant)
        if not rule_name:
            continue
        for ingredient_id, name in ingredient_name.items():
            if family_member_matches(rule_name, normalize_drug_name(name)):
                expanded.add(ingredient_id)
    return expanded


def expand_family_ingredient_ids_with_flag(ingredient_ids, drug_name, ingredient_name):
    expanded = expand_family_ingredient_ids(ingredient_ids, drug_name, ingredient_name)
    return expanded, expanded != set(ingredient_ids)


def resolve_name_to_ingredients(drug_name, ingredient_name_index, brand_name_index=None):
    cache_key = (id(ingredient_name_index), id(brand_name_index), drug_name or "")
    cached = _RESOLVE_NAME_CACHE.get(cache_key)
    if cached is not None:
        return set(cached[0]), cached[1]

    ids = explicit_component_split_ids(
        drug_name,
        ingredient_name_index,
        brand_name_index=brand_name_index,
    )
    if ids:
        result = (tuple(sorted(ids)), "drug_name_component_split")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    ids = partial_component_split_ids(
        drug_name,
        ingredient_name_index,
        brand_name_index=brand_name_index,
    )
    if ids:
        result = (tuple(sorted(ids)), "drug_name_component_split_partial")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    variants = candidate_drug_name_variants(drug_name)

    ids = component_resolution_with_ignorable_b12(
        drug_name,
        ingredient_name_index,
        brand_name_index=brand_name_index,
    )
    if ids:
        result = (tuple(sorted(ids)), "drug_name_component_with_b12_adjunct")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    ids = exact_ingredient_with_ignorable_context(drug_name, ingredient_name_index)
    if ids:
        result = (tuple(sorted(ids)), "drug_name_exact_with_ignorable_context")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    ids = repeated_exact_ingredient_with_ignorable_context(drug_name, ingredient_name_index)
    if ids:
        result = (tuple(sorted(ids)), "drug_name_repeated_exact_with_ignorable_context")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    ids = exact_ingredient_core_with_ignorable_context(drug_name, ingredient_name_index)
    if ids:
        result = (tuple(sorted(ids)), "drug_name_exact_core_with_ignorable_context")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    ids = insulin_suffix_ingredient_ids(drug_name, ingredient_name_index)
    if ids:
        result = (tuple(sorted(ids)), "drug_name_insulin_suffix")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    ids = brand_with_insulin_context_ids(drug_name, brand_name_index)
    if ids:
        result = (tuple(sorted(ids)), "brand_name_with_insulin_context")
        _RESOLVE_NAME_CACHE[cache_key] = result
        return set(result[0]), result[1]

    for index, variant in enumerate(variants):
        ids = ingredient_name_index.get(variant, set())
        if len(ids) == 1:
            method = "drug_name_exact" if index == 0 else "drug_name_cleaned"
            result = (tuple(sorted(ids)), method)
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        parts = split_combo_variant(variant)
        if not parts:
            continue

        combo_ids = set()
        all_parts_match = True
        for part in parts:
            ids = ingredient_name_index.get(part, set())
            if len(ids) != 1:
                ids, _method = resolve_name_to_ingredients(
                    part,
                    ingredient_name_index,
                    brand_name_index=brand_name_index,
                )
            if len(ids) != 1:
                all_parts_match = False
                break
            combo_ids.update(ids)

        if all_parts_match and combo_ids:
            result = (tuple(sorted(combo_ids)), "drug_name_combo_split")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        ids = exact_multi_ingredient_phrase_ids(variant, ingredient_name_index)
        if len(ids) > 1:
            result = (tuple(sorted(ids)), "drug_name_multi_phrase_exact")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        ids = partial_combo_split_ids(
            variant,
            ingredient_name_index,
            brand_name_index=brand_name_index,
        )
        if ids:
            result = (tuple(sorted(ids)), "drug_name_combo_split_partial")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        ids = repeated_exact_ingredient_with_ignorable_context(variant, ingredient_name_index)
        if ids:
            result = (tuple(sorted(ids)), "drug_name_repeated_exact_with_ignorable_context")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        ids = exact_ingredient_core_with_ignorable_context(variant, ingredient_name_index)
        if ids:
            result = (tuple(sorted(ids)), "drug_name_exact_core_with_ignorable_context")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        ids = insulin_suffix_ingredient_ids(variant, ingredient_name_index)
        if ids:
            result = (tuple(sorted(ids)), "drug_name_insulin_suffix")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        ids = brand_with_insulin_context_ids(variant, brand_name_index)
        if ids:
            result = (tuple(sorted(ids)), "brand_name_with_insulin_context")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    if brand_name_index is not None:
        for index, variant in enumerate(variants):
            ids = brand_name_index.get(variant, set())
            if len(ids) == 1:
                method = "brand_name_exact" if index == 0 else "brand_name_cleaned"
                result = (tuple(sorted(ids)), method)
                _RESOLVE_NAME_CACHE[cache_key] = result
                return set(result[0]), result[1]

    for variant in variants:
        ids = leading_brand_prefix_ids(
            variant,
            brand_name_index,
            ingredient_name_index=ingredient_name_index,
        )
        if ids:
            result = (tuple(sorted(ids)), "brand_name_prefix")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    for variant in variants:
        ids = approximate_match_ids(variant, ingredient_name_index)
        if len(ids) == 1:
            result = (tuple(sorted(ids)), "drug_name_approximate")
            _RESOLVE_NAME_CACHE[cache_key] = result
            return set(result[0]), result[1]

    if brand_name_index is not None:
        for variant in variants:
            ids = approximate_match_ids(variant, brand_name_index)
            if len(ids) == 1:
                result = (tuple(sorted(ids)), "brand_name_approximate")
                _RESOLVE_NAME_CACHE[cache_key] = result
                return set(result[0]), result[1]

    _RESOLVE_NAME_CACHE[cache_key] = (tuple(), "")
    return set(), ""


def resolve_drug_list_to_ingredients(
    path,
    ingredient_vocab_path,
    ingredient_to_product_path,
    product_vocab_path=None,
    rxnorm_release_dir="",
    rxcui_column=None,
    label_column=None,
):
    allowed_input_rxcuis, _, _ = load_drug_list(path, rxcui_column=rxcui_column, label_column=label_column)
    ingredient_name, ingredient_name_index = load_ingredient_vocab(ingredient_vocab_path)
    product_to_ingredients = load_product_to_ingredients(ingredient_to_product_path)
    if product_vocab_path:
        product_name, product_term_type = load_product_vocab(product_vocab_path)
    else:
        release_dir = rxnorm_release_dir or default_rxnorm_release_dir()
        product_name, product_term_type = (
            load_product_vocab_from_rxnorm_release(release_dir)
            if release_dir
            else ({}, {})
        )
    brand_name_index, ingredient_brand_names = build_brand_name_index(
        product_to_ingredients,
        product_name,
        product_term_type,
    )

    selected_ingredient_ids = set()
    canonical_output_ids_by_member = defaultdict(set)
    output_labels_by_id = defaultdict(set)
    resolved_rows = []
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        headers = reader.fieldnames or []
        if not headers:
            raise ValueError(f"No headers found in drug list file: {path}")
        selected_rxcui_col, selected_label_col = select_drug_list_columns(
            headers, rxcui_column=rxcui_column, label_column=label_column
        )

        for row in reader:
            drug_name = (row.get(selected_label_col) or "").strip()
            input_rxcui = (row.get(selected_rxcui_col) or "").strip()
            ingredient_ids = set()
            method = "unresolved"

            if input_rxcui and input_rxcui in ingredient_name:
                ingredient_ids = {input_rxcui}
                method = "input_rxcui_ingredient"
            elif input_rxcui and input_rxcui in product_to_ingredients:
                ingredient_ids = set(product_to_ingredients[input_rxcui])
                method = "input_rxcui_product_to_ingredient"
            else:
                ingredient_ids, method = resolve_name_to_ingredients(
                    drug_name,
                    ingredient_name_index,
                    brand_name_index=brand_name_index,
                )

            ingredient_ids, family_expanded = expand_family_ingredient_ids_with_flag(
                ingredient_ids,
                drug_name,
                ingredient_name,
            )
            output_ids = set(ingredient_ids)
            if (
                input_rxcui
                and input_rxcui in ingredient_name
                and input_rxcui in ingredient_ids
                and len(ingredient_ids) > 1
                and not family_expanded
            ):
                output_ids = {input_rxcui}

            keep_multi = (
                allow_multi_mapping([drug_name])
                or (method == "input_rxcui_product_to_ingredient" and len(ingredient_ids) > 1 and not family_expanded)
                or (preserve_explicit_multi_mapping([method], family_expanded=family_expanded) and len(ingredient_ids) > 1)
            )
            if not keep_multi:
                ingredient_ids = set(retain_only_one_to_one(ingredient_ids))
                output_ids = set(retain_only_one_to_one(output_ids))

            if ingredient_ids:
                selected_ingredient_ids.update(ingredient_ids)
            if output_ids:
                for ingredient_id in ingredient_ids:
                    if family_expanded:
                        canonical_output_ids_by_member[ingredient_id].add(ingredient_id)
                    else:
                        canonical_output_ids_by_member[ingredient_id].update(output_ids)
            if drug_name and len(output_ids) == 1:
                for output_id in output_ids:
                    output_labels_by_id[output_id].add(drug_name)
            resolved_rows.append(
                {
                    "drug_name": drug_name,
                    "input_rxcui": input_rxcui,
                    "ingredient_ids": sorted(ingredient_ids),
                    "output_ids": sorted(output_ids),
                    "method": method,
                }
            )

    return {
        "allowed_input_rxcuis": allowed_input_rxcuis,
        "selected_ingredient_ids": selected_ingredient_ids,
        "ingredient_name": ingredient_name,
        "ingredient_name_index": ingredient_name_index,
        "product_to_ingredients": product_to_ingredients,
        "brand_name_index": brand_name_index,
        "ingredient_brand_names": {
            ingredient_id: sorted(names)
            for ingredient_id, names in ingredient_brand_names.items()
        },
        "canonical_output_ids_by_member": {
            ingredient_id: sorted(output_ids)
            for ingredient_id, output_ids in canonical_output_ids_by_member.items()
        },
        "output_labels_by_id": {
            output_id: sorted(labels)
            for output_id, labels in output_labels_by_id.items()
        },
        "resolved_rows": resolved_rows,
    }


def select_drug_list_columns(headers, rxcui_column=None, label_column=None):
    selected_rxcui_col = rxcui_column
    selected_label_col = label_column

    if selected_rxcui_col is not None and selected_rxcui_col not in headers:
        raise ValueError(
            f"Requested RxCUI column '{selected_rxcui_col}' not found. Headers: {headers}"
        )
    if selected_label_col is not None and selected_label_col not in headers:
        raise ValueError(
            f"Requested label column '{selected_label_col}' not found. Headers: {headers}"
        )

    if selected_rxcui_col is None:
        exact_rxcui_headers = {
            "rxcui",
            "rxnorm_id",
            "rxnormid",
            "ingredient_rxcui",
            "ingredient_rxnorm_id",
        }
        for header in headers:
            if header.lower() in exact_rxcui_headers:
                selected_rxcui_col = header
                break
    if selected_rxcui_col is None:
        for header in headers:
            header_lower = header.lower()
            if "rxcui" in header_lower or "rxnorm" in header_lower:
                selected_rxcui_col = header
                break
    if selected_rxcui_col is None:
        raise ValueError(
            f"Could not auto-detect an RxCUI column. Headers: {headers}"
        )

    if selected_label_col is None:
        for header in headers:
            header_lower = header.lower()
            if "drug" in header_lower or "name" in header_lower:
                selected_label_col = header
                break
    if selected_label_col is None:
        selected_label_col = headers[0]

    return selected_rxcui_col, selected_label_col


def load_drug_list(path, rxcui_column=None, label_column=None):
    import csv

    allowed = set()
    label_to_rxcuis = {}
    component_to_rxcuis = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        headers = reader.fieldnames or []
        if not headers:
            raise ValueError(f"No headers found in drug list file: {path}")

        selected_rxcui_col, selected_label_col = select_drug_list_columns(
            headers, rxcui_column=rxcui_column, label_column=label_column
        )

        for row in reader:
            value = (row.get(selected_rxcui_col) or "").strip()
            if not value.isdigit():
                continue
            allowed.add(value)

            label = (row.get(selected_label_col) or "").strip()
            for key in iter_label_match_keys(label):
                label_to_rxcuis.setdefault(key, set()).add(value)

            component_key = normalized_component_key(label, strip_suffixes=True)
            if component_key:
                component_to_rxcuis.setdefault(component_key, set()).add(value)

    return allowed, label_to_rxcuis, component_to_rxcuis


def fallback_drug_list_rxcuis(
    drug_label, ingredient_name, label_to_rxcuis, component_to_rxcuis, max_matches=3
):
    candidate_sets = []
    for value in (drug_label, ingredient_name):
        if not value:
            continue
        for key in iter_label_match_keys(value):
            matches = label_to_rxcuis.get(key)
            if matches:
                candidate_sets.append(matches)
        component_key = normalized_component_key(value, strip_suffixes=True)
        if component_key:
            matches = component_to_rxcuis.get(component_key)
            if matches:
                candidate_sets.append(matches)

    if not candidate_sets:
        return []

    resolved = sorted({rxcui for matches in candidate_sets for rxcui in matches})
    if len(resolved) > max_matches:
        return []
    return resolved


def resolve_drug_row_rxcuis(
    drug_label,
    ingredient_name,
    source_rxcuis,
    allowed_rxcuis,
    label_to_rxcuis,
    component_to_rxcuis,
    explode_combo_ingredients=True,
):
    source_rxcuis = sorted({code for code in source_rxcuis if code})
    allowed_source_rxcuis = [code for code in source_rxcuis if code in allowed_rxcuis]
    if allowed_source_rxcuis:
        return allowed_source_rxcuis

    matched_allowed_rxcuis = [
        code
        for code in fallback_drug_list_rxcuis(
            drug_label,
            ingredient_name,
            label_to_rxcuis,
            component_to_rxcuis,
        )
        if code in allowed_rxcuis
    ]
    if explode_combo_ingredients and len(source_rxcuis) > 1 and matched_allowed_rxcuis:
        return source_rxcuis
    return matched_allowed_rxcuis


def resolve_drug_row_ingredient_ids(
    drug_label,
    ingredient_label,
    source_ingredient_ids,
    allowed_ingredient_ids,
    ingredient_name,
    ingredient_name_index,
    brand_name_index=None,
    canonical_output_ids_by_member=None,
):
    def canonicalize(ids, keep_multi=False):
        resolved = set()
        for code in ids:
            mapped = (canonical_output_ids_by_member or {}).get(code)
            if mapped:
                resolved.update(mapped)
            else:
                resolved.add(code)
        if allow_multi_mapping([drug_label, ingredient_label]) or keep_multi:
            return sorted(resolved)
        return retain_only_one_to_one(resolved)

    source_ingredient_ids = sorted({code for code in source_ingredient_ids if code})
    allowed_source_ids = [code for code in source_ingredient_ids if code in allowed_ingredient_ids]
    if allowed_source_ids:
        return canonicalize(allowed_source_ids, keep_multi=len(allowed_source_ids) > 1)

    resolved_ids = set()
    methods = []
    for value in (ingredient_label, drug_label):
        ids, method = resolve_name_to_ingredients(
            value,
            ingredient_name_index,
            brand_name_index=brand_name_index,
        )
        resolved_ids.update(ids)
        if method:
            methods.append(method)
    resolved_ids, family_expanded = expand_family_ingredient_ids_with_flag(
        resolved_ids,
        ingredient_label or drug_label,
        ingredient_name,
    )
    filtered_ids = [code for code in resolved_ids if code in allowed_ingredient_ids]
    keep_multi = preserve_explicit_multi_mapping(methods, family_expanded=family_expanded) and len(filtered_ids) > 1
    if not filtered_ids:
        embedded_ids = target_alias_embedded_ids(
            drug_label,
            ingredient_label,
            allowed_ingredient_ids,
            ingredient_name,
            brand_name_index=brand_name_index,
        )
        filtered_ids = [code for code in embedded_ids if code in allowed_ingredient_ids]
        keep_multi = len(filtered_ids) > 1
    return canonicalize(filtered_ids, keep_multi=keep_multi)
