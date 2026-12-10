#!/usr/bin/env python3
import argparse
import csv
import gzip
import math
import pickle
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from _cache_utils import load_or_build_gzip_pickle
from _light_stemming import light_stem_token
from _local_umls_search import (
    DEFAULT_LOCAL_UMLS_SEARCH_LIMIT,
    DEFAULT_LOCAL_UMLS_SEARCH_URL,
    candidate_name_matches_term,
    local_umls_top_snomed_candidates,
)
from _medgen_mapping import (
    DEFAULT_MEDGEN_ID_MAPPINGS,
    DEFAULT_MEDGEN_ID_MAPPINGS_URL,
    MEDGEN_OUTPUT_COLUMNS,
    collect_medgen_bridge_ids_by_cui,
    empty_medgen_mapping,
    ensure_medgen_id_mappings,
    load_medgen_cui_index,
    medgen_mapping_for_cuis,
)
from _mondo_xref_mapping import (
    DEFAULT_HPO_OBO,
    DEFAULT_HPO_OBO_URL,
    DEFAULT_MONDO_MAPPINGS_API_URL,
    DEFAULT_MONDO_MAPPINGS_DIR,
    DEFAULT_MONDO_OBO,
    DEFAULT_MONDO_OBO_URL,
    DEFAULT_MONDO_SSSOM_URL,
    MONDO_OUTPUT_COLUMNS,
    build_hpo_external_ids_by_cui,
    collect_meddra_cuis_by_code,
    collect_umls_external_ids_by_cui,
    empty_mondo_mapping,
    ensure_hpo_obo,
    ensure_mondo_mapping_files,
    ensure_mondo_obo,
    load_active_mondo_ids,
    load_hpo_xref_external_ids,
    load_mondo_exact_mapping_index,
    mondo_snomed_mapping_for_meddra,
)
from _paths import default_mrconso_path, default_mrrel_path, default_snomed_snapshot_root, repo_path
from _faers_manual_review import (
    DEFAULT_MANUAL_REVIEW_CACHE,
    DEFAULT_MANUAL_REVIEW_OVERRIDES,
    DEFAULT_MANUAL_WORKBOOK,
    load_manual_review_map_cached,
)
from _source_requirements import require_sources
from snomed_combined_coverage import (
    build_snomed_string_codes,
    empty_ohdsi_relationship_sets,
    format_codes,
    is_non_clinical_artifact_concept,
    load_snomed_concept_metadata,
    load_mdr_to_snomed_from_meddra_map,
    load_mdr_to_snomed_from_ohdsi_cached,
    load_snomed_standard_replacement_map,
    load_mdr_to_snomed_from_snomed_map,
    lexical_lookup_key,
    lexical_token_set_key,
    normalize_snomed_by_cui_entries,
    norm_text,
    preferred_mapping_codes,
    union_ohdsi_codes,
)
from suggest_unmapped_snomed import (
    MDR_PARENT_CODE_COLUMN,
    MDR_PARENT_CONFIDENCE_COLUMN,
    MDR_PARENT_PARENT_CODE_COLUMN,
    MDR_PARENT_PARENT_TERM_COLUMN,
    MDR_PARENT_PARENT_TTY_COLUMN,
    MDR_PARENT_REASON,
    MDR_PARENT_REASON_COLUMN,
    MDR_PARENT_REASON_CUI,
    MDR_PARENT_REASON_CUI_AND_STRING,
    MDR_PARENT_REASON_STRING,
    MDR_PARENT_STRING_COLUMN,
    SNOMED_BROADER_CHILD_CODE_COLUMN,
    SNOMED_BROADER_CHILD_STRING_COLUMN,
    SNOMED_BROADER_CODE_COLUMN,
    SNOMED_BROADER_CONFIDENCE_COLUMN,
    SNOMED_BROADER_REASON_COLUMN,
    SNOMED_BROADER_STRING_COLUMN,
    build_concepts_by_code,
    candidate_cache_dependencies,
    collect_term_candidates,
    configure_csv_limits,
    load_meddra_parent_index_cached,
    load_snomed_parent_index_cached,
    load_snomed_candidates_cached,
    suggest_from_snomed_broader,
    suggest_from_meddra_parents,
)


NEW_COLUMNS = [
    "string_codes",
    "string_strings",
    "cui_codes",
    "cui_strings",
    "meddra_map_codes",
    "meddra_map_strings",
    "snomed_map_codes",
    "snomed_map_strings",
    "ohdsi_codes",
    "ohdsi_strings",
    *MEDGEN_OUTPUT_COLUMNS,
    "medgen_additional_snomed_codes",
    "medgen_additional_snomed_strings",
    "medgen_mondo_additional_snomed_codes",
    "medgen_mondo_additional_snomed_strings",
    *MONDO_OUTPUT_COLUMNS,
    "umls_api_codes",
    "umls_api_strings",
    SNOMED_BROADER_CODE_COLUMN,
    SNOMED_BROADER_STRING_COLUMN,
    SNOMED_BROADER_CONFIDENCE_COLUMN,
    SNOMED_BROADER_REASON_COLUMN,
    SNOMED_BROADER_CHILD_CODE_COLUMN,
    SNOMED_BROADER_CHILD_STRING_COLUMN,
    "preferred_mapping_codes",
    "preferred_mapping_strings",
    "meddra_snomed_mapping_confidence",
    "meddra_snomed_mapping_confidence_score",
    "meddra_snomed_mapping_quality_rating",
    "meddra_snomed_mapping_confidence_basis",
    "mapping_decision",
    "mapping_target_vocab",
    "mapping_review_equivalency",
    "mapping_guardrail_flags",
    "mapping_review_comment",
    "mapping_review_automap_issue",
    MDR_PARENT_CODE_COLUMN,
    MDR_PARENT_STRING_COLUMN,
    MDR_PARENT_CONFIDENCE_COLUMN,
    MDR_PARENT_REASON_COLUMN,
    MDR_PARENT_PARENT_CODE_COLUMN,
    MDR_PARENT_PARENT_TERM_COLUMN,
    MDR_PARENT_PARENT_TTY_COLUMN,
    "any_codes",
    "any_strings",
]
DEFAULT_SNOMED_BROADER_MIN_SCORE = 0.60
DEFAULT_SNOMED_BROADER_CANDIDATE_LIMIT = 16
TEXT_LOOKUP_CACHE_VERSION = 3
LOCAL_UMLS_QUERY_SYNONYM_MIN_TOKEN_LENGTH = 7
LOCAL_UMLS_QUERY_SYNONYM_MIN_REPLACEMENT_LENGTH = 4
LOCAL_UMLS_QUERY_SYNONYM_UMLS_MAX_PER_TOKEN = 3
LOCAL_UMLS_QUERY_SYNONYM_GENERAL_MAX_PER_TOKEN = 2
LOCAL_UMLS_QUERY_MAX_VARIANTS = 16
LOCAL_UMLS_ALLOWED_SNOMED_CLASSES = {
    "Clinical Finding",
    "Disorder",
    "Procedure",
}
BRITISH_TO_AMERICAN_QUERY_REPLACEMENTS = (
    (r"\bhaemoglobin\b", "hemoglobin"),
    (r"\bhaematocrit\b", "hematocrit"),
    (r"\boedema\b", "edema"),
    (r"\bfoetal\b", "fetal"),
    (r"\bpaediatric\b", "pediatric"),
    (r"\banaemia\b", "anemia"),
    (r"\btumour\b", "tumor"),
    (r"\boesophageal\b", "esophageal"),
    (r"\bdiarrhoea\b", "diarrhea"),
)
GENERAL_THESAURUS_QUERY_SYNONYMS = {
    "abnormal": ("irregular", "atypical"),
    "coldness": ("cold", "chill"),
    "discomfort": ("pain", "unease"),
    "disturbance": ("disorder", "problem"),
    "fluctuation": ("variation", "instability"),
    "impairment": ("disorder", "loss"),
    "independence": ("autonomy",),
    "interrupted": ("stopped", "disrupted"),
    "sensitive": ("sensitivity", "reactive"),
    "sensitivity": ("sensitive", "reactivity"),
    "streaking": ("streak",),
    "storage": ("preservation",),
    "therapeutic": ("treatment",),
    "warmth": ("heat", "warming"),
    "wasting": ("atrophy",),
}
MANUAL_MDR_PARENT_FALLBACKS = {}
MANUAL_MDR_PARENT_FALLBACKS_BY_TERM = {}
MANUAL_DIRECT_MEDDRA_MAP_ALIASES = {}
MANUAL_DIRECT_MEDDRA_MAP_ALIASES_BY_TERM = {}
MANUAL_PREFERRED_SNOMED_OVERRIDES = {}
MANUAL_PREFERRED_SNOMED_OVERRIDES_BY_TERM = {}


def populate_manual_preferred_snomed_overrides(manual_review_map):
    preferred_overrides = {}
    preferred_overrides_by_term = {}
    for code, record in manual_review_map.items():
        target_vocab = (record.get("manual_target_vocab") or "SNOMEDCT").strip() or "SNOMEDCT"
        target_code = (record.get("manual_target_code") or "").strip()
        if target_vocab != "SNOMEDCT" or not target_code:
            continue
        preferred_overrides[code] = target_code
        term = norm_text(record.get("meddra_name") or record.get("manual_drugs") or "")
        if term and term not in preferred_overrides_by_term:
            preferred_overrides_by_term[term] = target_code
    return preferred_overrides, preferred_overrides_by_term


def mapping_quality_rating_from_score(score_value):
    text = str(score_value or "").strip()
    if not text:
        return ""
    try:
        score = float(text)
    except ValueError:
        return ""
    score = max(0.0, min(score, 1.0))
    return str(max(1, min(10, int(math.ceil(score * 10)))))


LAB_QUALITATIVE_RESULT_TOKENS = {
    "abnormal",
    "decreased",
    "elevated",
    "high",
    "increased",
    "low",
    "negative",
    "positive",
    "raised",
    "reduced",
}
LAB_CONTEXT_PATTERNS = (
    r"\btest\b",
    r"\bpanel\b",
    r"\bassay\b",
    r"\bcount\b",
    r"\blevel\b",
    r"\bmeasurement\b",
    r"\bfunction\b",
    r"\bbilirubin\b",
    r"\bcholesterol\b",
    r"\bcreatinine\b",
    r"\benzyme\b",
    r"\bglucose\b",
    r"\bhaemoglobin\b",
    r"\bhemoglobin\b",
    r"\bhaematocrit\b",
    r"\bhematocrit\b",
    r"\bliver\b",
    r"\bplatelet\b",
    r"\bpotassium\b",
    r"\bsodium\b",
    r"\btriglyceride\b",
)
ADMINISTRATIVE_STATUS_PATTERNS = (
    r"\badministration error\b",
    r"\bdevice issue\b",
    r"\berror\b",
    r"\bincorrect\b",
    r"\bmedication prescribed in error\b",
    r"\boff label\b",
    r"\bomission\b",
    r"\boverdose\b",
    r"\bproduct issue\b",
    r"\bprescription\b",
    r"\bunderdose\b",
    r"\bwrong\b",
)


def is_pipe_composite_term(effect_name):
    return "|" in (effect_name or "")


def is_lab_qualitative_result_term(effect_name):
    text = norm_text(effect_name)
    tokens = set(re.findall(r"[a-z0-9]+", text))
    if not tokens & LAB_QUALITATIVE_RESULT_TOKENS:
        return False
    return any(re.search(pattern, text) for pattern in LAB_CONTEXT_PATTERNS)


def has_increase_decrease_ambiguity(effect_name):
    tokens = set(re.findall(r"[a-z0-9]+", norm_text(effect_name)))
    return bool(tokens & {"decreased", "increased", "reduced", "raised"})


def is_administrative_status_term(effect_name):
    text = norm_text(effect_name)
    return any(re.search(pattern, text) for pattern in ADMINISTRATIVE_STATUS_PATTERNS)


def automatic_guardrail_flags(effect_name):
    flags = []
    if is_pipe_composite_term(effect_name):
        flags.append("complex_pipe_source")
    if is_lab_qualitative_result_term(effect_name):
        flags.append("lab_qualitative_result_context")
    elif has_increase_decrease_ambiguity(effect_name):
        flags.append("increase_decrease_context_ambiguous")
    if is_administrative_status_term(effect_name):
        flags.append("administrative_status_context")
    return flags


def automatic_mapping_decision(preferred_codes, guardrail_flags):
    if "complex_pipe_source" in guardrail_flags:
        return "review_needed_complex_map"
    if preferred_codes:
        if guardrail_flags:
            return "accepted_automatic_with_warnings"
        return "accepted_automatic"
    if guardrail_flags:
        return "review_needed"
    return "no_retained_snomed_map"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Map nSIDES drug effect MedDRA codes to SNOMED using the combined coverage logic."
    )
    parser.add_argument(
        "--in",
        dest="in_path",
        default=repo_path("nSIDES for REAL-KG", "drug_effect_pairs.csv"),
        help="Input CSV path",
    )
    parser.add_argument(
        "--out",
        dest="out_path",
        default=repo_path("nSIDES for REAL-KG", "drug_effect_pairs_snomed.csv"),
        help="Output CSV path",
    )
    parser.add_argument(
        "--meddra-code-column",
        default="effect_meddra_id",
        help="Column containing the MedDRA code",
    )
    parser.add_argument(
        "--effect-name-column",
        default="effect_name",
        help="Column containing the effect name",
    )
    parser.add_argument(
        "--mrconso-cache",
        default=repo_path("outputs", "cache", "mrconso_cache.pkl.gz"),
        help="Path to cached MRCONSO synonym index",
    )
    parser.add_argument(
        "--mrconso",
        default=default_mrconso_path(),
        help="Optional MRCONSO.RRF path for MedDRA parent fallback suggestions",
    )
    parser.add_argument(
        "--mrrel",
        default=default_mrrel_path(),
        help="Optional MRREL.RRF path for MedDRA parent fallback suggestions",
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
        "--ohdsi-map-cache",
        default=repo_path("outputs", "cache", "ohdsi_meddra_snomed_map.pkl.gz"),
        help="Cache path for OHDSI MedDRA/SNOMED relationship index",
    )
    parser.add_argument(
        "--disable-medgen",
        action="store_true",
        help="Disable exact NCBI MedGen CUI/source-identifier mapping.",
    )
    parser.add_argument(
        "--medgen-id-mappings",
        default=DEFAULT_MEDGEN_ID_MAPPINGS,
        help="Local cache of NCBI MedGenIDMappings.txt.gz.",
    )
    parser.add_argument(
        "--medgen-id-mappings-url",
        default=DEFAULT_MEDGEN_ID_MAPPINGS_URL,
        help="Official NCBI URL used when the MedGen identifier mapping cache is missing.",
    )
    parser.add_argument(
        "--refresh-medgen-id-mappings",
        action="store_true",
        help="Refresh the cached weekly NCBI MedGen identifier mapping report before mapping.",
    )
    parser.add_argument(
        "--disable-mondo",
        action="store_true",
        help="Disable exact MONDO xref MedDRA-to-SNOMED mapping.",
    )
    parser.add_argument(
        "--mondo-sssom",
        action="append",
        default=None,
        help=(
            "Additional MONDO SSSOM mapping TSV to load. Only exactMatch rows are used. "
            "By default the official MONDO mappings directory is cached and loaded."
        ),
    )
    parser.add_argument(
        "--mondo-sssom-url",
        default=DEFAULT_MONDO_SSSOM_URL,
        help="Legacy aggregate MONDO SSSOM URL used if the official mappings directory is unavailable.",
    )
    parser.add_argument(
        "--mondo-obo",
        default=DEFAULT_MONDO_OBO,
        help="MONDO OBO file used to filter obsolete MONDO terms.",
    )
    parser.add_argument(
        "--mondo-obo-url",
        default=DEFAULT_MONDO_OBO_URL,
        help="URL used to download the MONDO OBO file when --mondo-obo is missing.",
    )
    parser.add_argument(
        "--refresh-mondo-obo",
        action="store_true",
        help="Refresh the cached MONDO OBO file before mapping.",
    )
    parser.add_argument(
        "--mondo-mappings-dir",
        default=DEFAULT_MONDO_MAPPINGS_DIR,
        help="Directory used to cache official MONDO SSSOM mapping TSVs.",
    )
    parser.add_argument(
        "--mondo-mappings-api-url",
        default=DEFAULT_MONDO_MAPPINGS_API_URL,
        help="GitHub API URL for the official MONDO mappings directory.",
    )
    parser.add_argument(
        "--refresh-mondo-mappings",
        action="store_true",
        help="Refresh the cached official MONDO SSSOM mapping TSVs before mapping.",
    )
    parser.add_argument(
        "--enable-hpo-xrefs",
        action="store_true",
        help="Enable HPO OBO xref expansion for MONDO exact mapping.",
    )
    parser.add_argument(
        "--hpo-obo",
        default=DEFAULT_HPO_OBO,
        help="HPO OBO file used for optional HP term xref expansion into exact MONDO xrefs.",
    )
    parser.add_argument(
        "--hpo-obo-url",
        default=DEFAULT_HPO_OBO_URL,
        help="URL used to download the HPO OBO file when --hpo-obo is missing.",
    )
    parser.add_argument(
        "--refresh-hpo-obo",
        action="store_true",
        help="Refresh the cached HPO OBO file before mapping.",
    )
    parser.add_argument(
        "--snapshot-root",
        default=default_snomed_snapshot_root(),
        help="SNOMED CT RF2 Snapshot root directory for candidate generation",
    )
    parser.add_argument(
        "--concept-synonym",
        default=repo_path("data", "reference", "ohdsi", "CONCEPT_SYNONYM.csv"),
        help="Path to OHDSI CONCEPT_SYNONYM.csv",
    )
    parser.add_argument(
        "--candidate-cache",
        default=repo_path("outputs", "cache", "snomed_suggestion_candidates.pkl.gz"),
        help="Cache path for SNOMED suggestion candidate index",
    )
    parser.add_argument(
        "--mdr-parent-cache-dir",
        default=repo_path("outputs", "cache"),
        help="Directory for cached MedDRA parent indexes",
    )
    parser.add_argument(
        "--mdr-parent-min-score",
        type=float,
        default=0.75,
        help="Minimum score required to retain a MedDRA parent fallback suggestion",
    )
    parser.add_argument(
        "--snomed-broader-min-score",
        type=float,
        default=DEFAULT_SNOMED_BROADER_MIN_SCORE,
        help="Minimum score required to retain a broader SNOMED concept for an otherwise unmapped term.",
    )
    parser.add_argument(
        "--snomed-broader-candidate-limit",
        type=int,
        default=DEFAULT_SNOMED_BROADER_CANDIDATE_LIMIT,
        help="Number of lexical SNOMED candidates to inspect when choosing a broader concept fallback.",
    )
    parser.add_argument(
        "--local-umls-search-url",
        default=DEFAULT_LOCAL_UMLS_SEARCH_URL,
        help="Local UMLS search endpoint used as an additional direct SNOMED mapping source.",
    )
    parser.add_argument(
        "--local-umls-search-limit",
        type=int,
        default=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT,
        help="Maximum number of local UMLS search results to inspect per effect term.",
    )
    parser.add_argument(
        "--local-umls-search-timeout",
        type=float,
        default=2.0,
        help="Timeout in seconds for local UMLS search requests.",
    )
    parser.add_argument(
        "--manual-mapping-xlsx",
        default=DEFAULT_MANUAL_WORKBOOK,
        help="Manual FAERS MedDRA-to-SNOMED workbook used to seed the mapper.",
    )
    parser.add_argument(
        "--manual-review-overrides",
        default=DEFAULT_MANUAL_REVIEW_OVERRIDES,
        help="CSV of manual review overrides used to correct or suppress workbook mappings.",
    )
    parser.add_argument(
        "--manual-review-cache",
        default=DEFAULT_MANUAL_REVIEW_CACHE,
        help="Cache path for the merged manual review map.",
    )
    parser.add_argument(
        "--in-delimiter",
        default=",",
        help="Input delimiter. Use '\\t' for TSV input.",
    )
    parser.add_argument(
        "--out-delimiter",
        default=",",
        help="Output delimiter. Use '\\t' for TSV output.",
    )
    return parser.parse_args()


def load_snomed_metadata(snomed_by_cui, concept_metadata_by_code):
    tty_rank = {
        "PT": 0,
        "FN": 1,
    }
    name_by_code = {}
    lexical_forms_by_code = {}
    umls_snomed_codes = set()
    for entries in snomed_by_cui.values():
        for entry in entries:
            code = (entry.get("code") or "").strip()
            name = (entry.get("str") or "").strip()
            tty = (entry.get("tty") or "").strip()
            if not code or not name:
                continue
            umls_snomed_codes.add(code)
            lexical_forms_by_code.setdefault(code, {})[name] = "synonym"
            current = name_by_code.get(code)
            candidate_rank = (tty_rank.get(tty, 2), len(name), name)
            if current is None or candidate_rank < current[1]:
                name_by_code[code] = (name, candidate_rank)

    for code, metadata in concept_metadata_by_code.items():
        if code not in umls_snomed_codes:
            continue
        if (metadata.get("standard_concept") or "").strip() != "S":
            continue
        if (metadata.get("invalid_reason") or "").strip():
            continue
        concept_name = (metadata.get("concept_name") or "").strip()
        if concept_name:
            name_by_code[code] = (concept_name, (-1, len(concept_name), concept_name))
            lexical_forms_by_code.setdefault(code, {})[concept_name] = "preferred"
    return (
        {code: value[0] for code, value in name_by_code.items()},
        {
            code: tuple(sorted(form_map.items()))
            for code, form_map in lexical_forms_by_code.items()
        },
        umls_snomed_codes,
    )


def select_preferred_codes(effect_name, method_codes, lexical_forms_by_code, mdr_sense_codes=None):
    """Prefer the UMLS MedDRA/SNOMED same-CUI set; use other sources only when it is absent."""
    mdr_sense_codes = set(mdr_sense_codes or ())
    if mdr_sense_codes:
        umls_cui_methods = {
            "cui": mdr_sense_codes,
            "string": set(),
            "meddra_map": set(),
            "snomed_map": set(),
            "ohdsi": set(),
            "medgen": set(),
            "mondo": set(),
            "umls_api": set(),
        }
        return preferred_mapping_codes(
            effect_name,
            umls_cui_methods,
            lexical_forms_by_code,
            None,
        )
    return preferred_mapping_codes(
        effect_name,
        method_codes,
        lexical_forms_by_code,
        None,
    )


def umls_snomed_name_by_code(snomed_by_cui):
    tty_rank = {
        "PT": 0,
        "FN": 1,
        "SY": 2,
        "SYGB": 3,
    }
    ranked_names = {}
    for entries in snomed_by_cui.values():
        for entry in entries:
            code = (entry.get("code") or "").strip()
            name = (entry.get("str") or "").strip()
            tty = (entry.get("tty") or "").strip()
            if not code or not name:
                continue
            rank = (tty_rank.get(tty, 4), len(name), name)
            current = ranked_names.get(code)
            if current is None or rank < current[1]:
                ranked_names[code] = (name, rank)
    return {code: value[0] for code, value in ranked_names.items()}


def prepare_manual_review_map(manual_records, umls_snomed_names, name_by_code):
    prepared = {}
    for code, record in manual_records.items():
        manual_target_vocab = (record.get("manual_target_vocab") or "SNOMEDCT").strip() or "SNOMEDCT"
        manual_target_code = (record.get("manual_target_code") or "").strip()
        manual_target_name = (record.get("manual_target_name") or "").strip()
        manual_target_in_umls = bool(
            manual_target_vocab == "SNOMEDCT"
            and manual_target_code
            and manual_target_code in umls_snomed_names
        )
        if manual_target_vocab == "SNOMEDCT" and manual_target_code:
            target_name = manual_target_name or umls_snomed_names.get(manual_target_code, "")
            if target_name:
                name_by_code.setdefault(manual_target_code, target_name)
        prepared[code] = {
            **record,
            "manual_target_vocab": manual_target_vocab,
            "manual_target_code": manual_target_code,
            "manual_target_in_umls": manual_target_in_umls,
        }
    return prepared


def canonical_standard_snomed_code(code, known_snomed_codes, standard_replacement_by_code=None):
    code = (code or "").strip()
    if not code:
        return ""
    if code in known_snomed_codes:
        return code
    replacement = (standard_replacement_by_code or {}).get(code, "").strip()
    if replacement in known_snomed_codes:
        return replacement
    return ""


def format_code_names(codes, name_by_code):
    if not codes:
        return ""
    ordered = sorted(codes, key=lambda code: (len(code), code))
    return ", ".join(name_by_code.get(code, code) for code in ordered)


def unique_codes(value):
    return {
        part.strip()
        for part in re.split(r"\s*[,|]\s*", value or "")
        if part.strip()
    }


def union_codes(*groups):
    combined = set()
    for group in groups:
        combined.update(group or ())
    return combined


def output_fieldnames(existing_fieldnames):
    fieldnames = list(existing_fieldnames or [])
    for column_name in NEW_COLUMNS:
        if column_name not in fieldnames:
            fieldnames.append(column_name)
    return fieldnames


def manual_meddra_parent_fallback(effect_code, effect_name):
    code = str(effect_code or "").strip()
    fallback = MANUAL_MDR_PARENT_FALLBACKS.get(code)
    if fallback:
        return dict(fallback)
    return dict(MANUAL_MDR_PARENT_FALLBACKS_BY_TERM.get(norm_text(effect_name), {})) or None


def manual_direct_meddra_map_alias(effect_code, effect_name):
    code = str(effect_code or "").strip()
    alias = MANUAL_DIRECT_MEDDRA_MAP_ALIASES.get(code)
    if alias:
        return dict(alias)
    return dict(MANUAL_DIRECT_MEDDRA_MAP_ALIASES_BY_TERM.get(norm_text(effect_name), {})) or None


def manual_preferred_snomed_override(effect_code, effect_name):
    code = str(effect_code or "").strip()
    if code in MANUAL_PREFERRED_SNOMED_OVERRIDES:
        return MANUAL_PREFERRED_SNOMED_OVERRIDES[code]
    return MANUAL_PREFERRED_SNOMED_OVERRIDES_BY_TERM.get(norm_text(effect_name), "")


def review_decision(manual_review_record):
    target_vocab = (
        (manual_review_record or {}).get("target_vocab")
        or (manual_review_record or {}).get("manual_target_vocab")
        or "SNOMEDCT"
    ).strip() or "SNOMEDCT"
    target_code = (
        (manual_review_record or {}).get("target_code")
        or (manual_review_record or {}).get("manual_target_code")
        or ""
    ).strip()
    equivalency = (
        (manual_review_record or {}).get("equivalency")
        or (manual_review_record or {}).get("manual_review_equivalency")
        or ""
    ).strip()

    if target_vocab != "SNOMEDCT":
        return "manual_review_wrong_vocabulary", target_vocab, set(), "none", "0.00"
    if not target_code or equivalency.lower() == "no map":
        return "manual_review_no_map", target_vocab, set(), "none", "0.00"
    return "accepted_manual_review", target_vocab, {target_code}, "high", "0.97"


def lookup_map_backed_codes(
    mdr_code,
    effect_name,
    mdr_to_snomed_meddra_map,
    mdr_to_snomed_snomed_map,
    mdr_to_snomed_ohdsi,
):
    meddra_map_codes = set(mdr_to_snomed_meddra_map.get(mdr_code, set()))
    snomed_map_codes = set(mdr_to_snomed_snomed_map.get(mdr_code, set()))
    ohdsi_relationship_codes = mdr_to_snomed_ohdsi.get(
        mdr_code, empty_ohdsi_relationship_sets()
    )
    if meddra_map_codes or snomed_map_codes or union_ohdsi_codes(ohdsi_relationship_codes):
        return meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, None

    alias = manual_direct_meddra_map_alias(mdr_code, effect_name)
    if alias:
        alias_code = alias["code"]
        meddra_map_codes = set(mdr_to_snomed_meddra_map.get(alias_code, set()))
        snomed_map_codes = set(mdr_to_snomed_snomed_map.get(alias_code, set()))
        ohdsi_relationship_codes = mdr_to_snomed_ohdsi.get(
            alias_code, empty_ohdsi_relationship_sets()
        )
        if meddra_map_codes or snomed_map_codes or union_ohdsi_codes(ohdsi_relationship_codes):
            return meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, None

    fallback = manual_meddra_parent_fallback(mdr_code, effect_name)
    if not fallback:
        return meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, None

    parent_code = fallback["parent_code"]
    meddra_map_codes = set(mdr_to_snomed_meddra_map.get(parent_code, set()))
    snomed_map_codes = set(mdr_to_snomed_snomed_map.get(parent_code, set()))
    ohdsi_relationship_codes = mdr_to_snomed_ohdsi.get(
        parent_code, empty_ohdsi_relationship_sets()
    )
    if not (meddra_map_codes or snomed_map_codes or union_ohdsi_codes(ohdsi_relationship_codes)):
        return set(), set(), empty_ohdsi_relationship_sets(), None
    return meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, fallback


def existing_mdr_parent_suggestion(row):
    code = (row.get(MDR_PARENT_CODE_COLUMN) or "").strip()
    if not code:
        return None
    return {
        "code": code,
        "name": (row.get(MDR_PARENT_STRING_COLUMN) or "").strip(),
        "confidence": (row.get(MDR_PARENT_CONFIDENCE_COLUMN) or "").strip(),
        "reason": (row.get(MDR_PARENT_REASON_COLUMN) or "").strip(),
        "parent_code": (row.get(MDR_PARENT_PARENT_CODE_COLUMN) or "").strip(),
        "parent_term": (row.get(MDR_PARENT_PARENT_TERM_COLUMN) or "").strip(),
        "parent_tty": (row.get(MDR_PARENT_PARENT_TTY_COLUMN) or "").strip(),
        "source": "mdr_parent",
    }


def derived_text_lookup_cache_path(mrconso_cache_path):
    cache_path = Path(mrconso_cache_path)
    cache_name = cache_path.name
    if cache_name.endswith(".pkl.gz"):
        cache_name = cache_name[: -len(".pkl.gz")]
    else:
        cache_name = cache_path.stem
    return str(cache_path.with_name(f"{cache_name}_text_lookups_v{TEXT_LOOKUP_CACHE_VERSION}.pkl.gz"))


def load_mrconso_cache_sections(cache_path):
    with gzip.open(cache_path, "rb") as f:
        index = pickle.load(f)
    term_to_cuis = index.get("term_to_cuis", {})
    snomed_by_cui = index.get("snomed_by_cui", {})
    mdr_by_cui = index.get("mdr_by_cui", {})
    if not term_to_cuis or not snomed_by_cui:
        raise SystemExit("term_to_cuis/snomed_by_cui not found in cache")
    return term_to_cuis, snomed_by_cui, mdr_by_cui


def load_mdr_sense_snomed_codes(snomed_by_cui, mdr_by_cui, known_snomed_codes):
    if not mdr_by_cui or not snomed_by_cui:
        return {}

    codes_by_mdr_code = {}
    for cui, mdr_entries in mdr_by_cui.items():
        snomed_codes = {
            entry.get("code")
            for entry in snomed_by_cui.get(cui, [])
            if entry.get("code") in known_snomed_codes
        }
        if not snomed_codes:
            continue
        for mdr_entry in mdr_entries:
            mdr_code = (mdr_entry.get("code") or "").strip()
            if not mdr_code:
                continue
            codes_by_mdr_code.setdefault(mdr_code, set()).update(snomed_codes)
    return codes_by_mdr_code


def build_lexical_lookup(index):
    lexical_index = {}
    for term, values in index.items():
        lexical_term = lexical_lookup_key(term)
        if not lexical_term:
            continue
        lexical_index.setdefault(lexical_term, set()).update(values)
    return lexical_index


def build_token_set_lookup(index):
    token_set_index = {}
    for term, values in index.items():
        token_set_term = lexical_token_set_key(term)
        if not token_set_term:
            continue
        token_set_index.setdefault(token_set_term, set()).update(values)
    return token_set_index


def load_text_lookup_indexes_cached(
    cache_path,
    dependency_paths,
    term_to_cuis,
    snomed_by_cui,
    known_snomed_codes,
):
    payload = load_or_build_gzip_pickle(
        cache_path,
        dependency_paths,
        lambda: {
            "snomed_string_codes": build_snomed_string_codes(
                term_to_cuis,
                snomed_by_cui,
                known_snomed_codes,
            ),
            "lexical_term_to_cuis": build_lexical_lookup(term_to_cuis),
            "token_set_term_to_cuis": build_token_set_lookup(term_to_cuis),
        },
    )
    snomed_string_codes = payload["snomed_string_codes"]
    return (
        snomed_string_codes,
        payload["lexical_term_to_cuis"],
        build_lexical_lookup(snomed_string_codes),
        payload["token_set_term_to_cuis"],
        build_token_set_lookup(snomed_string_codes),
    )


def default_local_umls_query_synonym_cache_path():
    return repo_path("outputs", "cache", "umls_long_word_query_synonyms.pkl.gz")


def normalized_query_variant_token(token):
    return re.sub(r"^[^a-z0-9]+|[^a-z0-9]+$", "", (token or "").lower())


def query_synonym_surface_token(token, min_length=LOCAL_UMLS_QUERY_SYNONYM_MIN_TOKEN_LENGTH):
    normalized = re.sub(r"[^a-z0-9]+", "", (token or "").lower())
    if len(normalized) < int(min_length or 0):
        return ""
    return normalized


def query_synonym_token_key(token):
    normalized = normalized_query_variant_token(token)
    if not normalized:
        return ""
    return light_stem_token(normalized)


@lru_cache(maxsize=8)
def load_umls_long_word_query_synonyms(mrconso_path):
    mrconso = Path(mrconso_path).expanduser() if mrconso_path else None
    if mrconso is None or not mrconso.exists():
        return {}
    cache_path = default_local_umls_query_synonym_cache_path()

    def build():
        configure_csv_limits()
        by_cui = defaultdict(set)
        with mrconso.open("r", encoding="latin-1", errors="replace", newline="") as handle:
            reader = csv.reader(handle, delimiter="|")
            for row in reader:
                if len(row) < 17:
                    continue
                if row[1] != "ENG":
                    continue
                if row[16] and row[16] != "N":
                    continue
                cui = (row[0] or "").strip()
                term = query_synonym_surface_token(
                    row[14] or "",
                    min_length=LOCAL_UMLS_QUERY_SYNONYM_MIN_REPLACEMENT_LENGTH,
                )
                if not cui or not term:
                    continue
                by_cui[cui].add(term)

        synonym_counts = defaultdict(Counter)
        for terms in by_cui.values():
            if len(terms) < 2:
                continue
            for source in terms:
                if not query_synonym_surface_token(source):
                    continue
                source_key = query_synonym_token_key(source)
                if not source_key:
                    continue
                for target in terms:
                    if target == source:
                        continue
                    synonym_counts[source_key][target] += 1

        return {
            "synonyms": {
                key: [
                    token
                    for token, _count in sorted(
                        counts.items(),
                        key=lambda item: (-item[1], abs(len(item[0]) - len(key)), item[0]),
                    )[:LOCAL_UMLS_QUERY_SYNONYM_UMLS_MAX_PER_TOKEN]
                ]
                for key, counts in synonym_counts.items()
            }
        }

    try:
        payload = load_or_build_gzip_pickle(
            cache_path,
            [str(mrconso), str(Path(__file__).resolve()), repo_path("scripts", "_light_stemming.py")],
            build,
        )
    except OSError:
        return {}
    synonyms = payload.get("synonyms") if isinstance(payload, dict) else None
    return synonyms if isinstance(synonyms, dict) else {}


def general_thesaurus_query_synonyms_for_token(token):
    key = query_synonym_token_key(token)
    if not key:
        return []
    candidates = []
    seen = set()
    for source_key in (normalized_query_variant_token(token), key):
        for synonym in GENERAL_THESAURUS_QUERY_SYNONYMS.get(source_key, ()):
            surface = query_synonym_surface_token(
                synonym,
                min_length=LOCAL_UMLS_QUERY_SYNONYM_MIN_REPLACEMENT_LENGTH,
            )
            if not surface or surface in seen:
                continue
            seen.add(surface)
            candidates.append(surface)
            if len(candidates) >= LOCAL_UMLS_QUERY_SYNONYM_GENERAL_MAX_PER_TOKEN:
                return candidates
    return candidates


def replace_query_term_token(parts, index, replacement):
    updated = list(parts)
    original = updated[index]
    if original.isupper():
        replacement = replacement.upper()
    elif original[:1].isupper():
        replacement = replacement.capitalize()
    updated[index] = replacement
    return " ".join(updated)


def american_spelling_query_term(term):
    updated = " ".join((term or "").split())
    if not updated:
        return ""
    for pattern, replacement in BRITISH_TO_AMERICAN_QUERY_REPLACEMENTS:
        updated = re.sub(pattern, replacement, updated, flags=re.IGNORECASE)
    return updated


def long_word_synonym_query_terms(effect_name, mrconso_path=""):
    normalized = " ".join((effect_name or "").split())
    if not normalized:
        return []
    parts = normalized.split()
    umls_synonyms = load_umls_long_word_query_synonyms(mrconso_path)
    variants = []
    seen = set()

    def add(term):
        term = " ".join((term or "").split())
        if not term:
            return
        key = term.lower()
        if key in seen or key == normalized.lower():
            return
        seen.add(key)
        variants.append(term)

    for index, part in enumerate(parts):
        surface = query_synonym_surface_token(part)
        if not surface:
            continue
        lookup_key = query_synonym_token_key(surface)
        if not lookup_key:
            continue
        for synonym in umls_synonyms.get(lookup_key, ()):
            add(replace_query_term_token(parts, index, synonym))
        for synonym in general_thesaurus_query_synonyms_for_token(surface):
            add(replace_query_term_token(parts, index, synonym))
            if len(parts) == 2 and index == 0 and synonym.endswith(("ity", "ness", "tion", "sion", "ment")):
                add(f"{parts[1]} {synonym}")
        if len(variants) >= LOCAL_UMLS_QUERY_MAX_VARIANTS:
            break
    return variants[:LOCAL_UMLS_QUERY_MAX_VARIANTS]


def local_umls_query_terms(effect_name, mrconso_path=""):
    terms = []
    seen = set()

    def add(term):
        term = " ".join((term or "").split())
        if not term:
            return
        key = term.lower()
        if key in seen:
            return
        seen.add(key)
        terms.append(term)

    def add_with_two_word_queries(term):
        add(term)
        parts = term.split()
        if len(parts) < 3:
            return
        for index in range(len(parts) - 1):
            add(" ".join(parts[index : index + 2]))

    add_with_two_word_queries(effect_name)
    spelling_variant = american_spelling_query_term(effect_name)
    if spelling_variant and spelling_variant.lower() != effect_name.lower():
        add_with_two_word_queries(spelling_variant)
    for variant in lookup_variant_terms(effect_name):
        add_with_two_word_queries(variant)
        spelling_variant = american_spelling_query_term(variant)
        if spelling_variant and spelling_variant.lower() != variant.lower():
            add_with_two_word_queries(spelling_variant)
    for variant in long_word_synonym_query_terms(effect_name, mrconso_path):
        add(variant)
    return terms[: max(1, LOCAL_UMLS_QUERY_MAX_VARIANTS)]


def lookup_variant_terms(effect_name):
    lower = effect_name.lower().strip()
    variants = set()

    if lower.endswith(" increased"):
        variants.add(effect_name[: -len(" increased")] + " above reference range")
    if lower.endswith(" decreased"):
        variants.add(effect_name[: -len(" decreased")] + " below reference range")
    if lower.endswith(" abnormal"):
        base = effect_name[: -len(" abnormal")]
        variants.add("Abnormal " + base)
    if lower.endswith(" test positive"):
        base = effect_name[: -len(" test positive")]
        variants.add(base + " positive")
        variants.add("Positive " + base)
    if lower.endswith(" test negative"):
        base = effect_name[: -len(" test negative")]
        variants.add(base + " negative")
        variants.add("Negative " + base)

    return [variant for variant in variants if variant and variant != effect_name]


def collect_codes_for_term(
    effect_name,
    norm_effect_name,
    lexical_effect_name,
    token_set_effect_name,
    known_snomed_codes,
    snomed_string_codes,
    lexical_snomed_string_codes,
    token_set_snomed_string_codes,
    term_to_cuis,
    lexical_term_to_cuis,
    token_set_term_to_cuis,
    snomed_by_cui,
):
    def lookup_codes(candidate_norm, candidate_lexical, candidate_token_set):
        string_codes = {
            code
            for code in snomed_string_codes.get(candidate_norm, set())
            if code in known_snomed_codes
        }
        cui_codes = set()
        for cui in term_to_cuis.get(candidate_norm, set()):
            for snomed_entry in snomed_by_cui.get(cui, []):
                code = snomed_entry.get("code")
                if code and code in known_snomed_codes:
                    cui_codes.add(code)

        if not string_codes and candidate_lexical:
            string_codes = {
                code
                for code in lexical_snomed_string_codes.get(candidate_lexical, set())
                if code in known_snomed_codes
            }
        if not cui_codes and candidate_lexical:
            for cui in lexical_term_to_cuis.get(candidate_lexical, set()):
                for snomed_entry in snomed_by_cui.get(cui, []):
                    code = snomed_entry.get("code")
                    if code and code in known_snomed_codes:
                        cui_codes.add(code)

        if not string_codes and candidate_token_set:
            string_codes = {
                code
                for code in token_set_snomed_string_codes.get(candidate_token_set, set())
                if code in known_snomed_codes
            }
        if not cui_codes and candidate_token_set:
            for cui in token_set_term_to_cuis.get(candidate_token_set, set()):
                for snomed_entry in snomed_by_cui.get(cui, []):
                    code = snomed_entry.get("code")
                    if code and code in known_snomed_codes:
                        cui_codes.add(code)

        return string_codes, cui_codes

    string_codes, cui_codes = lookup_codes(
        norm_effect_name,
        lexical_effect_name,
        token_set_effect_name,
    )
    if string_codes or cui_codes:
        return string_codes, cui_codes

    alternate_terms = []
    seen_terms = {norm_effect_name}

    def add_alternate(term):
        normalized = norm_text(term)
        if not normalized or normalized in seen_terms:
            return
        seen_terms.add(normalized)
        alternate_terms.append(term)

    spelling_variant = american_spelling_query_term(effect_name)
    if spelling_variant and norm_text(spelling_variant) != norm_effect_name:
        add_alternate(spelling_variant)
    for variant in lookup_variant_terms(effect_name):
        add_alternate(variant)
        spelling_variant = american_spelling_query_term(variant)
        if spelling_variant and norm_text(spelling_variant) != norm_text(variant):
            add_alternate(spelling_variant)

    for alternate_term in alternate_terms:
        alternate_string_codes, alternate_cui_codes = lookup_codes(
            norm_text(alternate_term),
            lexical_lookup_key(alternate_term),
            lexical_token_set_key(alternate_term),
        )
        if alternate_string_codes or alternate_cui_codes:
            return alternate_string_codes, alternate_cui_codes

    return string_codes, cui_codes


def preferred_source_name(method_codes, preferred_codes=None):
    preferred_codes = None if preferred_codes is None else set(preferred_codes)
    priorities = [
        ("manual_review", "Manual review"),
        ("cui", "UMLS CUI synonymy"),
        ("medgen", "NCBI MedGen exact CUI mapping"),
        ("string", "String match"),
        ("meddra_map", "MedDRA->SNOMED map"),
        ("snomed_map", "SNOMED->MedDRA map"),
        ("mondo", "MONDO exact xref"),
        ("umls_api", "Local UMLS search"),
        ("snomed_broader", "SNOMED broader concept fallback"),
        ("ohdsi", "OHDSI"),
    ]
    for method_key, label in priorities:
        codes = set(method_codes.get(method_key, ()) or ())
        if codes and (preferred_codes is None or codes & preferred_codes):
            return method_key, label
    return None, ""


def mapping_confidence(preferred_codes, method_codes, keep_mdr_parent_suggestion, mdr_parent_suggestion):
    if preferred_codes:
        primary_method, primary_label = preferred_source_name(method_codes, preferred_codes)
        base_scores = {
            "manual_review": 0.97,
            "meddra_map": 0.93,
            "snomed_map": 0.90,
            "medgen": 0.88,
            "mondo": 0.82,
            "ohdsi": 0.84,
            "cui": 0.86,
            "string": 0.68,
            "umls_api": 0.70,
            "snomed_broader": 0.58,
        }
        score = base_scores.get(primary_method, 0.60)
        supporting_labels = []
        for method_key, label in [
            ("cui", "UMLS CUI synonymy"),
            ("string", "String match"),
            ("meddra_map", "MedDRA->SNOMED map"),
            ("snomed_map", "SNOMED->MedDRA map"),
            ("medgen", "NCBI MedGen exact CUI mapping"),
            ("mondo", "MONDO exact xref"),
            ("ohdsi", "OHDSI"),
            ("umls_api", "Local UMLS search"),
            ("snomed_broader", "SNOMED broader concept fallback"),
        ]:
            if preferred_codes & set(method_codes.get(method_key, set())):
                supporting_labels.append(label)
        support_count = len(set(supporting_labels))
        if primary_method == "manual_review":
            basis = "Manual review override"
            if support_count > 0:
                basis += f" with {support_count} supporting source signals"
            if len(preferred_codes) > 1:
                basis += "; multiple preferred codes retained"
            else:
                basis += "; single preferred code retained"
            return "high", "0.97", basis
        score += min(max(support_count - 1, 0) * 0.03, 0.09)
        if len(preferred_codes) == 1:
            score += 0.03
        else:
            score -= 0.12
        if primary_method == "string" and support_count == 1:
            score -= 0.04
        score = max(0.0, min(score, 0.99))
        if score >= 0.85:
            label = "high"
        elif score >= 0.65:
            label = "medium"
        else:
            label = "low"
        basis = primary_label
        if support_count > 1:
            basis += f" with {support_count} supporting source signals"
        if len(preferred_codes) > 1:
            basis += "; multiple preferred codes retained"
        else:
            basis += "; single preferred code retained"
        return label, f"{score:.2f}", basis

    if keep_mdr_parent_suggestion and mdr_parent_suggestion:
        label = (mdr_parent_suggestion.get("confidence") or "low").strip() or "low"
        score_map = {
            "high": 0.68,
            "medium": 0.50,
            "low": 0.32,
        }
        score = score_map.get(label, 0.32)
        basis = "MedDRA parent fallback suggestion"
        reason = (mdr_parent_suggestion.get("reason") or "").strip()
        if reason:
            basis += f" ({reason})"
        return label, f"{score:.2f}", basis

    return "none", "0.00", "No retained MedDRA-SNOMED mapping"


def local_umls_codes_for_effect_name(
    effect_name,
    known_snomed_codes,
    name_by_code,
    concept_metadata_by_code,
    standard_replacement_by_code,
    search_url,
    limit,
    timeout_seconds,
    mrconso_path="",
):
    if not search_url or limit <= 0:
        return set()
    umls_api_codes = set()
    umls_api_candidate_names = {}
    for query_term in local_umls_query_terms(effect_name, mrconso_path):
        for umls_api_candidate in local_umls_top_snomed_candidates(
            query_term,
            search_url=search_url,
            limit=limit,
            timeout_seconds=timeout_seconds,
            max_candidates=limit,
            require_name_match=True,
        ):
            candidate_code = canonical_standard_snomed_code(
                umls_api_candidate.get("code"),
                known_snomed_codes,
                standard_replacement_by_code,
            )
            candidate_name = (umls_api_candidate.get("name") or "").strip()
            preferred_name = (name_by_code.get(candidate_code) or candidate_name).strip()
            if (
                candidate_code
                and candidate_code in known_snomed_codes
                and (
                    candidate_name_matches_term(effect_name, candidate_name)
                    or candidate_name_matches_term(effect_name, preferred_name)
                )
            ):
                umls_api_codes.add(candidate_code)
                if candidate_name:
                    umls_api_candidate_names[candidate_code] = candidate_name
    for candidate_code, candidate_name in umls_api_candidate_names.items():
        name_by_code.setdefault(candidate_code, candidate_name)
    return umls_api_codes


def require_local_umls_search_available(search_url, timeout_seconds):
    probe_term = "__map_healthcheck__"
    try:
        local_umls_top_snomed_candidates(
            probe_term,
            search_url=search_url,
            limit=1,
            timeout_seconds=timeout_seconds,
        )
    except Exception as exc:
        raise RuntimeError(f"Local UMLS search is unavailable at {search_url}") from exc


def main():
    args = parse_args()
    if not args.snapshot_root:
        raise SystemExit("SNOMED snapshot root is required; no candidate-generation fallback is allowed.")
    requirements = [
        {
            "path": args.in_path,
            "label": "Base nSIDES drug/effect CSV",
            "source_key": "derived_nsides_pairs",
            "flag": "--in",
            "note": "Build the upstream nSIDES table before running this mapping step.",
        },
        {
            "path": args.mrconso_cache,
            "label": "Cached MRCONSO synonym index",
            "source_key": "umls_mrconso",
            "flag": "--mrconso-cache",
            "note": "This cache is expected under outputs/cache/ for the current workspace.",
        },
        {
            "path": args.meddra_map,
            "label": "MedDRA -> SNOMED map CSV",
            "source_key": "meddra_snomed_map",
            "flag": "--meddra-map",
        },
        {
            "path": args.snomed_map,
            "label": "SNOMED -> MedDRA map CSV",
            "source_key": "snomed_meddra_map",
            "flag": "--snomed-map",
        },
        {"path": args.ohdsi_concept, "label": "OHDSI CONCEPT.csv", "source_key": "ohdsi_vocab", "flag": "--ohdsi-concept"},
        {
            "path": args.ohdsi_relationship,
            "label": "OHDSI CONCEPT_RELATIONSHIP.csv",
            "source_key": "ohdsi_vocab",
            "flag": "--ohdsi-relationship",
        },
    ]
    if args.snapshot_root:
        requirements.extend(
            [
                {
                    "path": args.concept_synonym,
                    "label": "OHDSI CONCEPT_SYNONYM.csv",
                    "source_key": "ohdsi_vocab",
                    "flag": "--concept-synonym",
                },
                {"path": args.mrconso, "label": "UMLS MRCONSO.RRF", "source_key": "umls_mrconso", "flag": "--mrconso"},
                {"path": args.mrrel, "label": "UMLS MRREL.RRF", "source_key": "umls_mrrel", "flag": "--mrrel"},
            ]
        )
    requirements.extend(
        [
            {
                "path": args.manual_mapping_xlsx,
                "label": "Manual MedDRA-to-SNOMED workbook",
                "source_key": "manual_review",
                "flag": "--manual-mapping-xlsx",
            },
            {
                "path": args.manual_review_overrides,
                "label": "Manual review override CSV",
                "source_key": "manual_review",
                "flag": "--manual-review-overrides",
            },
        ]
    )
    require_sources("scripts/map_drug_effect_pairs_snomed.py", requirements)
    if int(args.local_umls_search_limit or 0) > 0:
        require_local_umls_search_available(
            args.local_umls_search_url,
            float(args.local_umls_search_timeout or 2.0),
        )
    in_delimiter = args.in_delimiter.encode("utf-8").decode("unicode_escape")
    out_delimiter = args.out_delimiter.encode("utf-8").decode("unicode_escape")
    concept_metadata_by_code = load_snomed_concept_metadata(args.ohdsi_concept)
    term_to_cuis, snomed_by_cui, mdr_by_cui = load_mrconso_cache_sections(args.mrconso_cache)
    umls_snomed_names = umls_snomed_name_by_code(snomed_by_cui)
    standard_replacement_by_code = load_snomed_standard_replacement_map(
        args.ohdsi_concept,
        args.ohdsi_relationship,
        concept_metadata_by_code,
    )
    name_by_code, lexical_forms_by_code, known_snomed_codes = load_snomed_metadata(
        snomed_by_cui,
        concept_metadata_by_code,
    )
    manual_review_map = prepare_manual_review_map(
        load_manual_review_map_cached(
            args.manual_review_cache,
            args.manual_mapping_xlsx,
            args.manual_review_overrides,
        ),
        umls_snomed_names,
        name_by_code,
    )
    global MANUAL_PREFERRED_SNOMED_OVERRIDES, MANUAL_PREFERRED_SNOMED_OVERRIDES_BY_TERM
    MANUAL_PREFERRED_SNOMED_OVERRIDES, MANUAL_PREFERRED_SNOMED_OVERRIDES_BY_TERM = (
        populate_manual_preferred_snomed_overrides(manual_review_map)
    )
    mdr_sense_snomed_codes = load_mdr_sense_snomed_codes(
        snomed_by_cui,
        mdr_by_cui,
        known_snomed_codes,
    )
    mdr_to_snomed_meddra_map = load_mdr_to_snomed_from_meddra_map(args.meddra_map)
    mdr_to_snomed_snomed_map = load_mdr_to_snomed_from_snomed_map(args.snomed_map)
    mdr_to_snomed_ohdsi = load_mdr_to_snomed_from_ohdsi_cached(
        args.ohdsi_concept,
        args.ohdsi_relationship,
        args.ohdsi_map_cache,
    )
    (
        snomed_string_codes,
        lexical_term_to_cuis,
        lexical_snomed_string_codes,
        token_set_term_to_cuis,
        token_set_snomed_string_codes,
    ) = load_text_lookup_indexes_cached(
        derived_text_lookup_cache_path(args.mrconso_cache),
        [args.mrconso_cache, args.ohdsi_concept, args.ohdsi_relationship],
        term_to_cuis,
        snomed_by_cui,
        known_snomed_codes,
    )
    with open(args.in_path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.DictReader(f, delimiter=in_delimiter)
        rows = list(reader)
        fieldnames = output_fieldnames(reader.fieldnames)

    target_meddra_codes = {
        (row.get(args.meddra_code_column) or "").strip()
        for row in rows
        if (row.get(args.meddra_code_column) or "").strip()
    }
    meddra_to_mapping_cuis = collect_meddra_cuis_by_code(mdr_by_cui, target_meddra_codes)
    target_cuis = {
        cui
        for cuis in meddra_to_mapping_cuis.values()
        for cui in cuis
    }

    medgen_index = {}
    medgen_source_file = ""
    if not args.disable_medgen:
        medgen_path = ensure_medgen_id_mappings(
            args.medgen_id_mappings,
            args.medgen_id_mappings_url,
            refresh=args.refresh_medgen_id_mappings,
        )
        medgen_source_file = str(medgen_path)
        medgen_index = load_medgen_cui_index(medgen_path, target_cuis=target_cuis)

    mondo_index = {"object_to_mondo": {}, "mondo_to_objects": {}, "mapping_file_count": 0}
    cui_to_mondo_external_ids = {}
    hpo_external_ids_by_cui = {}
    medgen_external_ids_by_cui = {}
    medgen_mondo_ids_by_cui = {}
    medgen_hpo_ids_by_cui = {}
    medgen_hpo_external_ids_by_cui = {}
    if not args.disable_mondo:
        mondo_obo_path = ensure_mondo_obo(
            args.mondo_obo,
            args.mondo_obo_url,
            refresh=args.refresh_mondo_obo,
        )
        active_mondo_ids = load_active_mondo_ids(mondo_obo_path)
        mondo_mapping_paths = ensure_mondo_mapping_files(
            args.mondo_mappings_dir,
            args.mondo_mappings_api_url,
            refresh=args.refresh_mondo_mappings,
            fallback_sssom_url=args.mondo_sssom_url,
        )
        if args.mondo_sssom:
            mondo_mapping_paths.extend(Path(path) for path in args.mondo_sssom)
        mondo_index = load_mondo_exact_mapping_index(
            mondo_mapping_paths,
            active_mondo_ids=active_mondo_ids,
            active_snomed_codes=known_snomed_codes,
        )
        cui_to_mondo_external_ids, cui_to_hpo_ids = collect_umls_external_ids_by_cui(
            args.mrconso,
            target_cuis,
            mondo_index["object_to_mondo"].keys(),
        )
        (
            medgen_external_ids_by_cui,
            medgen_mondo_ids_by_cui,
            medgen_hpo_ids_by_cui,
        ) = collect_medgen_bridge_ids_by_cui(medgen_index, mondo_index)
        if args.enable_hpo_xrefs and (cui_to_hpo_ids or medgen_hpo_ids_by_cui):
            hpo_obo_path = ensure_hpo_obo(
                args.hpo_obo,
                args.hpo_obo_url,
                refresh=args.refresh_hpo_obo,
            )
            hp_to_external_ids = load_hpo_xref_external_ids(
                hpo_obo_path,
                {
                    hp_id
                    for hp_ids_by_cui in (cui_to_hpo_ids, medgen_hpo_ids_by_cui)
                    for hp_ids in hp_ids_by_cui.values()
                    for hp_id in hp_ids
                },
                mondo_index["object_to_mondo"].keys(),
            )
            hpo_external_ids_by_cui = build_hpo_external_ids_by_cui(
                cui_to_hpo_ids,
                hp_to_external_ids,
            )
            medgen_hpo_external_ids_by_cui = build_hpo_external_ids_by_cui(
                medgen_hpo_ids_by_cui,
                hp_to_external_ids,
            )

    effect_term_cache = {}
    for effect_name in sorted({(row.get(args.effect_name_column) or "").strip() for row in rows}):
        norm_effect_name = norm_text(effect_name)
        lexical_effect_name = lexical_lookup_key(effect_name)
        token_set_effect_name = lexical_token_set_key(effect_name)
        string_codes, cui_codes = collect_codes_for_term(
            effect_name,
            norm_effect_name,
            lexical_effect_name,
            token_set_effect_name,
            known_snomed_codes,
            snomed_string_codes,
            lexical_snomed_string_codes,
            token_set_snomed_string_codes,
            term_to_cuis,
            lexical_term_to_cuis,
            token_set_term_to_cuis,
            snomed_by_cui,
        )
        # Local UMLS is an additional source, not a last-resort-only lookup.
        umls_api_codes = local_umls_codes_for_effect_name(
            effect_name,
            known_snomed_codes=known_snomed_codes,
            name_by_code=name_by_code,
            concept_metadata_by_code=concept_metadata_by_code,
            standard_replacement_by_code=standard_replacement_by_code,
            search_url=args.local_umls_search_url,
            limit=args.local_umls_search_limit,
            timeout_seconds=args.local_umls_search_timeout,
            mrconso_path=args.mrconso,
        )
        effect_term_cache[effect_name] = {
            "string_codes": frozenset(string_codes),
            "cui_codes": frozenset(cui_codes),
            "umls_api_codes": frozenset(umls_api_codes),
        }

    prepared_rows = []
    for row_index, row in enumerate(rows):
        mdr_code = (row.get(args.meddra_code_column) or "").strip()
        effect_name = (row.get(args.effect_name_column) or "").strip()
        guardrail_flags = automatic_guardrail_flags(effect_name)
        base_term_data = effect_term_cache.get(effect_name, {})
        string_codes = set(base_term_data.get("string_codes", ()))
        cui_codes = set(base_term_data.get("cui_codes", ()))
        umls_api_codes = set(base_term_data.get("umls_api_codes", ()))
        mdr_sense_codes = set(mdr_sense_snomed_codes.get(mdr_code, set()))
        if mdr_sense_codes:
            string_overlap = string_codes & mdr_sense_codes
            if string_overlap:
                string_codes = string_overlap
            cui_codes = set(mdr_sense_codes)
            umls_api_overlap = umls_api_codes & mdr_sense_codes
            if umls_api_overlap:
                umls_api_codes = umls_api_overlap

        (
            meddra_map_codes,
            snomed_map_codes,
            ohdsi_relationship_codes,
            _manual_parent_fallback,
        ) = lookup_map_backed_codes(
            mdr_code,
            effect_name,
            mdr_to_snomed_meddra_map,
            mdr_to_snomed_snomed_map,
            mdr_to_snomed_ohdsi,
        )
        ohdsi_codes = union_ohdsi_codes(ohdsi_relationship_codes)
        mapping_cuis = meddra_to_mapping_cuis.get(mdr_code, set())
        medgen_mapping = empty_medgen_mapping()
        medgen_codes = set()
        if not args.disable_medgen:
            medgen_mapping = medgen_mapping_for_cuis(
                mapping_cuis,
                medgen_index,
                known_snomed_codes=known_snomed_codes,
                snomed_name_by_code=name_by_code,
                source_file=medgen_source_file,
            )
            medgen_codes = unique_codes(medgen_mapping.get("medgen_codes"))
        mondo_mapping = empty_mondo_mapping()
        mondo_codes = set()
        baseline_mondo_codes = set()
        if not args.disable_mondo:
            baseline_mondo_mapping = mondo_snomed_mapping_for_meddra(
                mdr_code,
                mapping_cuis,
                mondo_index,
                known_snomed_codes=known_snomed_codes,
                snomed_name_by_code=name_by_code,
                cui_to_external_ids=cui_to_mondo_external_ids,
                hpo_external_ids_by_cui=hpo_external_ids_by_cui,
            )
            baseline_mondo_codes = unique_codes(baseline_mondo_mapping.get("mondo_codes"))
            mondo_mapping = mondo_snomed_mapping_for_meddra(
                mdr_code,
                mapping_cuis,
                mondo_index,
                known_snomed_codes=known_snomed_codes,
                snomed_name_by_code=name_by_code,
                cui_to_external_ids=cui_to_mondo_external_ids,
                hpo_external_ids_by_cui=hpo_external_ids_by_cui,
                medgen_external_ids_by_cui=medgen_external_ids_by_cui,
                medgen_mondo_ids_by_cui=medgen_mondo_ids_by_cui,
                medgen_hpo_external_ids_by_cui=medgen_hpo_external_ids_by_cui,
                medgen_source_file=medgen_source_file,
            )
            mondo_codes = unique_codes(mondo_mapping.get("mondo_codes"))
        medgen_mondo_additional_snomed_codes = mondo_codes - baseline_mondo_codes
        non_medgen_codes = union_codes(
            string_codes,
            cui_codes,
            meddra_map_codes,
            snomed_map_codes,
            baseline_mondo_codes,
            umls_api_codes,
        )
        medgen_additional_snomed_codes = union_codes(
            medgen_codes,
            medgen_mondo_additional_snomed_codes,
        ) - non_medgen_codes
        direct_match_codes = union_codes(
            string_codes,
            cui_codes,
            meddra_map_codes,
            snomed_map_codes,
            medgen_codes,
            mondo_codes,
            umls_api_codes,
        )
        fallback_only = not direct_match_codes
        method_codes = {
            "string": string_codes,
            "cui": cui_codes,
            "meddra_map": meddra_map_codes,
            "snomed_map": snomed_map_codes,
            # OHDSI remains provenance-only. UMLS 2026AA is the terminology
            # authority and an OHDSI relationship must never retain a mapping.
            "ohdsi": set(),
            "medgen": medgen_codes,
            "mondo": mondo_codes,
            "umls_api": umls_api_codes,
            "snomed_broader": set(),
        }
        preferred_codes = select_preferred_codes(
            effect_name,
            method_codes,
            lexical_forms_by_code,
            mdr_sense_codes,
        )
        manual_preferred_code = manual_preferred_snomed_override(mdr_code, effect_name)
        if manual_preferred_code:
            preferred_codes = {manual_preferred_code}
            direct_match_codes.add(manual_preferred_code)
            method_codes["manual_review"] = {manual_preferred_code}

        manual_review_record = manual_review_map.get(mdr_code)
        manual_review_no_map = False
        if manual_review_record:
            if (
                (manual_review_record.get("manual_target_vocab") or "").strip() == "SNOMEDCT"
                and (manual_review_record.get("manual_target_code") or "").strip()
                and not manual_review_record.get("manual_target_in_umls")
            ):
                guardrail_flags.append("manual_review_target_not_in_umls")
            manual_review_decision, manual_target_vocab, manual_preferred_codes, _, _ = review_decision(
                manual_review_record
            )
            if manual_review_decision == "accepted_manual_review":
                preferred_codes = set(manual_preferred_codes)
                direct_match_codes.update(manual_preferred_codes)
                method_codes["manual_review"] = set(manual_preferred_codes)
            else:
                preferred_codes = set()
                manual_review_no_map = True
            manual_review_record = {
                **manual_review_record,
                "manual_target_vocab": manual_target_vocab,
            }
            fallback_only = False

        prepared_row = {
            "row": row,
            "mdr_code": mdr_code,
            "effect_name": effect_name,
            "string_codes": string_codes,
            "cui_codes": cui_codes,
            "meddra_map_codes": meddra_map_codes,
            "snomed_map_codes": snomed_map_codes,
            "ohdsi_codes": ohdsi_codes,
            "medgen_codes": medgen_codes,
            "medgen_mapping": medgen_mapping,
            "medgen_additional_snomed_codes": medgen_additional_snomed_codes,
            "medgen_mondo_additional_snomed_codes": medgen_mondo_additional_snomed_codes,
            "mondo_codes": mondo_codes,
            "mondo_mapping": mondo_mapping,
            "umls_api_codes": umls_api_codes,
            "direct_match_codes": direct_match_codes,
            "preferred_codes": preferred_codes,
            "method_codes": method_codes,
            "existing_mdr_parent_suggestion": existing_mdr_parent_suggestion(row),
            "fallback_only": fallback_only,
            "manual_review_record": manual_review_record,
            "manual_review_no_map": manual_review_no_map,
            "guardrail_flags": guardrail_flags,
        }
        prepared_rows.append(prepared_row)

    hierarchy_target_codes = {
        prepared["mdr_code"]
        for prepared in prepared_rows
        if prepared["fallback_only"] and not prepared["preferred_codes"] and prepared["mdr_code"]
    }
    broader_effect_names = sorted(
        {
            prepared["effect_name"]
            for prepared in prepared_rows
            if prepared["fallback_only"] and not prepared["preferred_codes"] and prepared["effect_name"]
        }
    )
    needs_snomed_broader = bool(args.snapshot_root and broader_effect_names)
    needs_mdr_parent_index = bool(
        args.snapshot_root and args.mrconso and args.mrrel and hierarchy_target_codes
    )

    concepts = {}
    candidate_idf = {}
    candidate_by_token = {}
    concepts_by_code = {}
    if args.snapshot_root and (needs_mdr_parent_index or needs_snomed_broader):
        concepts, candidate_idf, candidate_by_token = load_snomed_candidates_cached(
            args.snapshot_root,
            args.ohdsi_concept,
            args.concept_synonym,
            args.mrconso,
            args.candidate_cache,
        )
        concepts_by_code = build_concepts_by_code(concepts)
    def cached_dependency_fallback(*paths):
        return [path for path in paths if path and Path(path).exists()]

    def safe_candidate_dependencies():
        try:
            return candidate_cache_dependencies(
                args.snapshot_root,
                args.ohdsi_concept,
                args.concept_synonym,
                args.mrconso,
            )
        except (FileNotFoundError, SystemExit):
            return cached_dependency_fallback(args.mrconso)

    mdr_parent_index = {}
    if needs_mdr_parent_index:
        mdr_parent_index = load_meddra_parent_index_cached(
            args.mrconso,
            args.mrrel,
            hierarchy_target_codes,
            concepts_by_code,
            args.mdr_parent_cache_dir,
            safe_candidate_dependencies(),
        )

    broader_candidates_by_effect = {}
    broader_target_codes = set()
    if needs_snomed_broader:
        for effect_name in broader_effect_names:
            candidates = collect_term_candidates(
                effect_name,
                concepts,
                candidate_idf,
                candidate_by_token,
                mode="best_effort",
                limit=args.snomed_broader_candidate_limit,
            )
            shortlisted = [
                {
                    "code": candidate["code"],
                    "name": candidate["name"],
                    "lexical_score": candidate["lexical_score"],
                }
                for candidate in candidates[: args.snomed_broader_candidate_limit]
            ]
            if shortlisted:
                broader_candidates_by_effect[effect_name] = shortlisted
                broader_target_codes.update(candidate["code"] for candidate in shortlisted)

    snomed_parent_index = {}
    if broader_target_codes:
        snomed_parent_index = load_snomed_parent_index_cached(
            args.snapshot_root,
            broader_target_codes,
            concepts_by_code,
            args.mdr_parent_cache_dir,
            safe_candidate_dependencies(),
        )

    with open(args.out_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter=out_delimiter)
        writer.writeheader()
        for row_index, prepared in enumerate(prepared_rows):
            row = prepared["row"]
            mdr_code = prepared["mdr_code"]
            effect_name = prepared["effect_name"]
            string_codes = prepared["string_codes"]
            cui_codes = prepared["cui_codes"]
            meddra_map_codes = prepared["meddra_map_codes"]
            snomed_map_codes = prepared["snomed_map_codes"]
            ohdsi_codes = prepared["ohdsi_codes"]
            medgen_codes = prepared["medgen_codes"]
            medgen_mapping = prepared["medgen_mapping"]
            medgen_additional_snomed_codes = prepared["medgen_additional_snomed_codes"]
            medgen_mondo_additional_snomed_codes = prepared[
                "medgen_mondo_additional_snomed_codes"
            ]
            mondo_codes = prepared["mondo_codes"]
            mondo_mapping = prepared["mondo_mapping"]
            umls_api_codes = prepared["umls_api_codes"]
            direct_match_codes = prepared["direct_match_codes"]
            method_codes = prepared["method_codes"]
            preferred_codes = set(prepared["preferred_codes"])
            existing_parent_suggestion = prepared["existing_mdr_parent_suggestion"]
            fallback_only = prepared["fallback_only"]
            manual_review_record = prepared.get("manual_review_record")
            manual_review_no_map = bool(prepared.get("manual_review_no_map"))
            guardrail_flags = list(prepared["guardrail_flags"])

            snomed_broader_suggestion = None
            keep_snomed_broader_suggestion = False
            if fallback_only and not preferred_codes and snomed_parent_index:
                snomed_broader_suggestion = suggest_from_snomed_broader(
                    effect_name,
                    broader_candidates_by_effect.get(effect_name, ()),
                    snomed_parent_index,
                    concepts_by_code,
                    candidate_idf,
                )
            keep_snomed_broader_suggestion = (
                snomed_broader_suggestion
                and snomed_broader_suggestion.get("source") == "snomed_broader"
                and float(snomed_broader_suggestion.get("score") or 0.0) >= args.snomed_broader_min_score
            )
            snomed_broader_codes = set()
            if keep_snomed_broader_suggestion:
                snomed_broader_codes = {snomed_broader_suggestion["code"]}
                method_codes["snomed_broader"] = set(snomed_broader_codes)

            any_codes = union_codes(
                string_codes,
                cui_codes,
                meddra_map_codes,
                snomed_map_codes,
                medgen_codes,
                mondo_codes,
                umls_api_codes,
                snomed_broader_codes,
            )
            mdr_parent_suggestion = None
            if fallback_only and not preferred_codes and mdr_parent_index and mdr_code:
                mdr_parent_suggestion = suggest_from_meddra_parents(
                    effect_name,
                    [mdr_code],
                    mdr_parent_index,
                    concepts_by_code,
                    candidate_idf,
                    row_cui_codes=cui_codes,
                    row_string_codes=string_codes,
                )
            if fallback_only and not preferred_codes and not mdr_parent_suggestion and existing_parent_suggestion:
                mdr_parent_suggestion = existing_parent_suggestion
            keep_mdr_parent_suggestion = (
                mdr_parent_suggestion
                and mdr_parent_suggestion.get("source") == "mdr_parent"
                and mdr_parent_suggestion["score"] >= args.mdr_parent_min_score
            )
            if existing_parent_suggestion and mdr_parent_suggestion == existing_parent_suggestion:
                keep_mdr_parent_suggestion = True

            mapping_decision = automatic_mapping_decision(preferred_codes, guardrail_flags)
            mapping_target_vocab = "SNOMEDCT" if preferred_codes else ""
            if manual_review_record:
                manual_review_decision, manual_target_vocab, _, _, _ = review_decision(
                    {
                        "manual_target_vocab": manual_review_record.get("manual_target_vocab", ""),
                        "manual_target_code": manual_review_record.get("manual_target_code", ""),
                        "manual_review_equivalency": manual_review_record.get(
                            "manual_review_equivalency", ""
                        ),
                    }
                )
                mapping_target_vocab = manual_target_vocab
                mapping_decision = manual_review_decision
                if manual_review_decision != "accepted_manual_review":
                    preferred_codes = set()
            elif "complex_pipe_source" in guardrail_flags:
                preferred_codes = set()
                keep_mdr_parent_suggestion = False
                mapping_target_vocab = "SNOMEDCT"
                mapping_decision = "review_needed_complex_map"
            any_codes.update(preferred_codes)

            row["string_codes"] = format_codes(string_codes)
            row["string_strings"] = format_code_names(string_codes, name_by_code)
            row["cui_codes"] = format_codes(cui_codes)
            row["cui_strings"] = format_code_names(cui_codes, name_by_code)
            row["meddra_map_codes"] = format_codes(meddra_map_codes)
            row["meddra_map_strings"] = format_code_names(meddra_map_codes, name_by_code)
            row["snomed_map_codes"] = format_codes(snomed_map_codes)
            row["snomed_map_strings"] = format_code_names(snomed_map_codes, name_by_code)
            row["ohdsi_codes"] = format_codes(ohdsi_codes)
            row["ohdsi_strings"] = format_code_names(ohdsi_codes, name_by_code)
            row.update(medgen_mapping)
            row["medgen_additional_snomed_codes"] = format_codes(
                medgen_additional_snomed_codes
            )
            row["medgen_additional_snomed_strings"] = format_code_names(
                medgen_additional_snomed_codes,
                name_by_code,
            )
            row["medgen_mondo_additional_snomed_codes"] = format_codes(
                medgen_mondo_additional_snomed_codes
            )
            row["medgen_mondo_additional_snomed_strings"] = format_code_names(
                medgen_mondo_additional_snomed_codes,
                name_by_code,
            )
            row.update(mondo_mapping)
            row["umls_api_codes"] = format_codes(umls_api_codes)
            row["umls_api_strings"] = format_code_names(umls_api_codes, name_by_code)
            row[SNOMED_BROADER_CODE_COLUMN] = format_codes(snomed_broader_codes)
            row[SNOMED_BROADER_STRING_COLUMN] = format_code_names(snomed_broader_codes, name_by_code)
            row[SNOMED_BROADER_CONFIDENCE_COLUMN] = (
                snomed_broader_suggestion["confidence"] if keep_snomed_broader_suggestion else ""
            )
            row[SNOMED_BROADER_REASON_COLUMN] = (
                snomed_broader_suggestion["reason"] if keep_snomed_broader_suggestion else ""
            )
            row[SNOMED_BROADER_CHILD_CODE_COLUMN] = (
                snomed_broader_suggestion.get("child_code", "") if keep_snomed_broader_suggestion else ""
            )
            row[SNOMED_BROADER_CHILD_STRING_COLUMN] = (
                snomed_broader_suggestion.get("child_name", "") if keep_snomed_broader_suggestion else ""
            )
            row["preferred_mapping_codes"] = format_codes(preferred_codes)
            row["preferred_mapping_strings"] = format_code_names(preferred_codes, name_by_code)
            (
                row["meddra_snomed_mapping_confidence"],
                row["meddra_snomed_mapping_confidence_score"],
                row["meddra_snomed_mapping_confidence_basis"],
            ) = mapping_confidence(
                preferred_codes,
                method_codes,
                keep_mdr_parent_suggestion,
                mdr_parent_suggestion,
            )
            if mapping_decision != "accepted_manual_review" and "complex_pipe_source" in guardrail_flags:
                row["meddra_snomed_mapping_confidence"] = "none"
                row["meddra_snomed_mapping_confidence_score"] = "0.00"
                row["meddra_snomed_mapping_confidence_basis"] = (
                    "Guardrail: pipe-delimited source string requires a complex map"
                )
            row["meddra_snomed_mapping_quality_rating"] = mapping_quality_rating_from_score(
                row["meddra_snomed_mapping_confidence_score"]
            )
            row["mapping_decision"] = mapping_decision
            row["mapping_target_vocab"] = mapping_target_vocab
            row["mapping_review_equivalency"] = (
                manual_review_record.get("manual_review_equivalency", "") if manual_review_record else ""
            )
            row["mapping_guardrail_flags"] = " | ".join(guardrail_flags)
            row["mapping_review_comment"] = (
                manual_review_record.get("manual_review_comment", "") if manual_review_record else ""
            )
            row["mapping_review_automap_issue"] = (
                manual_review_record.get("manual_review_automap_issue", "") if manual_review_record else ""
            )
            row[MDR_PARENT_CODE_COLUMN] = (
                mdr_parent_suggestion["code"] if keep_mdr_parent_suggestion else ""
            )
            row[MDR_PARENT_STRING_COLUMN] = (
                mdr_parent_suggestion["name"] if keep_mdr_parent_suggestion else ""
            )
            row[MDR_PARENT_CONFIDENCE_COLUMN] = (
                mdr_parent_suggestion["confidence"] if keep_mdr_parent_suggestion else ""
            )
            row[MDR_PARENT_REASON_COLUMN] = (
                mdr_parent_suggestion["reason"] if keep_mdr_parent_suggestion else ""
            )
            row[MDR_PARENT_PARENT_CODE_COLUMN] = (
                mdr_parent_suggestion.get("parent_code", "") if keep_mdr_parent_suggestion else ""
            )
            row[MDR_PARENT_PARENT_TERM_COLUMN] = (
                mdr_parent_suggestion.get("parent_term", "") if keep_mdr_parent_suggestion else ""
            )
            row[MDR_PARENT_PARENT_TTY_COLUMN] = (
                mdr_parent_suggestion.get("parent_tty", "") if keep_mdr_parent_suggestion else ""
            )
            row["any_codes"] = format_codes(any_codes)
            row["any_strings"] = format_code_names(any_codes, name_by_code)
            writer.writerow(row)

    print(f"Wrote {args.out_path} with {len(rows)} mapped rows.")


if __name__ == "__main__":
    main()
