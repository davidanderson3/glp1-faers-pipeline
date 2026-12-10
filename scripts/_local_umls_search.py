import json
import socket
from functools import lru_cache
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

from _light_stemming import light_stem_token
from _paths import repo_path


DEFAULT_LOCAL_UMLS_SEARCH_URL = "http://localhost:3000/api/search"
DEFAULT_LOCAL_UMLS_SEARCH_LIMIT = 3
DEFAULT_LOCAL_UMLS_INCLUDE_DEFINITIONS = False
DEFAULT_LOCAL_UMLS_CACHE_PATH = repo_path("outputs", "cache", "glp1_fuzzy_umls_top3_nodef_v3.json")
LOCAL_UMLS_NAME_MATCH_STOPWORDS = {
    "a",
    "an",
    "and",
    "for",
    "in",
    "of",
    "on",
    "or",
    "the",
    "to",
    "with",
    "without",
}
LOCAL_UMLS_GENERIC_CANDIDATE_EXTRA_TOKENS = {
    light_stem_token(token)
    for token in (
        "abnormality",
        "condition",
        "disease",
        "disorder",
        "event",
        "finding",
        "reaction",
        "status",
        "symptom",
        "syndrome",
    )
}
LOCAL_UMLS_GENERIC_TERM_MISSING_TOKENS = {
    light_stem_token(token)
    for token in (
        "test",
        "tests",
    )
}


def normalize_local_umls_text(value):
    return " ".join(
        "".join(char.lower() if char.isalnum() else " " for char in (value or "")).split()
    )


def local_umls_match_tokens(value):
    return {
        light_stem_token(token)
        for token in normalize_local_umls_text(value).split()
        if token and token not in LOCAL_UMLS_NAME_MATCH_STOPWORDS
    }


def extract_snomed_candidates_from_local_payload(payload, max_results=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT):
    candidates = []
    seen = set()

    def walk(node):
        if isinstance(node, dict):
            vocab = ""
            for key in (
                "vocab",
                "vocabulary",
                "source",
                "root_source",
                "rootSource",
                "SAB",
                "sab",
                "sourceVocabulary",
                "code_system",
                "codeSystem",
                "system",
            ):
                value = node.get(key)
                if value:
                    vocab = str(value)
                    break
            if "snomed" in vocab.lower():
                code = ""
                for key in ("code", "ui", "conceptId", "concept_id", "id", "target_code", "CODE"):
                    value = node.get(key)
                    if value:
                        code = str(value).strip()
                        break
                name = ""
                for key in ("name", "display", "term", "label", "str", "STR", "preferred_name"):
                    value = node.get(key)
                    if value:
                        name = str(value).strip()
                        break
                if code and (code, name) not in seen:
                    seen.add((code, name))
                    candidates.append({"code": code, "name": name})
            for key, value in node.items():
                if key in {"related_concepts", "relatedConcepts"}:
                    continue
                walk(value)
            return
        if isinstance(node, list):
            for value in node:
                walk(value)

    if isinstance(payload, dict) and isinstance(payload.get("results"), list):
        results = payload.get("results") or []
        for result in results[: max(0, int(max_results or 0))]:
            walk(result)
        return candidates

    walk(payload)
    return candidates


def candidate_name_matches_term(term, candidate_name):
    normalized_term = normalize_local_umls_text(term)
    normalized_name = normalize_local_umls_text(candidate_name)
    if not normalized_term or not normalized_name:
        return False
    if normalized_name == normalized_term:
        return True
    collapsed_term = "".join(char for char in normalized_term if char.isalnum())
    collapsed_name = "".join(char for char in normalized_name if char.isalnum())
    if collapsed_term and collapsed_term == collapsed_name:
        return True
    term_tokens = local_umls_match_tokens(term)
    candidate_tokens = local_umls_match_tokens(candidate_name)
    if not term_tokens or not candidate_tokens:
        return False
    if term_tokens == candidate_tokens:
        return True
    if term_tokens <= candidate_tokens and (candidate_tokens - term_tokens) <= LOCAL_UMLS_GENERIC_CANDIDATE_EXTRA_TOKENS:
        return True
    if candidate_tokens <= term_tokens and (term_tokens - candidate_tokens) <= LOCAL_UMLS_GENERIC_TERM_MISSING_TOKENS:
        return True
    return False


def build_local_umls_search_url(
    term,
    search_url=DEFAULT_LOCAL_UMLS_SEARCH_URL,
    limit=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT,
    fuzzy=True,
    include_definitions=DEFAULT_LOCAL_UMLS_INCLUDE_DEFINITIONS,
):
    return f"{search_url}?{urlencode({'q': term, 'size': limit, 'limit': limit, 'fuzzy': str(bool(fuzzy)).lower(), 'include_definitions': str(bool(include_definitions)).lower()})}"


@lru_cache(maxsize=1)
def load_local_umls_candidate_cache(cache_path=DEFAULT_LOCAL_UMLS_CACHE_PATH):
    path = Path(cache_path)
    if not path.exists():
        return {}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return {}
    return payload if isinstance(payload, dict) else {}


@lru_cache(maxsize=4096)
def fetch_local_umls_snomed_candidates(
    term,
    search_url=DEFAULT_LOCAL_UMLS_SEARCH_URL,
    limit=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT,
    timeout_seconds=2.0,
    fuzzy=True,
    include_definitions=DEFAULT_LOCAL_UMLS_INCLUDE_DEFINITIONS,
):
    if not search_url:
        raise RuntimeError("Local UMLS search URL is required.")
    url = build_local_umls_search_url(
        term,
        search_url=search_url,
        limit=limit,
        fuzzy=fuzzy,
        include_definitions=include_definitions,
    )
    try:
        with urlopen(url, timeout=timeout_seconds) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except (
        HTTPError,
        URLError,
        TimeoutError,
        socket.timeout,
        json.JSONDecodeError,
        UnicodeDecodeError,
        ValueError,
    ) as exc:
        cached_candidates = load_local_umls_candidate_cache().get(term)
        if isinstance(cached_candidates, list):
            return [
                {
                    "code": str(candidate.get("code") or "").strip(),
                    "name": str(candidate.get("name") or "").strip(),
                }
                for candidate in cached_candidates
                if isinstance(candidate, dict) and (candidate.get("code") or "").strip()
            ][:limit]
        raise RuntimeError(f"Local UMLS search failed for term '{term}': {exc}") from exc
    return extract_snomed_candidates_from_local_payload(payload, max_results=limit)


def select_unique_matching_snomed_candidate(term, candidates):
    matching_candidates = [
        candidate
        for candidate in candidates
        if candidate_name_matches_term(term, candidate.get("name") or "")
    ]
    unique_codes = {
        (candidate["code"], candidate.get("name") or "")
        for candidate in matching_candidates
        if candidate.get("code")
    }
    if len(unique_codes) != 1:
        return None
    code, name = next(iter(unique_codes))
    return {"code": code, "name": name}


def select_top_matching_snomed_candidates(term, candidates, max_candidates=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT):
    matching_candidates = []
    seen_codes = set()
    for candidate in candidates:
        code = (candidate.get("code") or "").strip()
        name = (candidate.get("name") or "").strip()
        if not code or code in seen_codes:
            continue
        if not candidate_name_matches_term(term, name):
            continue
        seen_codes.add(code)
        matching_candidates.append({"code": code, "name": name})
        if len(matching_candidates) >= max_candidates:
            break
    return matching_candidates


def select_top_snomed_candidates(candidates, max_candidates=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT):
    selected_candidates = []
    seen_codes = set()
    for candidate in candidates:
        code = (candidate.get("code") or "").strip()
        name = (candidate.get("name") or "").strip()
        if not code or code in seen_codes:
            continue
        seen_codes.add(code)
        selected_candidates.append({"code": code, "name": name})
        if len(selected_candidates) >= max_candidates:
            break
    return selected_candidates


def local_umls_single_snomed_candidate(
    term,
    search_url=DEFAULT_LOCAL_UMLS_SEARCH_URL,
    limit=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT,
    timeout_seconds=2.0,
    fuzzy=True,
    include_definitions=DEFAULT_LOCAL_UMLS_INCLUDE_DEFINITIONS,
):
    return select_unique_matching_snomed_candidate(
        term,
        fetch_local_umls_snomed_candidates(
            term,
            search_url=search_url,
            limit=limit,
            timeout_seconds=timeout_seconds,
            fuzzy=fuzzy,
            include_definitions=include_definitions,
        ),
    )


def local_umls_top_snomed_candidates(
    term,
    search_url=DEFAULT_LOCAL_UMLS_SEARCH_URL,
    limit=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT,
    timeout_seconds=2.0,
    max_candidates=DEFAULT_LOCAL_UMLS_SEARCH_LIMIT,
    require_name_match=False,
    fuzzy=True,
    include_definitions=DEFAULT_LOCAL_UMLS_INCLUDE_DEFINITIONS,
):
    candidates = fetch_local_umls_snomed_candidates(
        term,
        search_url=search_url,
        limit=limit,
        timeout_seconds=timeout_seconds,
        fuzzy=fuzzy,
        include_definitions=include_definitions,
    )
    if require_name_match:
        return select_top_matching_snomed_candidates(
            term,
            candidates,
            max_candidates=max_candidates,
        )
    return select_top_snomed_candidates(
        candidates,
        max_candidates=max_candidates,
    )
