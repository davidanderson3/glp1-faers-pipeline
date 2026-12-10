import csv
import json
import re
from collections import deque
from pathlib import Path
from urllib.request import Request, urlopen

from _paths import repo_path


DEFAULT_MONDO_SSSOM = repo_path("outputs", "cache", "mondo.sssom.tsv")
DEFAULT_MONDO_SSSOM_URL = "https://purl.obolibrary.org/obo/mondo/mappings/mondo.sssom.tsv"
DEFAULT_MONDO_OBO = repo_path("outputs", "cache", "mondo.obo")
DEFAULT_MONDO_OBO_URL = "https://purl.obolibrary.org/obo/mondo.obo"
DEFAULT_MONDO_MAPPINGS_DIR = repo_path("outputs", "cache", "mondo_mappings")
DEFAULT_MONDO_MAPPINGS_API_URL = (
    "https://api.github.com/repos/monarch-initiative/mondo/contents/src/ontology/mappings?ref=master"
)
DEFAULT_HPO_OBO = repo_path("outputs", "cache", "hp.obo")
DEFAULT_HPO_OBO_URL = "https://purl.obolibrary.org/obo/hp.obo"

EXACT_PREDICATES = {"skos:exactMatch", "exactMatch"}

UMLS_SAB_TO_MONDO_PREFIX = {
    "DO": "DOID",
    "DOID": "DOID",
    "EFO": "EFO",
    "GARD": "GARD",
    "HPO": "HP",
    "HP": "HP",
    "ICD10": "ICD10WHO",
    "ICD10CM": "ICD10CM",
    "MDR": "MedDRA",
    "MEDDRA": "MedDRA",
    "MEDGEN": "MEDGEN",
    "MSH": "mesh",
    "MESH": "mesh",
    "NCIT": "NCIT",
    "NCI": "NCIT",
    "MONDO": "MONDO",
    "OMIM": "OMIM",
    "ORPHANET": "Orphanet",
    "ORDO": "Orphanet",
    "SNOMEDCT": "SCTID",
    "SNOMEDCT_US": "SCTID",
    "SCTID": "SCTID",
    "UMLS": "UMLS",
}

MONDO_OUTPUT_COLUMNS = [
    "mondo_codes",
    "mondo_strings",
    "mondo_ids",
    "mondo_names",
    "mondo_meddra_code",
    "mondo_mapping_sources",
    "mondo_mapping_match_ids",
    "mondo_mapping_predicates",
    "mondo_mapping_files",
]


def is_appledouble_path(path):
    return any(part.startswith("._") for part in Path(path).parts)


def clean(value):
    return (value or "").strip()


def unique_join(values):
    seen = set()
    result = []
    for value in values:
        value = clean(value)
        if not value or value in seen:
            continue
        seen.add(value)
        result.append(value)
    return " | ".join(result)


def empty_mondo_mapping():
    return {column: "" for column in MONDO_OUTPUT_COLUMNS}


def ensure_url_file(path, url, refresh=False):
    path = Path(path)
    if path.exists() and not refresh:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    request = Request(url, headers={"User-Agent": "faers-mondo-mapping/1.0"})
    with urlopen(request, timeout=120) as response, path.open("wb") as handle:
        handle.write(response.read())
    return path


def ensure_mondo_obo(path=DEFAULT_MONDO_OBO, url=DEFAULT_MONDO_OBO_URL, refresh=False):
    return ensure_url_file(path, url, refresh=refresh)


def ensure_hpo_obo(path=DEFAULT_HPO_OBO, url=DEFAULT_HPO_OBO_URL, refresh=False):
    return ensure_url_file(path, url, refresh=refresh)


def ensure_mondo_sssom(path=DEFAULT_MONDO_SSSOM, url=DEFAULT_MONDO_SSSOM_URL):
    return ensure_url_file(path, url, refresh=False)


def ensure_mondo_mapping_files(
    mapping_dir=DEFAULT_MONDO_MAPPINGS_DIR,
    api_url=DEFAULT_MONDO_MAPPINGS_API_URL,
    refresh=False,
    fallback_sssom_url=DEFAULT_MONDO_SSSOM_URL,
):
    mapping_dir = Path(mapping_dir)
    mapping_dir.mkdir(parents=True, exist_ok=True)
    existing_paths = sorted(
        path
        for path in mapping_dir.glob("*.sssom.tsv")
        if path.is_file() and not is_appledouble_path(path)
    )
    if existing_paths and not refresh:
        return existing_paths

    request = Request(api_url, headers={"User-Agent": "faers-mondo-mapping/1.0"})
    try:
        with urlopen(request, timeout=120) as response:
            manifest = json.load(response)
    except Exception:
        if existing_paths:
            return existing_paths
        return [ensure_mondo_sssom(DEFAULT_MONDO_SSSOM, fallback_sssom_url)]

    mapping_items = [
        item
        for item in manifest
        if item.get("type") == "file"
        and (item.get("name") or "").endswith(".sssom.tsv")
        and item.get("download_url")
    ]
    downloaded_paths = []
    for item in mapping_items:
        output_path = mapping_dir / item["name"]
        download_request = Request(
            item["download_url"],
            headers={"User-Agent": "faers-mondo-mapping/1.0"},
        )
        with urlopen(download_request, timeout=120) as response, output_path.open("wb") as handle:
            handle.write(response.read())
        downloaded_paths.append(output_path)

    manifest_path = mapping_dir / "manifest.json"
    with manifest_path.open("w", encoding="utf-8") as handle:
        json.dump(mapping_items, handle, indent=2, sort_keys=True)
        handle.write("\n")

    return sorted(downloaded_paths)


def load_active_mondo_ids(obo_path):
    active_ids = set()
    current = None

    def add_term(term):
        if not term or term.get("obsolete"):
            return
        mondo_id = clean(term.get("id"))
        if mondo_id.startswith("MONDO:"):
            active_ids.add(mondo_id)

    with Path(obo_path).open(encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line == "[Term]":
                add_term(current)
                current = {}
                continue
            if line.startswith("["):
                add_term(current)
                current = None
                continue
            if current is None:
                continue
            if line.startswith("id: "):
                current["id"] = line.split("id: ", 1)[1].strip()
            elif line.startswith("is_obsolete: true"):
                current["obsolete"] = True
    add_term(current)
    return active_ids


def mondo_external_id_variants(source, values):
    prefix = UMLS_SAB_TO_MONDO_PREFIX.get(clean(source))
    if not prefix:
        return set()

    variants = set()
    for value in values:
        code = clean(value)
        if not code:
            continue
        if code.startswith(f"{prefix}:"):
            variants.add(code)
        elif prefix == "mesh" and code.startswith("MESH:"):
            variants.add(f"mesh:{code.split(':', 1)[1]}")
        elif prefix == "Orphanet":
            if code.startswith("Orphanet:"):
                variants.add(code)
            elif code.startswith("Orphanet_"):
                variants.add(f"Orphanet:{code.split('_', 1)[1]}")
            else:
                variants.add(f"Orphanet:{code}")
        elif prefix == "HP" and code.startswith("HPO:"):
            variants.add(f"HP:{code.split(':', 1)[1]}")
        else:
            variants.add(f"{prefix}:{code}")
    return variants


def load_mondo_exact_mapping_index(paths, active_mondo_ids=None, active_snomed_codes=None):
    if isinstance(paths, (str, Path)):
        paths = [paths]
    paths = [Path(path) for path in paths]
    active_mondo_ids = set(active_mondo_ids or ())
    active_snomed_codes = None if active_snomed_codes is None else set(active_snomed_codes)

    object_to_mondo = {}
    mondo_to_objects = {}
    seen = set()
    loaded_paths = []

    for path in paths:
        if is_appledouble_path(path) or not path.is_file():
            continue
        loaded_paths.append(path)
        source_file = path.name
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
            for row in reader:
                predicate = clean(row.get("predicate_id"))
                if predicate not in EXACT_PREDICATES:
                    continue
                subject_id = clean(row.get("subject_id"))
                subject_label = clean(row.get("subject_label"))
                object_id = clean(row.get("object_id"))
                object_label = clean(row.get("object_label"))
                justification = clean(row.get("mapping_justification"))
                if not subject_id or not object_id:
                    continue

                if subject_id.startswith("MONDO:"):
                    mondo_id = subject_id
                    mondo_name = subject_label
                    external_id = object_id
                    external_label = object_label
                elif object_id.startswith("MONDO:"):
                    mondo_id = object_id
                    mondo_name = object_label
                    external_id = subject_id
                    external_label = subject_label
                else:
                    continue

                if active_mondo_ids and mondo_id not in active_mondo_ids:
                    continue
                if active_snomed_codes is not None and external_id.startswith("SCTID:"):
                    snomed_code = external_id.split(":", 1)[1]
                    if snomed_code not in active_snomed_codes:
                        continue

                key = (source_file, mondo_id, external_id, predicate, justification)
                if key in seen:
                    continue
                seen.add(key)

                mapping = {
                    "mondo_id": mondo_id,
                    "mondo_name": mondo_name,
                    "object_id": external_id,
                    "object_label": external_label,
                    "predicate": predicate,
                    "justification": justification,
                    "source_file": source_file,
                }
                object_to_mondo.setdefault(external_id, []).append(mapping)
                mondo_to_objects.setdefault(mondo_id, []).append(mapping)

    return {
        "object_to_mondo": object_to_mondo,
        "mondo_to_objects": mondo_to_objects,
        "mapping_file_count": len(loaded_paths),
    }


def collect_meddra_cuis_by_code(mdr_by_cui, target_meddra_codes):
    target_meddra_codes = set(target_meddra_codes or ())
    meddra_to_cuis = {}
    if not target_meddra_codes:
        return meddra_to_cuis
    for cui, entries in (mdr_by_cui or {}).items():
        for entry in entries:
            code = clean(entry.get("code"))
            if code in target_meddra_codes:
                meddra_to_cuis.setdefault(code, set()).add(cui)
    return meddra_to_cuis


def collect_umls_external_ids_by_cui(mrconso_path, target_cuis, mondo_object_ids):
    mrconso_path = Path(mrconso_path) if mrconso_path else None
    target_cuis = set(target_cuis or ())
    mondo_object_ids = set(mondo_object_ids or ())
    if not mrconso_path or not mrconso_path.exists() or not target_cuis or not mondo_object_ids:
        return {}, {}

    cui_to_external_ids = {}
    cui_to_hpo_ids = {}
    with mrconso_path.open("r", encoding="latin-1", errors="replace", newline="") as handle:
        for line in handle:
            row = line.rstrip("\n").split("|")
            if len(row) < 17:
                continue
            cui = row[0]
            if cui not in target_cuis:
                continue
            suppress = clean(row[16])
            if suppress and suppress != "N":
                continue
            sab = clean(row[11])
            external_ids = mondo_external_id_variants(sab, (row[9], row[10], row[13]))
            for external_id in external_ids:
                if external_id in mondo_object_ids:
                    cui_to_external_ids.setdefault(cui, set()).add(external_id)
                if external_id.startswith("HP:"):
                    cui_to_hpo_ids.setdefault(cui, set()).add(external_id)
    return cui_to_external_ids, cui_to_hpo_ids


def parse_hpo_xref_value(line_value):
    token = clean(line_value).split()[0] if line_value else ""
    if ":" not in token:
        return "", ""
    return token.split(":", 1)


def load_hpo_xref_links(obo_path, target_hpo_ids, mondo_object_ids):
    obo_path = Path(obo_path) if obo_path else None
    target_hpo_ids = set(target_hpo_ids or ())
    mondo_object_ids = set(mondo_object_ids or ())
    if not obo_path or not obo_path.exists() or not target_hpo_ids or not mondo_object_ids:
        return {}, {}

    hp_to_external_ids = {}
    external_id_to_hp_ids = {}
    current = None

    def add_term(term):
        if not term or term.get("obsolete"):
            return
        hp_id = clean(term.get("id"))
        if hp_id not in target_hpo_ids:
            return
        for xref in term.get("xrefs", ()):
            prefix, code = parse_hpo_xref_value(xref)
            if not prefix or not code:
                continue
            for external_id in mondo_external_id_variants(prefix, (code,)):
                if external_id in mondo_object_ids:
                    hp_to_external_ids.setdefault(hp_id, set()).add(external_id)
                    external_id_to_hp_ids.setdefault(external_id, set()).add(hp_id)

    with obo_path.open(encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line == "[Term]":
                add_term(current)
                current = {"xrefs": []}
                continue
            if line.startswith("["):
                add_term(current)
                current = None
                continue
            if current is None:
                continue
            if line.startswith("id: "):
                current["id"] = line.split("id: ", 1)[1].strip()
            elif line.startswith("is_obsolete: true"):
                current["obsolete"] = True
            elif line.startswith("xref: "):
                current["xrefs"].append(line.split("xref: ", 1)[1].strip())
    add_term(current)
    return hp_to_external_ids, external_id_to_hp_ids


def load_hpo_component_xref_links(obo_path, mondo_object_ids):
    obo_path = Path(obo_path) if obo_path else None
    mondo_object_ids = set(mondo_object_ids or ())
    if not obo_path or not obo_path.exists() or not mondo_object_ids:
        return {}, {}

    hp_to_external_ids = {}
    external_id_to_hp_ids = {}
    current = None

    def add_term(term):
        if not term or term.get("obsolete"):
            return
        hp_id = clean(term.get("id"))
        if not hp_id.startswith("HP:"):
            return
        for xref in term.get("xrefs", ()):
            prefix, code = parse_hpo_xref_value(xref)
            if not prefix or not code:
                continue
            for external_id in mondo_external_id_variants(prefix, (code,)):
                if external_id in mondo_object_ids:
                    hp_to_external_ids.setdefault(hp_id, set()).add(external_id)
                    external_id_to_hp_ids.setdefault(external_id, set()).add(hp_id)

    with obo_path.open(encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line == "[Term]":
                add_term(current)
                current = {"xrefs": []}
                continue
            if line.startswith("["):
                add_term(current)
                current = None
                continue
            if current is None:
                continue
            if line.startswith("id: "):
                current["id"] = line.split("id: ", 1)[1].strip()
            elif line.startswith("is_obsolete: true"):
                current["obsolete"] = True
            elif line.startswith("xref: "):
                current["xrefs"].append(line.split("xref: ", 1)[1].strip())
    add_term(current)
    return hp_to_external_ids, external_id_to_hp_ids


def load_hpo_xref_external_ids(obo_path, target_hpo_ids, mondo_object_ids):
    hp_to_external_ids, _ = load_hpo_xref_links(obo_path, target_hpo_ids, mondo_object_ids)
    return hp_to_external_ids


def build_hpo_external_ids_by_cui(cui_to_hpo_ids, hp_to_external_ids):
    result = {}
    for cui, hp_ids in (cui_to_hpo_ids or {}).items():
        for hp_id in hp_ids:
            for external_id in hp_to_external_ids.get(hp_id, ()):
                result.setdefault(cui, set()).add(external_id)
    return result


def mondo_component_prefixes_for_seeds(
    seed_external_ids,
    mondo_index,
    hp_to_external_ids=None,
    external_to_hp_ids=None,
):
    seed_external_ids = {clean(value) for value in (seed_external_ids or ()) if clean(value)}
    hp_to_external_ids = hp_to_external_ids or {}
    external_to_hp_ids = external_to_hp_ids or {}
    visited_external = set()
    visited_mondo = set()
    prefixes = set()
    queue = deque(("external", external_id) for external_id in sorted(seed_external_ids))

    while queue:
        kind, node = queue.popleft()
        if kind == "external":
            if node in visited_external:
                continue
            visited_external.add(node)
            prefix = node.split(":", 1)[0] if ":" in node else ""
            if prefix:
                prefixes.add(prefix)
            if prefix == "HP":
                for external_id in sorted(hp_to_external_ids.get(node, ())):
                    if external_id not in visited_external:
                        queue.append(("external", external_id))
            for hp_id in sorted(external_to_hp_ids.get(node, ())):
                if hp_id not in visited_external:
                    queue.append(("external", hp_id))
            for mapping in mondo_index["object_to_mondo"].get(node, ()):
                mondo_id = clean(mapping.get("mondo_id"))
                if mondo_id and mondo_id not in visited_mondo:
                    queue.append(("mondo", mondo_id))
        else:
            if node in visited_mondo:
                continue
            visited_mondo.add(node)
            for mapping in mondo_index["mondo_to_objects"].get(node, ()):
                external_id = clean(mapping.get("object_id"))
                if external_id and external_id not in visited_external:
                    queue.append(("external", external_id))

    return prefixes, visited_mondo, visited_external


def mondo_component_prefixes_by_source_id(records, hpo_obo_path=None):
    records = list(records or ())
    mondo_index = {"object_to_mondo": {}, "mondo_to_objects": {}}
    target_hpo_ids = set()

    for record in records:
        object_id = clean(record.get("object_id"))
        mondo_id = clean(record.get("mondo_id"))
        if not object_id or not mondo_id:
            continue
        mapping = {
            "mondo_id": mondo_id,
            "mondo_name": clean(record.get("mondo_name")),
            "object_id": object_id,
            "object_label": clean(record.get("object_label")),
            "predicate": clean(record.get("predicate_id") or record.get("predicate")),
            "justification": clean(record.get("mapping_justification") or record.get("justification")),
            "source_file": clean(record.get("mapping_file") or record.get("source_file")),
        }
        mondo_index["object_to_mondo"].setdefault(object_id, []).append(mapping)
        mondo_index["mondo_to_objects"].setdefault(mondo_id, []).append(mapping)
        if object_id.startswith("HP:"):
            target_hpo_ids.add(object_id)

    hp_to_external_ids = {}
    external_to_hp_ids = {}
    if hpo_obo_path:
        hp_to_external_ids, external_to_hp_ids = load_hpo_component_xref_links(
            ensure_hpo_obo(hpo_obo_path),
            mondo_index["object_to_mondo"].keys(),
        )

    source_prefixes_by_id = {}
    for source_id in sorted(mondo_index["object_to_mondo"]):
        prefixes, _, _ = mondo_component_prefixes_for_seeds(
            [source_id],
            mondo_index,
            hp_to_external_ids,
            external_to_hp_ids,
        )
        source_prefixes_by_id[source_id] = prefixes

    return source_prefixes_by_id


def add_mondo_hits(hits, mondo_index, match_id, source):
    mappings = mondo_index["object_to_mondo"].get(match_id, ())
    if mappings:
        for mapping in mappings:
            hits.append(
                {
                    **mapping,
                    "match_id": match_id,
                    "source": source,
                }
            )
        return
    hits.append(
        {
            "mondo_id": "",
            "mondo_name": "",
            "object_id": match_id,
            "object_label": "",
            "predicate": "",
            "justification": "",
            "source_file": "",
            "match_id": match_id,
            "source": source,
        }
    )


def add_direct_mondo_hits(hits, mondo_index, mondo_ids, source, source_file=""):
    for mondo_id in sorted(set(mondo_ids or ())):
        mappings = mondo_index.get("mondo_to_objects", {}).get(mondo_id, ())
        if not mappings:
            continue
        mondo_name = next(
            (clean(mapping.get("mondo_name")) for mapping in mappings if clean(mapping.get("mondo_name"))),
            "",
        )
        hits.append(
            {
                "mondo_id": mondo_id,
                "mondo_name": mondo_name,
                "object_id": mondo_id,
                "object_label": mondo_name,
                "predicate": "sameCUI",
                "justification": "NCBI MedGen identifier integration",
                "source_file": clean(source_file),
                "match_id": mondo_id,
                "source": source,
            }
        )


def deduplicate_hits(hits):
    seen = set()
    deduplicated = []
    for hit in hits:
        key = (
            hit.get("mondo_id", ""),
            hit.get("match_id", ""),
            hit.get("source", ""),
            hit.get("predicate", ""),
            hit.get("source_file", ""),
        )
        if key in seen:
            continue
        seen.add(key)
        deduplicated.append(hit)
    return deduplicated


def mondo_exact_hits_for_meddra_code(
    meddra_code,
    cuis,
    mondo_index,
    cui_to_external_ids=None,
    hpo_external_ids_by_cui=None,
    medgen_external_ids_by_cui=None,
    medgen_mondo_ids_by_cui=None,
    medgen_hpo_external_ids_by_cui=None,
    medgen_source_file="",
):
    meddra_code = clean(meddra_code)
    cuis = set(cuis or ())
    cui_to_external_ids = cui_to_external_ids or {}
    hpo_external_ids_by_cui = hpo_external_ids_by_cui or {}
    medgen_external_ids_by_cui = medgen_external_ids_by_cui or {}
    medgen_mondo_ids_by_cui = medgen_mondo_ids_by_cui or {}
    medgen_hpo_external_ids_by_cui = medgen_hpo_external_ids_by_cui or {}
    hits = []

    if meddra_code:
        add_mondo_hits(hits, mondo_index, f"MedDRA:{meddra_code}", "direct_meddra")

    for cui in sorted(cuis):
        add_mondo_hits(hits, mondo_index, f"UMLS:{cui}", "umls_from_meddra")
        excluded = {f"MedDRA:{meddra_code}", f"UMLS:{cui}"}
        for external_id in sorted(cui_to_external_ids.get(cui, ())):
            if external_id not in excluded:
                add_mondo_hits(hits, mondo_index, external_id, "umls_xref_from_meddra")
        for external_id in sorted(hpo_external_ids_by_cui.get(cui, ())):
            if external_id not in excluded:
                add_mondo_hits(hits, mondo_index, external_id, "hpo_xref_from_meddra")
        for external_id in sorted(medgen_external_ids_by_cui.get(cui, ())):
            if external_id not in excluded:
                add_mondo_hits(hits, mondo_index, external_id, "medgen_xref_from_meddra")
        add_direct_mondo_hits(
            hits,
            mondo_index,
            medgen_mondo_ids_by_cui.get(cui, ()),
            "medgen_mondo_from_meddra",
            source_file=medgen_source_file,
        )
        for external_id in sorted(medgen_hpo_external_ids_by_cui.get(cui, ())):
            if external_id not in excluded:
                add_mondo_hits(hits, mondo_index, external_id, "medgen_hpo_xref_from_meddra")

    return deduplicate_hits(hits)


def mondo_single_snomed_mapping_from_hits(
    meddra_code,
    hits,
    mondo_index,
    known_snomed_codes=None,
    snomed_name_by_code=None,
):
    known_snomed_codes = None if known_snomed_codes is None else set(known_snomed_codes)
    snomed_name_by_code = snomed_name_by_code or {}
    candidate_hits = []
    seen = set()
    for hit in hits:
        mondo_id = clean(hit.get("mondo_id"))
        if not mondo_id:
            continue
        for mapping in mondo_index["mondo_to_objects"].get(hit["mondo_id"], ()):
            object_id = clean(mapping.get("object_id"))
            if not object_id.startswith("SCTID:"):
                continue
            snomed_code = object_id.split(":", 1)[1]
            if known_snomed_codes is not None and snomed_code not in known_snomed_codes:
                continue
            key = (
                snomed_code,
                mapping["mondo_id"],
                mapping.get("predicate", ""),
                mapping.get("source_file", ""),
                hit.get("match_id", ""),
                hit.get("source", ""),
            )
            if key in seen:
                continue
            seen.add(key)
            candidate_hits.append(
                {
                    **hit,
                    "snomed_code": snomed_code,
                    "snomed_name": clean(mapping.get("object_label"))
                    or clean(snomed_name_by_code.get(snomed_code)),
                    "snomed_predicate": mapping.get("predicate", ""),
                    "snomed_source_file": mapping.get("source_file", ""),
                }
            )

    snomed_codes = {hit["snomed_code"] for hit in candidate_hits}
    if not hits:
        return empty_mondo_mapping()
    if len(snomed_codes) != 1:
        return {
            "mondo_codes": "",
            "mondo_strings": "",
            "mondo_ids": "",
            "mondo_names": "",
            "mondo_meddra_code": clean(meddra_code),
            "mondo_mapping_sources": unique_join(hit["source"] for hit in hits),
            "mondo_mapping_match_ids": unique_join(hit["match_id"] for hit in hits),
            "mondo_mapping_predicates": unique_join(
                list(hit.get("predicate", "") for hit in hits)
                + list(hit.get("snomed_predicate", "") for hit in hits)
            ),
            "mondo_mapping_files": unique_join(
                list(hit.get("source_file", "") for hit in hits)
                + list(hit.get("snomed_source_file", "") for hit in hits)
            ),
        }

    return {
        "mondo_codes": unique_join(hit["snomed_code"] for hit in candidate_hits),
        "mondo_strings": unique_join(hit["snomed_name"] for hit in candidate_hits),
        "mondo_ids": unique_join(hit["mondo_id"] for hit in candidate_hits),
        "mondo_names": unique_join(hit["mondo_name"] for hit in candidate_hits),
        "mondo_meddra_code": clean(meddra_code),
        "mondo_mapping_sources": unique_join(hit["source"] for hit in candidate_hits),
        "mondo_mapping_match_ids": unique_join(hit["match_id"] for hit in candidate_hits),
        "mondo_mapping_predicates": unique_join(
            list(hit["predicate"] for hit in candidate_hits)
            + list(hit["snomed_predicate"] for hit in candidate_hits)
        ),
        "mondo_mapping_files": unique_join(
            list(hit["source_file"] for hit in candidate_hits)
            + list(hit["snomed_source_file"] for hit in candidate_hits)
        ),
    }


def mondo_snomed_mapping_for_meddra(
    meddra_code,
    cuis,
    mondo_index,
    known_snomed_codes=None,
    snomed_name_by_code=None,
    cui_to_external_ids=None,
    hpo_external_ids_by_cui=None,
    medgen_external_ids_by_cui=None,
    medgen_mondo_ids_by_cui=None,
    medgen_hpo_external_ids_by_cui=None,
    medgen_source_file="",
):
    hits = mondo_exact_hits_for_meddra_code(
        meddra_code,
        cuis,
        mondo_index,
        cui_to_external_ids=cui_to_external_ids,
        hpo_external_ids_by_cui=hpo_external_ids_by_cui,
        medgen_external_ids_by_cui=medgen_external_ids_by_cui,
        medgen_mondo_ids_by_cui=medgen_mondo_ids_by_cui,
        medgen_hpo_external_ids_by_cui=medgen_hpo_external_ids_by_cui,
        medgen_source_file=medgen_source_file,
    )
    return mondo_single_snomed_mapping_from_hits(
        meddra_code,
        hits,
        mondo_index,
        known_snomed_codes=known_snomed_codes,
        snomed_name_by_code=snomed_name_by_code,
    )
