import csv
import gzip
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen

from _paths import repo_path


DEFAULT_MEDGEN_ID_MAPPINGS = repo_path(
    "outputs", "cache", "MedGenIDMappings.txt.gz"
)
DEFAULT_MEDGEN_ID_MAPPINGS_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pub/medgen/MedGenIDMappings.txt.gz"
)

# These MedGen rows describe associations rather than alternate identifiers for
# the disease concept.  In particular, one OMIM allelic variant can be observed
# in several distinct diseases, so treating it as an equivalence bridge merges
# those diseases into one graph component.
NON_EQUIVALENCE_MEDGEN_SOURCES = {
    "OMIM allelic variant",
    "OMIM included",
    "OMIM Phenotypic Series",
}

# Curated upstream rows that behave like associations or lexical collisions,
# not alternate identifiers for the CUI.  Keep these keyed by the complete
# source row so the rest of each MedGen concept remains usable.
NON_EQUIVALENCE_MEDGEN_ROWS = {
    # "PALE" (posttransplant acute limbic encephalitis) was conflated with
    # pallor/pale complexion under C0241137.
    ("C0241137", "Orphanet", "Orphanet_163921"),
    # General hypomagnesemia C0151723 was associated with a GARD record for the
    # narrower disorder renal hypomagnesemia 3.
    ("C0151723", "GARD", "2906"),
}

MEDGEN_OUTPUT_COLUMNS = [
    "medgen_codes",
    "medgen_strings",
    "medgen_cuis",
    "medgen_uids",
    "medgen_mondo_ids",
    "medgen_hpo_ids",
    "medgen_external_ids",
    "medgen_unverified_snomed_codes",
    "medgen_mapping_routes",
    "medgen_source_file",
]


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


def empty_medgen_mapping():
    return {column: "" for column in MEDGEN_OUTPUT_COLUMNS}


def medgen_external_id_variants(source, source_id):
    source = clean(source)
    source_id = clean(source_id)
    if not source or not source_id:
        return set()
    if source in NON_EQUIVALENCE_MEDGEN_SOURCES:
        return set()
    if source == "SNOMEDCT_US":
        return {source_id if source_id.startswith("SCTID:") else f"SCTID:{source_id}"}
    if source == "HPO":
        return {source_id if source_id.startswith("HP:") else f"HP:{source_id}"}
    if source == "MONDO":
        return {source_id if source_id.startswith("MONDO:") else f"MONDO:{source_id}"}
    if source == "MedGen":
        return {source_id if source_id.startswith("MEDGEN:") else f"MEDGEN:{source_id}"}
    if source == "MeSH":
        code = source_id.split(":", 1)[-1]
        return {f"mesh:{code}"}
    if source == "OMIM":
        code = source_id.split(":", 1)[-1]
        return {f"OMIM:{code}"}
    if source == "Orphanet":
        code = source_id.replace("Orphanet_", "").split(":", 1)[-1]
        return {f"Orphanet:{code}"}
    if source == "GARD":
        code = source_id.split(":", 1)[-1]
        variants = {f"GARD:{code}"}
        if code.isdigit():
            variants.add(f"GARD:{code.zfill(7)}")
        return variants
    return set()


def ensure_medgen_id_mappings(
    path=DEFAULT_MEDGEN_ID_MAPPINGS,
    url=DEFAULT_MEDGEN_ID_MAPPINGS_URL,
    refresh=False,
):
    """Return a local copy of NCBI's weekly MedGen identifier mapping report."""
    path = Path(path)
    if path.exists() and not refresh:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    request = Request(url, headers={"User-Agent": "faers-medgen-mapping/1.0"})
    temporary_path = None
    try:
        with urlopen(request, timeout=120) as response, NamedTemporaryFile(
            "wb", dir=path.parent, prefix=f".{path.name}.", delete=False
        ) as handle:
            temporary_path = Path(handle.name)
            while True:
                chunk = response.read(1024 * 1024)
                if not chunk:
                    break
                handle.write(chunk)
        temporary_path.replace(path)
    except Exception:
        if temporary_path and temporary_path.exists():
            temporary_path.unlink()
        raise
    return path


def _open_text(path):
    path = Path(path)
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="")
    return path.open("r", encoding="utf-8-sig", errors="replace", newline="")


def load_medgen_cui_index(path, target_cuis=None):
    """Load exact MedGen source identifiers for the requested UMLS/NCBI CUIs."""
    path = Path(path)
    targets = None if target_cuis is None else set(target_cuis)
    index = {}
    with _open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="|")
        if not reader.fieldnames:
            raise ValueError(f"MedGen identifier mapping file has no header: {path}")
        cui_field = next(
            (name for name in reader.fieldnames if clean(name).lstrip("#") == "CUI_or_CN_id"),
            None,
        )
        required = {"pref_name", "source_id", "source"}
        missing = required - set(reader.fieldnames)
        if not cui_field or missing:
            missing_fields = sorted(missing | ({"CUI_or_CN_id"} if not cui_field else set()))
            raise ValueError(
                f"MedGen identifier mapping file is missing columns {', '.join(missing_fields)}: {path}"
            )
        for row in reader:
            cui = clean(row.get(cui_field))
            if not cui or (targets is not None and cui not in targets):
                continue
            source = clean(row.get("source"))
            source_id = clean(row.get("source_id"))
            if not source or not source_id:
                continue
            if (cui, source, source_id) in NON_EQUIVALENCE_MEDGEN_ROWS:
                continue
            record = index.setdefault(
                cui,
                {
                    "pref_names": set(),
                    "snomed_codes": set(),
                    "hpo_ids": set(),
                    "mondo_ids": set(),
                    "medgen_uids": set(),
                    "external_ids": set(),
                },
            )
            pref_name = clean(row.get("pref_name"))
            if pref_name:
                record["pref_names"].add(pref_name)
            record["external_ids"].update(
                medgen_external_id_variants(source, source_id)
            )
            if source == "SNOMEDCT_US":
                record["snomed_codes"].add(source_id)
            elif source == "HPO":
                record["hpo_ids"].add(
                    source_id if source_id.startswith("HP:") else f"HP:{source_id}"
                )
            elif source == "MONDO":
                record["mondo_ids"].add(
                    source_id if source_id.startswith("MONDO:") else f"MONDO:{source_id}"
                )
            elif source == "MedGen":
                record["medgen_uids"].add(source_id)
    return index


def collect_medgen_bridge_ids_by_cui(medgen_index, mondo_index):
    """Build all MedGen cross-identifier seeds recognized by the MONDO index."""
    mondo_index = mondo_index or {}
    object_ids = set(mondo_index.get("object_to_mondo", {}))
    mondo_ids = set(mondo_index.get("mondo_to_objects", {}))
    external_ids_by_cui = {}
    mondo_ids_by_cui = {}
    hpo_ids_by_cui = {}
    for cui, record in (medgen_index or {}).items():
        external_ids = set()
        external_ids.update(set(record.get("external_ids", ())) & object_ids)
        direct_mondo_ids = set(record.get("mondo_ids", ())) & mondo_ids
        hpo_ids = set(record.get("hpo_ids", ()))
        if external_ids:
            external_ids_by_cui[cui] = external_ids
        if direct_mondo_ids:
            mondo_ids_by_cui[cui] = direct_mondo_ids
        if hpo_ids:
            hpo_ids_by_cui[cui] = hpo_ids
    return external_ids_by_cui, mondo_ids_by_cui, hpo_ids_by_cui


def medgen_mapping_for_cuis(
    cuis,
    medgen_index,
    known_snomed_codes=None,
    snomed_name_by_code=None,
    source_file=DEFAULT_MEDGEN_ID_MAPPINGS,
):
    """Return row-level exact MedGen evidence, retaining only UMLS-active SNOMED codes."""
    known_snomed_codes = None if known_snomed_codes is None else set(known_snomed_codes)
    snomed_name_by_code = snomed_name_by_code or {}
    matched_cuis = []
    raw_snomed_codes = set()
    hpo_ids = set()
    mondo_ids = set()
    medgen_uids = set()
    external_ids = set()
    routes = []
    for cui in sorted(set(cuis or ())):
        record = (medgen_index or {}).get(cui)
        if not record:
            continue
        matched_cuis.append(cui)
        for external_id in sorted(record.get("external_ids", ())):
            external_ids.add(external_id)
            routes.append(f"UMLS:{cui} -> MedGen:{external_id}")
        for code in sorted(record.get("snomed_codes", ())):
            raw_snomed_codes.add(code)
            routes.append(f"UMLS:{cui} -> MedGen:SNOMEDCT_US:{code}")
        for hpo_id in sorted(record.get("hpo_ids", ())):
            hpo_ids.add(hpo_id)
            routes.append(f"UMLS:{cui} -> MedGen:{hpo_id}")
        for mondo_id in sorted(record.get("mondo_ids", ())):
            mondo_ids.add(mondo_id)
            routes.append(f"UMLS:{cui} -> MedGen:{mondo_id}")
        for uid in sorted(record.get("medgen_uids", ())):
            medgen_uids.add(uid)
            routes.append(f"UMLS:{cui} -> MEDGEN:{uid}")

    retained_codes = (
        raw_snomed_codes
        if known_snomed_codes is None
        else raw_snomed_codes & known_snomed_codes
    )
    unverified_codes = raw_snomed_codes - retained_codes
    return {
        "medgen_codes": unique_join(sorted(retained_codes, key=lambda code: (len(code), code))),
        "medgen_strings": unique_join(
            snomed_name_by_code.get(code, code)
            for code in sorted(retained_codes, key=lambda code: (len(code), code))
        ),
        "medgen_cuis": unique_join(matched_cuis),
        "medgen_uids": unique_join(sorted(medgen_uids, key=lambda uid: (len(uid), uid))),
        "medgen_mondo_ids": unique_join(sorted(mondo_ids)),
        "medgen_hpo_ids": unique_join(sorted(hpo_ids)),
        "medgen_external_ids": unique_join(sorted(external_ids)),
        "medgen_unverified_snomed_codes": unique_join(
            sorted(unverified_codes, key=lambda code: (len(code), code))
        ),
        "medgen_mapping_routes": unique_join(routes),
        "medgen_source_file": os.path.basename(str(source_file)) if matched_cuis else "",
    }
