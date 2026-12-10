import os
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_SNOMED_SNAPSHOT_GLOB = "SnomedCT_*/Snapshot"
DEFAULT_UMLS_META_DIR = Path(
    os.environ.get("UMLS_META_DIR", REPO_ROOT / "data" / "external" / "umls" / "META")
)


def repo_path(*parts):
    return str(REPO_ROOT.joinpath(*parts))


def default_snomed_snapshot_root():
    direct_snapshot = REPO_ROOT / "Snapshot"
    if direct_snapshot.exists():
        return str(direct_snapshot)

    candidates = sorted(REPO_ROOT.glob(DEFAULT_SNOMED_SNAPSHOT_GLOB))
    for candidate in candidates:
        if candidate.exists():
            return str(candidate)
    return ""


def default_umls_meta_dir():
    return str(DEFAULT_UMLS_META_DIR)


def default_mrconso_path():
    return str(DEFAULT_UMLS_META_DIR / "MRCONSO.RRF")


def default_mrrel_path():
    return str(DEFAULT_UMLS_META_DIR / "MRREL.RRF")
