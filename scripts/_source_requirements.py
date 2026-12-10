from pathlib import Path
import sys


SOURCE_GUIDE = {
    "umls_mrconso": (
        "Obtain a licensed UMLS Metathesaurus release from NLM, extract "
        "`MRCONSO.RRF`, then pass `--mrconso /path/to/MRCONSO.RRF` or place it at the default path."
    ),
    "umls_mrrel": (
        "Obtain the same licensed UMLS release and extract `MRREL.RRF`, then pass "
        "`--mrrel /path/to/MRREL.RRF` or place it at the default path."
    ),
    "faers_ascii": (
        "Download the FDA FAERS ASCII quarterly files, extract them under "
        "`data/raw/faers_ascii_<quarter>/ASCII/`, or override the file paths with `--reac`, `--indi`, and `--drug`."
    ),
    "ohdsi_vocab": (
        "Download the OHDSI / Athena vocabulary export that includes SNOMED and MedDRA, "
        "then place the required CSVs under `data/reference/ohdsi/` or override the relevant `--concept*` flags."
    ),
    "meddra_snomed_map": (
        "Restore the licensed `MedDRA - SNOMED Map.csv` file used by this workspace, "
        "or place an equivalent local export at `data/reference/mappings/MedDRA - SNOMED Map.csv`."
    ),
    "snomed_meddra_map": (
        "Restore the licensed `SNOMED - MedDRA Map.csv` file used by this workspace, "
        "or place an equivalent local export at `data/reference/mappings/SNOMED - MedDRA Map.csv`."
    ),
    "nsides_bundle": (
        "Restore the nSIDES workspace data files under `nSIDES for REAL-KG/` "
        "including `drugs.csv`, `OFFSIDES.csv`, `product_adverse_effect.csv`, "
        "`product_to_rxnorm.csv`, and the `vocab_rxnorm_*.csv` files."
    ),
    "derived_precomputed_faers": (
        "This is a derived file. Generate it by running `python3 scripts/precompute_tables.py` "
        "after `python3 scripts/extract_drug_reac_json.py`."
    ),
    "derived_faers_pairs": (
        "This is a derived file. Generate it by running `python3 scripts/export_faers_rxcui_meddra_snomed_pairs.py`."
    ),
    "derived_nsides_pairs": (
        "This is a derived file. Build the base nSIDES table with "
        "`python3 scripts/build_drugs_label_offsides_report.py`, "
        "then generate the mapped table with `python3 scripts/map_drug_effect_pairs_snomed.py`."
    ),
    "combined_mapping_table": (
        "This is a derived file. Generate it by running `python3 scripts/rebuild_snomed_combined.py`."
    ),
    "manual_review_updates": (
        "Restore `outputs/tables/manual_review_updates.tsv` if you keep manual overrides in versioned workspace data. "
        "If you are starting fresh, create the TSV from reviewed suggestions before running the combined rebuild with "
        "manual-review application enabled, or rerun with `--skip-manual-review`."
    ),
}


def _format_missing_message(script_name, missing):
    lines = [f"Missing required inputs for {script_name}:"]
    for item in missing:
        path = Path(item["path"]).expanduser()
        lines.append(f"- {item['label']}: {path}")
        how = SOURCE_GUIDE.get(item["source_key"])
        if how:
            lines.append(f"  How to get it: {how}")
        flag = item.get("flag")
        if flag:
            lines.append(f"  Override with: {flag}")
        note = item.get("note")
        if note:
            lines.append(f"  Note: {note}")
    lines.append("See README.md: 'Getting Missing External Sources'.")
    return "\n".join(lines)


def require_sources(script_name, requirements):
    missing = []
    for item in requirements:
        path = Path(item["path"]).expanduser()
        if not path.exists():
            missing.append(item)
    if missing:
        raise SystemExit(_format_missing_message(script_name, missing))


def warn_missing_sources(script_name, requirements):
    missing = []
    for item in requirements:
        path = Path(item["path"]).expanduser()
        if not path.exists():
            missing.append(item)
    if missing:
        print(_format_missing_message(script_name, missing), file=sys.stderr)
