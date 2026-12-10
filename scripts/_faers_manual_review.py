#!/usr/bin/env python3
import csv
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

from _cache_utils import load_or_build_gzip_pickle
from _paths import repo_path


DEFAULT_MANUAL_WORKBOOK = repo_path("manual-mapping.xlsx")
DEFAULT_MANUAL_REVIEW_OVERRIDES = repo_path(
    "data",
    "reference",
    "faers_glp1_meddra_snomed_review_overrides.csv",
)
DEFAULT_MANUAL_REVIEW_CACHE = repo_path(
    "outputs",
    "cache",
    "faers_glp1_manual_review_map.pkl.gz",
)


def _shared_strings(zip_file):
    shared_strings = []
    if "xl/sharedStrings.xml" not in zip_file.namelist():
        return shared_strings

    root = ET.fromstring(zip_file.read("xl/sharedStrings.xml"))
    ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    for si in root.findall("a:si", ns):
        shared_strings.append("".join(text.text or "" for text in si.iterfind(".//a:t", ns)))
    return shared_strings


def _cell_text(cell, shared_strings):
    cell_type = cell.attrib.get("t")
    value_ref = cell.find("a:v", {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"})
    if cell_type == "s" and value_ref is not None and value_ref.text is not None:
        index = int(value_ref.text)
        return shared_strings[index] if index < len(shared_strings) else ""
    if cell_type == "inlineStr":
        return "".join(text.text or "" for text in cell.iterfind(".//a:t", {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}))
    return value_ref.text if value_ref is not None and value_ref.text is not None else ""


def _xlsx_rows(path):
    path = Path(path)
    with zipfile.ZipFile(path) as zip_file:
        shared_strings = _shared_strings(zip_file)
        workbook = ET.fromstring(zip_file.read("xl/workbook.xml"))
        ns = {
            "a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
            "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
        }
        rels = ET.fromstring(zip_file.read("xl/_rels/workbook.xml.rels"))
        relmap = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
        first_sheet = workbook.find("a:sheets", ns)[0]
        target = relmap[first_sheet.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]]
        sheet_root = ET.fromstring(zip_file.read(f"xl/{target}"))
        for row in sheet_root.findall(".//a:row", ns):
            yield [
                _cell_text(cell, shared_strings)
                for cell in row.findall("a:c", ns)
            ]


def _normalize_text(value):
    return " ".join((value or "").strip().split())


def _build_workbook_map(workbook_path):
    manual_by_code = {}
    rows = list(_xlsx_rows(workbook_path))
    if not rows:
        return manual_by_code

    for row_number, row in enumerate(rows[1:], start=2):
        if len(row) < 6:
            continue
        drugs = _normalize_text(row[0])
        meddra_code = _normalize_text(row[1])
        meddra_name = _normalize_text(row[2])
        reason = _normalize_text(row[3])
        target_code = _normalize_text(row[4])
        target_name = _normalize_text(row[5])
        if not meddra_code:
            continue
        if meddra_code in manual_by_code:
            raise SystemExit(f"Duplicate workbook manual mapping for MedDRA code {meddra_code}")
        manual_by_code[meddra_code] = {
            "meddra_code": meddra_code,
            "meddra_name": meddra_name,
            "manual_target_vocab": "SNOMEDCT",
            "manual_target_code": target_code,
            "manual_target_name": target_name,
            "manual_source_kind": "workbook",
            "manual_source_file": Path(workbook_path).name,
            "manual_source_row": str(row_number),
            "manual_drugs": drugs,
            "manual_review_equivalency": "",
            "manual_review_comment": reason,
            "manual_review_automap_issue": "",
            "manual_no_map": not bool(target_code),
        }
    return manual_by_code


def _build_review_map(review_path):
    manual_by_code = {}
    with open(review_path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        for row_number, row in enumerate(reader, start=2):
            meddra_code = _normalize_text(row.get("meddra_code"))
            if not meddra_code:
                continue
            if meddra_code in manual_by_code:
                raise SystemExit(f"Duplicate review manual mapping for MedDRA code {meddra_code}")
            target_code = _normalize_text(row.get("reviewed_target_code"))
            manual_by_code[meddra_code] = {
                "meddra_code": meddra_code,
                "meddra_name": _normalize_text(row.get("meddra_name")),
                "manual_target_vocab": _normalize_text(row.get("reviewed_target_vocab")) or "SNOMEDCT",
                "manual_target_code": target_code,
                "manual_target_name": _normalize_text(row.get("reviewed_target_name")),
                "manual_source_kind": "review",
                "manual_source_file": Path(review_path).name,
                "manual_source_row": str(row_number),
                "manual_drugs": "",
                "manual_review_equivalency": _normalize_text(row.get("map_equivalency")),
                "manual_review_comment": _normalize_text(row.get("review_comment")),
                "manual_review_automap_issue": _normalize_text(row.get("automap_issue")),
                "manual_no_map": not bool(target_code),
            }
    return manual_by_code


def build_manual_review_map(workbook_path, review_path):
    manual_by_code = _build_workbook_map(workbook_path)
    manual_by_code.update(_build_review_map(review_path))
    return manual_by_code


def load_manual_review_map_cached(
    cache_path=DEFAULT_MANUAL_REVIEW_CACHE,
    workbook_path=DEFAULT_MANUAL_WORKBOOK,
    review_path=DEFAULT_MANUAL_REVIEW_OVERRIDES,
):
    return load_or_build_gzip_pickle(
        cache_path,
        [workbook_path, review_path, Path(__file__).resolve()],
        lambda: build_manual_review_map(workbook_path, review_path),
    )
