#!/usr/bin/env python3
import argparse
import csv
import json
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from _paths import repo_path


DEFAULT_CONFIG_PATH = repo_path("pipelines", "glp1_faers", "validation.json")
DEFAULT_MAPPED_TSV_PATH = repo_path("outputs", "tables", "faers_glp1_report_mapped.csv")
DEFAULT_MAPPED_PROVENANCE_PATH = repo_path(
    "outputs",
    "metadata",
    "glp1_target_faers_mapped.provenance.json",
)
DEFAULT_REPORT_PROVENANCE_PATH = repo_path(
    "outputs",
    "metadata",
    "glp1_target_faers_report.provenance.json",
)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Validate canonical GLP-1 FAERS mapped/report outputs before promotion."
    )
    parser.add_argument(
        "--mapped-tsv",
        default=DEFAULT_MAPPED_TSV_PATH,
        help="Mapped GLP-1 FAERS TSV to validate.",
    )
    parser.add_argument(
        "--report-html",
        default="",
        help="Optional GLP-1 FAERS HTML report to validate against the mapped TSV.",
    )
    parser.add_argument(
        "--config",
        default=DEFAULT_CONFIG_PATH,
        help="Validation config JSON path.",
    )
    parser.add_argument(
        "--mapped-provenance-out",
        default="",
        help="Optional provenance JSON path for mapped TSV validation output.",
    )
    parser.add_argument(
        "--report-provenance-out",
        default="",
        help="Optional provenance JSON path for report validation output.",
    )
    return parser.parse_args()


def load_validation_config(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def split_codes(value):
    return [
        part
        for part in re.split(r"\s*\|\s*|\s*,\s*", (value or "").strip())
        if part
    ]


def has_manual_review_disposition(row):
    decision = (row.get("mapping_decision") or "").strip()
    return decision == "accepted_manual_review" or decision.startswith("manual_review_")


def is_unmatched_row(row):
    return not (row.get("preferred_mapping_codes") or "").strip() and not has_manual_review_disposition(row)


def compute_mapped_metrics(mapped_tsv_path):
    mapped_tsv_path = Path(mapped_tsv_path)
    delimiter = "\t" if mapped_tsv_path.suffix.lower() == ".tsv" else ","
    with open(mapped_tsv_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        rows = list(reader)
        fieldnames = reader.fieldnames or []

    concept_status = {}
    for row in rows:
        concept_key = (row.get("effect_meddra_id") or "").strip()
        if not concept_key:
            continue
        status = concept_status.setdefault(
            concept_key,
            {
                "preferred_concepts": False,
                "multiple_preferred_concepts": False,
                "unmatched_concepts": False,
            },
        )
        if (row.get("preferred_mapping_codes") or "").strip():
            status["preferred_concepts"] = True
        if len(split_codes(row.get("preferred_mapping_codes"))) > 1:
            status["multiple_preferred_concepts"] = True
        if is_unmatched_row(row):
            status["unmatched_concepts"] = True

    preferred_rows = sum(
        1 for row in rows if (row.get("preferred_mapping_codes") or "").strip()
    )
    multiple_preferred_rows = sum(
        1 for row in rows if len(split_codes(row.get("preferred_mapping_codes"))) > 1
    )
    unmatched_rows = sum(1 for row in rows if is_unmatched_row(row))
    return {
        "total_rows": len(rows),
        "preferred_rows": preferred_rows,
        "multiple_preferred_rows": multiple_preferred_rows,
        "unmatched_rows": unmatched_rows,
        "total_meddra_concepts": len(concept_status),
        "preferred_concepts": sum(1 for status in concept_status.values() if status["preferred_concepts"]),
        "multiple_preferred_concepts": sum(
            1 for status in concept_status.values() if status["multiple_preferred_concepts"]
        ),
        "unmatched_concepts": sum(1 for status in concept_status.values() if status["unmatched_concepts"]),
        "fieldnames": fieldnames,
    }


def validate_mapped_metrics(metrics, config):
    errors = []
    mapped_config = config.get("mapped_tsv", {})
    required_columns = mapped_config.get("required_columns", [])
    missing_columns = [column for column in required_columns if column not in metrics["fieldnames"]]
    if missing_columns:
        errors.append(
            f"mapped TSV is missing required columns: {', '.join(sorted(missing_columns))}"
        )

    expected_total_rows = mapped_config.get("expected_total_rows")
    if expected_total_rows is not None and metrics["total_rows"] != expected_total_rows:
        errors.append(
            f"mapped TSV total_rows={metrics['total_rows']} does not match expected_total_rows={expected_total_rows}"
        )

    min_preferred_rows = mapped_config.get("min_preferred_rows")
    if min_preferred_rows is not None and metrics["preferred_rows"] < min_preferred_rows:
        errors.append(
            f"mapped TSV preferred_rows={metrics['preferred_rows']} is below min_preferred_rows={min_preferred_rows}"
        )

    max_unmatched_rows = mapped_config.get("max_unmatched_rows")
    if max_unmatched_rows is not None and metrics["unmatched_rows"] > max_unmatched_rows:
        errors.append(
            f"mapped TSV unmatched_rows={metrics['unmatched_rows']} exceeds max_unmatched_rows={max_unmatched_rows}"
        )

    max_multiple_preferred_rows = mapped_config.get("max_multiple_preferred_rows")
    if (
        max_multiple_preferred_rows is not None
        and metrics["multiple_preferred_rows"] > max_multiple_preferred_rows
    ):
        errors.append(
            "mapped TSV multiple_preferred_rows="
            f"{metrics['multiple_preferred_rows']} exceeds "
            f"max_multiple_preferred_rows={max_multiple_preferred_rows}"
        )
    return errors


def extract_report_summary_metrics(report_html):
    labels = {
        "preferred_concepts": "Preferred mappings present",
        "multiple_preferred_concepts": "Codes with multiple preferred mappings",
        "unmatched_concepts": "Unmatched",
    }
    metrics = {}
    for key, label in labels.items():
        match = re.search(
            rf"<tr><td>{re.escape(label)}</td><td>(\d+)</td>",
            report_html,
        )
        if not match:
            if key == "multiple_preferred_concepts":
                metrics[key] = 0
                continue
            return {}
        metrics[key] = int(match.group(1))
    return metrics


def validate_report_html(report_html_path, mapped_metrics, config):
    report_html = Path(report_html_path).read_text(encoding="utf-8")
    errors = []
    report_config = config.get("report_html", {})
    required_sections = report_config.get("required_sections", [])
    for section_title in required_sections:
        if section_title not in report_html:
            errors.append(f"report is missing required section: {section_title}")

    report_metrics = extract_report_summary_metrics(report_html)
    if not report_metrics:
        errors.append("report summary metrics table could not be parsed")
    else:
        for key in ("preferred_concepts", "multiple_preferred_concepts", "unmatched_concepts"):
            if report_metrics.get(key) != mapped_metrics.get(key):
                errors.append(
                    f"report {key}={report_metrics.get(key)} does not match mapped TSV {key}={mapped_metrics.get(key)}"
                )
    return errors, report_metrics


def current_git_revision():
    try:
        completed = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            check=True,
            capture_output=True,
            text=True,
        )
    except (FileNotFoundError, subprocess.CalledProcessError):
        return ""
    return completed.stdout.strip()


def write_json(path, payload):
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main():
    args = parse_args()
    config = load_validation_config(args.config)
    mapped_path = Path(args.mapped_tsv).resolve(strict=False)
    mapped_metrics = compute_mapped_metrics(mapped_path)
    mapped_errors = validate_mapped_metrics(mapped_metrics, config)

    print(
        "mapped_tsv",
        f"total_rows={mapped_metrics['total_rows']}",
        f"preferred_rows={mapped_metrics['preferred_rows']}",
        f"multiple_preferred_rows={mapped_metrics['multiple_preferred_rows']}",
        f"unmatched_rows={mapped_metrics['unmatched_rows']}",
    )

    generated_at = datetime.now(timezone.utc).isoformat()
    git_revision = current_git_revision()

    if args.mapped_provenance_out:
        write_json(
            args.mapped_provenance_out,
            {
                "artifact_type": "mapped_tsv",
                "config_path": str(Path(args.config).resolve(strict=False)),
                "generated_at": generated_at,
                "git_revision": git_revision,
                "mapped_tsv_path": str(mapped_path),
                "metrics": {
                    key: value
                    for key, value in mapped_metrics.items()
                    if key != "fieldnames"
                },
                "validation_errors": mapped_errors,
            },
        )

    report_errors = []
    report_metrics = {}
    if args.report_html:
        report_path = Path(args.report_html).resolve(strict=False)
        report_errors, report_metrics = validate_report_html(report_path, mapped_metrics, config)
        print(
            "report_html",
            f"path={report_path}",
            f"preferred_concepts={report_metrics.get('preferred_concepts', 'n/a')}",
            f"multiple_preferred_concepts={report_metrics.get('multiple_preferred_concepts', 'n/a')}",
            f"unmatched_concepts={report_metrics.get('unmatched_concepts', 'n/a')}",
        )
        if args.report_provenance_out:
            write_json(
                args.report_provenance_out,
                {
                    "artifact_type": "report_html",
                    "config_path": str(Path(args.config).resolve(strict=False)),
                    "generated_at": generated_at,
                    "git_revision": git_revision,
                    "mapped_tsv_path": str(mapped_path),
                    "report_html_path": str(report_path),
                    "mapped_metrics": {
                        key: value
                        for key, value in mapped_metrics.items()
                        if key != "fieldnames"
                    },
                    "report_metrics": report_metrics,
                    "validation_errors": report_errors,
                },
            )

    errors = [*mapped_errors, *report_errors]
    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
