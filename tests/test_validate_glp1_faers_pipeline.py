import sys
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from validate_glp1_faers_pipeline import (  # noqa: E402
    compute_mapped_metrics,
    extract_report_summary_metrics,
    validate_mapped_metrics,
    validate_report_html,
)


class ValidateGlp1FaersPipelineTests(unittest.TestCase):
    def test_reviewed_without_preferred_snomed_is_not_unmatched(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mapped_path = Path(tmpdir) / "mapped.tsv"
            mapped_path.write_text(
                "effect_meddra_id\tpreferred_mapping_codes\tmapping_decision\n"
                "1\t\tmanual_review_no_map\n"
                "2\t\tno_retained_snomed_map\n",
                encoding="utf-8",
            )
            metrics = compute_mapped_metrics(mapped_path)

        self.assertEqual(metrics["unmatched_rows"], 1)
        self.assertEqual(metrics["unmatched_concepts"], 1)

    def test_validate_mapped_metrics_flags_unexpected_unmatched_drift(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mapped_path = Path(tmpdir) / "mapped.tsv"
            mapped_path.write_text(
                "\t".join(
                    [
                        "ingredient_names",
                        "effect_meddra_id",
                        "effect_name",
                        "faers_case_count",
                        "max_incidence_per_1000",
                        "max_multiple_of_avg",
                        "preferred_mapping_codes",
                        "preferred_mapping_strings",
                    ]
                )
                + "\n"
                + "\n".join(
                    [
                        "\t".join(["semaglutide", "1", "A", "10", "1.0", "2.0", "123", "Mapped A"]),
                        "\t".join(["semaglutide", "2", "B", "10", "1.0", "2.0", "", ""]),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            metrics = compute_mapped_metrics(mapped_path)
        errors = validate_mapped_metrics(
            metrics,
            {
                "mapped_tsv": {
                    "expected_total_rows": 2,
                    "min_preferred_rows": 2,
                    "max_unmatched_rows": 0,
                    "required_columns": ["preferred_mapping_codes"],
                }
            },
        )
        self.assertTrue(any("preferred_rows=1" in error for error in errors))
        self.assertTrue(any("unmatched_rows=1" in error for error in errors))

    def test_extract_report_summary_metrics_reads_current_summary_table(self):
        html = (
            "<table><tbody>"
            "<tr><td>Preferred mappings present</td><td>4325</td><td>82.6%</td></tr>"
            "<tr><td>Codes with multiple preferred mappings</td><td>18</td><td>0.3%</td></tr>"
            "<tr><td>Unmatched</td><td>912</td><td>17.4%</td></tr>"
            "</tbody></table>"
        )
        self.assertEqual(
            extract_report_summary_metrics(html),
            {
                "preferred_concepts": 4325,
                "multiple_preferred_concepts": 18,
                "unmatched_concepts": 912,
            },
        )

    def test_extract_report_summary_metrics_treats_omitted_multiple_row_as_zero(self):
        html = (
            "<table><tbody>"
            "<tr><td>Preferred mappings present</td><td>4937</td><td>79.8%</td></tr>"
            "<tr><td>Unmatched</td><td>1230</td><td>19.9%</td></tr>"
            "</tbody></table>"
        )
        self.assertEqual(
            extract_report_summary_metrics(html),
            {
                "preferred_concepts": 4937,
                "multiple_preferred_concepts": 0,
                "unmatched_concepts": 1230,
            },
        )

    def test_validate_report_html_requires_sections_and_metric_match(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            report_path = Path(tmpdir) / "report.html"
            report_path.write_text(
                "\n".join(
                    [
                        "<h2>Most Relevant Reactions By Ingredient</h2>",
                        "<h2>Unmatched</h2>",
                        "<h2>All Unmatched MedDRA Codes</h2>",
                        "<table><tbody>",
                        "<tr><td>Preferred mappings present</td><td>4325</td><td>82.6%</td></tr>",
                        "<tr><td>Codes with multiple preferred mappings</td><td>18</td><td>0.3%</td></tr>",
                        "<tr><td>Unmatched</td><td>912</td><td>17.4%</td></tr>",
                        "</tbody></table>",
                    ]
                ),
                encoding="utf-8",
            )
            errors, report_metrics = validate_report_html(
                report_path,
                {
                    "preferred_concepts": 4325,
                    "multiple_preferred_concepts": 18,
                    "unmatched_concepts": 912,
                },
                {
                    "report_html": {
                        "required_sections": [
                            "Most Relevant Reactions By Ingredient",
                            "Unmatched",
                            "All Unmatched MedDRA Codes",
                        ]
                    }
                },
            )
        self.assertEqual(errors, [])
        self.assertEqual(report_metrics["unmatched_concepts"], 912)
