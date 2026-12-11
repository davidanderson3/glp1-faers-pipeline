import sys
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from build_drug_effect_pairs_snomed_report import (  # noqa: E402
    primary_mapping_source_key,
    render_mapping_source_contribution_table,
)


class BuildDrugEffectPairsSnomedReportTests(unittest.TestCase):
    def test_primary_mapping_source_uses_selected_confidence_basis(self):
        row = {
            "preferred_mapping_codes": "123",
            "cui_codes": "123",
            "string_codes": "123",
            "meddra_snomed_mapping_confidence_basis": (
                "UMLS CUI synonymy with 2 supporting source signals; "
                "single preferred code retained"
            ),
            "mapping_decision": "accepted_automatic",
        }

        self.assertEqual(primary_mapping_source_key(row), "cui_codes")

    def test_manual_review_is_the_selected_source(self):
        row = {
            "preferred_mapping_codes": "123",
            "cui_codes": "123",
            "mapping_decision": "accepted_manual_review",
        }

        self.assertEqual(primary_mapping_source_key(row), "manual_review")

    def test_contribution_table_sorts_largest_to_smallest(self):
        html = render_mapping_source_contribution_table(
            {
                "manual_review": 700,
                "cui_codes": 3980,
                "meddra_map_codes": 238,
                "mondo_codes": 14,
                "snomed_map_codes": 5,
            },
            4937,
        )

        labels = [
            "UMLS same-CUI mapping",
            "Manual review",
            "MedDRA-&gt;SNOMED map",
            "MONDO exact xref",
            "SNOMED-&gt;MedDRA map",
        ]
        positions = [html.index(label) for label in labels]
        self.assertEqual(positions, sorted(positions))
        self.assertIn("3980", html)
        self.assertIn("80.6%", html)


if __name__ == "__main__":
    unittest.main()
