import sys
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from _local_umls_search import (  # noqa: E402
    build_local_umls_search_url,
    candidate_name_matches_term,
    extract_snomed_candidates_from_local_payload,
    select_top_snomed_candidates,
    select_top_matching_snomed_candidates,
    select_unique_matching_snomed_candidate,
)


class LocalUmlsSearchTests(unittest.TestCase):
    def test_build_local_umls_search_url_disables_definitions_by_default(self):
        url = build_local_umls_search_url("Hypophagia", limit=3, fuzzy=True)

        self.assertIn("q=Hypophagia", url)
        self.assertIn("limit=3", url)
        self.assertIn("size=3", url)
        self.assertIn("fuzzy=true", url)
        self.assertIn("include_definitions=false", url)

    def test_extract_snomed_candidates_reads_nested_umls_search_payload(self):
        payload = {
            "results": [
                {
                    "preferred_name": "Hypoglycemia",
                    "codes": [
                        {
                            "SAB": "SNOMEDCT_US",
                            "CODE": "302866003",
                            "STR": "Hypoglycemia",
                        },
                        {
                            "SAB": "RXNORM",
                            "CODE": "12345",
                            "STR": "Not SNOMED",
                        },
                    ],
                }
            ]
        }

        candidates = extract_snomed_candidates_from_local_payload(payload)

        self.assertEqual(
            candidates,
            [{"code": "302866003", "name": "Hypoglycemia"}],
        )

    def test_extract_snomed_candidates_uses_only_top_results_and_skips_related(self):
        payload = {
            "results": [
                {
                    "preferred_name": "Alpha",
                    "codes": [
                        {"SAB": "SNOMEDCT_US", "CODE": "111", "STR": "Alpha"},
                    ],
                    "related_concepts": [
                        {
                            "codes": [
                                {"SAB": "SNOMEDCT_US", "CODE": "999", "STR": "Should be ignored"},
                            ]
                        }
                    ],
                },
                {
                    "preferred_name": "Beta",
                    "codes": [
                        {"SAB": "SNOMEDCT_US", "CODE": "222", "STR": "Beta"},
                    ],
                },
                {
                    "preferred_name": "Gamma",
                    "codes": [
                        {"SAB": "SNOMEDCT_US", "CODE": "333", "STR": "Gamma"},
                    ],
                },
                {
                    "preferred_name": "Delta",
                    "codes": [
                        {"SAB": "SNOMEDCT_US", "CODE": "444", "STR": "Delta"},
                    ],
                },
            ]
        }

        candidates = extract_snomed_candidates_from_local_payload(payload, max_results=3)

        self.assertEqual(
            candidates,
            [
                {"code": "111", "name": "Alpha"},
                {"code": "222", "name": "Beta"},
                {"code": "333", "name": "Gamma"},
            ],
        )

    def test_select_unique_matching_snomed_candidate_requires_single_direct_match(self):
        single = select_unique_matching_snomed_candidate(
            "Pediatric use",
            [
                {"code": "123", "name": "Pediatric use"},
                {"code": "999", "name": "Child"},
            ],
        )
        ambiguous = select_unique_matching_snomed_candidate(
            "Pediatric use",
            [
                {"code": "123", "name": "Pediatric use"},
                {"code": "456", "name": "Pediatric use finding"},
            ],
        )

        self.assertEqual(single, {"code": "123", "name": "Pediatric use"})
        self.assertIsNone(ambiguous)

    def test_select_top_matching_snomed_candidates_keeps_up_to_three_codes(self):
        candidates = select_top_matching_snomed_candidates(
            "Hypersensitivity",
            [
                {"code": "111", "name": "Hypersensitivity"},
                {"code": "222", "name": "Hypersensitivity reaction"},
                {"code": "333", "name": "Hypersensitivity finding"},
                {"code": "444", "name": "Hypersensitivity disorder"},
                {"code": "555", "name": "Unrelated"},
            ],
            max_candidates=3,
        )

        self.assertEqual(
            candidates,
            [
                {"code": "111", "name": "Hypersensitivity"},
                {"code": "222", "name": "Hypersensitivity reaction"},
                {"code": "333", "name": "Hypersensitivity finding"},
            ],
        )

    def test_candidate_name_matches_term_rejects_arbitrary_extra_content(self):
        self.assertFalse(
            candidate_name_matches_term(
                "Food craving",
                "Craving for food or drink",
            )
        )

    def test_candidate_name_matches_term_allows_generic_clinical_suffix(self):
        self.assertTrue(
            candidate_name_matches_term(
                "Hypersensitivity",
                "Hypersensitivity reaction",
            )
        )

    def test_candidate_name_matches_term_rejects_excess_extra_content(self):
        self.assertFalse(
            candidate_name_matches_term(
                "Food craving",
                "Craving for food or drink during night",
            )
        )

    def test_candidate_name_matches_term_allows_collapsed_spacing_variant(self):
        self.assertTrue(
            candidate_name_matches_term(
                "Post procedural swelling",
                "Postprocedural swelling",
            )
        )

    def test_candidate_name_matches_term_allows_missing_generic_test_token(self):
        self.assertTrue(
            candidate_name_matches_term(
                "Intraocular pressure test abnormal",
                "Abnormal intraocular pressure",
            )
        )

    def test_candidate_name_matches_term_does_not_apply_derivational_stemming_to_short_words(self):
        self.assertFalse(
            candidate_name_matches_term(
                "Gas pain",
                "Gassy pain",
            )
        )

    def test_select_top_snomed_candidates_keeps_first_three_unique_codes(self):
        candidates = select_top_snomed_candidates(
            [
                {"code": "111", "name": "Alpha"},
                {"code": "111", "name": "Alpha duplicate"},
                {"code": "222", "name": "Beta"},
                {"code": "333", "name": "Gamma"},
                {"code": "444", "name": "Delta"},
            ],
            max_candidates=3,
        )

        self.assertEqual(
            candidates,
            [
                {"code": "111", "name": "Alpha"},
                {"code": "222", "name": "Beta"},
                {"code": "333", "name": "Gamma"},
            ],
        )


if __name__ == "__main__":
    unittest.main()
