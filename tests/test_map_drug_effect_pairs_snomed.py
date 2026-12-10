import sys
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from map_drug_effect_pairs_snomed import (  # noqa: E402
    automatic_guardrail_flags,
    automatic_mapping_decision,
    canonical_standard_snomed_code,
    collect_codes_for_term,
    derived_text_lookup_cache_path,
    empty_ohdsi_relationship_sets,
    local_umls_query_terms,
    local_umls_codes_for_effect_name,
    load_snomed_metadata,
    lookup_map_backed_codes,
    review_decision,
    manual_direct_meddra_map_alias,
    manual_meddra_parent_fallback,
    manual_preferred_snomed_override,
    mapping_confidence,
    mapping_quality_rating_from_score,
    normalize_snomed_by_cui_entries,
    prepare_manual_review_map,
    select_preferred_codes,
    umls_snomed_name_by_code,
)
from snomed_combined_coverage import preferred_mapping_codes  # noqa: E402


class MapDrugEffectPairsSnomedTests(unittest.TestCase):
    def test_medgen_can_supply_preferred_code_when_higher_priority_sources_are_empty(self):
        preferred = select_preferred_codes(
            "Example disorder",
            {
                "cui": set(),
                "string": set(),
                "meddra_map": set(),
                "snomed_map": set(),
                "ohdsi": set(),
                "medgen": {"12345"},
                "mondo": set(),
                "umls_api": set(),
            },
            {"12345": (("Example disorder", "preferred"),)},
        )

        self.assertEqual(preferred, {"12345"})

    def test_medgen_confidence_basis_only_uses_sources_supporting_selected_code(self):
        confidence, score, basis = mapping_confidence(
            {"12345"},
            {
                "string": {"99999"},
                "medgen": {"12345"},
            },
            False,
            None,
        )

        self.assertEqual(confidence, "high")
        self.assertEqual(score, "0.91")
        self.assertEqual(basis, "NCBI MedGen exact CUI mapping; single preferred code retained")

    def test_mapping_quality_rating_uses_one_to_ten_scale(self):
        self.assertEqual(mapping_quality_rating_from_score("0.95"), "10")
        self.assertEqual(mapping_quality_rating_from_score("0.68"), "7")
        self.assertEqual(mapping_quality_rating_from_score("0.32"), "4")
        self.assertEqual(mapping_quality_rating_from_score("0.00"), "1")

    def test_review_decision_blocks_reviewed_no_map(self):
        decision = review_decision(
            {
                "target_vocab": "SNOMEDCT",
                "target_code": "",
                "equivalency": "No Map",
            }
        )

        self.assertEqual(decision, ("manual_review_no_map", "SNOMEDCT", set(), "none", "0.00"))

    def test_review_decision_blocks_wrong_target_vocabulary(self):
        decision = review_decision(
            {
                "target_vocab": "LOINC",
                "target_code": "1234-5",
                "equivalency": "Equivalent",
            }
        )

        self.assertEqual(decision, ("manual_review_wrong_vocabulary", "LOINC", set(), "none", "0.00"))

    def test_automatic_guardrails_warn_for_lab_qualitative_terms_without_blocking_snomed(self):
        self.assertIn(
            "complex_pipe_source",
            automatic_guardrail_flags("Abdominal wall neoplasm | Peritoneal neoplasm"),
        )
        self.assertIn(
            "lab_qualitative_result_context",
            automatic_guardrail_flags("Liver function test decreased"),
        )
        self.assertEqual(
            automatic_mapping_decision({"111"}, ["lab_qualitative_result_context"]),
            "accepted_automatic_with_warnings",
        )

    def test_umls_meddra_same_cui_codes_take_precedence(self):
        preferred = select_preferred_codes(
            "Malignant neoplasm progression",
            {
                "cui": set(),
                "string": set(),
                "meddra_map": {"999"},
                "snomed_map": set(),
                "ohdsi": set(),
                "mondo": set(),
                "umls_api": set(),
            },
            {
                "1371415000": (("Malignant neoplasm progression", "preferred"),),
                "999": (("Unrelated map", "preferred"),),
            },
            {"1371415000"},
        )

        self.assertEqual(preferred, {"1371415000"})

    def test_preferred_mapping_codes_can_use_single_mondo_source(self):
        preferred = preferred_mapping_codes(
            "Example disease",
            {"mondo": {"12345"}},
            {"12345": (("Example disorder", "preferred"),)},
            {"12345": {"standard_concept": "S", "invalid_reason": ""}},
        )

        self.assertEqual(preferred, {"12345"})

    def test_local_umls_codes_require_candidate_name_match(self):
        import map_drug_effect_pairs_snomed as mod

        original = mod.local_umls_top_snomed_candidates
        try:
            seen = {}

            def fake_local_umls_top_snomed_candidates(*args, **kwargs):
                seen["require_name_match"] = kwargs.get("require_name_match")
                return [{"code": "29857009", "name": "Postprocedural swelling"}]

            mod.local_umls_top_snomed_candidates = fake_local_umls_top_snomed_candidates
            name_by_code = {}
            codes = local_umls_codes_for_effect_name(
                "Post procedural swelling",
                known_snomed_codes={"29857009"},
                name_by_code=name_by_code,
                concept_metadata_by_code={
                    "29857009": {
                        "concept_class_id": "Clinical Finding",
                        "standard_concept": "S",
                        "invalid_reason": "",
                    }
                },
                standard_replacement_by_code={},
                search_url="http://localhost:3000/api/search",
                limit=3,
                timeout_seconds=2.0,
            )
        finally:
            mod.local_umls_top_snomed_candidates = original

        self.assertTrue(seen["require_name_match"])
        self.assertEqual(codes, {"29857009"})
        self.assertEqual(name_by_code, {"29857009": "Postprocedural swelling"})

    def test_local_umls_codes_reject_arbitrary_extra_content(self):
        import map_drug_effect_pairs_snomed as mod

        original = mod.local_umls_top_snomed_candidates
        try:
            def fake_local_umls_top_snomed_candidates(*args, **kwargs):
                return [{"code": "248132003", "name": "Craving for food or drink"}]

            mod.local_umls_top_snomed_candidates = fake_local_umls_top_snomed_candidates
            name_by_code = {}
            codes = local_umls_codes_for_effect_name(
                "Food craving",
                known_snomed_codes={"248132003"},
                name_by_code=name_by_code,
                concept_metadata_by_code={
                    "248132003": {
                        "concept_class_id": "Clinical Finding",
                        "standard_concept": "S",
                        "invalid_reason": "",
                    }
                },
                standard_replacement_by_code={},
                search_url="http://localhost:3000/api/search",
                limit=3,
                timeout_seconds=2.0,
            )
        finally:
            mod.local_umls_top_snomed_candidates = original

        self.assertEqual(codes, set())
        self.assertEqual(name_by_code, {})

    def test_local_umls_codes_reject_non_clinical_candidates(self):
        import map_drug_effect_pairs_snomed as mod

        original = mod.local_umls_top_snomed_candidates
        try:
            def fake_local_umls_top_snomed_candidates(*args, **kwargs):
                return [
                    {"code": "86762007", "name": "Digestive system"},
                    {"code": "346992009", "name": "Hydrocortisone 10 mg/g cutaneous cream"},
                    {"code": "126859007", "name": "Neoplasm of pancreas"},
                ]

            mod.local_umls_top_snomed_candidates = fake_local_umls_top_snomed_candidates
            name_by_code = {}
            codes = local_umls_codes_for_effect_name(
                "Pancreaticobiliary carcinoma",
                known_snomed_codes={"86762007", "346992009", "126859007"},
                name_by_code=name_by_code,
                concept_metadata_by_code={
                    "86762007": {
                        "concept_class_id": "Body Structure",
                        "standard_concept": "S",
                        "invalid_reason": "",
                        "domain_id": "Spec Anatomic Site",
                    },
                    "346992009": {
                        "concept_class_id": "Clinical Drug",
                        "standard_concept": "",
                        "invalid_reason": "",
                        "domain_id": "Drug",
                    },
                    "126859007": {
                        "concept_class_id": "Disorder",
                        "standard_concept": "S",
                        "invalid_reason": "",
                        "domain_id": "Condition",
                    },
                },
                standard_replacement_by_code={},
                search_url="http://localhost:3000/api/search",
                limit=3,
                timeout_seconds=2.0,
            )
        finally:
            mod.local_umls_top_snomed_candidates = original

        self.assertEqual(codes, set())
        self.assertEqual(name_by_code, {})

    def test_local_umls_query_terms_include_general_and_umls_synonym_variants(self):
        import map_drug_effect_pairs_snomed as mod

        original = mod.load_umls_long_word_query_synonyms
        try:
            mod.load_umls_long_word_query_synonyms = lambda _path: {"glycosylate": ["glycated"]}
            terms = local_umls_query_terms(
                "Glycosylated haemoglobin decreased",
                "/tmp/fake-mrconso.rrf",
            )
        finally:
            mod.load_umls_long_word_query_synonyms = original

        self.assertIn("Glycosylated hemoglobin decreased", terms)
        self.assertIn("Glycosylated haemoglobin below reference range", terms)
        self.assertIn("Glycated haemoglobin decreased", terms)

    def test_local_umls_query_terms_include_two_word_windows_for_three_word_terms(self):
        terms = local_umls_query_terms("Severe injection site reaction")

        self.assertIn("Severe injection", terms)
        self.assertIn("injection site", terms)
        self.assertIn("site reaction", terms)

    def test_local_umls_codes_can_search_multiple_queries(self):
        import map_drug_effect_pairs_snomed as mod

        original = mod.local_umls_top_snomed_candidates
        original_terms = mod.local_umls_query_terms
        try:
            seen_terms = []

            def fake_local_umls_query_terms(effect_name, mrconso_path=""):
                return [effect_name, "Postprocedural swelling"]

            def fake_local_umls_top_snomed_candidates(term, *args, **kwargs):
                seen_terms.append(term)
                if term == "Postprocedural swelling":
                    return [{"code": "29857009", "name": "Postprocedural swelling"}]
                return []

            mod.local_umls_query_terms = fake_local_umls_query_terms
            mod.local_umls_top_snomed_candidates = fake_local_umls_top_snomed_candidates
            name_by_code = {}
            codes = local_umls_codes_for_effect_name(
                "Post procedural swelling",
                known_snomed_codes={"29857009"},
                name_by_code=name_by_code,
                concept_metadata_by_code={
                    "29857009": {
                        "concept_class_id": "Clinical Finding",
                        "standard_concept": "S",
                        "invalid_reason": "",
                    }
                },
                standard_replacement_by_code={},
                search_url="http://localhost:3000/api/search",
                limit=3,
                timeout_seconds=2.0,
                mrconso_path="/tmp/fake-mrconso.rrf",
            )
        finally:
            mod.local_umls_query_terms = original_terms
            mod.local_umls_top_snomed_candidates = original

        self.assertEqual(seen_terms, ["Post procedural swelling", "Postprocedural swelling"])
        self.assertEqual(codes, {"29857009"})
        self.assertEqual(name_by_code, {"29857009": "Postprocedural swelling"})

    def test_collect_codes_for_term_uses_british_to_us_spelling_variant_for_string_lookup(self):
        string_codes, cui_codes = collect_codes_for_term(
            "Diarrhoea",
            "diarrhoea",
            "",
            "",
            {"12345"},
            {"diarrhea": {"12345"}},
            {},
            {},
            {},
            {},
            {},
            {},
        )

        self.assertEqual(string_codes, {"12345"})
        self.assertEqual(cui_codes, set())

    def test_manual_meddra_parent_fallbacks_are_disabled(self):
        self.assertIsNone(manual_meddra_parent_fallback("10074904", "Accidental underdose"))
        self.assertIsNone(manual_meddra_parent_fallback("", "Intentional underdose"))
        self.assertIsNone(manual_meddra_parent_fallback("10066083", "Injection site injury"))

    def test_manual_direct_meddra_map_aliases_are_disabled(self):
        self.assertIsNone(manual_meddra_parent_fallback("10012587", "Device leakage"))
        self.assertIsNone(manual_meddra_parent_fallback("10063829", "Device malfunction"))
        self.assertIsNone(
            manual_meddra_parent_fallback("10068945", "Incorrect dose administered by device")
        )
        self.assertIsNone(manual_direct_meddra_map_alias("10012587", "Device leakage"))
        self.assertIsNone(manual_direct_meddra_map_alias("10063829", "Device malfunction"))
        self.assertIsNone(
            manual_direct_meddra_map_alias("10068945", "Incorrect dose administered by device")
        )
        self.assertEqual(manual_preferred_snomed_override("10049238", "Food aversion"), "")

    def test_prepare_manual_review_map_uses_umls_but_preserves_reviewed_unlisted_sctid(self):
        umls_names = umls_snomed_name_by_code(
            {
                "C1": [
                    {"code": "111", "tty": "FN", "str": "Alpha finding (finding)"},
                    {"code": "111", "tty": "PT", "str": "Alpha finding"},
                ]
            }
        )
        name_by_code = {}
        prepared = prepare_manual_review_map(
            {
                "1001": {
                    "manual_target_vocab": "SNOMEDCT",
                    "manual_target_code": "111",
                    "manual_target_name": "",
                },
                "1002": {
                    "manual_target_vocab": "SNOMEDCT",
                    "manual_target_code": "999",
                    "manual_target_name": "Reviewed new concept",
                },
            },
            umls_names,
            name_by_code,
        )

        self.assertTrue(prepared["1001"]["manual_target_in_umls"])
        self.assertFalse(prepared["1002"]["manual_target_in_umls"])
        self.assertEqual(prepared["1002"]["manual_target_code"], "999")
        self.assertEqual(name_by_code["111"], "Alpha finding")
        self.assertEqual(name_by_code["999"], "Reviewed new concept")

    def test_load_snomed_metadata_uses_umls_identity_not_ohdsi_standard_status(self):
        name_by_code, lexical_forms_by_code, known_snomed_codes = load_snomed_metadata(
            {
                "C1": [
                    {"code": "111", "tty": "PT", "str": "Active name"},
                    {"code": "222", "tty": "PT", "str": "Deprecated name"},
                    {"code": "333", "tty": "PT", "str": "Nonstandard name"},
                ]
            },
            {
                "111": {
                    "concept_name": "Active preferred",
                    "standard_concept": "S",
                    "invalid_reason": "",
                },
                "222": {
                    "concept_name": "Deprecated preferred",
                    "standard_concept": "S",
                    "invalid_reason": "D",
                },
                "333": {
                    "concept_name": "Nonstandard preferred",
                    "standard_concept": "",
                    "invalid_reason": "",
                },
            },
        )

        self.assertEqual(known_snomed_codes, {"111", "222", "333"})
        self.assertEqual(name_by_code["111"], "Active preferred")
        self.assertIn(("Active preferred", "preferred"), lexical_forms_by_code["111"])
        self.assertEqual(name_by_code["222"], "Deprecated name")
        self.assertEqual(name_by_code["333"], "Nonstandard name")

    def test_canonical_standard_snomed_code_promotes_deprecated_match(self):
        self.assertEqual(
            canonical_standard_snomed_code(
                "16629000",
                {"398119006"},
                {"16629000": "398119006"},
            ),
            "398119006",
        )

    def test_normalize_snomed_by_cui_entries_reuses_deprecated_synonym_text(self):
        normalized = normalize_snomed_by_cui_entries(
            {
                "C1": [
                    {"code": "16629000", "tty": "PT", "str": "Delayed recovery from anesthesia"},
                ]
            },
            {"398119006"},
            {"16629000": "398119006"},
        )

        self.assertEqual(
            normalized,
            {
                "C1": [
                    {
                        "code": "398119006",
                        "tty": "PT",
                        "str": "Delayed recovery from anesthesia",
                    }
                ]
            },
        )

    def test_derived_text_lookup_cache_path_is_versioned(self):
        cache_path = derived_text_lookup_cache_path("/tmp/mrconso_cache.pkl.gz")
        self.assertTrue(cache_path.endswith("_text_lookups_v3.pkl.gz"))

    def test_lookup_map_backed_codes_does_not_use_manual_parent_when_variant_unmapped(self):
        meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, fallback = lookup_map_backed_codes(
            "10074904",
            "Accidental underdose",
            {"10057362": {"448152000"}},
            {},
            {},
        )

        self.assertEqual(meddra_map_codes, set())
        self.assertEqual(snomed_map_codes, set())
        self.assertEqual(ohdsi_relationship_codes, empty_ohdsi_relationship_sets())
        self.assertIsNone(fallback)

    def test_lookup_map_backed_codes_keeps_direct_specific_mapping(self):
        meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, fallback = lookup_map_backed_codes(
            "10074904",
            "Accidental underdose",
            {"10074904": {"111"}, "10057362": {"448152000"}},
            {},
            {},
        )

        self.assertEqual(meddra_map_codes, {"111"})
        self.assertEqual(snomed_map_codes, set())
        self.assertEqual(ohdsi_relationship_codes, empty_ohdsi_relationship_sets())
        self.assertIsNone(fallback)

    def test_lookup_map_backed_codes_does_not_use_direct_alias_before_parent_fallback(self):
        meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, fallback = lookup_map_backed_codes(
            "10012587",
            "Device leakage",
            {"10056871": {"1156074004"}},
            {"10056871": {"1156074004"}},
            {},
        )

        self.assertEqual(meddra_map_codes, set())
        self.assertEqual(snomed_map_codes, set())
        self.assertEqual(ohdsi_relationship_codes, empty_ohdsi_relationship_sets())
        self.assertIsNone(fallback)

    def test_lookup_map_backed_codes_does_not_map_product_dose_omission_issue_to_underdose(self):
        meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, fallback = lookup_map_backed_codes(
            "10084406",
            "Product dose omission issue",
            {"10057362": {"448152000"}},
            {},
            {},
        )

        self.assertEqual(meddra_map_codes, set())
        self.assertEqual(snomed_map_codes, set())
        self.assertEqual(ohdsi_relationship_codes, empty_ohdsi_relationship_sets())
        self.assertIsNone(fallback)

    def test_lookup_map_backed_codes_does_not_map_injection_site_injury_to_injection_site_reaction(self):
        meddra_map_codes, snomed_map_codes, ohdsi_relationship_codes, fallback = lookup_map_backed_codes(
            "10066083",
            "Injection site injury",
            {"10022095": {"95376002"}},
            {"10022095": {"95376002"}},
            {},
        )

        self.assertEqual(meddra_map_codes, set())
        self.assertEqual(snomed_map_codes, set())
        self.assertEqual(ohdsi_relationship_codes, empty_ohdsi_relationship_sets())
        self.assertIsNone(fallback)

if __name__ == "__main__":
    unittest.main()
