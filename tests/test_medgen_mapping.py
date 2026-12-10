import csv
import gzip
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from _medgen_mapping import (  # noqa: E402
    collect_medgen_bridge_ids_by_cui,
    load_medgen_cui_index,
    medgen_external_id_variants,
    medgen_mapping_for_cuis,
)


def write_medgen(path, rows):
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["#CUI_or_CN_id", "pref_name", "source_id", "source", ""],
            delimiter="|",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "": ""})


class MedGenMappingTests(unittest.TestCase):
    def test_loads_snomed_hpo_mondo_and_medgen_uid_for_same_cui(self):
        with TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "MedGenIDMappings.txt.gz"
            write_medgen(
                path,
                [
                    {"#CUI_or_CN_id": "C0000001", "pref_name": "Example", "source_id": "12345", "source": "SNOMEDCT_US"},
                    {"#CUI_or_CN_id": "C0000001", "pref_name": "Example", "source_id": "HP:0000001", "source": "HPO"},
                    {"#CUI_or_CN_id": "C0000001", "pref_name": "Example", "source_id": "MONDO:0000001", "source": "MONDO"},
                    {"#CUI_or_CN_id": "C0000001", "pref_name": "Example", "source_id": "987", "source": "MedGen"},
                    {"#CUI_or_CN_id": "C0000002", "pref_name": "Other", "source_id": "67890", "source": "SNOMEDCT_US"},
                ],
            )

            index = load_medgen_cui_index(path, target_cuis={"C0000001"})

            self.assertEqual(set(index), {"C0000001"})
            self.assertEqual(index["C0000001"]["snomed_codes"], {"12345"})
            self.assertEqual(index["C0000001"]["hpo_ids"], {"HP:0000001"})
            self.assertEqual(index["C0000001"]["mondo_ids"], {"MONDO:0000001"})
            self.assertEqual(index["C0000001"]["medgen_uids"], {"987"})
            self.assertEqual(
                index["C0000001"]["external_ids"],
                {"SCTID:12345", "HP:0000001", "MONDO:0000001", "MEDGEN:987"},
            )

    def test_normalizes_only_concept_level_medgen_cross_identifiers(self):
        self.assertEqual(medgen_external_id_variants("MeSH", "D003085"), {"mesh:D003085"})
        self.assertEqual(medgen_external_id_variants("OMIM", "200100"), {"OMIM:200100"})
        self.assertEqual(
            medgen_external_id_variants("OMIM Phenotypic Series", "PS200600"),
            set(),
        )
        self.assertEqual(
            medgen_external_id_variants("Orphanet", "Orphanet_14"),
            {"Orphanet:14"},
        )
        self.assertEqual(
            medgen_external_id_variants("GARD", "5"),
            {"GARD:5", "GARD:0000005"},
        )

    def test_does_not_treat_omim_allelic_variants_as_equivalent_concepts(self):
        self.assertEqual(
            medgen_external_id_variants("OMIM allelic variant", "516000.0005"),
            set(),
        )
        self.assertEqual(
            medgen_external_id_variants("OMIM included", "104300"),
            set(),
        )

    def test_excludes_curated_medgen_associations_without_dropping_the_cui(self):
        with TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "MedGenIDMappings.txt.gz"
            write_medgen(
                path,
                [
                    {"#CUI_or_CN_id": "C0241137", "pref_name": "Pallor", "source_id": "Orphanet_163921", "source": "Orphanet"},
                    {"#CUI_or_CN_id": "C0241137", "pref_name": "Pallor", "source_id": "HP:0000980", "source": "HPO"},
                    {"#CUI_or_CN_id": "C0151723", "pref_name": "Hypomagnesemia", "source_id": "2906", "source": "GARD"},
                    {"#CUI_or_CN_id": "C0151723", "pref_name": "Hypomagnesemia", "source_id": "HP:0002917", "source": "HPO"},
                ],
            )

            index = load_medgen_cui_index(path)

            self.assertEqual(index["C0241137"]["external_ids"], {"HP:0000980"})
            self.assertEqual(index["C0151723"]["external_ids"], {"HP:0002917"})

    def test_only_umls_active_snomed_codes_are_retained(self):
        medgen_index = {
            "C0000001": {
                "pref_names": {"Example"},
                "snomed_codes": {"12345", "99999"},
                "hpo_ids": {"HP:0000001"},
                "mondo_ids": {"MONDO:0000001"},
                "medgen_uids": {"987"},
            }
        }

        mapping = medgen_mapping_for_cuis(
            {"C0000001"},
            medgen_index,
            known_snomed_codes={"12345"},
            snomed_name_by_code={"12345": "Example disorder"},
            source_file="MedGenIDMappings.txt.gz",
        )

        self.assertEqual(mapping["medgen_codes"], "12345")
        self.assertEqual(mapping["medgen_strings"], "Example disorder")
        self.assertEqual(mapping["medgen_unverified_snomed_codes"], "99999")
        self.assertEqual(mapping["medgen_cuis"], "C0000001")
        self.assertEqual(mapping["medgen_uids"], "987")
        self.assertEqual(mapping["medgen_mondo_ids"], "MONDO:0000001")
        self.assertEqual(mapping["medgen_hpo_ids"], "HP:0000001")
        self.assertIn("MedGen:SNOMEDCT_US:12345", mapping["medgen_mapping_routes"])

    def test_collects_only_bridge_ids_present_in_mondo_index(self):
        medgen_index = {
            "C0000001": {
                "pref_names": {"Example"},
                "snomed_codes": {"12345"},
                "hpo_ids": {"HP:0000001", "HP:9999999"},
                "mondo_ids": {"MONDO:0000001", "MONDO:9999999"},
                "medgen_uids": {"987", "654"},
                "external_ids": {
                    "SCTID:12345",
                    "HP:0000001",
                    "HP:9999999",
                    "MONDO:0000001",
                    "MONDO:9999999",
                    "MEDGEN:987",
                    "MEDGEN:654",
                },
            }
        }
        mondo_index = {
            "object_to_mondo": {
                "MEDGEN:987": [{}],
                "HP:0000001": [{}],
            },
            "mondo_to_objects": {"MONDO:0000001": [{}]},
        }

        external, mondo, hpo = collect_medgen_bridge_ids_by_cui(medgen_index, mondo_index)

        self.assertEqual(external, {"C0000001": {"MEDGEN:987", "HP:0000001"}})
        self.assertEqual(mondo, {"C0000001": {"MONDO:0000001"}})
        self.assertEqual(hpo, {"C0000001": {"HP:0000001", "HP:9999999"}})


if __name__ == "__main__":
    unittest.main()
