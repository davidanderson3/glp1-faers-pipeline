import csv
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from _mondo_xref_mapping import (  # noqa: E402
    build_hpo_external_ids_by_cui,
    collect_umls_external_ids_by_cui,
    ensure_mondo_mapping_files,
    load_hpo_xref_external_ids,
    load_mondo_exact_mapping_index,
    mondo_component_prefixes_by_source_id,
    mondo_snomed_mapping_for_meddra,
)


def write_sssom(path, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        handle.write("# metadata\n")
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "subject_id",
                "subject_label",
                "predicate_id",
                "object_id",
                "object_label",
                "mapping_justification",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def mrconso_line(cui, sab, code, *, scui="", sdui="", string="Example", suppress="N"):
    row = [""] * 18
    row[0] = cui
    row[1] = "ENG"
    row[9] = scui
    row[10] = sdui
    row[11] = sab
    row[12] = "PT"
    row[13] = code
    row[14] = string
    row[16] = suppress
    return "|".join(row) + "|\n"


class MondoXrefMappingTests(unittest.TestCase):
    def test_appledouble_sidecars_are_ignored(self):
        with TemporaryDirectory() as tmpdir:
            mapping_dir = Path(tmpdir)
            mondo_path = mapping_dir / "mondo_exactmatch_sctid.sssom.tsv"
            sidecar_path = mapping_dir / "._mondo_exactmatch_sctid.sssom.tsv"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    }
                ],
            )
            sidecar_path.write_bytes(b"\x00\x05\x16\x07AppleDouble")

            self.assertEqual(
                ensure_mondo_mapping_files(mapping_dir),
                [mondo_path],
            )
            mondo_index = load_mondo_exact_mapping_index([sidecar_path, mondo_path])
            self.assertEqual(mondo_index["mapping_file_count"], 1)
            self.assertIn("SCTID:12345", mondo_index["object_to_mondo"])

    def test_direct_meddra_exact_match_maps_single_snomed_and_mondo_id(self):
        with TemporaryDirectory() as tmpdir:
            mondo_path = Path(tmpdir) / "mondo.sssom.tsv"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "MedDRA:10000001",
                        "object_label": "Example disease",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                ],
            )

            mapping = mondo_snomed_mapping_for_meddra(
                "10000001",
                set(),
                load_mondo_exact_mapping_index(mondo_path),
                known_snomed_codes={"12345"},
            )

            self.assertEqual(mapping["mondo_codes"], "12345")
            self.assertEqual(mapping["mondo_ids"], "MONDO:0000001")
            self.assertEqual(mapping["mondo_meddra_code"], "10000001")
            self.assertEqual(mapping["mondo_mapping_sources"], "direct_meddra")

    def test_non_exact_mondo_xrefs_do_not_map(self):
        with TemporaryDirectory() as tmpdir:
            mondo_path = Path(tmpdir) / "mondo.sssom.tsv"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:closeMatch",
                        "object_id": "MedDRA:10000001",
                        "object_label": "Example disease",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                ],
            )

            mapping = mondo_snomed_mapping_for_meddra(
                "10000001",
                set(),
                load_mondo_exact_mapping_index(mondo_path),
                known_snomed_codes={"12345"},
            )

            self.assertEqual(mapping["mondo_codes"], "")
            self.assertEqual(mapping["mondo_ids"], "")

    def test_multiple_snomed_candidates_are_not_output(self):
        with TemporaryDirectory() as tmpdir:
            mondo_path = Path(tmpdir) / "mondo.sssom.tsv"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "MedDRA:10000001",
                        "object_label": "Example disease",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:67890",
                        "object_label": "Second example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                ],
            )

            mapping = mondo_snomed_mapping_for_meddra(
                "10000001",
                set(),
                load_mondo_exact_mapping_index(mondo_path),
                known_snomed_codes={"12345", "67890"},
            )

            self.assertEqual(mapping["mondo_codes"], "")
            self.assertEqual(mapping["mondo_ids"], "")
            self.assertEqual(mapping["mondo_mapping_sources"], "direct_meddra")
            self.assertEqual(mapping["mondo_mapping_match_ids"], "MedDRA:10000001")

    def test_umls_external_source_bridge_can_reach_mondo(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            mondo_path = tmp_path / "mondo.sssom.tsv"
            mrconso_path = tmp_path / "MRCONSO.RRF"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "mesh:D012345",
                        "object_label": "Example disease",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                ],
            )
            mondo_index = load_mondo_exact_mapping_index(mondo_path)
            mrconso_path.write_text(
                mrconso_line("C0000001", "MSH", "D012345", string="Example disease"),
                encoding="latin-1",
            )
            cui_to_external_ids, _ = collect_umls_external_ids_by_cui(
                mrconso_path,
                {"C0000001"},
                mondo_index["object_to_mondo"].keys(),
            )

            mapping = mondo_snomed_mapping_for_meddra(
                "10000001",
                {"C0000001"},
                mondo_index,
                known_snomed_codes={"12345"},
                cui_to_external_ids=cui_to_external_ids,
            )

            self.assertEqual(mapping["mondo_codes"], "12345")
            self.assertEqual(mapping["mondo_mapping_sources"], "umls_xref_from_meddra")
            self.assertEqual(mapping["mondo_mapping_match_ids"], "mesh:D012345")

    def test_hpo_xref_expansion_can_reach_exact_mondo_snomed_xref(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            mondo_path = tmp_path / "mondo.sssom.tsv"
            hpo_path = tmp_path / "hp.obo"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                ],
            )
            mondo_index = load_mondo_exact_mapping_index(mondo_path)
            hpo_path.write_text(
                "format-version: 1.2\n\n"
                "[Term]\n"
                "id: HP:0000001\n"
                "name: Example phenotype\n"
                "xref: SNOMEDCT_US:12345\n",
                encoding="utf-8",
            )
            hp_to_external_ids = load_hpo_xref_external_ids(
                hpo_path,
                {"HP:0000001"},
                mondo_index["object_to_mondo"].keys(),
            )
            hpo_external_ids_by_cui = build_hpo_external_ids_by_cui(
                {"C0000001": {"HP:0000001"}},
                hp_to_external_ids,
            )

            mapping = mondo_snomed_mapping_for_meddra(
                "10000001",
                {"C0000001"},
                mondo_index,
                known_snomed_codes={"12345"},
                hpo_external_ids_by_cui=hpo_external_ids_by_cui,
            )

            self.assertEqual(mapping["mondo_codes"], "12345")
            self.assertEqual(mapping["mondo_mapping_sources"], "hpo_xref_from_meddra")
            self.assertEqual(mapping["mondo_mapping_match_ids"], "SCTID:12345")

    def test_medgen_uid_bridge_can_reach_exact_mondo_snomed_xref(self):
        with TemporaryDirectory() as tmpdir:
            mondo_path = Path(tmpdir) / "mondo.sssom.tsv"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "MEDGEN:987",
                        "object_label": "Example disease",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    },
                ],
            )

            mapping = mondo_snomed_mapping_for_meddra(
                "10000001",
                {"C0000001"},
                load_mondo_exact_mapping_index(mondo_path),
                known_snomed_codes={"12345"},
                medgen_external_ids_by_cui={"C0000001": {"MEDGEN:987"}},
                medgen_source_file="MedGenIDMappings.txt.gz",
            )

            self.assertEqual(mapping["mondo_codes"], "12345")
            self.assertEqual(mapping["mondo_mapping_sources"], "medgen_xref_from_meddra")
            self.assertEqual(mapping["mondo_mapping_match_ids"], "MEDGEN:987")

    def test_medgen_direct_mondo_bridge_can_reach_snomed(self):
        with TemporaryDirectory() as tmpdir:
            mondo_path = Path(tmpdir) / "mondo.sssom.tsv"
            write_sssom(
                mondo_path,
                [
                    {
                        "subject_id": "MONDO:0000001",
                        "subject_label": "example disease",
                        "predicate_id": "skos:exactMatch",
                        "object_id": "SCTID:12345",
                        "object_label": "Example disorder",
                        "mapping_justification": "semapv:ManualMappingCuration",
                    }
                ],
            )

            mapping = mondo_snomed_mapping_for_meddra(
                "10000001",
                {"C0000001"},
                load_mondo_exact_mapping_index(mondo_path),
                known_snomed_codes={"12345"},
                medgen_mondo_ids_by_cui={"C0000001": {"MONDO:0000001"}},
                medgen_source_file="MedGenIDMappings.txt.gz",
            )

            self.assertEqual(mapping["mondo_codes"], "12345")
            self.assertEqual(mapping["mondo_mapping_sources"], "medgen_mondo_from_meddra")
            self.assertEqual(mapping["mondo_mapping_match_ids"], "MONDO:0000001")
            self.assertIn("MedGenIDMappings.txt.gz", mapping["mondo_mapping_files"])

    def test_mondo_component_prefixes_follow_hpo_xref_closure(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            hpo_path = tmp_path / "hp.obo"
            hpo_path.write_text(
                "format-version: 1.2\n\n"
                "[Term]\n"
                "id: HP:0000001\n"
                "name: Example phenotype\n"
                "xref: SNOMEDCT_US:12345\n",
                encoding="utf-8",
            )

            records = [
                {
                    "mondo_id": "MONDO:0000001",
                    "mondo_name": "example disease",
                    "object_id": "UMLS:C0000001",
                    "object_label": "Example disease",
                    "predicate_id": "skos:exactMatch",
                    "mapping_justification": "semapv:ManualMappingCuration",
                    "mapping_file": "mondo.sssom.tsv",
                },
                {
                    "mondo_id": "MONDO:0000001",
                    "mondo_name": "example disease",
                    "object_id": "HP:0000001",
                    "object_label": "Example phenotype",
                    "predicate_id": "skos:exactMatch",
                    "mapping_justification": "semapv:ManualMappingCuration",
                    "mapping_file": "mondo.sssom.tsv",
                },
                {
                    "mondo_id": "MONDO:0000001",
                    "mondo_name": "example disease",
                    "object_id": "SCTID:12345",
                    "object_label": "Example disorder",
                    "predicate_id": "skos:exactMatch",
                    "mapping_justification": "semapv:ManualMappingCuration",
                    "mapping_file": "mondo.sssom.tsv",
                },
                {
                    "mondo_id": "MONDO:0000002",
                    "mondo_name": "linked disease",
                    "object_id": "SCTID:12345",
                    "object_label": "Example disorder",
                    "predicate_id": "skos:exactMatch",
                    "mapping_justification": "semapv:ManualMappingCuration",
                    "mapping_file": "mondo.sssom.tsv",
                },
                {
                    "mondo_id": "MONDO:0000002",
                    "mondo_name": "linked disease",
                    "object_id": "NCIT:C999",
                    "object_label": "Linked concept",
                    "predicate_id": "skos:exactMatch",
                    "mapping_justification": "semapv:ManualMappingCuration",
                    "mapping_file": "mondo.sssom.tsv",
                },
            ]

            source_prefixes = mondo_component_prefixes_by_source_id(records, hpo_path)

            self.assertEqual(
                source_prefixes["UMLS:C0000001"],
                {"UMLS", "HP", "SCTID", "NCIT"},
            )
            self.assertEqual(
                source_prefixes["SCTID:12345"],
                {"UMLS", "HP", "SCTID", "NCIT"},
            )

    def test_mondo_component_prefixes_follow_reverse_hpo_xref_closure(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            hpo_path = tmp_path / "hp.obo"
            hpo_path.write_text(
                "format-version: 1.2\n\n"
                "[Term]\n"
                "id: HP:0000001\n"
                "name: Example phenotype\n"
                "xref: NCIT:C999\n"
                "xref: SNOMEDCT_US:12345\n",
                encoding="utf-8",
            )

            records = [
                {
                    "mondo_id": "MONDO:0000001",
                    "mondo_name": "example disease",
                    "object_id": "NCIT:C999",
                    "object_label": "Linked concept",
                    "predicate_id": "skos:exactMatch",
                    "mapping_justification": "semapv:ManualMappingCuration",
                    "mapping_file": "mondo.sssom.tsv",
                }
            ]

            source_prefixes = mondo_component_prefixes_by_source_id(records, hpo_path)

            self.assertEqual(
                source_prefixes["NCIT:C999"],
                {"NCIT", "HP"},
            )


if __name__ == "__main__":
    unittest.main()
