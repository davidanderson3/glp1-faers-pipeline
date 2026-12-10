import math
import csv
import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from export_faers_rxcui_meddra_snomed_pairs import (  # noqa: E402
    compute_disproportionality_stats,
    load_snomed_names_from_mrconso,
)
from export_glp1_faers_pairs_from_source_csv import export_pairs  # noqa: E402
from export_glp1_faers_event_report_counts import export_report_counts  # noqa: E402


class ExportFaersPairsTests(unittest.TestCase):
    def test_exporter_writes_plain_pair_columns(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            input_path = tmp_path / "reaction_drug.jsonl"
            output_path = tmp_path / "pairs.tsv"
            drug_list_path = tmp_path / "drugs.csv"
            ingredient_vocab_path = tmp_path / "ingredient.csv"
            ingredient_to_product_path = tmp_path / "ingredient_to_product.csv"
            product_vocab_path = tmp_path / "product.csv"
            mrconso_path = tmp_path / "MRCONSO.RRF"

            input_records = [
                {
                    "label": "Nausea",
                    "code": "10028813",
                    "snomed_codes": ["422587007"],
                    "avg_incidence_per_1000": "30.0",
                    "drugs": [
                        {
                            "label": "ALPHA",
                            "ingredient": "alpha",
                            "rxcui": ["1"],
                            "count": 10,
                            "supporting_drug_rows": 12,
                            "exposed_case_count": 100,
                            "incidence_per_1000": "100.0",
                            "multiple_of_avg": "3.33",
                            "role_codes": ["PS"],
                            "role_case_counts": {"PS": 10},
                        },
                        {
                            "label": "BETA",
                            "ingredient": "beta",
                            "rxcui": ["2"],
                            "count": 5,
                            "supporting_drug_rows": 6,
                            "exposed_case_count": 200,
                            "incidence_per_1000": "25.0",
                            "multiple_of_avg": "0.83",
                            "role_codes": ["PS"],
                            "role_case_counts": {"PS": 5},
                        },
                    ],
                }
            ]
            input_path.write_text(
                "\n".join(json.dumps(record) for record in input_records) + "\n",
                encoding="utf-8",
            )
            drug_list_path.write_text("Drug,RxCUI\nALPHA,1\nBETA,2\n", encoding="utf-8")
            ingredient_vocab_path.write_text(
                "rxnorm_id,rxnorm_name\n1,alpha\n2,beta\n",
                encoding="utf-8",
            )
            ingredient_to_product_path.write_text(
                "product_id,ingredient_id\n10,1\n20,2\n",
                encoding="utf-8",
            )
            product_vocab_path.write_text(
                "rxnorm_id,rxnorm_name,rxnorm_term_type\n"
                "10,alpha 1 MG tablet,SCD\n"
                "20,beta 1 MG tablet,SCD\n",
                encoding="utf-8",
            )
            mrconso_path.write_text(
                "C0000000|ENG|P|L0000000|PF|S0000000|Y|A0000000||SC0000000||SNOMEDCT_US|PT|422587007|Nausea|0|N|256|\n",
                encoding="latin-1",
            )

            subprocess.run(
                [
                    sys.executable,
                    str(REPO_ROOT / "scripts" / "export_faers_rxcui_meddra_snomed_pairs.py"),
                    "--input",
                    str(input_path),
                    "--output",
                    str(output_path),
                    "--drug-list",
                    str(drug_list_path),
                    "--ingredient-vocab",
                    str(ingredient_vocab_path),
                    "--ingredient-to-product",
                    str(ingredient_to_product_path),
                    "--product-vocab",
                    str(product_vocab_path),
                    "--product-lookup-source",
                    "product-vocab",
                    "--mrconso",
                    str(mrconso_path),
                ],
                check=True,
                cwd=REPO_ROOT,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )

            with output_path.open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                rows = list(reader)

            self.assertEqual(len(rows), 2)
            self.assertIn("ingredient_rxcui", reader.fieldnames)
            self.assertIn("adverse_event_meddra_id", reader.fieldnames)
            self.assertIn("signal_weight", reader.fieldnames)
            self.assertNotIn("edge_id", reader.fieldnames)
            self.assertNotIn("subject_id", reader.fieldnames)
            self.assertNotIn("object_id", reader.fieldnames)
            self.assertEqual(rows[0]["adverse_event_snomed_codes"], "422587007")
            self.assertFalse(rows[0]["ingredient_rxcui"].startswith("RXCUI:"))
            self.assertFalse(rows[0]["adverse_event_meddra_id"].startswith("MedDRA:"))

    def test_source_csv_converter_filters_targets_and_computes_weights(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            source_path = tmp_path / "source.csv"
            drug_list_path = tmp_path / "targets.csv"
            output_path = tmp_path / "pairs.tsv"
            counts_output_path = tmp_path / "pair_counts.tsv"

            source_fieldnames = [
                "rxcui",
                "effect_meddra_id",
                "effect_name",
                "drug_labels",
                "source_rxcuis",
                "ingredient_names",
                "expanded_brand_names",
                "matched_faers_drugnames",
                "matched_faers_prod_ai",
                "role_codes",
                "role_case_counts",
                "supporting_drug_rows",
                "faers_case_count",
                "faers_exposed_case_count",
                "max_incidence_per_1000",
                "avg_incidence_per_1000",
                "max_multiple_of_avg",
                "preferred_mapping_codes",
                "preferred_mapping_strings",
            ]
            source_rows = [
                {
                    "rxcui": "1",
                    "effect_meddra_id": "10028813",
                    "effect_name": "Nausea",
                    "drug_labels": "alpha",
                    "source_rxcuis": "1",
                    "ingredient_names": "alpha",
                    "expanded_brand_names": "Alpha",
                    "matched_faers_drugnames": "ALPHA",
                    "matched_faers_prod_ai": "ALPHA",
                    "role_codes": "PS",
                    "role_case_counts": "PS:10",
                    "supporting_drug_rows": "10",
                    "faers_case_count": "10",
                    "faers_exposed_case_count": "100",
                    "max_incidence_per_1000": "100.0000",
                    "avg_incidence_per_1000": "50.0000",
                    "max_multiple_of_avg": "2.00",
                    "preferred_mapping_codes": "422587007",
                    "preferred_mapping_strings": "Nausea",
                },
                {
                    "rxcui": "2",
                    "effect_meddra_id": "10028813",
                    "effect_name": "Nausea",
                    "drug_labels": "beta",
                    "source_rxcuis": "2",
                    "ingredient_names": "beta",
                    "faers_case_count": "5",
                    "faers_exposed_case_count": "200",
                },
                {
                    "rxcui": "3",
                    "effect_meddra_id": "10028813",
                    "effect_name": "Nausea",
                    "drug_labels": "gamma",
                    "source_rxcuis": "3",
                    "ingredient_names": "gamma",
                    "faers_case_count": "7",
                    "faers_exposed_case_count": "300",
                },
            ]
            with source_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=source_fieldnames)
                writer.writeheader()
                writer.writerows(source_rows)
            drug_list_path.write_text("Drug,RxCUI,Ingredient\nALPHA,1,alpha\nBETA,2,beta\n", encoding="utf-8")

            count = export_pairs(source_path, drug_list_path, output_path)

            with output_path.open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                rows = list(reader)

            self.assertEqual(count, 2)
            self.assertEqual(len(rows), 2)
            self.assertNotIn("edge_id", reader.fieldnames)
            self.assertEqual({row["ingredient_rxcui"] for row in rows}, {"1", "2"})
            alpha = next(row for row in rows if row["ingredient_rxcui"] == "1")
            self.assertEqual(alpha["adverse_event_snomed_codes"], "422587007")
            self.assertEqual(alpha["target_universe_total_exposed_case_count"], "300")
            self.assertEqual(alpha["A"], "10")
            self.assertEqual(alpha["B"], "90")
            self.assertEqual(alpha["C"], "5")
            self.assertEqual(alpha["D"], "195")
            self.assertAlmostEqual(float(alpha["PRR"]), 4.0)
            self.assertGreater(float(alpha["signal_weight"]), 0)

            count = export_pairs(source_path, drug_list_path, counts_output_path, counts_only=True)

            with counts_output_path.open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                rows = list(reader)

            self.assertEqual(count, 2)
            self.assertEqual(len(rows), 2)
            self.assertNotIn("signal_weight", reader.fieldnames)
            self.assertNotIn("PRR", reader.fieldnames)
            self.assertNotIn("ROR", reader.fieldnames)
            self.assertNotIn("max_incidence_per_1000", reader.fieldnames)
            alpha = next(row for row in rows if row["ingredient_rxcui"] == "1")
            self.assertEqual(alpha["ingredient_adverse_event_case_count"], "10")
            self.assertEqual(alpha["ingredient_case_count"], "100")
            self.assertEqual(alpha["ingredient_without_adverse_event_case_count"], "90")
            self.assertEqual(alpha["target_universe_case_count"], "300")
            self.assertEqual(alpha["target_universe_adverse_event_case_count"], "15")
            self.assertEqual(alpha["comparator_case_count"], "200")
            self.assertEqual(alpha["comparator_adverse_event_case_count"], "5")
            self.assertEqual(alpha["comparator_without_adverse_event_case_count"], "195")

    def test_event_report_counts_include_only_ingredient_count_and_total_faers_event_count(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            source_path = tmp_path / "source.csv"
            drug_list_path = tmp_path / "targets.csv"
            reac_path = tmp_path / "REAC.txt"
            output_path = tmp_path / "event_report_counts.tsv"

            source_fieldnames = [
                "rxcui",
                "effect_meddra_id",
                "effect_name",
                "drug_labels",
                "source_rxcuis",
                "ingredient_names",
                "faers_case_count",
                "preferred_mapping_codes",
                "preferred_mapping_strings",
            ]
            source_rows = [
                {
                    "rxcui": "1",
                    "effect_meddra_id": "10028813",
                    "effect_name": "Nausea",
                    "drug_labels": "alpha",
                    "source_rxcuis": "1",
                    "ingredient_names": "alpha",
                    "faers_case_count": "2",
                    "preferred_mapping_codes": "422587007",
                    "preferred_mapping_strings": "Nausea",
                }
            ]
            with source_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=source_fieldnames)
                writer.writeheader()
                writer.writerows(source_rows)
            drug_list_path.write_text("Drug,RxCUI,Ingredient\nALPHA,1,alpha\n", encoding="utf-8")
            reac_path.write_text(
                "primaryid$caseid$pt$drug_rec_act\n"
                "p1$c1$Nausea$\n"
                "p2$c2$Nausea$\n"
                "p2$c2$Nausea$\n"
                "p3$c3$Rash$\n",
                encoding="latin-1",
            )

            summary = export_report_counts(source_path, drug_list_path, reac_path, output_path)

            with output_path.open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                rows = list(reader)

            self.assertEqual(summary["rows"], 1)
            self.assertEqual(summary["matched_event_names"], 1)
            self.assertEqual(rows[0]["ingredient_adverse_event_report_count"], "2")
            self.assertEqual(rows[0]["faers_adverse_event_report_count"], "2")
            self.assertNotIn("signal_weight", reader.fieldnames)
            self.assertNotIn("PRR", reader.fieldnames)
            self.assertNotIn("ingredient_case_count", reader.fieldnames)
            self.assertNotIn("comparator_case_count", reader.fieldnames)

    def test_compute_disproportionality_stats_uses_prr_log_error(self):
        stats = compute_disproportionality_stats(a=10, b=90, c=20, d=880)

        expected_prr = (10 / 100) / (20 / 900)
        expected_error = math.sqrt((1 / 10) - (1 / 100) + (1 / 20) - (1 / 900))
        expected_lcl = math.exp(math.log(expected_prr) - (1.96 * expected_error))

        self.assertAlmostEqual(stats["PRR"], expected_prr)
        self.assertAlmostEqual(stats["PRR_error"], expected_error)
        self.assertAlmostEqual(stats["PRR_lcl_95"], expected_lcl)
        self.assertAlmostEqual(stats["mean_reporting_frequency"], 0.1)
        self.assertGreater(stats["signal_weight"], 0)

    def test_compute_disproportionality_stats_continuity_corrects_signal_weight(self):
        stats = compute_disproportionality_stats(a=5, b=95, c=0, d=100)

        self.assertTrue(math.isinf(stats["PRR"]))
        self.assertIsNone(stats["PRR_error"])
        self.assertIsNotNone(stats["PRR_haldane"])
        self.assertIsNotNone(stats["PRR_haldane_error"])
        self.assertGreaterEqual(stats["signal_weight"], 0)

    def test_load_snomed_names_from_mrconso_returns_best_name_by_code(self):
        with TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            mrconso_path = tmp_path / "MRCONSO.RRF"
            mrconso_path.write_text(
                "C0000000|ENG|P|L0000000|PF|S0000000|Y|A0000000||SC0000000||SNOMEDCT_US|SY|166891009|Low blood glucose|0|N|256|\n"
                "C0000001|ENG|P|L0000001|PF|S0000001|Y|A0000001||SC0000001||SNOMEDCT_US|PT|166891009|Blood glucose decreased|0|N|256|\n",
                encoding="latin-1",
            )

            names = load_snomed_names_from_mrconso(
                str(mrconso_path),
                {"166891009"},
            )
            self.assertEqual(names["166891009"], "Blood glucose decreased")


if __name__ == "__main__":
    unittest.main()
