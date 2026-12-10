.PHONY: all check-inputs faers-jsonl faers-pairs faers-map csvs report validate test
.NOTPARALLEL:

PYTHON ?= python3

QUARTERS ?= 2018q1 2018q2 2018q3 2018q4 2019q1 2019q2 2019q3 2019q4 2020q1 2020q2 2020q3 2020q4 2021q1 2021q2 2021q3 2021q4 2022q1 2022q2 2022q3 2022q4 2023q1 2023q2 2023q3 2023q4 2024q1 2024q2 2024q3 2024q4 2025q1 2025q2 2025q3 2025q4 2026q1
PERIOD ?= 2018q1_2026q1
SOURCE_PERIOD ?= 2018Q1-2026Q1

FAERS_ROOT ?= data/raw
TARGET_DRUGS ?= data/reference/glp1_faers_target_drugs.csv
REFERENCE_COUNTS ?= data/reference/glp1_target_drugs.csv
RXNORM_LOOKUP_DIR ?= data/reference/rxnorm_lookup
INGREDIENT_VOCAB ?= $(RXNORM_LOOKUP_DIR)/vocab_rxnorm_ingredient.csv
INGREDIENT_TO_PRODUCT ?= $(RXNORM_LOOKUP_DIR)/vocab_rxnorm_ingredient_to_product.csv
PRODUCT_VOCAB ?= $(RXNORM_LOOKUP_DIR)/vocab_rxnorm_product.csv

UMLS_META_DIR ?= data/external/umls/META
MRCONSO ?= $(UMLS_META_DIR)/MRCONSO.RRF
MRREL ?= $(UMLS_META_DIR)/MRREL.RRF
RXNORM_RELEASE_DIR ?= data/external/rxnorm/rrf
SNOMED_SNAPSHOT ?= data/external/snomed/Snapshot
OHDSI_DIR ?= data/external/ohdsi
OHDSI_CONCEPT ?= $(OHDSI_DIR)/CONCEPT.csv
OHDSI_RELATIONSHIP ?= $(OHDSI_DIR)/CONCEPT_RELATIONSHIP.csv
OHDSI_SYNONYM ?= $(OHDSI_DIR)/CONCEPT_SYNONYM.csv

MAPPING_DIR ?= data/reference/mappings
MEDDRA_SNOMED_MAP ?= $(MAPPING_DIR)/MedDRA - SNOMED Map.csv
SNOMED_MEDDRA_MAP ?= $(MAPPING_DIR)/SNOMED - MedDRA Map.csv
MANUAL_MAPPING_XLSX ?= data/reference/manual-mapping.xlsx
MANUAL_REVIEW_OVERRIDES ?= data/reference/faers_glp1_meddra_snomed_review_overrides.csv

LOCAL_UMLS_SEARCH_URL ?= http://localhost:3000/api/search
LOCAL_UMLS_SEARCH_LIMIT ?= 3
LOCAL_UMLS_SEARCH_TIMEOUT ?= 2.0

MEDGEN_ID_MAPPINGS ?= outputs/cache/MedGenIDMappings.txt.gz
MEDGEN_ID_MAPPINGS_URL ?= https://ftp.ncbi.nlm.nih.gov/pub/medgen/MedGenIDMappings.txt.gz
HPO_OBO ?= outputs/cache/hp.obo
MRCONSO_CACHE ?= outputs/cache/mrconso_cache.pkl.gz

CODED_JSONLS := $(addprefix outputs/json/faers_drug_reac_,$(addsuffix _with_codes.jsonl,$(QUARTERS)))
CODED_JSONL := outputs/json/faers_drug_reac_$(PERIOD)_with_codes.jsonl
PRECOMPUTED_DRUG_JSONL := outputs/json/precomputed_glp1_faers_$(PERIOD)_pairs_drug_reaction.jsonl
PRECOMPUTED_REACTION_JSONL := outputs/json/precomputed_glp1_faers_$(PERIOD)_pairs_reaction_drug.jsonl
PAIRS_TSV := outputs/tables/faers_glp1_$(PERIOD)_ingredient_adverse_event_pairs.tsv
REPORT_INPUT_CSV := outputs/tables/faers_glp1_$(PERIOD)_report_input.csv
MAPPED_CSV := outputs/tables/faers_glp1_$(PERIOD)_report_mapped.csv
MAPPED_DERIVATIVE_CSV := outputs/tables/faers_glp1_$(PERIOD)_report_mapped_derivative.csv
CASES_CSV := outputs/reports/faers_glp1_$(PERIOD)_cases.csv
REPORT_HTML := outputs/reports/faers_glp1_$(PERIOD)_report.html
REPORT_MDR_PARENT_HTML := outputs/reports/faers_glp1_$(PERIOD)_report_mdr_parent.html
PROVENANCE_JSON := outputs/metadata/faers_glp1_$(PERIOD).provenance.json
VALIDATION_CONFIG ?= config/validation.json

DRUG_ASCII := $(shell $(PYTHON) -c 'quarters="$(QUARTERS)".split(); root="$(FAERS_ROOT)"; print(" ".join("%s/faers_ascii_%s/ASCII/DRUG%sQ%s.txt" % (root, q, q[2:4], q[-1]) for q in quarters))')
REAC_ASCII := $(shell $(PYTHON) -c 'quarters="$(QUARTERS)".split(); root="$(FAERS_ROOT)"; print(" ".join("%s/faers_ascii_%s/ASCII/REAC%sQ%s.txt" % (root, q, q[2:4], q[-1]) for q in quarters))')
INDI_ASCII := $(shell $(PYTHON) -c 'quarters="$(QUARTERS)".split(); root="$(FAERS_ROOT)"; print(" ".join("%s/faers_ascii_%s/ASCII/INDI%sQ%s.txt" % (root, q, q[2:4], q[-1]) for q in quarters))')

all: csvs report validate

check-inputs:
	@set -e; missing=0; \
	for path in \
		"$(TARGET_DRUGS)" \
		"$(INGREDIENT_VOCAB)" \
		"$(INGREDIENT_TO_PRODUCT)" \
		"$(PRODUCT_VOCAB)" \
		"$(MRCONSO)" \
		"$(MRREL)" \
		"$(RXNORM_RELEASE_DIR)" \
		"$(SNOMED_SNAPSHOT)" \
		"$(OHDSI_CONCEPT)" \
		"$(OHDSI_RELATIONSHIP)" \
		"$(OHDSI_SYNONYM)" \
		"$(MEDDRA_SNOMED_MAP)" \
		"$(SNOMED_MEDDRA_MAP)" \
		"$(MANUAL_MAPPING_XLSX)" \
		"$(MANUAL_REVIEW_OVERRIDES)" \
		$(foreach path,$(DRUG_ASCII),"$(path)") \
		$(foreach path,$(REAC_ASCII),"$(path)") \
		$(foreach path,$(INDI_ASCII),"$(path)"); do \
		if [ ! -e "$$path" ]; then echo "Missing: $$path"; missing=1; fi; \
	done; \
	if [ "$$missing" -ne 0 ]; then echo "See INPUTS.md for acquisition and layout instructions."; exit 1; fi; \
	echo "Required local inputs are present."

outputs/json/faers_drug_reac_%_with_codes.jsonl:
	@set -e; \
	mkdir -p "$(dir $@)" outputs/cache; \
	quarter="$*"; \
	year="$${quarter%q*}"; \
	q="$${quarter#*q}"; \
	yy="$${year#20}"; \
	suffix="$${yy}Q$${q}"; \
	raw_dir="$(FAERS_ROOT)/faers_ascii_$${quarter}/ASCII"; \
	tmp="$@.tmp"; \
	trap 'rm -f "$$tmp"' EXIT; \
	$(PYTHON) scripts/extract_drug_reac_json.py \
		--drug "$$raw_dir/DRUG$${suffix}.txt" \
		--reac "$$raw_dir/REAC$${suffix}.txt" \
		--indi "$$raw_dir/INDI$${suffix}.txt" \
		--out "$$tmp" \
		--format jsonl \
		--drug-list "$(TARGET_DRUGS)" \
		--ingredient-vocab "$(INGREDIENT_VOCAB)" \
		--ingredient-to-product "$(INGREDIENT_TO_PRODUCT)" \
		--product-vocab "$(PRODUCT_VOCAB)" \
		--mrconso "$(MRCONSO)" \
		--mrconso-cache "$(MRCONSO_CACHE)" \
		--mdr-to-snomed "$(MEDDRA_SNOMED_MAP)" \
		--snomed-to-mdr "$(SNOMED_MEDDRA_MAP)" \
		--case-key-prefix "$$quarter"; \
	mv "$$tmp" "$@"

$(CODED_JSONL): $(CODED_JSONLS)
	@set -e; \
	mkdir -p "$(dir $@)"; \
	tmp="$@.tmp"; \
	trap 'rm -f "$$tmp"' EXIT; \
	: > "$$tmp"; \
	for jsonl in $(CODED_JSONLS); do cat "$$jsonl" >> "$$tmp"; done; \
	mv "$$tmp" "$@"

faers-jsonl: $(CODED_JSONL)

$(PRECOMPUTED_REACTION_JSONL): $(CODED_JSONL) scripts/precompute_tables.py
	@mkdir -p "$(dir $@)"
	$(PYTHON) scripts/precompute_tables.py \
		--jsonl "$(CODED_JSONL)" \
		--drug-list "$(TARGET_DRUGS)" \
		--out-drug "$(PRECOMPUTED_DRUG_JSONL)" \
		--out-reaction "$(PRECOMPUTED_REACTION_JSONL)"

$(PAIRS_TSV): $(PRECOMPUTED_REACTION_JSONL) scripts/export_faers_rxcui_meddra_snomed_pairs.py
	@mkdir -p "$(dir $@)"
	$(PYTHON) scripts/export_faers_rxcui_meddra_snomed_pairs.py \
		--input "$(PRECOMPUTED_REACTION_JSONL)" \
		--drug-list "$(TARGET_DRUGS)" \
		--ingredient-vocab "$(INGREDIENT_VOCAB)" \
		--ingredient-to-product "$(INGREDIENT_TO_PRODUCT)" \
		--mrconso "$(MRCONSO)" \
		--rxnorm-release-dir "$(RXNORM_RELEASE_DIR)" \
		--output "$@"

faers-pairs: $(PAIRS_TSV)

$(REPORT_INPUT_CSV): $(PAIRS_TSV) scripts/export_faers_glp1_report_input_from_pairs.py
	@mkdir -p "$(dir $@)"
	$(PYTHON) scripts/export_faers_glp1_report_input_from_pairs.py \
		--input "$(PAIRS_TSV)" \
		--output "$@" \
		--source-period "$(SOURCE_PERIOD)"

$(MEDGEN_ID_MAPPINGS): scripts/fetch_medgen_id_mappings.py scripts/_medgen_mapping.py
	@mkdir -p "$(dir $@)"
	$(PYTHON) scripts/fetch_medgen_id_mappings.py \
		--output "$@" \
		--url "$(MEDGEN_ID_MAPPINGS_URL)"

$(MAPPED_CSV): $(REPORT_INPUT_CSV) $(MEDGEN_ID_MAPPINGS) scripts/map_drug_effect_pairs_snomed.py
	@set -e; \
	mkdir -p "$(dir $@)" outputs/cache; \
	tmp="$@.tmp"; \
	trap 'rm -f "$$tmp"' EXIT; \
	$(PYTHON) scripts/map_drug_effect_pairs_snomed.py \
		--in "$(REPORT_INPUT_CSV)" \
		--out "$$tmp" \
		--in-delimiter ',' \
		--out-delimiter ',' \
		--mrconso-cache "$(MRCONSO_CACHE)" \
		--mrconso "$(MRCONSO)" \
		--mrrel "$(MRREL)" \
		--meddra-map "$(MEDDRA_SNOMED_MAP)" \
		--snomed-map "$(SNOMED_MEDDRA_MAP)" \
		--ohdsi-concept "$(OHDSI_CONCEPT)" \
		--ohdsi-relationship "$(OHDSI_RELATIONSHIP)" \
		--concept-synonym "$(OHDSI_SYNONYM)" \
		--snapshot-root "$(SNOMED_SNAPSHOT)" \
		--medgen-id-mappings "$(MEDGEN_ID_MAPPINGS)" \
		--medgen-id-mappings-url "$(MEDGEN_ID_MAPPINGS_URL)" \
		--local-umls-search-url "$(LOCAL_UMLS_SEARCH_URL)" \
		--local-umls-search-limit "$(LOCAL_UMLS_SEARCH_LIMIT)" \
		--local-umls-search-timeout "$(LOCAL_UMLS_SEARCH_TIMEOUT)" \
		--enable-hpo-xrefs \
		--hpo-obo "$(HPO_OBO)" \
		--manual-mapping-xlsx "$(MANUAL_MAPPING_XLSX)" \
		--manual-review-overrides "$(MANUAL_REVIEW_OVERRIDES)"; \
	mv "$$tmp" "$@"

faers-map: $(MAPPED_CSV)

$(MAPPED_DERIVATIVE_CSV): $(MAPPED_CSV) scripts/export_faers_glp1_report_mapped_derivative.py
	$(PYTHON) scripts/export_faers_glp1_report_mapped_derivative.py --in "$<" --out "$@"

$(CASES_CSV): $(MAPPED_CSV) scripts/export_faers_glp1_four_ingredient_report_counts_with_ids.py
	@mkdir -p "$(dir $@)"
	$(PYTHON) scripts/export_faers_glp1_four_ingredient_report_counts_with_ids.py \
		--input-csv "$(MAPPED_CSV)" \
		--drug-list "$(TARGET_DRUGS)" \
		$(foreach path,$(REAC_ASCII),--reac "$(path)") \
		--output "$@"

csvs: $(PAIRS_TSV) $(REPORT_INPUT_CSV) $(MAPPED_CSV) $(MAPPED_DERIVATIVE_CSV) $(CASES_CSV)

$(REPORT_HTML): $(MAPPED_CSV) scripts/build_drug_effect_pairs_snomed_report.py
	@set -e; \
	mkdir -p "$(dir $@)"; \
	tmp_dir="$$(mktemp -d "$(dir $@).report.XXXXXX")"; \
	tmp="$$tmp_dir/$$(basename "$@")"; \
	tmp_parent="$${tmp%.html}_mdr_parent.html"; \
	trap 'rm -f "$$tmp" "$$tmp_parent"; rmdir "$$tmp_dir" 2>/dev/null || true' EXIT; \
	$(PYTHON) scripts/build_drug_effect_pairs_snomed_report.py \
		--in "$(MAPPED_CSV)" \
		--out "$$tmp" \
		--unmatched-choice-out "$(REPORT_HTML:.html=_unmatched_choices.tsv)" \
		--delimiter ',' \
		--title 'GLP-1 Target FAERS Mapping Summary ($(SOURCE_PERIOD))' \
		--ingredient-column ingredient_names \
		--drug-summary-mode matched \
		--reference-counts "$(REFERENCE_COUNTS)" \
		--manual-unmatched-section none \
		--mrconso "$(MRCONSO)" \
		--mrrel "$(MRREL)" \
		--snapshot-root "$(SNOMED_SNAPSHOT)" \
		--local-umls-search-url "$(LOCAL_UMLS_SEARCH_URL)" \
		--local-umls-search-limit "$(LOCAL_UMLS_SEARCH_LIMIT)" \
		--local-umls-search-timeout "$(LOCAL_UMLS_SEARCH_TIMEOUT)"; \
	if [ -f "$$tmp_parent" ]; then mv "$$tmp_parent" "$(REPORT_MDR_PARENT_HTML)"; fi; \
	mv "$$tmp" "$@"; \
	rmdir "$$tmp_dir"; \
	trap - EXIT

report: $(REPORT_HTML)

validate: $(REPORT_HTML) $(MAPPED_CSV)
	@mkdir -p "$(dir $(PROVENANCE_JSON))"
	$(PYTHON) scripts/validate_glp1_faers_pipeline.py \
		--mapped-tsv "$(MAPPED_CSV)" \
		--report-html "$(REPORT_HTML)" \
		--config "$(VALIDATION_CONFIG)" \
		--mapped-provenance-out "$(PROVENANCE_JSON)"

test:
	$(PYTHON) -m pytest -q tests
