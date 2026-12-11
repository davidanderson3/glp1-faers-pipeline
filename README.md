# GLP-1 FAERS pipeline

This workflow starts with FDA quarterly FAERS ASCII extracts and builds
ingredient/reaction tables, the MedDRA-to-SNOMED mapped CSV, a counts CSV, and
the HTML mapping report.

The default analysis covers `2018q1` through `2026q1`. Change
`QUARTERS`, `PERIOD`, and `SOURCE_PERIOD` together when intentionally building a
different range.

## Four-ingredient scope

The workflow supports four ingredients:
**dulaglutide, exenatide, liraglutide, and semaglutide**. Extending the workflow
to an additional ingredient involves adding and validating its ingredient name
and RxCUI, brand/product names and RxCUIs, spelling and free-text variants found
in FAERS, and any relevant combination products. Extend the reference rows and
regression tests at the same time.

## What is included

- `Makefile`: portable raw-to-report targets.
- `scripts/`: the pipeline scripts and their local Python dependencies.
- `config/validation.json`: validation thresholds for the default period.
- `data/reference/manual-mapping.xlsx`: the pinned HDS-reviewed manual mapping
  workbook.
- `data/reference/faers_glp1_meddra_snomed_review_overrides.csv`: reviewed
  decisions that supersede workbook rows where applicable.
- `tests/`: focused unit tests for extraction, mapping, and validation logic.

Supply the remaining FAERS records, reference inputs, and terminology releases
using the local layout in [INPUTS.md](INPUTS.md). Generated caches and results
are written under `outputs/`.

## Inputs

- **FDA FAERS quarterly ASCII extracts:** download each configured quarter from
  the [FDA quarterly extract page](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html),
  unzip it, and place its `DRUG`, `REAC`, and `INDI` files under
  `data/raw/faers_ascii_<quarter>/ASCII/`.
- **Four-ingredient target list:** obtain
  `glp1_faers_target_drugs.csv` from the project maintainer and place it under
  `data/reference/`. It contains dulaglutide, exenatide, liraglutide, and
  semaglutide ingredient and product identifiers.
- **UMLS Metathesaurus:** obtain a license and release from
  [NLM UMLS](https://www.nlm.nih.gov/databases/umls.html), then place
  `MRCONSO.RRF` and `MRREL.RRF` under `data/external/umls/META/`.
- **SNOMED CT US Edition:** download an RF2 release through
  [NLM UTS](https://www.nlm.nih.gov/healthit/snomedct/us_edition.html) and place
  its `Snapshot` directory under `data/external/snomed/`.
- **RxNorm:** download a full monthly release from
  [NLM RxNorm](https://www.nlm.nih.gov/research/umls/rxnorm/docs/rxnormfiles.html)
  and place its RRF files under `data/external/rxnorm/rrf/`. Obtain the three
  project lookup CSVs from the maintainer and place them under
  `data/reference/rxnorm_lookup/`.
- **Optional SNOMED CT→MedDRA map:** download the licensed RF2 Simple Map
  package from the [NLM SNOMED CT International Edition page](https://www.nlm.nih.gov/healthit/snomedct/international.html)
  and normalize it to `data/reference/mappings/SNOMED - MedDRA Map.csv`.
- **Optional MedDRA→SNOMED CT map:** licensed MedDRA users obtain the
  spreadsheet release through the [MedDRA mapping page](https://www.meddra.org/mapping)
  and Downloads area, then place the normalized file at
  `data/reference/mappings/MedDRA - SNOMED Map.csv`.
- **Optional OHDSI mapping evidence:** download a MedDRA and SNOMED vocabulary
  bundle from [OHDSI Athena](https://athena.ohdsi.org/) and place
  `CONCEPT.csv`, `CONCEPT_RELATIONSHIP.csv`, and `CONCEPT_SYNONYM.csv` under
  `data/external/ohdsi/`.
- **HDS-reviewed manual mappings:** the repository includes the pinned
  `data/reference/manual-mapping.xlsx` workbook. Each MedDRA code in the
  workbook supplies the reviewed preferred SNOMED target used by the mapper.
- **Review overrides:** the repository includes
  `data/reference/faers_glp1_meddra_snomed_review_overrides.csv`. A row in this
  file supersedes the workbook decision for the same MedDRA code.
- **MedGen, MONDO, and HPO mappings:** the first mapping run downloads the
  public MedGen identifier map, MONDO ontology and SSSOM mappings, and HPO
  ontology into `outputs/cache/`.

The exact filenames, CSV headers, directory tree, and path override variables
are documented in [INPUTS.md](INPUTS.md). Verify the layout with
`make check-inputs`.

## Setup

Use Python 3.9.6 and create an environment:

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements-dev.txt
```

Add the external and non-bundled project inputs described in `INPUTS.md`, then
check the layout before starting the long build:

```sh
make check-inputs
```

## Build

Build the complete outputs and run the validation gate:

```sh
make all
```

Important targets:

- `make faers-jsonl`: join and code each FAERS quarter, then concatenate it.
- `make faers-pairs`: build the aggregated ingredient/adverse-event TSV.
- `make faers-map`: build the mapped CSV.
- `make csvs`: build the four-ingredient shareable CSV/TSV artifacts.
- `make report`: build the FAERS HTML report.
- `make validate`: validate the mapped table and report.
- `make test`: run focused unit tests.
- `make all`: run `csvs`, `report`, and `validate`.

The raw workflow runs serially because the quarterly jobs share terminology
caches. Use the documented `make` commands as written.

MONDO, HPO, and MedGen reference caches are downloaded by the mapping scripts
into `outputs/cache/` as needed. Supply the remaining inputs locally. UMLS
mapping uses the pinned Metathesaurus release files directly; no separate UMLS
search service or API key is required.

## Mapping-source contribution

For the reference 2018Q1-2026Q1 build, 4,937 distinct MedDRA concepts received
a preferred SNOMED mapping. The table assigns each mapping to the source
selected by the mapper and orders the contributions from largest to smallest.

| Selected mapping source | Preferred mappings | Share |
|---|---:|---:|
| UMLS same-CUI mapping | 3,980 | 80.6% |
| Manual review | 700 | 14.2% |
| MedDRA-to-SNOMED map | 238 | 4.8% |
| MONDO exact xref | 14 | 0.3% |
| SNOMED-to-MedDRA map | 5 | 0.1% |

These primary-source counts are mutually exclusive. Other sources can support
the same retained mapping as corroborating evidence; for example, UMLS supports
4,073 of the 4,937 preferred mappings (82.5%) when both primary and
corroborating roles are counted.

## Outputs

The default build writes:

- `outputs/tables/faers_glp1_2018q1_2026q1_ingredient_adverse_event_pairs.tsv`
- `outputs/tables/faers_glp1_2018q1_2026q1_report_input.csv`
- `outputs/tables/faers_glp1_2018q1_2026q1_report_mapped.csv`
- `outputs/tables/faers_glp1_2018q1_2026q1_report_mapped_derivative.csv`
- `outputs/reports/faers_glp1_2018q1_2026q1_cases.csv`
- `outputs/reports/faers_glp1_2018q1_2026q1_report.html`
- `outputs/reports/faers_glp1_2018q1_2026q1_report_mdr_parent.html` when parent
  fallback evidence is available.
- `outputs/reports/faers_glp1_2018q1_2026q1_report_unmatched_choices.tsv`
- `outputs/reports/faers_glp1_2018q1_2026q1_report_unmatched_choices.csv`
- `outputs/metadata/faers_glp1_2018q1_2026q1.provenance.json`

Intermediate JSONL files and downloaded caches are stored under `outputs/`.

## Reproducibility and interpretation

- Keep the UMLS release, SNOMED release, RxNorm release, manual-review files,
  quarter list, and any optional crosswalk/OHDSI releases fixed for a
  reproducible rerun.
- UMLS `MRCONSO.RRF`/`MRREL.RRF` and SNOMED RF2 are the terminology authority.
  The directional crosswalks and OHDSI files contribute optional supporting
  mapping evidence; omitting them leaves their output columns empty and can
  reduce coverage.
- FAERS is a spontaneous-reporting system. Interpret counts and
  disproportionality fields as reporting summaries and evaluate clinical
  causality with appropriate additional evidence.
- `config/validation.json` is calibrated to the default 2018Q1-2026Q1 inputs,
  including the optional evidence files used for that reference build. Review
  its thresholds before validating a different quarter range, evidence bundle,
  or terminology/manual-review release.
