# Input files

Keep the files in this document in the documented local directories. The
repository already includes the two HDS-reviewed files in section 7. Obtain and
use the remaining licensed UMLS, SNOMED CT, MedDRA, RxNorm, and optional OHDSI
content under the applicable licenses.

Run `make check-inputs` after adding the files. Every path can also be replaced
on the command line with the Make variable shown below.

## 1. FDA quarterly FAERS ASCII files

Download the ASCII ZIP for every quarter in the configured `QUARTERS` list from
the FDA quarterly extract page:

<https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html>

Extract each ZIP to this layout (case-sensitive filenames shown):

```text
data/raw/
  faers_ascii_2018q1/ASCII/
    DRUG18Q1.txt
    REAC18Q1.txt
    INDI18Q1.txt
  ...
  faers_ascii_2026q1/ASCII/
    DRUG26Q1.txt
    REAC26Q1.txt
    INDI26Q1.txt
```

Set `FAERS_ROOT` to use a different parent directory.

The FDA files are quarterly and non-cumulative. Use the quarterly ASCII extracts
linked above for this workflow.

## 2. GLP-1 target list

Create `data/reference/glp1_faers_target_drugs.csv` (`TARGET_DRUGS`). The
pipeline expects the following columns and rows for exactly four ingredients:

```csv
Drug,RxCUI,Ingredient,AliasType,Source,PublishedDate,ProductRxCUI,SetID,Title
```

The supported ingredient rows are **dulaglutide, exenatide, liraglutide, and
semaglutide**. Use ingredient RxCUIs and
`AliasType=manual_ingredient`. `Drug`, `Ingredient`, `RxCUI`, and `AliasType`
are the key matching fields.

Supporting an additional ingredient involves corresponding code and reference
logic for its ingredient and brand/product names, RxCUIs, spelling and FAERS
free-text variants, and any combination products, plus regression tests for
those rules.

An optional `data/reference/glp1_target_drugs.csv` (`REFERENCE_COUNTS`) can hold
the broader reference/product rows displayed by compatible report modes. The
FAERS report uses `drug-summary-mode=matched`.

## 3. UMLS Metathesaurus

Obtain a UMLS license and download one release from NLM:

<https://www.nlm.nih.gov/databases/umls.html>

Place these two files from the same release at:

```text
data/external/umls/META/MRCONSO.RRF
data/external/umls/META/MRREL.RRF
```

Use `UMLS_META_DIR`, or set `MRCONSO` and `MRREL` individually, for a different
location. The default configuration uses UMLS 2026AA. `MRCONSO.RRF` is also used
to build `outputs/cache/mrconso_cache.pkl.gz` during the first extraction step.

## 4. SNOMED CT US Edition RF2 Snapshot

Download the SNOMED CT US Edition through NLM UTS:

<https://www.nlm.nih.gov/healthit/snomedct/us_edition.html>

Extract the release and point `SNOMED_SNAPSHOT` at its `Snapshot` directory.
The directory must contain the active RF2 concept, description, and relationship
snapshot files. The default is `data/external/snomed/Snapshot`.

## 5. RxNorm release and lookup CSVs

Download and extract an NLM full monthly RxNorm release:

<https://www.nlm.nih.gov/research/umls/rxnorm/docs/rxnormfiles.html>

Set `RXNORM_RELEASE_DIR` to either the release root or its `rrf/` directory. It
must contain `RXNCONSO.RRF` and `RXNREL.RRF`.

The extraction stage also needs these three RxNorm lookup exports:

```text
data/reference/rxnorm_lookup/vocab_rxnorm_ingredient.csv
data/reference/rxnorm_lookup/vocab_rxnorm_ingredient_to_product.csv
data/reference/rxnorm_lookup/vocab_rxnorm_product.csv
```

Their required headers are:

```text
vocab_rxnorm_ingredient.csv:            rxnorm_id,rxnorm_name,rxnorm_term_type
vocab_rxnorm_ingredient_to_product.csv: product_id,ingredient_id
vocab_rxnorm_product.csv:               rxnorm_id,rxnorm_name,rxnorm_term_type
```

Obtain the same project exports from the maintainer for exact reproduction, or
build equivalent tables from the pinned RxNorm release. Override their paths with
`INGREDIENT_VOCAB`, `INGREDIENT_TO_PRODUCT`, and `PRODUCT_VOCAB`.

## 6. Optional MedDRA-SNOMED and OHDSI mapping evidence

None of the files in this section is required to run the pipeline. When absent,
the corresponding evidence columns remain empty and mapping coverage can be
lower.

### SNOMED CT to MedDRA

NLM distributes the licensed **SNOMED CT→MedDRA Simple Map** in RF2 format from
the [SNOMED CT International Edition download page](https://www.nlm.nih.gov/healthit/snomedct/international.html).
The [April 2026 NLM release notice](https://www.nlm.nih.gov/pubs/techbull/mj26/brief/mj26_snomed_meddra.html)
explains the UMLS license/login requirement and the dependent SNOMED CT release.

Normalize the RF2 map to this project CSV:

```text
data/reference/mappings/SNOMED - MedDRA Map.csv
```

The project CSV uses SNOMED CT code in column 1 and MedDRA code in column 3.
Override its path with `SNOMED_MEDDRA_MAP`.

### MedDRA to SNOMED CT

Obtain the licensed **MedDRA→SNOMED CT** spreadsheet from the
[MedDRA mapping page](https://www.meddra.org/mapping) and its authenticated
Downloads area. Normalize it, if necessary, to:

```text
data/reference/mappings/MedDRA - SNOMED Map.csv
```

The project CSV uses MedDRA code in column 1 and SNOMED CT code in column 3.
Override its path with `MEDDRA_SNOMED_MAP`.

These are directional maps, not a complete crosswalk between the two
terminologies. Keep the map releases pinned with the corresponding MedDRA and
SNOMED CT releases for reproducibility.

### OHDSI

Download an OHDSI Athena vocabulary bundle containing MedDRA and SNOMED:

<https://athena.ohdsi.org/>

Place these tab-delimited files at:

```text
data/external/ohdsi/CONCEPT.csv
data/external/ohdsi/CONCEPT_RELATIONSHIP.csv
data/external/ohdsi/CONCEPT_SYNONYM.csv
```

Override the directory with `OHDSI_DIR`. These tables supply optional supporting
mapping and metadata evidence; UMLS/SNOMED remain authoritative for terminology
identity and activity. `make check-inputs` reports missing files from this
section as informational warnings rather than failures.

## 7. HDS-reviewed manual mappings

The repository includes and tracks the pinned HDS-reviewed mapping workbook and
the subsequent review decisions at:

```text
data/reference/manual-mapping.xlsx
data/reference/faers_glp1_meddra_snomed_review_overrides.csv
```

No separate download is required for these two default inputs. Override their
paths with `MANUAL_MAPPING_XLSX` and `MANUAL_REVIEW_OVERRIDES` when testing an
intentional replacement. The mapper joins workbook rows by MedDRA code and uses
the workbook SCTID and SNOMED term as the preferred manual mapping. The review
CSV supersedes a workbook row with the same MedDRA code and records later target
corrections, vocabulary dispositions, and reviewed No Map decisions. The
override CSV has this header:

```csv
meddra_code,meddra_name,reviewed_target_vocab,reviewed_target_code,reviewed_target_name,map_equivalency,semantic_tag,review_comment,automap_match_check,automap_issue,review_source_file,review_source_row
```

## 8. Automatically downloaded caches

The pipeline downloads these public resources as needed and stores them under
`outputs/cache/`:

- NCBI MedGen `MedGenIDMappings.txt.gz`
- MONDO OBO and official SSSOM mapping files
- HPO OBO

The first mapping run downloads these resources using network access.
Pre-populated caches make the resources available locally.
