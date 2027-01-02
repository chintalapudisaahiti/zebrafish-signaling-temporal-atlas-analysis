# Zebrafish Tyrosine Kinase Temporal Atlas

This repository has three parts.

1. **Causal strength.** Within each tissue and developmental stage, ΔP measures how much the chance of detecting an NRTK differs between cells that express an RTK and cells that do not. A significant pair is a candidate for an experiment. It is not proof of a biochemical mechanism.
2. **KEGG.** Directed RTK→NRTK paths on zebrafish KEGG maps are a positive-control set. The same ΔP calculation is run on those pairs.
3. **Literature survey.** Each significant pair is checked against the literature, graded for support, and, when unresolved, given a suggested experiment. The suggested experiments are AI-drafted hypotheses for expert review, not evidence.

Run the scripts in `code/`. They read and write the `data/` directory. Commands below are from the repository root.

## Abstract

Tyrosine kinases regulate vertebrate embryogenesis through signaling relationships that vary across tissues and developmental stages. Zebrafish (*Danio rerio*), with its rapid development and rich single-cell atlases, provides a powerful system for discovering and prioritizing candidate RTK→NRTK dependencies for experimental validation of developmental signaling mechanisms.

We present the Zebrafish Tyrosine Kinase Temporal Atlas, a data-driven, minimal-assumption framework for discovering and prioritizing tissue- and stage-resolved receptor tyrosine kinase (RTK) to non-receptor tyrosine kinase (NRTK) candidate dependencies from the DanioCell single-cell transcriptomic dataset. Rather than relying primarily on static pathway knowledge, co-expression, or fitted network models, the framework uses the biological RTK→NRTK orientation and introduces a causal-strength statistic that measures how much NRTK detection probability differs between RTK-positive and RTK-negative cells within the same tissue and developmental stage. This statistic is used for candidate discovery rather than as evidence of biochemical causation. Analysis of 76 RTKs and 43 NRTKs defined 3,268 possible pairs across 20 tissues and 63 developmental-stage labels, with 3,039 showing a significant dependency in at least one tissue–stage context. Evaluating contexts independently preserves transient and tissue-restricted relationships and reconstructs developmental trajectories showing when candidate dependencies emerge, strengthen, weaken, disappear, recur, or change sign. To assess prior evidence, we developed an AI-assisted literature pipeline that classifies support for each candidate, links supported relationships to relevant literature, and identifies literature-unresolved relationships; an AI-based module then proposes context-specific experimental strategies for unresolved candidates. Independently, directed RTK→NRTK relationships from zebrafish KEGG pathway graphs provide a positive-control benchmark for recovery of established signaling structure.

The Atlas therefore integrates minimal-assumption candidate discovery, temporal localization, literature evidence and references, pathway-based benchmarking, and experimental hypothesis generation to identify which RTK→NRTK relationships merit investigation, where they should be examined, and when perturbational testing during development may be most informative.

## Setup

```bash
pip install -r requirements.txt
python -m spacy download en_core_web_sm
```

`en_core_web_sm` is used only by literature Stage 2.

Copy `code/.env.example` to `code/.env` (or to `.env` at the repository root) before the literature survey:

- `NCBI_EMAIL` is required for PubMed retrieval.
- `NCBI_API_KEY` is optional.
- `OPENAI_API_KEY` is required for Stage 3 grading and for the experiment plans. The default model is `gpt-4o-mini`.
- `OPENAI_MODEL` is optional and overrides that default.

Gene mapping also needs network access to ZFIN and Ensembl. `Rscript` and `org.Dr.eg.db` are optional; the mapping still runs if they are absent.

DanioCell expression files are the Sur et al. 2023 matrix. Gene names, cell IDs, and metadata are already in `data/daniocell/`. The count matrix is not in this repository.

Download the UMI counts table from [Daniocell](https://daniocell.nichd.nih.gov/) (Data Availability). That page gives the counts file on GEO series [GSE223922](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223922): `GSE223922_Sur2023_counts.mtx.gz`. Decompress it and save it as `data/daniocell/Sur2023_counts.mtx`. If `data/daniocell/Sur2023_counts.npz` is already present, the scripts use that file instead.

| File | Role |
|------|------|
| `Sur2023_counts.mtx` or `Sur2023_counts.npz` | Count matrix. Download this file; it is not in the repository |
| `GSE223922_Sur2023_counts_rows_genes.txt` | Gene name for each matrix row |
| `GSE223922_Sur2023_counts_cols_cells.txt` | Cell ID for each matrix column |
| `GSE223922_Sur2023_metadata.tsv` | Tissue (`tissue.name`) and stage (`stage.integer`) |

Two count rows are two genes, with one exception. The mapping does not merge symbols that hit different rows in the gene-name file, except `ERBB4` and `ERBB4 (1 of many)`, which are one gene split by sequencing method. The screen reads both rows for it; [the reasons are here](docs/Gene_Identity_ERBB4_and_ephb3b.md#why-the-two-erbb4-rows-are-combined).

## Data directories

| Path | Contents |
|------|----------|
| `data/daniocell/` | DanioCell counts, gene rows, cell IDs, and cell metadata |
| `data/KEGG_Database_TK_List/` | KEGG BRITE RTK and NRTK gene lists |
| `data/pathway_json/` | 195 zebrafish KEGG pathway maps as JSON |
| `data/raw_kgml/` | Same maps as KGML |
| `data/metadata/` | `zebrafish_kegg_pathway_list.json`, `download_summary.json` |
| `data/KEGG_pathways_filtered_RTK_NRTK/` | Maps that contain an RTK or NRTK, plus compiled flow pairs |
| `data/RTK_NRTK_Gene_Mapping/` | Cross-source gene mapping JSON |
| `data/RTK_NRTK_Gene_Mapping_Inputs/` | Seed list used by the mapping script |
| `data/rtk_nrtk_full_list_causal_strength/` | Full RTK×NRTK ΔP tables |
| `data/rtk_nrtk_kegg_flow_pairs_causal_strength/` | ΔP tables for KEGG flow pairs |
| `data/rtk_list.csv` | Released RTK table (82 rows) |
| `data/nrtk_list.csv` | Released NRTK table (47 rows) |
| `data/candidate_pairs.csv` | Released significant summary (27,138 tissue rows) |
| `data/literature_results.csv` | Released literature survey (3,039 pairs) |
| `data/literature_evidence/literature_evidence_trimmed.csv` | Paper-level grades behind the survey, one row per pair and PMID (5,595 rows). `supports_edge` is the grader's own call and `audit_supports_edge` the call after the January 2027 quote-level audit. `verbatim_quote` holds short excerpts from PubMed abstracts, cited by PMID; full abstracts are not included |
| `data/experiment_plans/` | Released experiment plans for the 2,840 literature-unresolved pairs |
| `data/supplementary/` | Supplementary Tables S1, S2 and S4–S6 |
| `code/outputs/` | Literature-stage and experiment-plan files. This directory is gitignored |

`candidate_pairs.csv` has one row per NRTK, RTK, and tissue, with the significant stages in `stages`. `literature_results.csv` has one row per pair.

The released causal-strength screen used 76 RTKs and 43 NRTKs (3,268 pairs; 3,039 significant in at least one tissue and stage). The KEGG positive-control set is 41 RTK→NRTK flow pairs on 4 maps (`dre04012`, `dre04370`, `dre04510`, `dre04540`).

## 1. Causal strength

ΔP in one tissue and stage is

`P(NRTK detected | RTK detected) − P(NRTK detected | RTK not detected)`.

A cell is detected when its count is greater than 0. Relation `P` means ΔP is positive and the test passes at 0.05. Relation `N` means ΔP is negative and the test passes. Small tables use a two-sided Fisher exact test. Larger tables use a pooled two-proportion *z*-test.

### Gene mapping

`code/RTK_NRTK_List_Mapping_From_Multiple_Sources.py` builds one record per gene from the KEGG lists, the curated markdown, the DanioCell gene-name file, ZFIN, and Ensembl.

| | |
|--|--|
| Input | `data/KEGG_Database_TK_List/*.csv`, `code/RTK_NRTK_CuratedLists_ChallaAndSur2023_Gaps.md`, `data/daniocell/GSE223922_Sur2023_counts_rows_genes.txt`, `data/RTK_NRTK_Gene_Mapping_Inputs/RTK_NRTK_DeltaP_2026_4_29.py` |
| Output | `data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json` |

```bash
python code/RTK_NRTK_List_Mapping_From_Multiple_Sources.py
```

`--no-network` uses local files only. `--refresh` re-downloads the ZFIN cache.

The genes behind the ambiguous `ERBB4` and `ephb3` matrix rows are identified in [docs/Gene_Identity_ERBB4_and_ephb3b.md](docs/Gene_Identity_ERBB4_and_ephb3b.md).

### Full RTK×NRTK screen

`code/rtk_nrtk_full_list_causal_strength_analysis.py` pairs every mapped RTK with every mapped NRTK and scores each pair in every tissue and stage. The expression lookup is the DanioCell row name on the mapping record, plus the second row listed there for `ERBB4`.

| | |
|--|--|
| Input | `data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json` and the four files in `data/daniocell/` |
| Output | `data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength.csv` (every test), `full_list_causal_strength_significant.csv` (relation `P` or `N`), `full_list_causal_strength_significant_summary.csv` (one row per NRTK, RTK, and tissue) |

```bash
python code/rtk_nrtk_full_list_causal_strength_analysis.py
python code/rtk_nrtk_full_list_causal_strength_analysis.py --overwrite
python code/rtk_nrtk_full_list_causal_strength_analysis.py --only-receptor ERBB4
```

If the full CSV already exists, the default command rebuilds only the significant table and the summary. `--overwrite` recomputes all three from the count matrix. That step is slow. `--only-receptor` recomputes one receptor, given by its matrix row name, replaces only its rows in the full CSV, and rebuilds the other two.

`data/candidate_pairs.csv` is the released copy of the significant summary.

## 2. KEGG positive control

### Download the gene lists

`code/KeggDatabase_RTK_NRTK_ListDownloadCode.py` downloads KEGG BRITE `dre01001` and writes the zebrafish RTK and NRTK lists.

| | |
|--|--|
| Input | KEGG REST, `https://rest.kegg.jp/get/br:dre01001` |
| Output | `data/KEGG_Database_TK_List/kegg_dre_receptor_tyrosine_kinases_RTK.csv` and `kegg_dre_non_receptor_tyrosine_kinases_NRTK.csv` (TSV copies are written beside them) |

```bash
python code/KeggDatabase_RTK_NRTK_ListDownloadCode.py
```

### Download the pathway maps

`code/KeggDatabaseZebrafishPathwaysDownloadCode.py` downloads every zebrafish (`dre`) KEGG pathway.

| | |
|--|--|
| Input | KEGG REST |
| Output | `data/pathway_json/*.json` (195 maps), `data/raw_kgml/*.xml`, `data/metadata/zebrafish_kegg_pathway_list.json`, `data/metadata/download_summary.json` |

```bash
python code/KeggDatabaseZebrafishPathwaysDownloadCode.py
```

### Find RTK→NRTK paths

`code/RTK_NRTK_KEGG_Pathway_Filter.py` keeps maps that contain an RTK or an NRTK, then searches for a directed path from an RTK box to an NRTK box. Activation, expression, phosphorylation, compound, indirect effect (`..>`), and inhibition (`--|`) are followed. Binding and dephosphorylation are not. Each saved pair records `arrow_kinds` and `path_edges` so later analysis can see which arrows were used. Genes that share a map box are each paired with the genes in the box at the other end of the path.

| | |
|--|--|
| Input | `data/KEGG_Database_TK_List/*.csv`, `data/pathway_json/*.json` |
| Output | `data/KEGG_pathways_filtered_RTK_NRTK/{pathway_id}.json`, `RTK_or_NRTK_KEGG_pathway_list.json`, `RTK_NRTK_KEGG_Flow_Pairs_Compiled.json`, plus `data/RTK_NRTK_KEGG_pathway_list.txt` and `.tsv` |

```bash
python code/RTK_NRTK_KEGG_Pathway_Filter.py
```

The released compiled list has 41 pairs on 4 maps.

### Score the KEGG pairs

`code/RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.py` runs the same ΔP test on the compiled flow pairs.

| | |
|--|--|
| Input | `data/KEGG_pathways_filtered_RTK_NRTK/RTK_NRTK_KEGG_Flow_Pairs_Compiled.json` and `data/daniocell/` |
| Output | `data/rtk_nrtk_kegg_flow_pairs_causal_strength/kegg_flow_pairs_causal_strength.csv`, `kegg_flow_pairs_causal_strength_significant.csv`, `kegg_flow_pairs_causal_strength_significant_summary.csv` |

```bash
python code/RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.py
python code/RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.py --overwrite
```

### Compare the KEGG pairs with other pairs

`code/KEGG_Enrichment_and_Same_Kinase_Comparison.py` counts the significant tissue and stage contexts of each pair, then compares the 32 unique KEGG pairs with (1) all other pairs in the screen and (2) the 18 other pairings of the same 10 RTKs and 5 NRTKs. It uses a one-sided Mann-Whitney *U* test. It does not need the count matrix.

| | |
|--|--|
| Input | `data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant.csv`, `data/KEGG_pathways_filtered_RTK_NRTK/RTK_NRTK_KEGG_Flow_Pairs_Compiled.json`, `data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json`, `data/daniocell/GSE223922_Sur2023_metadata.tsv` |
| Output | `data/rtk_nrtk_kegg_flow_pairs_causal_strength/kegg_comparison_pair_counts.csv` (one row per pair), `kegg_comparison_summary.csv` (one row per comparison) |

```bash
python code/KEGG_Enrichment_and_Same_Kinase_Comparison.py
```

| Comparison | KEGG pairs | Comparison pairs | Fold | *P* |
|--|--|--|--|--|
| All other pairs (3,236) | 9.9% of contexts, median 87.5 | 3.6%, median 17 | 2.7 | 8.5 × 10⁻¹² |
| Same kinases, not a KEGG pair (18) | 9.9% of contexts, median 87.5 | 8.8%, median 74.5 | 1.1 | 0.18 |

KEGG pairs are enriched over the rest of the screen. They are not significantly enriched over other pairings of the same kinases, so the screen recovers known pairs but does not show that it separates them from those pairings.

`code/KEGG_Random_Set_Permutation_Test.py` reads `kegg_comparison_pair_counts.csv` and compares the KEGG pairs with 10,000 random sets of 32 pairs drawn from all 3,268 (seed 20261208, standard library only). No random set reaches the KEGG rate (random-set mean 3.68%, permutation *P* = 0.00010). It writes one row per random set to `kegg_random_set_permutation.csv` in the same folder.

```bash
python code/KEGG_Random_Set_Permutation_Test.py
```

## 3. Literature survey

`code/Literature_Analysis_for_RTK_NRTK_Causality.py` reads the full-list significant summary and keeps pairs that were significant in at least one tissue.

| Stage | What it does | Output directory |
|-------|----------------|------------------|
| 0 | Annotates pairs from curated databases | `code/outputs/stage0_curated_db/` |
| 1 | Retrieves PubMed and Europe PMC records | `code/outputs/stage1_retrieval/` |
| 2 | Drops papers that do not test the pair | `code/outputs/stage2_filter/` |
| 3 | Grades the remaining papers | `code/outputs/stage3_extract_grade/` |
| final | Writes the survey table | `code/outputs/final/survey_results.json` and `survey_results.csv` |

| | |
|--|--|
| Input | `data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant_summary.csv`, `data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json`, `code/.env` |
| Output | The stage directories above. `data/literature_results.csv` is the released survey (3,039 pairs) |

```bash
python code/Literature_Analysis_for_RTK_NRTK_Causality.py
python code/Literature_Analysis_for_RTK_NRTK_Causality.py --stage 1 --resume
python code/Literature_Analysis_for_RTK_NRTK_Causality.py --limit 20
```

`--resume` continues a stage from its checkpoint. `--overwrite` starts that stage over. `--limit` is useful for a short check before a full run.

## 4. Experiment plans for unresolved pairs

`code/Suggest_Experiments_for_Novel_Candidates.py` takes the pairs the survey marked `novel`, attaches their significant tissues and stages, and asks a model to propose validation experiments for each one. The unit is one RTK→NRTK pair, not one protocol per tissue. Each plan holds a hypothesis, recommended contexts, two to four experiments, an overall recommendation, and risks and confounders.

These plans are AI-drafted hypotheses. They are suggestions for an expert to review, not evidence, and not a claim that the relationship is real. No plan was checked at the bench.

| | |
|--|--|
| Input | `code/outputs/final/survey_results.json` (novelty), `data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant_summary.csv`, `full_list_causal_strength_significant.csv`, `code/.env` |
| Output | `code/outputs/suggested_experiments/novel_experiment_suggestions.{jsonl,json,csv}` and `run_progress.json`. `data/experiment_plans/` holds the released JSON and CSV |

```bash
python code/Suggest_Experiments_for_Novel_Candidates.py
python code/Suggest_Experiments_for_Novel_Candidates.py --limit 5
python code/Suggest_Experiments_for_Novel_Candidates.py --overwrite
```

Resume is the default; the run checkpoints to the JSONL after every pair. `--overwrite` starts over. `--limit` is useful for a short check. `--rtk` and `--nrtk` restrict the run to one symbol.

`survey_results.json` is written by the literature survey final stage and is not in this repository, so run that stage first. `--assume-novel` treats every pair in the significant summary as novel instead, which is a different and much larger candidate set.

The released plans use `gpt-4o-mini` and hold 2,840 plans, one per literature-unresolved pair, with 6,338 experiments in total. 2,631 were generated on 22–23 July 2026; the 30 for ERBB4 pairs were generated on 1 January 2027, after the two ERBB4 matrix rows were combined; the remaining 179 were generated on 1 January 2027 for pairs that the literature audit moved into the unresolved set. The CSV has one row per experiment and the JSON one record per pair.

Two things to know when reading the released plans.

- Gene symbols are as the survey supplied them. 38 plans are for a pair whose symbol is the bare `ephb3`, and 45 plans mention bare `ephb3` somewhere in their text; a further 39 are for `ephb3a`. In this dataset bare `ephb3` is `ephb3b` (see [docs/Gene_Identity_ERBB4_and_ephb3b.md](docs/Gene_Identity_ERBB4_and_ephb3b.md)). `ephb3a` is a separate gene and is correct as written. The plan text is kept exactly as generated, so the old label is still in it.
- The tissue and stage counts inside each plan (`n_significant_strata`, `n_tissues`, `priority_tissues`) come from the significant table as it stood in July 2026, before the repeated comparisons were removed from it. For 237 of the 2,840 plans those counts are higher than the current table gives; the other 2,603 agree. The pairs themselves, the tissues and the stages are unaffected. Rerun the script to regenerate the plans against the current tables.

## Supplementary tables

`code/Build_Supplementary_Tables.py` builds both tables from the released data. It uses only the Python standard library.

| | |
|--|--|
| Input | `data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json`, `data/rtk_list.csv`, `data/nrtk_list.csv`, `data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant.csv` |
| Output | `data/supplementary/Table_S1_kinase_inventory.csv`, `data/supplementary/Table_S2_screen_positive_contexts.csv` |
| Also in `data/supplementary/` | `Table_S4_KEGG_positive_controls.csv`, `Table_S5_literature_results.csv`, `Table_S6_literature_audit.csv`, built by `code/Build_Supplementary_Tables_S4_S6.py` |

```bash
python code/Build_Supplementary_Tables.py
```

- **Table S1** has one row per mapped kinase (122: 78 RTKs and 44 NRTKs), with its identifiers and whether it was screened (119 were). `exclusion_reason` says why a kinase was not screened. `sur2023_row_name` gives the main matrix row; for `ERBB4` the screen also reads `ERBB4 (1 of many)`. `n_source_records` and `source_row_names` trace the 129 rows of `rtk_list.csv` and `nrtk_list.csv` to the mapped kinases.
- **Table S2** has one row per screen-positive pair, tissue, and stage (120,024 rows), with cell counts, detection probabilities, ΔP, the test used, and its p-value. The values are copied unchanged from the significant table; only the column names differ.
- **Table S4** has one row per KEGG pathway-instance pair (41 rows): map, kinase families, shortest path length, testable contexts, and screen-positive contexts by sign.
- **Table S5** is `data/literature_results.csv` under its manuscript name: one row per candidate pair (3,039 rows).
- **Table S6** has one row for each of the 378 pairs that Stage 3 called supported (378 rows), with the audited verdict and the PMIDs retained and discarded.

## The January 2027 literature audit

Stage 3 of the literature survey over-counted support. It accepted quotes that list kinases without relating them, quotes naming a different protein whose symbol resembles the queried one (`SRC-1` the transcriptional coactivator for SRC, "Yes1-associated transcriptional regulator" which is YAP, the cell line `Kit 225`, and "TECs" meaning epithelial cells rather than TEC kinase), and quotes about the right receptor with an unrelated partner.

Every supporting record was therefore re-read against its queried pair and kept only where the quote asserts a relationship between that receptor and that non-receptor kinase. This reduced support from 638 records over 378 pairs to **291 records over 199 pairs** (193 Tier A, 1 Tier B, 5 Tier C) across 161 papers, and raised the literature-unresolved set from 2,661 to 2,840 pairs. The audit was generous where a gene appeared under a protein alias or its ligand, and counted direct links in either direction, so 199 is an upper bound.

**The audit was carried out by a language model (Claude, Anthropic), not by expert review.** Its per-pair outcome is released as Table S6 so that individual calls can be rechecked, and `literature_evidence_trimmed.csv` keeps the grader's original `supports_edge` column alongside `audit_supports_edge`.

## Check a run against the released tables

| Check | Released value |
|-------|----------------|
| `data/candidate_pairs.csv` | 27,138 data rows; columns `NRTK`, `RTK`, `Tissue`, `stages` |
| `data/literature_results.csv` | 3,039 data rows |
| `data/experiment_plans/novel_experiment_suggestions.json` | 2,840 plans |
| `data/experiment_plans/novel_experiment_suggestions.csv` | 6,338 data rows, one per experiment |
| `data/rtk_list.csv` / `data/nrtk_list.csv` | 82 and 47 data rows |
| `RTK_NRTK_KEGG_Flow_Pairs_Compiled.json` | 41 flow pairs; 4 pathway IDs |
| `data/pathway_json/` | 195 JSON maps |
