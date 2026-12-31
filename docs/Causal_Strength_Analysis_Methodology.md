# Causal-strength (ΔP) analysis methodology

This document describes the **statistical methodology** used to nominate directed RTK→NRTK candidate dependencies from DanioCell / Sur *et al.* 2023 single-cell RNA-seq. It is the methods write-up; per-script run guides are listed at the end.

**Claim discipline.** ΔP is **conditional co-expression in single cells**. It nominates candidate RTK→NRTK dependencies. It is **not** interventional causality. The RTK→NRTK arrow is a **biological assumption** (receptor upstream of non-receptor kinase), not a data-derived direction.

---

## 1. Purpose and two analysis scopes

The same ΔP / significance engine (`danio_cell_causal_strength_core.py`) is applied to two pair sets:

| Analysis | Pair source | Script | Output folder |
|----------|-------------|--------|---------------|
| **KEGG-validated** | 41 RTK→NRTK flow pairs on zebrafish KEGG maps | `RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.py` | `Data/rtk_nrtk_kegg_flow_pairs_causal_strength/` |
| **Full list** | Every mapped RTK × every mapped NRTK (78 × 44 gene records) | `rtk_nrtk_full_list_causal_strength_analysis.py` | `Data/rtk_nrtk_full_list_causal_strength/` |

The **full-list** significant summary is the source of truth for the literature survey. The **KEGG** analysis asks whether map-validated edges are also co-expressed in DanioCell. Headline counts are in **Results** below.

---

## 2. Data

| Input | Role |
|-------|------|
| Sur2023 / DanioCell counts (`Sur2023_counts.npz` or `.mtx`) | Sparse gene × cell expression |
| `GSE223922_Sur2023_counts_rows_genes.txt` | Gene row names (lookup keys) |
| `GSE223922_Sur2023_counts_cols_cells.txt` | Cell barcodes |
| `GSE223922_Sur2023_metadata.tsv` | Tissue (`tissue.name`) and developmental stage |

**Gene lookup** uses DanioCell / Sur2023 symbols (`egfra`, `src`), not KEGG IDs. The full-list analysis prefers `identifiers.sur2023_row_name` from `Data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json`, then the canonical symbol. Case-insensitive match is allowed; parenthetical suffixes are stripped if needed. Pairs whose symbols are absent from the matrix are skipped (`ackc`, `epha5`, `epha10`).

**ERBB4 is read from two rows.** The matrix splits this one gene (si:ch73-383l1.1) by sequencing method: `ERBB4` has only Drop-seq cells (3–12 hpf) and `ERBB4 (1 of many)` only 10x cells (14–120 hpf). A cell counts as ERBB4-positive if either row has a count above 0; with the first row alone, ERBB4 would be untested after 12 hpf. The second row is listed in `identifiers.sur2023_additional_rows`, and no other screened kinase has one. Reasons and effect: [Why the two ERBB4 rows are combined](Gene_Identity_ERBB4_and_ephb3b.md#why-the-two-erbb4-rows-are-combined).

---

## 3. Unit of analysis

For each RTK (receptor) *R* and NRTK (target) *N*, statistics are computed **separately in each tissue × developmental-stage stratum**.

- Tissue column: `tissue.name`
- Stage: first available among `stage`, `development.stage`, `stage_name`, `dev_stage`, `timepoint`, `age.hpf`, `age_dpf`, `stage_label`, `stage.integer`
- Cells with missing metadata barcodes are dropped
- Empty strata are skipped

A pair may be significant and **positive in some strata and negative in others**. Signs are never averaged away.

---

## 4. Binarization and 2×2 table

Within a stratum of *n* cells:

| | Target expressed | Target not expressed |
|--|------------------|----------------------|
| Receptor expressed (count > 0) | *a* = *N*(target ∧ receptor) | *b* |
| Receptor not expressed | *c* = *N*(target ∧ ¬receptor) | *d* |

Expression is **presence/absence**: count > 0 vs = 0. No TPM/CPM threshold beyond that.

Derived counts:

- *n*_rec⁺ = *a* + *b*  *n*_rec⁻ = *c* + *d*
- *p*₁ = P(target⁺ | receptor⁺) = *a* / *n*_rec⁺
- *p*₀ = P(target⁺ | receptor⁻) = *c* / *n*_rec⁻

If either receptor arm is empty (*n*_rec⁺ = 0 or *n*_rec⁻ = 0), the 2×2 table is invalid (`InvalidMargin(no_2x2)`); ΔP and tests are not defined.

---

## 5. Effect size: ΔP and relatives

\[
\Delta P = p_1 - p_0 = P(N^{+} \mid R^{+}) - P(N^{+} \mid R^{-})
\]

| Quantity | When | Definition |
|----------|------|------------|
| **ΔP** | always (if *p*₁, *p*₀ finite) | *p*₁ − *p*₀ |
| **relative gain** | ΔP > 0 and *p*₁ > 0 | ΔP / *p*₁ |
| **relative suppression** | ΔP < 0 and *p*₀ > 0 | ΔP / *p*₀ |
| **relativeDeltaP** | same as the applicable relative | gain if positive; suppression if negative |

Also stored: Pearson **φ** on the 2×2 table.

**Interpretation.** Positive ΔP: NRTK is more often co-expressed when the RTK is on. Negative ΔP: NRTK is less often expressed when the RTK is on. Magnitude is a probability difference, not a fold-change of continuous expression.

---

## 6. Significance test routing

α = **0.05** (two-sided). Per-stratum *p*-values are **uncorrected** (no Bonferroni / BH in the production CSVs). Optional FDR across strata is a paper-level refinement, not applied in the current output files.

Both Fisher’s exact test and a pooled two-proportion *z*-test are computed when the table is valid. **One** of them is the decision test:

### Use Fisher exact (two-sided) if any of:

1. Smaller receptor arm < **5** cells (`MIN_ARM_FOR_Z_TEST`)
2. Total cells *n* < **20** (`COCHRAN_N_TOTAL_MIN`)
3. Any expected cell count under independence < **5** (`EXPECTED_CELL_MIN`)

Expected counts: row-total × column-total / *n* for each of *a, b, c, d*.

### Otherwise: pooled two-proportion *z*-test

\[
z = \frac{p_1 - p_0}{\sqrt{\hat p(1-\hat p)(1/n_1 + 1/n_2)}},\quad
\hat p = (a+c)/n
\]

Two-sided *p* = 2 × (1 − Φ(|*z*|)). This is the large-sample test used in place of χ² for 2×2 tables.

`decision_test_name` records which test was used (`FisherExact(two-sided)` or `TwoPropZ`). `decision_p_value` is the *p*-value of **that** test. `decision_stat` is the odds ratio (Fisher) or *z* (TwoPropZ).

---

## 7. Relation label (P / N / O)

| `relation` | Rule |
|------------|------|
| **P** (positive) | `decision_p_value` < 0.05 **and** ΔP > 0 |
| **N** (negative) | `decision_p_value` < 0.05 **and** ΔP < 0 |
| **O** (other / not significant) | *p* ≥ 0.05, ΔP = 0, or non-finite ΔP / *p* |

**Significant rows** kept in the `*_significant.csv` files: `decision_p_value < 0.05` **and** relation ∈ {P, N}.

---

## 8. Collapsed summary

`*_significant_summary.csv` has one row per **(NRTK, RTK, tissue)** with comma-separated significant **stages** (sorted numerically when possible).

| NRTK | RTK | Tissue | stages |
|------|-----|--------|--------|
| abl1 | egfra | axial | 24, 30, 42, 60 |

Rows that share the same genes and tissue across multiple KEGG pathways are merged in the KEGG summary.

A pair enters the literature survey if it appears **anywhere** in this summary (a single significant tissue/stage is enough). See **Results** for counts.

---

## 9. Outputs

Each analysis writes three CSVs:

| File | Contents |
|------|----------|
| `*_causal_strength.csv` | Every pair × tissue × stage (all tests, including non-significant) |
| `*_causal_strength_significant.csv` | Significant P/N rows only |
| `*_causal_strength_significant_summary.csv` | Collapsed NRTK / RTK / tissue + stages |

Default run: if the full CSV already exists, skip reloading the expression matrix and only regenerate the two derived files. `--overwrite` recomputes from counts. In the full-list script, `--only-receptor NAME` recomputes one receptor and replaces only its rows in the full CSV.

---

## Results

Counts below are from the production CSVs in `Data/rtk_nrtk_full_list_causal_strength/` and `Data/rtk_nrtk_kegg_flow_pairs_causal_strength/`. A **stratum** is one tissue × developmental-stage bin for one RTK→NRTK pair. **Significant** means `decision_p_value` < 0.05 and `relation` P or N (uncorrected α = 0.05).

### Full RTK × NRTK screen (discovery set)

Gene inventory is from `rtk_nrtk_gene_mapping.json`. Three records have no row in the Sur2023 matrix, so the analysis table is a **76 × 43** cartesian product (not 78 × 44). Each pair × tissue × stage appears once.

| Statistic | Count | Notes |
|-----------|------:|-------|
| Mapping gene records | 122 | 78 RTK + 44 NRTK |
| Mapping records with a Sur2023 row name | 119 | 76 RTK + 43 NRTK |
| Unresolved mapping records | 3 | 2 RTK + 1 NRTK (`mapping_status`); none has a matrix row |
| Records resolved by annotation | 1 | `ERBB4` (si:ch73-383l1.1), identified by hand and read from two matrix rows |
| Cartesian mapping-record pairs | 3,432 | 78 × 44 |
| **RTKs analyzed** (unique Sur2023 symbols) | **76** | Present in the full result CSV |
| **NRTKs analyzed** | **43** | Present in the full result CSV |
| **Pairs analyzed** | **3,268** | 76 × 43 unique RTK→NRTK |
| Tissues | 20 | DanioCell `tissue.name` |
| Developmental stages | 63 | Integer stage labels in metadata |
| Stratum rows (pair × tissue × stage) | 3,268,000 | Full CSV; 3,268 pairs × 1,000 populated tissue × stage bins |
| Invalid 2×2 (empty receptor arm) | 1,289,871 | `InvalidMargin(no_2x2)` → relation O |
| Fisher exact used | 1,877,422 | Small-sample routing |
| Two-proportion *z* used | 100,707 | Large-sample routing |
| **Significant strata** | **120,024** | 3.67% of all stratum rows |
|  positive (P) | 117,018 | 97.5% of significant strata |
|  negative (N) | 3,006 | 2.5% of significant strata |
| **Pairs with ≥1 significant stratum** | **3,039** | **93.0%** of 3,268 analyzed |
| Pairs with no significant stratum | 229 | 7.0% of analyzed |
| Significant pairs that are P-only | 2,226 | Significant strata all positive |
| Significant pairs that are N-only | 10 | Significant strata all negative |
| Significant pairs mixed P and N | 803 | Sign depends on tissue/stage |
| Significant (NRTK, RTK, tissue) summary rows | 27,138 | Collapsed stages per tissue |
| RTKs / NRTKs in the significant set | 76 / 43 | Same genes as the analyzed set |

**Takeaway.** Almost every analyzed pair is significant in at least one tissue/stage. Most significant strata are **positive** ΔP. A minority of pairs (803) flip sign across contexts; purely negative pairs are rare (10).

Skipped symbols are the mapping entries with no row in the matrix: `ackc`, `epha5`, and `epha10`. `ephb3b` is analyzed under its matrix row name, `ephb3`.

Tissues in the significant summary: axial, blastomeres, cephalic, endoderm, epidermis, eye, fin, glial, hematopoietic, ionocytes, mesenchyme, mural, muscle, neural, otic, periderm, pgc, pigment, pronephros, taste.

### KEGG-validated flow pairs (map-supported set)

Compiled KEGG list = **41 pathway-instance** pairs on **4** maps. Several gene pairs appear on more than one map, so there are **32 unique** (RTK, NRTK) symbol pairs (10 RTKs × 5 NRTKs, not a full cartesian).

| Statistic | Count | Notes |
|-----------|------:|-------|
| Pathways with RTK→NRTK flow | 4 | ErbB, VEGF, focal adhesion, gap junction |
| Pathway-instance flow pairs | 41 | Rows in the compiled JSON |
| **Unique gene pairs analyzed** | **32** | Distinct RTK→NRTK symbols |
| RTKs / NRTKs in the KEGG set | 10 / 5 | |
| Stratum rows | 41,000 | 41 instances × tissue × stage |
| Invalid 2×2 | 12,144 | Empty receptor arm |
| **Significant strata** | **3,966** | 9.7% of KEGG stratum rows |
|  positive (P) | 3,771 | 95.1% of significant strata |
|  negative (N) | 195 | 4.9% of significant strata |
| Unique gene pairs with ≥1 significant stratum | **32 / 32** | Every KEGG pair is significant somewhere |
| Pathway-instances with ≥1 significant stratum | **41 / 41** | |
| Significant pairs P-only | 13 | |
| Significant pairs N-only | 0 | |
| Significant pairs mixed P and N | 19 | |
| Significant (NRTK, RTK, tissue) summary rows | 455 | Pathway instances merged per gene pair × tissue |

**Takeaway.** Every KEGG-map RTK→NRTK pair is co-expression–significant in at least one DanioCell stratum. The **per-stratum hit rate** is higher than in the full screen (9.7% vs 3.7%), as expected for annotated cascade edges, but sign is still context-dependent (19/32 pairs are mixed P/N).

### Side-by-side

| | Full list | KEGG flow pairs |
|--|----------:|----------------:|
| RTKs analyzed | 76 | 10 |
| NRTKs analyzed | 43 | 5 |
| Unique pairs analyzed | 3,268 | 32 (41 map instances) |
| Unique pairs with ≥1 significant stratum | 3,039 (93.0%) | 32 (100%) |
| Significant strata | 120,024 | 3,966 |
| Share of strata that are significant | 3.7% | 9.7% |
| Share of significant strata that are P | 97.5% | 95.1% |
| Summary rows (pair × tissue) | 27,138 | 455 |
| Tissues / stages | 20 / 63 | 20 / 63 |

The literature survey and experiment-suggestion pipeline consume the **full-list** significant set, not the KEGG 32. The released survey covers the 3,008 pairs that were significant before the two ERBB4 rows were combined; the 31 added ERBB4 pairs are not in it yet.

---

## 10. Limitations (for paper language)

1. **Observational.** Single-cell co-expression ≠ perturbation of *R* affecting *N*.
2. **Direction is assumed.** The code always treats RTK as receptor and NRTK as target.
3. **Binarized counts.** Ignores expression magnitude above zero; dropout and capture bias remain.
4. **Multiple testing.** Thousands of strata; α = 0.05 is uncorrected in the CSVs.
5. **Stratum size.** Small tissue×stage bins are routed to Fisher; power is limited.
6. **Missing genes.** Unresolved or absent Sur2023 symbols are skipped, not imputed.

---

## Related code-level docs (how to run)

Run from the project root. `danio_cell_causal_strength_core.py` is imported by both ΔP scripts; do not run it alone. Sur2023 counts and metadata must already be on disk.

```
1a  KeggDatabase_RTK_NRTK_ListDownloadCode.py
1b  KeggDatabaseZebrafishPathwaysDownloadCode.py     (parallel with 1a; KEGG screen only)
        │
        ├─ KEGG screen
        │     2  RTK_NRTK_KEGG_Pathway_Filter.py
        │     3  KEGG_DanioCell_Flow_Pairs_Causal_Strength.py
        │
        └─ Full list (literature-survey input)
              2  RTK_NRTK_List_Mapping_From_Multiple_Sources.py
              3  rtk_nrtk_full_list_causal_strength_analysis.py
```

| File | Covers |
|------|--------|
| `KEGG_DanioCell_Flow_Pairs_Causal_Strength.md` | How to run the KEGG 41-pair analysis |
| `RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.md` | Backward-compatible alias for the same KEGG run |
| `RTK_NRTK_List_Mapping_From_Multiple_Sources.md` | Gene mapping required before the full-list screen |
| This file | Engine (`danio_cell_causal_strength_core.py`) and full-list script |

See also `KEGG_Zebrafish_Validation_Methodology_and_Results.md` for how the 41 KEGG pairs are defined.
