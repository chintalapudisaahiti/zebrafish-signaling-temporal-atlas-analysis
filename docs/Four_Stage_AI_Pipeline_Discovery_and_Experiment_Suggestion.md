# Four-stage AI pipeline: literature discovery and experiment suggestion

This document is the **methods + results** write-up for the agentic pipeline that takes computationally nominated RTK→NRTK pairs, asks whether prior experiments already support them, and (for novel pairs) drafts validation experiments.

It unifies material that previously lived in several files (listed at the end). Those files remain the detailed run logs and CLI guides.

---

## Update, 1 January 2027: the ERBB4 pairs

Every count below describes the run of 17-22 July 2026 over 3,008 pairs, and is kept as the record of that run.

Combining the two ERBB4 matrix rows (see [Gene_Identity_ERBB4_and_ephb3b.md](Gene_Identity_ERBB4_and_ephb3b.md)) added 31 candidate pairs, which were put through the same code with the same settings on 1 January 2027: `gpt-4o-mini`, Stage 2 with spaCy lemmatization and embeddings on at threshold 0.42. Stage 1 retrieved 102 pair-PMID records over 62 papers for 25 of the 31 pairs; Stage 2 kept 83 records over 47 papers for 22 pairs; Stage 3 found 10 supporting records for 6 pairs, all tier A (frk, fyna, jak2a, src, tec, tyk2). The remaining 25 pairs are literature-unresolved, and all 6 supported pairs are `literature_broader`, so the two context overlaps are unchanged.

The released tables therefore now cover **3,039** pairs:

| | July 2026 run | Released tables |
|--|--|--|
| Pairs surveyed | 3,008 | **3,039** |
| Stage 1 pair-PMID records / pairs | 6,685 / 1,582 | **6,787 / 1,607** |
| Stage 2 records / pairs | 5,512 / 1,475 | **5,595 / 1,497** |
| Stage 3 supporting records / pairs | 628 / 372 | **638 / 378** |
| Tiers A / B / C | 359 / 1 / 12 | **365 / 1 / 12** |
| Literature-unresolved | 2,636 | **2,661** |
| Experiment plans | 2,636 | **2,661** (5,930 experiments) |
| Pair-tissue rows in the screen | 26,868 | **27,138** |

The funnel closes as 1,432 with no PubMed hit + 110 whose papers were all rejected at Stage 2 + 1,119 with a wrong or insufficient edge = 2,661.

---

## 1. Place in the larger project

```
DanioCell ΔP (full RTK×NRTK list)
        ↓
3,008 unique pairs with ≥1 significant tissue/stage
        ↓
┌──────────┐   ┌──────────┐   ┌──────────┐   ┌──────────┐
│ Stage 0  │ → │ Stage 1  │ → │ Stage 2  │ → │ Stage 3  │
│ Curated  │   │ Smart    │   │ Hard     │   │ Extract  │
│ DBs      │   │ PubMed   │   │ filter   │   │ + grade  │
└──────────┘   └──────────┘   └──────────┘   └──────────┘
                                                    ↓
                                              Final merge
                                           novel | not_novel
                                                    ↓
                                      Experiment suggestions
                                      (GPT, novel pairs only)
```

**Stages 0–3** are the four-stage literature architecture (`Literature_Analysis_for_RTK_NRTK_Causality.py`).  
**Experiment suggestion** is a downstream fifth product (`Suggest_Experiments_for_Novel_Candidates.py`), not a fifth literature-evidence stage.

The computation **nominates** pairs. Stages 0–3 ask whether causality is **already in the literature**. Experiment suggestion is **not** proof; it is a lab-facing plan for pairs still labeled `novel`.

---

## 2. Input (source of truth)

```
Data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant_summary.csv
```

| Column | Meaning |
|--------|---------|
| `RTK` | Receptor tyrosine kinase (Sur2023 / zebrafish symbol) |
| `NRTK` | Non-receptor tyrosine kinase |
| `Tissue` | Tissue with ≥1 significant stage |
| `stages` | Comma-separated significant stages in that tissue |

- **26,868** (RTK, NRTK, tissue) rows  
- **3,008** unique (RTK, NRTK) pairs — the survey set  
- **76** RTKs, **43** NRTKs, **20** tissues  

Every pair in this file is surveyed (a single significant stratum is enough). Sign (P vs N) is retained per stratum in the underlying full table. The summary does not carry sign. Stage 0 records `sign: "unknown"`, and the final merge always sets `sign_consistency` to `not_comparable`. The survey does not compare a paper’s direction with ΔP.

---

## 3. Evidence rubric (used in Stage 3 and novelty)

The survey question is **not** “were both genes mentioned?” It is:

> Has an experiment shown that perturbing or activating RTK *R* causally affects NRTK *N* (activity, phosphorylation, localization, expression, or downstream function)?

| Tier | Label | Meaning |
|------|-------|---------|
| **A** | Direct causal | Perturb *R* → measured change in *N* |
| **B** | Biochemical link | *R* directly modifies or recruits *N* (pY, binding, complex) |
| **C** | Pathway-level | Same cascade; no direct *R*→*N* test |
| **D** | Associative | Co-expression, co-citation, kinome list |
| **E** | None | Nothing usable after search/filter |

**Novelty (final merge):**

- `not_novel` if best supporting tier ∈ {**A, B, C**}
- `novel` otherwise (D/E only, or no citations)

“Experimentally verified” in a strict paper sense is **A or B only**. Tier C is prior *pathway* support, not a direct edge.

**Quote rule:** no verbatim supporting quote → `supports_edge: no`, tier **E**.

**Survey exclusions (Stage 3 LLM):** skip as evidence (force E) when the paper is primarily (1) cancer expression / phosphoproteomics, or (2) small-molecule intervention **in a cancer/oncology context**. Non-cancer inhibitor studies are kept.

---

## 4. Stage 0 — curated databases / pair skeleton

**Role:** Build the pair list and attach cheap structured-DB edges **before** PubMed. No OpenAI.

**Methods:**

1. Group the summary CSV by (RTK, NRTK); attach `computational_profile` (tissues + per-tissue stages).
2. Expand `human_search_symbols` (zebrafish symbol + heuristic / mapping orthologs) for later retrieval.
3. Optional local `curated_edges/` tables and optional OmniPath (`--use-omnipath`).
4. Label `database_supported` if best DB tier ∈ {A,B,C}; else `needs_literature_mining`.

**This run:** OmniPath off; no local curated-edge hits. All **3,008** pairs had `needs_literature_mining: true`. Completed **2026-07-17**.

**Outputs:** `Literature Analysis for Causality/outputs/stage0_curated_db/`  
(`pair_skeleton.json`, `pair_db_annotations.json`)

---

## 5. Stage 1 — smart PubMed retrieval

**Role:** Retrieve candidate papers with **causal-language templates**, not bare co-mention. No LLM.

**Why not the old pipeline:** `(RTK[Title/Abstract]) AND (NRTK[Title/Abstract])` returns kinome lists, unrelated dual mentions, and pathway figures. Co-occurrence ≠ causal test.

**Methods:**

- Query zebrafish and human symbols (up to 3 each) with intervention / readout / dependence language (*inhibit*, *knockdown*, *KO*, *CRISPR*, *phosphorylat*, *downstream*, *dependent*, …).
- NCBI E-utilities (`esearch`, `esummary`, `efetch`).
- Checkpoint every pair (OneDrive-safe JSONL + resume).

**This run (completed 2026-07-18):**

| Metric | Value |
|--------|------:|
| Pairs queried | **3,008** |
| Pairs with ≥1 candidate PMID | **1,582** (52.6%) |
| Pairs with 0 candidates | **1,426** |
| Candidate paper records (pair × PMID) | **6,685** |
| Median candidates per pair | 1 (max 16) |

**Outputs:** `outputs/stage1_retrieval/candidates_by_pair.json` (+ JSONL checkpoint)

---

## 6. Stage 2 — hard relevance filter

**Role:** Keep abstracts that contain both gene names and both an intervention cue and a readout cue. **No LLM.** A paper that contains those strings passes even if it does not test the queried pair.

**Pass rule (after basic checks):**

- Both RTK and NRTK symbols appear as substrings in title+abstract (zebrafish or human forms), **and**
- **Intervention** language, by lexicon or by embedding similarity, **and**
- **Readout** language, by lexicon or by embedding similarity.

Relational language and “zebrafish” mentions are **flags only** (they do not gate pass).

Detection (OR of backends): expanded gold lexicons (`stage2_filter_resources.json`), lemmatization (spaCy), sentence-embedding similarity to seed sentences (`all-MiniLM-L6-v2`, threshold 0.42).

Auto-reject: empty text, retraction, missing co-occurrence, kinome/list or review **without** Intervention∧Readout, missing intervention and/or readout.

**This run (completed 2026-07-18):**

| Metric | Value |
|--------|------:|
| Pairs | **3,008** |
| Papers passed | **5,512** |
| Papers rejected | **1,173** |
| Pairs with ≥1 passed paper | **1,475** |
| Pairs with none | **1,533** |

**Outputs:** `outputs/stage2_filter/passed.json`, `rejected.json`, `filter_by_pair.jsonl`

---

## 7. Stage 3 — extract and grade

**Role:** For each Stage 2–passed abstract, emit strict JSON: `supports_edge`, tier A–E, species, assay, direction, quote, rationale, survey-exclusion flags.

**This run:** LLM only, **`gpt-4o-mini`**, title+abstract (no full text). Rule-based fallback exists in code but was not used. Completed **2026-07-18**. All **3,008** pairs processed.

| Metric | Value |
|--------|------:|
| Extraction records | **5,512** |
| Unique PMIDs | **1,664** |
| `supports_edge: yes` | **850** (15.4% of extractions) |
| `supports_edge: no` | **4,662** |
| Pairs with ≥1 `yes` | **441** (14.7% of 3,008) |

**Tiers among all extractions:** E 4,663 · A 774 · C 55 · B 16 · D 4.  
Among `yes` only: A 774, B 16, C 55, D 4, E 1.

Stage 2 is necessary but not sufficient: most Intervention∧Readout abstracts do **not** support the **specific** queried RTK→NRTK edge.

Evidence is overwhelmingly **mammalian ortholog** literature. Few abstracts mention zebrafish; tissue/stage almost never match the DanioCell grid (`context_resolution` is usually `none` or `cell_line`). Reconciliation is typically `literature_broader`, not exact `context_overlap`.

Example high-support pairs (count of tier-A `yes` before final exclusions): `fgfr4→src`, `kitb→ptk2ab`, `fgfr2→src`, `egfra→fer`, `kitb→jak1`, `mertka→src`, `pdgfrb→jak2a`.

**Outputs:** `outputs/stage3_extract_grade/per_pair_extractions.jsonl`

---

## 8. Final merge (novelty)

Merges Stage 0 computational profiles + Stage 3 graded citations. Excluded Stage 3 records do not count toward A/B/C.

**This run** (`outputs/final/survey_results.json` / `.csv`, 2026-07-22): **2,636 novel / 372 not_novel** out of **3,008**. Full tables are in **Results** below.

---

## 9. Experiment suggestion (novel pairs)

**Script:** `Suggest_Experiments_for_Novel_Candidates.py`  
**Model (this run):** `gpt-4o-mini`  
**Unit:** one experiment **package per RTK→NRTK pair** (not one protocol per tissue×stage).

**Inputs:** `survey_results.json` (`novelty == novel`) + significant-summary tissues/stages. Tissues are always ranked by |mean ΔP| from the significant causal-strength table. `--enrich-stats` does not change that.

**GPT is asked for:** hypothesis; recommended tissues/stages; 2–4 prioritized assays (perturbation, readout, controls, expected outcomes); overall recommendation; risks/confounders.

**This run (completed 2026-07-23):**

| Metric | Value |
|--------|------:|
| Novel candidates | **2,636** |
| Suggestions `ok` | **2,636** |
| Errors | **0** |

**Outputs:** `Literature Analysis for Causality/outputs/suggested_experiments/`  
(`novel_experiment_suggestions.json` / `.jsonl` / `.csv`, `run_progress.json`)

These are **model-generated guidance**, not a substitute for experimental design review. They do not invent PMIDs or re-grade literature.

---

## Results

Counts are from the production run (Stage 0: 2026-07-17; Stages 1–3: 2026-07-18; final merge: 2026-07-22; experiment suggestions: 2026-07-23). Use these tables for the zebrafish paper’s literature-survey subsection.

### Final survey outcome (pair-level)

Of **3,008** computationally significant RTK→NRTK pairs surveyed, **2,636 (87.6%)** were labeled **novel** (no A/B/C literature support after exclusions) and **372 (12.4%)** **not_novel**.

| Outcome | Pairs | % of 3,008 | Rule |
|---------|------:|----------:|------|
| **Novel** | **2,636** | 87.6% | Best remaining tier D or E (or no citations) |
| **Not novel** | **372** | 12.4% | Best remaining tier A, B, or C |
| Total surveyed | **3,008** | 100% | All pairs with ≥1 significant ΔP stratum |

**Not-novel breakdown** (strict experimental vs pathway-level):

| Best tier | `evidence_level` | Pairs | % of 3,008 | Paper language |
|-----------|------------------|------:|----------:|----------------|
| **A** | Confirmed | 359 | 11.9% | Direct causal (perturb RTK → NRTK readout) |
| **B** | Confirmed | 1 | &lt;0.1% | Direct biochemical link |
| **A+B** | Confirmed | **360** | **12.0%** | Strict “experimentally verified” |
| **C** | Supported | 12 | 0.4% | Same pathway; no direct R→N test |
| **A+B+C** | | **372** | **12.4%** | `not_novel` as used in the pipeline |

Confirmed (360) = A+B. Supported (12) = C. Novel (2,636) = D/E / no citation.

**Computational ↔ literature reconciliation** (native paper context vs DanioCell tissue×stage):

| `reconciliation` | Pairs | Meaning |
|------------------|------:|---------|
| `no_experimental_evidence` | 2,636 | All novel pairs |
| `literature_broader` | 343 | Ortholog / organism / cell-line evidence, coarser than our grid |
| `literature_elsewhere` | 27 | Shown in a context we did not test or were not significant |
| `context_overlap` | 2 | Literature context intersects a significant DanioCell stratum |

Almost all `not_novel` calls are **mammalian ortholog transfer** (`literature_broader`), not zebrafish-stage confirmation.

### Pair funnel (how 3,008 → 372 not_novel / 2,636 novel)

Every pair starts in the survey. At each stage, some pairs **lose the chance of a literature-supported call** and will be novel unless a later stage finds evidence (none do, once they drop out). The rightmost column is the running **novel** remainder.

| Stage | What must still be true to remain “possibly supported” | Pairs still in that path | Left this stage (join novel remainder) | Running novel remainder | % of 3,008 still possibly supported |
|------:|----------------------------------------------------------|-------------------------:|---------------------------------------:|------------------------:|------------------------------------:|
| ΔP input | ≥1 significant tissue/stage | 3,008 | — (from 3,268 analyzed pairs; 260 had no sig. stratum and were never surveyed) | — | 100% |
| **0** Curated DBs | Needs literature mining (no A/B/C DB edge) | 3,008 | 0 DB-supported | 0 | 100% |
| **1** PubMed | ≥1 causal-template hit | 1,582 | **1,426** zero PMIDs | 1,426 | 52.6% |
| **2** Filter | ≥1 Intervention ∧ Readout abstract | 1,475 | **107** (hits existed, all rejected) | 1,533 | 49.0% |
| **3** Extract | ≥1 abstract `supports_edge: yes` | 441 | **1,034** (passed filter, wrong/insufficient edge) | 2,567 | 14.7% |
| **Final** | Best tier A/B/C **after** cancer exclusions | **372 not_novel** | **69** (68 A/B/C only via excluded cancer papers + 1 D-only `yes`) | **2,636 novel** | 12.4% |

Check: 1,426 + 107 + 1,034 + 69 = **2,636** novel.

```
3,268 unique pairs analyzed (ΔP)
   └─ 260 never surveyed (no significant stratum)
3,008 enter literature survey
   ├─ Stage 0: 0 pulled out as DB-supported
   ├─ Stage 1: 1,426 no PubMed hit              → novel
   ├─ Stage 2: 107 no Intervention∧Readout paper → novel
   ├─ Stage 3: 1,034 abstracts do not support edge → novel
   ├─ Final:   69 yes-calls dropped (exclusions / D-only) → novel
   └─ 372 not_novel (359 A, 1 B, 12 C)
         └─ 2,636 novel → GPT experiment packages
```

### Paper funnel (pair × PMID records)

Independent of the pair funnel: how retrieved abstracts were winnowed.

| Stage | Papers (pair×PMID rows) | Kept | Dropped | Keep rate |
|------:|-------------------------:|-----:|--------:|----------:|
| **1** Retrieved | 6,685 | 6,685 | — | — |
| **2** Intervention ∧ Readout | 6,685 | **5,512** | 1,173 | 82.5% |
| **3** `supports_edge: yes` for the queried pair | 5,512 | **850** | 4,662 | 15.4% |

Stage 2 is a wide net (most causal-query hits pass Intervention∧Readout). Stage 3 is the steep cut: only **~15%** of those abstracts were judged to support **that** RTK→NRTK edge. Unique PMIDs in Stage 3: **1,664**.

Pre-exclusion Stage 3 preview: **440** pairs with best tier A/B/C (424 A, 2 B, 14 C). Cancer-context exclusions reduced that to **372** (359 A, 1 B, 12 C).

### Downstream: experiment suggestions

| | Count |
|--|------:|
| Novel pairs sent to GPT | 2,636 |
| Experiment packages written (`ok`) | **2,636** |
| Errors | 0 |
| Model | `gpt-4o-mini` |

### Sentence draft for the paper

> We surveyed all 3,008 RTK→NRTK pairs with at least one significant DanioCell ΔP stratum. Causal-language PubMed search retrieved candidates for 1,582 pairs (6,685 abstract records). An Intervention∧Readout filter retained 5,512 records across 1,475 pairs. Structured grading of title and abstract (`gpt-4o-mini`) found support for the queried edge in 850 records (441 pairs); after excluding cancer expression/phosphoproteomic and cancer-pharmacology papers, **372 / 3,008 (12.4%)** pairs were literature-supported (360 tier A/B experimental, 12 tier C pathway-level), overwhelmingly at mammalian ortholog resolution rather than zebrafish tissue×stage. The remaining **2,636 (87.6%)** pairs were labeled computationally novel and assigned experiment-suggestion packages.

---

## Limitations

1. **Abstract-only.** Full-text Methods would raise recall for zebrafish tissue/stage and true Tier B biochemistry.
2. **Ortholog transfer.** Most `not_novel` calls are human/mouse papers mapped onto zebrafish paralog labels.
3. **LLM grading.** Tiers are `gpt-4o-mini` extractions with a quote constraint; they are auditable, not gold-standard curation.
4. **Uncorrected ΔP.** The survey set is large because α = 0.05 is applied per stratum without FDR.
5. **Experiment GPT.** Suggestions can be generic or impractical; they prioritize ΔP tissues, they do not validate them.

---

## Related files (already existed as pieces)

| File | Role |
|------|------|
| `Literature Analysis for Causality/agentic_RTK_NRTK_literature_Survey_architecture.md` | Design note for Stages 0–3 (the original “four stages” spec) |
| `Literature Analysis for Causality/Literature_Analysis_for_RTK_NRTK_Causality.md` | CLI / how to run Stages 0–final |
| `Literature Analysis for Causality/summary_stage_0.md` … `summary_stage_3.md` | Per-stage methodology + **this run’s** file-level results |
| `Literature Analysis for Causality/Suggest_Experiments_for_Novel_Candidates.md` | How to run experiment suggestion |

Upstream statistics: `Causal_Strength_Analysis_Methodology.md`.  
KEGG map check (orthogonal to this literature pipeline): `KEGG_Zebrafish_Validation_Methodology_and_Results.md`.
