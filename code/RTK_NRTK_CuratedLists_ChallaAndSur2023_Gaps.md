# RTK and NRTK curated lists: Challa & Chatti (2013) context and gaps vs Sur2023 annotation

This note documents the **`RECEPTOR_TKS`** and **`NONRECEPTOR_TKS`** arrays shared by `RTK_NRTK_DeltaP_2026_4_29.py`, `RTK_NRTK_DeltaP_09_13_2025.py`, and `RTK_NRTK_DeltaP_WithSignificance_2026_4_2.py`. Lookup rules match **`get_gene_idx`** (exact symbol, case-insensitive match, then first token before `(`).

## Summary

| Scope | Count | Notes |
|-------|------:|-------|
| **Listed RTK** (pipeline) | 84 | Superset aligned with Challa & Chatti Table 1 + Sur reconciliations; **125 pipeline strings versus 122 loci**: see §3 for **AXL** row, **`ephb3`/`ephb3a`** vs Table’s **ephb3a/ephb3b**, etc. |
| **Listed NRTK** (pipeline) | 41 | Same. |
| **Challa et al. zebrafish kinome (paper)** | **122** | **83** receptor-type + **39** non-receptor-type tyrosine kinase genes (genome/HMM survey). |
| **Rows resolving in Sur gene file** | 76 RTK / 37 NRTK | After `get_gene_idx` against `GSE223922_Sur2023_counts_rows_genes.txt`. |
| **RTK×NRTK pairs with both genes found** | 2812 | 76×37; remaining listed pairs hit `[SKIP]` at runtime. |

`../../Data/` from `Research/Code/Pipeline For Temporal Atals/` resolves to **`Research/Data/`**. Primary gene annotation file: **`GSE223922_Sur2023_counts_rows_genes.txt`** (GSE223922 / Sur *et al.* 2023 scRNA-seq build used in this pipeline).

---

## 1. Receptor-type tyrosine kinases (`RECEPTOR_TKS`)

| # | Pipeline string | Sur row name if resolved |
|---|----------------|---------------------------|
| 1 | `aatka` | `aatka` |
| 2 | `aatkb` | `aatkb` |
| 3 | `alk` | `alk` |
| 4 | `AXL` | `AXL` |
| 5 | `axla` | *missing* |
| 6 | `axlb` | *missing* |
| 7 | `csf1ra` | `csf1ra` |
| 8 | `csf1rb` | `csf1rb` |
| 9 | `ddr1` | `ddr1` |
| 10 | `ddr2a` | `ddr2a` |
| 11 | `ddr2b` | `ddr2b` |
| 12 | `ddr2l (ddr2c)` | `ddr2l` |
| 13 | `egfra` | `egfra` |
| 14 | `egfrb` | *missing* |
| 15 | `ek1 (epha4d)` | `ek1` |
| 16 | `epha10` | *missing* |
| 17 | `epha2a` | `epha2a` |
| 18 | `epha2b` | `epha2b` |
| 19 | `epha3 (epha3l)` | `epha3` |
| 20 | `epha4a (sa0111)` | `epha4a` |
| 21 | `epha4b` | `epha4b` |
| 22 | `epha4l (epha4c)` | `epha4l` |
| 23 | `epha5` | *missing* |
| 24 | `epha6` | `epha6` |
| 25 | `epha7` | `epha7` |
| 26 | `epha8` | `epha8` |
| 27 | `ephb1` | `ephb1` |
| 28 | `ephb2a (ephb2)` | `ephb2a` |
| 29 | `ephb2b (ephb2)` | `ephb2b` |
| 30 | `ephb3` | `ephb3` |
| 31 | `ephb3a` | `ephb3a` |
| 32 | `ephb4a (hu3378, 3445)` | `ephb4a` |
| 33 | `ephb4b` | `ephb4b` |
| 34 | `ephb6` | `ephb6` |
| 35 | `erbb2` | `erbb2` |
| 36 | `erbb3a` | `erbb3a` |
| 37 | `erbb3b` | `erbb3b` |
| 38 | `erbb4 (5/5)` | `ERBB4` |
| 39 | `erbb4a` | `erbb4a` |
| 40 | `erbb4b` | `erbb4b` |
| 41 | `fgfr1a (hu3264, t3R705H)` | `fgfr1a` |
| 42 | `fgfr1b` | `fgfr1b` |
| 43 | `fgfr2 (hu2897,hu2987)` | `fgfr2` |
| 44 | `fgfr3` | `fgfr3` |
| 45 | `fgfr4 (hu3514, hu3582)` | `fgfr4` |
| 46 | `flt1 (flt1a)` | `flt1` |
| 47 | `flt3` | `flt3` |
| 48 | `flt4 (hu4602)` | `flt4` |
| 49 | `igf1ra` | `igf1ra` |
| 50 | `igf1rb` | `igf1rb` |
| 51 | `insra` | `insra` |
| 52 | `insrb` | `insrb` |
| 53 | `kdr` | `kdr` |
| 54 | `kdrl (t20257, t21588, um19, um6, y17, flt1b)` | `kdrl` |
| 55 | `kita` | `kita` |
| 56 | `kitb` | `kitb` |
| 57 | `lmtk2 (si:ch73-206d17.1)` | `lmtk2` |
| 58 | `ltk (j9e1, j9e2, j9s1, tc205, te295, te300, tf238c, th219, ti263c, tj229e, tm46a, tp218, ty70, ty82, ty9)` | `ltk` |
| 59 | `mertka` | `mertka` |
| 60 | `mertkb (CU570987.1-201)` | *missing* |
| 61 | `met` | `met` |
| 62 | `mst1ra` | `mst1ra` |
| 63 | `mst1rb` | `mst1rb` |
| 64 | `MuSK (p31cd, tbb72, tbo81, tbr160, tbr307, tbt187, tdp253, te314b)` | `musk` |
| 65 | `ntrk1` | `ntrk1` |
| 66 | `ntrk2a` | `ntrk2a` |
| 67 | `ntrk2b (sa0039)` | `ntrk2b` |
| 68 | `ntrk3a` | `ntrk3a` |
| 69 | `ntrk3b` | `ntrk3b` |
| 70 | `pdgfra (b1059)` | `pdgfra` |
| 71 | `pdgfrb (pdgfrb2)` | `pdgfrb` |
| 72 | `ptk7a (zgc:112211, CH211-174J2.1, ptk7)` | `ptk7a` |
| 73 | `ret` | `ret` |
| 74 | `ror1` | `ror1` |
| 75 | `ror2` | `ror2` |
| 76 | `ros1` | `ros1` |
| 77 | `ryk` | `ryk` |
| 78 | `si:dkey-14o18.2 (lmtk3)` | `si:dkey-14o18.2` |
| 79 | `styk1a` | `styk1a` |
| 80 | `styk1b` | `styk1b` |
| 81 | `styk1c` | *missing* |
| 82 | `tie1` | `tie1` |
| 83 | `tie2` | *missing* |
| 84 | `tyro3` | `tyro3` |

### RTK genes absent from Sur row list *(listed in pipeline but do not resolve)*
`axla`, `axlb`, `egfrb`, `epha10`, `epha5`, `mertkb (CU570987.1-201)`, `styk1c`, `tie2`

---

## 2. Non-receptor tyrosine kinases (`NONRECEPTOR_TKS`)

| # | Pipeline string | Sur row name if resolved |
|---|----------------|---------------------------|
| 1 | `abl1` | `abl1` |
| 2 | `abl2` | `abl2` |
| 3 | `ackb` | *missing* |
| 4 | `ackc (tnk2(2/3))` | *missing* |
| 5 | `blk (bltk)` | `blk` |
| 6 | `btk` | `btk` |
| 7 | `csk` | `csk` |
| 8 | `cska` | *missing* |
| 9 | `cskb` | *missing* |
| 10 | `fer` | `fer` |
| 11 | `fes` | `fes` |
| 12 | `frk (frka)` | `frk` |
| 13 | `fyna (hu2570)` | `fyna` |
| 14 | `fynb` | `fynb` |
| 15 | `hck` | `hck` |
| 16 | `itk` | `itk` |
| 17 | `jak1` | `jak1` |
| 18 | `jak2a` | `jak2a` |
| 19 | `jak2b` | `jak2b` |
| 20 | `jak3` | `jak3` |
| 21 | `lck` | `lck` |
| 22 | `lyn` | `lyn` |
| 23 | `matk` | `matk` |
| 24 | `ptk2aa (faka, ptk2a)` | `ptk2aa` |
| 25 | `ptk2ab (fakb)` | `ptk2ab` |
| 26 | `ptk2ba (ptk2a, ptk2ba)` | `ptk2ba` |
| 27 | `ptk2bb (ptk2b, ptk2bb)` | `ptk2bb` |
| 28 | `ptk6a` | `ptk6a` |
| 29 | `ptk6b` | `ptk6b` |
| 30 | `si:ch73-340m8.2 (frkb, CH73-340M8.3)` | `si:ch73-340m8.2` |
| 31 | `src` | `src` |
| 32 | `syk` | `syk` |
| 33 | `tec` | `tec` |
| 34 | `tnk1` | `tnk1` |
| 35 | `tnk2a (acka, tnk2a)` | `tnk2a` |
| 36 | `tnk2b` | `tnk2b` |
| 37 | `txk (si:ch211-200p22.4)` | `txk` |
| 38 | `tyk2` | `tyk2` |
| 39 | `yes1` | `yes1` |
| 40 | `yrk` | `yrk` |
| 41 | `zap70` | `zap70` |

### NRTK genes absent from Sur row list *(listed in pipeline but do not resolve)*
`ackb`, `ackc (tnk2(2/3))`, `cska`, `cskb`

---

## 3. Gaps and reconciliations relative to **Challa & Chatti 2013**

### 3.1 Paper baseline
- **122** zebrafish tyrosine kinase genes with kinase domains: **83** receptor-type, **39** non-receptor-type.
- Human genes **without** a clear zebrafish ortholog in that study: **EPHA1**, **INSRR** (RTK-side); **BMX**, **FGR**, **SRM** (non-receptor). Zebrafish **yrk** has no annotated human ortholog.
- Table 1 uses merged naming in places (e.g. **`tnk1 (tnk2b)`** as one zebrafish gene row tied to duplicate **TNK1** complexity; **`epha4c (epha4l)`**, **`flt1a (flt1)`**, **`flt1b (kdrl)`**).

### 3.2 How the pipeline list differs from a strict Table-1 transcription
- **Counts:** Challa totals **122** zebrafish TK loci (**83 RTK + 39 NRTK**). The pipeline carries **125** string entries (**84 RTK lines + 41 NRTK lines**) because of (i) **`AXL`** as the Sur annotation row *in addition to* **`axla`/`axlb`** from Table 1, (ii) separate **`tnk1`** and **`tnk2b`** lines vs one **`tnk1 (tnk2b)`** row in the paper table, (iii) **`csk`** alongside **`cska`**/**`cskb`**, (iv) **`ephb3`** listed with **`ephb3a`** (Table duplicate section names **ephb3a**/ **ephb3b** relative to human **EPHB3**).
- **`AXL`** is included as written in **`GSE223922_Sur2023_counts_rows_genes.txt`** (capitalized row). **`axla`** / **`axlb`** remain as in Challa (duplicates of human **AXL**); they do **not** appear as separate lowercase rows in Sur, so lookups for `axla`/`axlb` fail while **`AXL`** resolves.
- **`ephb3`** is listed alongside **`ephb3a`** (duplicate paralog nomenclature in Table 1: **ephb3a** / **ephb3b**). Naming follows Sur-aligned usage in downstream analyses.
- **`epha4l (epha4c)`**: same locus as Challa’s **`epha4c (epha4l)`**; ordering swap so the primary token (**`epha4l`**) matches the Sur row.
- **`ddr2l (ddr2c)`** matches Challa’s **`ddr2c (ddr2l)`** naming with primary token **`ddr2l`** for lookup.
- **`si:dkey-14o18.2 (lmtk3)`**: Ensembl/ZFIN-style identifier for **lmtk3** (duplicate section of Table 1 also lists **lmtk3** bare). Sur resolves on the **`si:dkey…`** token.
- **Non-receptor:** **`csk`** appears in addition to **`cska`** / **`cskb`** (Table 1 duplicate split). Sur has **`csk`**; **`cska`** / **`cskb`** do not appear as separate rows in this Sur build.
- **`tnk1`** and **`tnk2b`** are separate entries (Table 1 shows **`tnk1 (tnk2b)`** as one row; Sur has both **`tnk1`** and **`tnk2b`**). **`tnk2a (acka, tnk2a)`** matches Challa **acka (tnk2a)**.
- **`blk (bltk)`** matches Challa **bltk** linked to human **BLK**.

### 3.3 “Gaps” in the sense **Challa genes not in Sur matrix**
These are cases where Challa documents a zebrafish gene symbol that has **no** matching row after `get_gene_idx` in **`GSE223922_Sur2023_counts_rows_genes.txt`** (sparse count matrix row space), even though the genome paper lists them:

- **Sur-missing symbols from our curated arrays:**
  - RTK: `axla`, `axlb`, `egfrb`, `epha10`, `epha5`, `mertkb (CU570987.1-201)`, `styk1c`, `tie2`.
  - NRTK: `ackb`, `ackc (tnk2(2/3))`, `cska`, `cskb`.
- **Interpretation:** the scRNA-seq gene reference can omit genes, rename loci, or collapse symbols relative to Ensembl/ZFIN nomenclature at the time of Challa *et al.*; **`[SKIP]`** in the pipeline denotes no row.

---

## References
- Challa AK, Chatti K. Conservation and Early Expression of Zebrafish Tyrosine Kinases Support the Utility of Zebrafish as a Model for Tyrosine Kinase Biology. *Zebrafish*. 2013;10(3):264–274. [DOI 10.1089/zeb.2012.0781](https://doi.org/10.1089/zeb.2012.0781).
- Gene rows for ΔP pipelines: **`GSE223922_Sur2023_counts_rows_genes.txt`** (relative path **`../../Data/`** from scripts under `Research/Code/Pipeline For Temporal Atals/`). GEO series: **GSE223922**.

*Generated by `helperFiles/_generate_rtk_nrtk_reference_md.py`; from project root: `python helperFiles/_generate_rtk_nrtk_reference_md.py` after editing TK lists.*