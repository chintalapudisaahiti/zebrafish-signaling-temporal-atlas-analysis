# Gene identity of the `ERBB4` and `ephb3` matrix rows

Checked 2026-12-31. This note records which zebrafish genes two ambiguous rows in the Daniocell count matrix (GEO GSE223922) represent, and why.

| Matrix row | Gene | NCBI Gene | Ensembl | ZFIN | GRCz11 location | Certainty |
|---|---|---|---|---|---|---|
| `ephb3` | **ephb3b** | 108181204 | ENSDARG00000103576 | ZDB-GENE-100811-1 | chr22:35,930,162-36,028,626 | Confirmed |
| `ERBB4` | **si:ch73-383l1.1**, a third zebrafish ERBB4-type gene | 101885162 | ENSDARG00000090408 | ZDB-GENE-121214-64 | chr1:7,189,839-7,460,508 | Very likely (inferred; see below) |

Neither row duplicates another gene in the RTK list. `ephb3a` (chr2), `erbb4a` (chr1:6,817,290-6,929,018) and `erbb4b` (chr9) are separate genes with their own rows.

## Where the row names come from

Daniocell reads were aligned to GRCz11 with the Lawson Lab zebrafish transcriptome annotation v4.3.2 [1, 2]. The lab's gene information table [3] gives the location and database IDs behind each row name. The matrix file itself contains names only, with no gene IDs.

## `ephb3` is ephb3b

- The Lawson table has one gene named `ephb3`. It is on chr22 and carries NCBI 108181204 and Ensembl ENSDARG00000103576. Both databases call that gene ephb3b.
- `ephb3a` is a separate entry on chr2 (NCBI 30313, ENSDARG00000031548).
- NCBI lists `ephb3` as a synonym of both genes, so the name alone does not settle it. The location and IDs do.

**An apparent conflict, resolved.** The Lawson table flags the Ensembl match ("may be complex gene structure or incorrect Ensembl assignment"), and the Lawson gene is on the opposite strand from ephb3b. NCBI's GRCz11 annotation split this region into two models: ephb3b (plus strand, chr22:35,930,519-35,942,473) and LOC137487186, "ephrin type-B receptor 3-like" (minus strand, chr22:35,964,002-36,028,577). Three findings show they are one gene:

- The LOC137487186 protein (XP_021325321.1) is 99.9% identical to the ephb3b protein (NP_001352511.2) over all 979 residues. For comparison, ephb3b and ephb3a are 79.5% identical.
- NCBI has withdrawn LOC137487186, and its record now points to ephb3b (108181204).
- In the newer GRCz13ab assembly, ephb3b is a single 87 kb gene on chr22.

## `ERBB4` is si:ch73-383l1.1

**What the gene is**

- The Lawson table contains no gene named plain `ERBB4`. Its only ERBB4-named entry besides erbb4a and erbb4b is `ERBB4 (1 of many)`, which is si:ch73-383l1.1.
- NCBI describes the product as "receptor tyrosine-protein kinase erbB-4" and the gene as orthologous to human ERBB4. KEGG lists it as ERBB4 (K05085, dre:101885162), next to erbb4a and erbb4b in the ErbB signaling pathway (dre04012).
- The protein (XP_021331611.1, 1,392 residues) is 77.2% identical to human ERBB4 and 55.4% identical to human EGFR. It keeps the kinase motifs HRDLAARN and DFG, so it is not a fragment.
- It is 82.2% identical to erbb4a and 78.4% identical to erbb4b, and lies about 260 kb from erbb4a on chr1.

**Why the plain `ERBB4` row is this gene**

The matrix holds two rows: `ERBB4` and `ERBB4 (1 of many)`. They are the same gene, named differently for the two sequencing methods in the atlas.

| Row | Drop-seq cells with the gene | 10x cells with the gene |
|---|---|---|
| `ERBB4` | 48 | 0 |
| `ERBB4 (1 of many)` | 0 | 7,577 |

- 63 genes in the matrix have both a plain name and a "(1 of many)" name. All 63 split this way: the plain row has only Drop-seq cells, and the "(1 of many)" row has only 10x cells.
- For all 63, the plain row sits at the place in the matrix order where the Lawson table has the "(1 of many)" gene. `ERBB4` falls between `erbb3b` and `erbb4a` in both.

The likely cause is that the "(1 of many)" suffix was dropped when the Drop-seq samples were processed.

**What is inferred.** No file we have states the ID of the plain `ERBB4` row. The naming explanation comes from the 63-of-63 pattern. The Daniocell authors could confirm it.

Two cautions on names. Ensembl's current human-to-zebrafish homology table lists only erbb4b as an ERBB4 ortholog, so its orthology call differs from NCBI's. Also, do not call this gene "erbb4c": NCBI lists that as a synonym of erbb4a.

## What this means for the analysis

1. **The kinase counts stand.** `ERBB4` is a distinct gene, so 76 RTK labels and 3,268 pairs do not include a duplicate of erbb4a or erbb4b.
2. **The original ERBB4 screen used very little of the data.** It read only the Drop-seq row: 48 of the 7,625 cells in which this gene was detected (0.6%). Every stage in the atlas uses one method only (Drop-seq at 3-12 hpf, 10x at 14-120 hpf), so ERBB4 was not tested at any stage after 12 hpf. The screen now reads both rows (see [below](#why-the-two-erbb4-rows-are-combined)).
3. **The original ERBB4 results were incomplete, not wrong.** The 9 candidate pairs (btk, csk, fer, fynb, jak1, jak2b, SRMS, tnk1, tnk2b) came from 10 Drop-seq contexts, with 1 to 15 ERBB4-positive cells each. Adding the 10x row left those 10 results unchanged and added the later stages.
4. **The KEGG set does not change.** The KEGG parsing step dropped this gene because its symbol contains a colon (`si:ch73-383l1.1` was read as `si`). Putting it back still gives the same 32 known pairs, because KEGG draws no directed path from ERBB4 to any of the screened non-receptor kinases.
5. **`ephb3b` needs no correction.** One limit applies: its row has no Drop-seq detections, so it is effectively measured in 10x cells only (110,371 cells). The same is true of `epha4l`, `jak2a`, `ntrk1`, `tie1` and `zap70`. For these genes, a zero in a Drop-seq cell may mean "not measured".

No other kinase in the screen has a second "(1 of many)" row.

## Why the two `ERBB4` rows are combined

**Decision.** On 2026-12-31 the authors (krishna) chose to combine the two rows in the RTK x NRTK screen.

**Reasons**

- The two rows are very likely one gene. Reading only one of them left out 7,577 of the 7,625 cells in which it was detected.
- Every stage in the atlas was sequenced with one method: Drop-seq at 3-12 hpf, 10x at 14-120 hpf. Reading only the Drop-seq row meant ERBB4 was never tested after 12 hpf, while most other kinases were tested at all stages.
- Combining does not mix methods inside a test, because no tissue-stage context contains cells from both.
- The alternatives were weaker. Keeping only the Drop-seq row would report missing data as if it were a result. Dropping ERBB4 would remove a real kinase that is distinct from erbb4a and erbb4b.

**How.** A cell is ERBB4-positive if either row has a count above 0. The mapping record lists the second row in `identifiers.sur2023_additional_rows`, and `code/rtk_nrtk_full_list_causal_strength_analysis.py` reads it. No other kinase in the screen has a second row, so no other result changes. The tests and the unadjusted P < 0.05 rule are the same as before.

**Effect**

| Measure | Before | After |
|---|---|---|
| ERBB4 candidate pairs (of 43) | 9 | 40 |
| ERBB4 screen-positive contexts | 10 | 734 |
| All candidate pairs (of 3,268) | 3,008 | 3,039 |
| All screen-positive contexts | 119,300 | 120,024 |
| KEGG pairs | 32 | 32 |
| KEGG rate against all other pairs | 2.76-fold | 2.74-fold |

The 10 earlier ERBB4 contexts are unchanged.

**What could change this.** The match between the plain `ERBB4` row and si:ch73-383l1.1 is inferred from row naming, not from a gene ID. If the Daniocell authors say otherwise, remove `sur2023_additional_rows` from the mapping record and rerun with `--only-receptor ERBB4`.

## How this was checked

Detected cells were counted for every matrix row, separately for Drop-seq (38,731 cells) and 10x (450,955 cells), using the `method` column of the GSE223922 metadata. Protein identities are from local alignments (BLOSUM62, gap open 11, extend 1) and cover the aligned region only. The ephb3 and ERBB4 rows were matched to the Lawson table by name, then checked against NCBI Gene, Ensembl (GRCz11) and the NCBI GRCz11 annotation (GCF_000002035.6).

## Sources

1. Sur A, et al. Single-cell analysis of shared signatures and transcriptional diversity during zebrafish development. *Dev Cell* 2023;58(24):3028-3047. https://doi.org/10.1016/j.devcel.2023.11.001 (annotation version read from the preprint methods: https://www.biorxiv.org/content/10.1101/2023.03.20.533545v3.full.pdf)
2. Lawson lab annotation paper: An improved zebrafish transcriptome annotation for sensitive and comprehensive detection of cell type-specific genes. *eLife* 2020. https://elifesciences.org/articles/55792
3. Lawson v4.3.2 gene information table: https://www.umassmed.edu/globalassets/lawson-lab/downloadfiles/v4_3_2geneinfo.txt
4. NCBI Gene: https://www.ncbi.nlm.nih.gov/gene/108181204 (ephb3b), https://www.ncbi.nlm.nih.gov/gene/137487186 (withdrawn model), https://www.ncbi.nlm.nih.gov/gene/101885162 (si:ch73-383l1.1)
5. ZFIN: https://zfin.org/ZDB-GENE-100811-1 (ephb3b), https://zfin.org/ZDB-GENE-121214-64 (si:ch73-383l1.1)
