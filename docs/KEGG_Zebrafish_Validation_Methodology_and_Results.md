# KEGG zebrafish RTK→NRTK validation — methodology and results

This document is the **end-to-end methods + results** write-up for using zebrafish (*Danio rerio*, organism code `dre`) KEGG maps as an independent structural check on RTK→NRTK signaling. Per-script run guides are listed at the end.

**What “validation” means here.** A pair is **KEGG-map-supported** if a **directed forward signaling path** exists from an RTK gene node to an NRTK gene node on a zebrafish KEGG pathway map. That is **pathway annotation**, not experimental proof. DanioCell ΔP is then used as a **co-expression corroboration** of those map edges.

---

## 1. Goal

1. Inventory zebrafish RTKs and NRTKs from KEGG BRITE.
2. Download the full zebrafish KEGG pathway corpus.
3. Keep maps that contain at least one RTK or NRTK.
4. On each such map, find directed **RTK → NRTK flow pairs**.
5. Extract visualizable subgraphs for those pairs.
6. Test the same pairs in Sur2023 / DanioCell with the ΔP causal-strength engine.

```
KEGG BRITE dre01001 (RTK / NRTK lists)
        +
KEGG REST pathway/dre (195 maps)
        ↓
Filter: pathway contains ≥1 RTK or ≥1 NRTK   →  37 maps
        ↓
Forward-flow BFS: RTK → NRTK on map          →  4 maps, 41 pairs
        ↓
Reachable subgraphs + ΔP in DanioCell
```

---

## 2. Methodology

### 2.1 RTK and NRTK reference lists

**Script:** `KeggDatabase_RTK_NRTK_ListDownloadCode.py`  
**Source:** KEGG BRITE **dre01001** (Protein kinases), REST `https://rest.kegg.jp/get/br:dre01001`

Parsed gene entries are written to `Data/KEGG_Database_TK_List/`:

- `kegg_dre_receptor_tyrosine_kinases_RTK.csv` (76 BRITE rows)
- `kegg_dre_non_receptor_tyrosine_kinases_NRTK.csv` (44 BRITE rows)

Columns: `gene_class`, `family`, `kegg_gene_id` (e.g. `dre:378478`), `gene_symbol`, `description`, `source_brite`, `source_url`.

**Parse-artifact filter** (applied when matching maps): symbols such as `si`, `ephrin`, `epidermal`, `melanoma`, `tyrosine-protein`, `muscle`, `skeletal` are excluded so truncated BRITE text is not treated as genes.

A separate multi-source mapping (`RTK_NRTK_List_Mapping_From_Multiple_Sources.py`) expands this to 122 gene records (78 RTK + 44 NRTK) with ZFIN / Ensembl / Sur2023 identifiers. **Map validation uses KEGG BRITE IDs**; **ΔP uses Sur2023 symbols**.

### 2.2 Zebrafish pathway corpus

**Script:** `KeggDatabaseZebrafishPathwaysDownloadCode.py`

| Step | API / product |
|------|----------------|
| List maps | `https://rest.kegg.jp/list/pathway/dre` |
| Per map KGML | `https://rest.kegg.jp/get/{pathway_id}/kgml` |
| Parse | nodes, directed relations (edges), reactions, graphics |

**Result:** **195 / 195** pathways downloaded and parsed (0 failures). Stored as:

- `Data/raw_kgml/{id}.kgml`
- `Data/pathway_json/{id}.json`
- `Data/metadata/zebrafish_kegg_pathway_list.json`
- `Data/metadata/download_summary.json`

### 2.3 Pathway filter (RTK or NRTK present)

**Script:** `RTK_NRTK_KEGG_Pathway_Filter.py`

A pathway is kept if **any** node or reaction substrate/product name contains a `dre:` gene ID that is on the RTK or NRTK BRITE list.

**Result:** **37 / 195** maps contain ≥1 RTK or ≥1 NRTK.  
Extracts: `Data/KEGG_pathways_filtered_RTK_NRTK/{pathway_id}.json` plus manifest `RTK_or_NRTK_KEGG_pathway_list.json`.

Presence of both classes on the same map is **not** sufficient for a flow pair: there must be a **directed path**.

### 2.4 Forward signaling edges

Only KEGG relations treated as **forward flow** (source → target) are used:

| Included (examples) | Excluded |
|---------------------|----------|
| activation `-->` | binding/association `---` |
| expression `-->` | dephosphorylation `-p` |
| indirect effect `-->` | |
| phosphorylation `+p` or `-->` | |
| inhibition `--|` / `-|` | |
| compound (via metabolite) | |
| `PPrel` / `GErel` / `PCrel` with no subtype | |

Inhibition is traversed in its annotated direction, because the search asks whether a directed route exists from an RTK to an NRTK, not what sign the route carries. It makes no difference to the results reported here: none of the 41 qualifying pathway-instance paths contains an inhibition edge (27 are a single activation edge and 14 are a two-edge path through one intermediate).

Group nodes are expanded so genes inside a KEGG “group” still count as RTK or NRTK.

### 2.5 RTK→NRTK flow pairs

On the forward adjacency graph:

1. Locate map entries that contain a given RTK or NRTK (including groups).
2. BFS from RTK entries along forward edges.
3. If an NRTK entry is reached, record the pair and a **shortest path** (`path_length`, `path_entry_ids`).

One compiled list: `Data/KEGG_pathways_filtered_RTK_NRTK/RTK_NRTK_KEGG_Flow_Pairs_Compiled.json`.

### 2.6 Reachable subgraphs (visualization)

**Script:** `Flow_Pair_Subgraph_Extractor.py`

For each compiled pair:

```
subgraph nodes = forward_reachable(RTK entries) ∩ backward_reachable(NRTK entries)
```

This is **all** intermediate nodes on any forward path, not only the shortest path. Consumed by `KeggDatabasePathwayVisualizerCode.py`.

**Result:** 41 subgraph JSON files + `flow_pair_subgraphs_manifest.json` under `Data/Flow_Pairs_Subgraphs/`.

### 2.7 Expression corroboration (ΔP)

**Scripts:** `RTK_NRTK_KEGG_Pathway_Flow_Pairs_Causal_Strength_Analysis.py` (engine: `danio_cell_causal_strength_core.py`)

Each of the 41 pairs is scored in every DanioCell tissue × stage stratum (see `Causal_Strength_Analysis_Methodology.md`). Outputs:

- `Data/rtk_nrtk_kegg_flow_pairs_causal_strength/kegg_flow_pairs_causal_strength.csv`
- `..._significant.csv`
- `..._significant_summary.csv` (**455** NRTK / RTK / tissue rows with significant stages)

---

## 3. Results

### 3.1 Corpus and filter

| Step | Count |
|------|------:|
| Zebrafish KEGG maps downloaded | **195** (0 failed) |
| Maps with ≥1 RTK or ≥1 NRTK | **37** |
| Maps with a directed RTK→NRTK path | **4** |
| Maps with RTK/NRTK present but **no** RTK→NRTK path | **33** |
| Compiled flow pairs | **41** |
| Unique subgraph files | **41** |

**Interpretation.** Most zebrafish maps that *mention* a tyrosine kinase do **not** encode a directed RTK→NRTK cascade. KEGG is a **sparse** structural prior for this question, not a complete interactome.

### 3.2 Pathways that carry RTK→NRTK flow

| Pathway ID | Title | RTKs on map | NRTKs on map | Flow pairs |
|------------|-------|------------:|-------------:|-----------:|
| dre04012 | ErbB signaling pathway | 6 | 5 | **5** |
| dre04370 | VEGF signaling pathway | 1 | 3 | **3** |
| dre04510 | Focal adhesion | 10 | 5 | **30** |
| dre04540 | Gap junction | 3 | 1 | **3** |
| | **Total** | | | **41** |

Focal adhesion dominates the compiled list (30/41). VEGF is *kdr* → FAK/Src family; ErbB is *egfra* → Abl/FAK/Src; gap junction is EGFR/PDGFR → *src*.

### 3.3 Compiled pair families (from the JSON)

**ErbB (dre04012, 5 pairs):** `egfra` → `abl1`, `abl2`, `ptk2aa`, `ptk2ab`, `src`

**VEGF (dre04370, 3 pairs):** `kdr` → `ptk2aa`, `ptk2ab`, `src`

**Focal adhesion (dre04510, 30 pairs):** RTKs `egfra`, `erbb2`, `flt4`, `igf1ra`, `igf1rb`, `kdr`, `kdrl`, `met`, `pdgfra`, `pdgfrb` each to NRTKs `ptk2aa`, `ptk2ab`, `src`

**Gap junction (dre04540, 3 pairs):** `egfra`, `pdgfra`, `pdgfrb` → `src`

Several gene pairs appear on more than one map (e.g. `egfra`→`src` on ErbB, focal adhesion, and gap junction). Compiled count **41** is **pathway-instance** pairs, not unique (RTK, NRTK) symbols.

### 3.4 DanioCell ΔP on the 41 pairs

The KEGG-validated pairs were tested in DanioCell with the same ΔP / Fisher / two-proportion-*z* rules as the full list.

| Product | Role |
|---------|------|
| Full tissue×stage table | All 41 pairs in every stratum |
| Significant subset | `decision_p_value` < 0.05 and relation P or N |
| Summary | **455** rows: one per (NRTK, RTK, tissue) with comma-separated significant stages |

Example (from the summary): `egfra` → `abl1` is significant in axial stages 24, 30, 42, 60, and in many other tissues/stages. Map support and co-expression support can **agree without proving** a direct biochemical edge.

### 3.5 How this relates to the full RTK×NRTK screen

| | KEGG flow pairs | Full mapping list |
|--|-----------------|-------------------|
| Pair definition | Path on a `dre` map | Every mapped RTK × NRTK |
| Scale | 41 pathway instances | 3,008 significant unique pairs |
| Role | Positive structural control / known cascade | Discovery set for literature + experiments |

Most computationally significant pairs are **not** KEGG-map-supported in zebrafish. That is expected: KEGG `dre` maps are incomplete, often human-centric, and only four maps even contain an RTK→NRTK path under the forward-edge rules.

---

## 4. Limitations

1. **Annotation, not experiment.** A KEGG arrow can be inferred, ortholog-transferred, or coarse.
2. **Edges carry no sign.** Inhibition is followed like activation, so a qualifying path says a directed route exists, not that the NRTK is activated. Binding-only and dephosphorylation edges are not followed.
3. **Shortest path ≠ mechanism.** Intermediates may be the true biochemical steps.
4. **Paralogs.** Zebrafish *a/b* copies may share a human KEGG ortholog box.
5. **ΔP is still observational** even when the pair is on a map.

---

## Related code-level docs (how to run)

| File | Covers |
|------|--------|
| `KeggDatabase_RTK_NRTK_ListDownloadCode.md` | BRITE RTK/NRTK download |
| `KeggDatabaseZebrafishPathwaysDownloadCode.md` | 195-map KGML → JSON |
| `RTK_NRTK_KEGG_Pathway_Filter.md` | Filter + flow-pair BFS |
| `Flow_Pair_Subgraph_Extractor.md` | Reachable subgraphs |
| `KeggDatabasePathwayVisualizerCode.md` | Desktop map viewer |
| `KEGG_DanioCell_Flow_Pairs_Causal_Strength.md` | ΔP on the 41 pairs |
| `overview.md` | Data-folder inventory |
| `SUR_KEGG_gaps.md` / `Sur2023_vs_KEGG_RTK_NRTK_Gaps.md` | Gene-list gaps vs DanioCell |

Statistical details: `Causal_Strength_Analysis_Methodology.md`.
