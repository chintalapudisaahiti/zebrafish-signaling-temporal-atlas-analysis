import os
import csv
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import load_npz

# ================== PATHS (edit these to match your setup) ==================
base_path = "../../Data/"
metadata_path      = os.path.join(base_path, "GSE223922_Sur2023_metadata.tsv")
counts_path        = os.path.join(base_path, "Sur2023_counts.mtx")
cell_names_path    = os.path.join(base_path, "GSE223922_Sur2023_counts_cols_cells.txt")
gene_names_path    = os.path.join(base_path, "GSE223922_Sur2023_counts_rows_genes.txt")
cached_counts_path = os.path.join(base_path, "Sur2023_counts.npz")

out_root = "./rtk_nrtk_conditionals_BY_TARGET"
os.makedirs(out_root, exist_ok=True)

# If you want to overwrite on each run, set this True.
OVERWRITE_OUTPUT = True

# ================== SETTINGS ==================
group_col = "tissue.name"
candidate_stage_cols = [
    "stage", "development.stage", "stage_name", "dev_stage", "timepoint",
    "age.hpf", "age_dpf", "stage_label", "stage.integer"
]

# ================== RECEPTOR / NON-RECEPTOR GENE LISTS ==================
# Challa & Chatti 2013–style zebrafish TK superset plus later reconciliations:
# listed 84 receptor-type + 41 non-receptor = 125 TK entries below (sorted A–Z case-insensitive).
# Aliases in parentheses aid get_gene_idx (first token before "(" for si: IDs, etc.).
# GSE223922 Sur row lookup: 76 listed RTKs resolve, 37 listed NRTKs resolve (2812 pairs with both resolving);
# absent rows emit [SKIP]; see helperFiles/_audit_current_deltap.py. (If your notes say 86×34, that differs from this matrix.)
RECEPTOR_TKS = [
    "aatka",
    "aatkb",
    "alk",
    "AXL",
    "axla",
    "axlb",
    "csf1ra",
    "csf1rb",
    "ddr1",
    "ddr2a",
    "ddr2b",
    "ddr2l (ddr2c)",
    "egfra",
    "egfrb",
    "ek1 (epha4d)",
    "epha10",
    "epha2a",
    "epha2b",
    "epha3 (epha3l)",
    "epha4a (sa0111)",
    "epha4b",
    "epha4l (epha4c)",
    "epha5",
    "epha6",
    "epha7",
    "epha8",
    "ephb1",
    "ephb2a (ephb2)",
    "ephb2b (ephb2)",
    "ephb3",
    "ephb3a",
    "ephb4a (hu3378, 3445)",
    "ephb4b",
    "ephb6",
    "erbb2",
    "erbb3a",
    "erbb3b",
    "erbb4 (5/5)",
    "erbb4a",
    "erbb4b",
    "fgfr1a (hu3264, t3R705H)",
    "fgfr1b",
    "fgfr2 (hu2897,hu2987)",
    "fgfr3",
    "fgfr4 (hu3514, hu3582)",
    "flt1 (flt1a)",
    "flt3",
    "flt4 (hu4602)",
    "igf1ra",
    "igf1rb",
    "insra",
    "insrb",
    "kdr",
    "kdrl (t20257, t21588, um19, um6, y17, flt1b)",
    "kita",
    "kitb",
    "lmtk2 (si:ch73-206d17.1)",
    "ltk (j9e1, j9e2, j9s1, tc205, te295, te300, tf238c, th219, ti263c, tj229e, tm46a, tp218, ty70, ty82, ty9)",
    "mertka",
    "mertkb (CU570987.1-201)",
    "met",
    "mst1ra",
    "mst1rb",
    "MuSK (p31cd, tbb72, tbo81, tbr160, tbr307, tbt187, tdp253, te314b)",
    "ntrk1",
    "ntrk2a",
    "ntrk2b (sa0039)",
    "ntrk3a",
    "ntrk3b",
    "pdgfra (b1059)",
    "pdgfrb (pdgfrb2)",
    "ptk7a (zgc:112211, CH211-174J2.1, ptk7)",
    "ret",
    "ror1",
    "ror2",
    "ros1",
    "ryk",
    "si:dkey-14o18.2 (lmtk3)",
    "styk1a",
    "styk1b",
    "styk1c",
    "tie1",
    "tie2",
    "tyro3",
]

NONRECEPTOR_TKS = [
    "abl1",
    "abl2",
    "ackb",
    "ackc (tnk2(2/3))",
    "blk (bltk)",
    "btk",
    "csk",
    "cska",
    "cskb",
    "fer",
    "fes",
    "frk (frka)",
    "fyna (hu2570)",
    "fynb",
    "hck",
    "itk",
    "jak1",
    "jak2a",
    "jak2b",
    "jak3",
    "lck",
    "lyn",
    "matk",
    "ptk2aa (faka, ptk2a)",
    "ptk2ab (fakb)",
    "ptk2ba (ptk2a, ptk2ba)",
    "ptk2bb (ptk2b, ptk2bb)",
    "ptk6a",
    "ptk6b",
    "si:ch73-340m8.2 (frkb, CH73-340M8.3)",
    "src",
    "syk",
    "tec",
    "tnk1",
    "tnk2a (acka, tnk2a)",
    "tnk2b",
    "txk (si:ch211-200p22.4)",
    "tyk2",
    "yes1",
    "yrk",
    "zap70",
]

# ================== LOAD DATA (once) ==================
print("Loading metadata...")
metadata = pd.read_csv(metadata_path, sep="\t", low_memory=False)

print("Loading gene and cell names...")
gene_names = pd.read_csv(gene_names_path, header=None)[0].astype(str).tolist()
cell_names = pd.read_csv(cell_names_path, header=None)[0].astype(str).tolist()

print("Loading counts matrix...")
if os.path.exists(cached_counts_path):
    M = load_npz(cached_counts_path).tocsc()   # genes x cells
else:
    M = mmread(counts_path).tocsc()            # genes x cells

assert M.shape[0] == len(gene_names), "Row count ≠ #genes"
assert M.shape[1] == len(cell_names), "Column count ≠ #cells"

# ================== INDEX HELPERS ==================
gene_to_idx = {g: i for i, g in enumerate(gene_names)}
gene_to_idx_lower = {g.lower(): i for i, g in enumerate(gene_names)}

def get_gene_idx(name: str):
    """
    Return (row_index, canonical_name) for a gene; case-insensitive.
    Also trims anything in parentheses if needed.
    """
    if name in gene_to_idx:
        return gene_to_idx[name], name
    lname = name.lower()
    if lname in gene_to_idx_lower:
        idx = gene_to_idx_lower[lname]
        return idx, gene_names[idx]
    if "(" in name and ")" in name:
        base = name.split("(", 1)[0].strip()
        if base in gene_to_idx:
            return gene_to_idx[base], base
        if base.lower() in gene_to_idx_lower:
            idx = gene_to_idx_lower[base.lower()]
            return idx, gene_names[idx]
    raise KeyError(f"Gene '{name}' not found in gene list.")

# ================== ALIGN CELLS / METADATA ==================
metadata = metadata.set_index("cell")
valid_cells = [c for c in cell_names if c in metadata.index]
valid_idx = np.array([cell_names.index(c) for c in valid_cells], dtype=int)

# Determine stage column (optional)
stage_col = None
for cand in candidate_stage_cols:
    if cand in metadata.columns:
        stage_col = cand
        break

# ================== OUTPUT LAYOUT ==================
FIELDNAMES = [
    "receptor","target","tissue","stage","N_cells",
    "N_receptor>0","N_receptor=0",
    "N_target∧receptor","N_target∧¬receptor",
    "P(target|receptor>0)","P(target|receptor=0)","ΔP",
    "relativeDeltaP","relative_gain","relative_suppression"
]

def sanitize(name: str) -> str:
    return name.replace("/", "-").replace("\\", "-").replace(" ", "_")

# ================== CORE ANALYSIS (writes into an open csv writer) ==================
def analyze_pair(receptor_gene: str, target_gene: str, writer: csv.DictWriter):
    """Compute conditionals for one receptor/target pair and append rows via the provided writer."""
    try:
        idx_rec, actual_rec = get_gene_idx(receptor_gene)
        idx_tgt, actual_tgt = get_gene_idx(target_gene)
    except KeyError as e:
        print(f"[SKIP] {receptor_gene} vs {target_gene}: {e}")
        return

    rec_vec = np.asarray(M[idx_rec, :].todense()).ravel()[valid_idx]
    tgt_vec = np.asarray(M[idx_tgt, :].todense()).ravel()[valid_idx]

    rec_pos = rec_vec > 0
    tgt_pos = tgt_vec > 0

    df = pd.DataFrame({
        "cell": np.array(valid_cells),
        group_col: metadata.loc[valid_cells, group_col].values,
        "rec_pos": rec_pos,
        "tgt_pos": tgt_pos
    })
    if stage_col is not None:
        df[stage_col] = metadata.loc[valid_cells, stage_col].values

    groupby_cols = [group_col] + ([stage_col] if stage_col is not None else [])

    for keys, sub in df.groupby(groupby_cols):
        if isinstance(keys, tuple):
            tissue = keys[0]
            stage_val = keys[1] if len(keys) > 1 else ""
        else:
            tissue = keys
            stage_val = ""

        n = len(sub)
        if n == 0:
            continue

        n_rec_pos = int(sub["rec_pos"].sum())
        n_rec_neg = n - n_rec_pos

        n_tgt_and_rec = int((sub["tgt_pos"] & sub["rec_pos"]).sum())
        n_tgt_and_not = int((sub["tgt_pos"] & ~sub["rec_pos"]).sum())

        p_tgt_given_rec   = (n_tgt_and_rec / n_rec_pos) if n_rec_pos > 0 else np.nan
        p_tgt_given_norec = (n_tgt_and_not / n_rec_neg) if n_rec_neg > 0 else np.nan

        dP = (p_tgt_given_rec - p_tgt_given_norec) if (not np.isnan(p_tgt_given_rec) and not np.isnan(p_tgt_given_norec)) else np.nan

        relative_delta_p = np.nan
        relative_gain = np.nan
        relative_suppression = np.nan
        if not np.isnan(dP):
            if dP > 0 and p_tgt_given_rec > 0:
                relative_delta_p = dP / p_tgt_given_rec
                relative_gain = relative_delta_p
            elif dP < 0 and p_tgt_given_norec > 0:
                relative_delta_p = dP / p_tgt_given_norec
                relative_suppression = relative_delta_p

        writer.writerow({
            "receptor": actual_rec,
            "target": actual_tgt,
            "tissue": tissue,
            "stage": stage_val,
            "N_cells": n,
            "N_receptor>0": n_rec_pos,
            "N_receptor=0": n_rec_neg,
            "N_target∧receptor": n_tgt_and_rec,
            "N_target∧¬receptor": n_tgt_and_not,
            "P(target|receptor>0)": p_tgt_given_rec,
            "P(target|receptor=0)": p_tgt_given_norec,
            "ΔP": dP,
            "relativeDeltaP": relative_delta_p,
            "relative_gain": relative_gain,
            "relative_suppression": relative_suppression
        })

# ================== RUN: ONE FILE PER NON-RECEPTOR ==================
for nrtk in NONRECEPTOR_TKS:
    # sanitized_target is a filesystem-safe version of the target gene name.
    sanitized_target = sanitize(nrtk)
    out_csv = os.path.join(out_root, f"{sanitized_target}_conditional_summary_2026_4_29.csv")
    if OVERWRITE_OUTPUT and os.path.exists(out_csv):
        os.remove(out_csv)

    print(f"\n=== Writing file for target (non-receptor): {nrtk} ===\n -> {os.path.abspath(out_csv)}")

    with open(out_csv, "a", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        # header once per file
        writer.writeheader()

        # all receptors vs this one non-receptor target
        for rec in RECEPTOR_TKS:
            print(f"  Analyzing pair: {rec} vs {nrtk}")
            analyze_pair(rec, nrtk, writer)

print("\n=== DONE ===")
print(f"One CSV per non-receptor saved in:\n  {os.path.abspath(out_root)}")
if stage_col is not None:
    print(f"Grouped by: '{group_col}' and stage '{stage_col}'")
else:
    print(f"Grouped by: '{group_col}' (no stage column detected)")
