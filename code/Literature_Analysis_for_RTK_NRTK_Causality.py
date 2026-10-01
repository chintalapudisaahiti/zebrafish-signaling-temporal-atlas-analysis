#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Literature survey for experimentally established RTK→NRTK causality.

Implements the staged architecture in
  agentic_RTK_NRTK_literature_Survey_architecture.md

Source of truth (pairs to survey):
  data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant_summary.csv

Stages
------
  0  Curated-database / pair-skeleton annotation
  1  Smart PubMed / Europe PMC retrieval
  2  Hard relevance filter (precision over recall)
  3  Structured extraction + evidence grading
  final  Merge Stages 0–3 into §11 JSON + flat CSV

CLI (default = run all stages)
------------------------------
  python Literature_Analysis_for_RTK_NRTK_Causality.py
  python Literature_Analysis_for_RTK_NRTK_Causality.py --stage 0
  python Literature_Analysis_for_RTK_NRTK_Causality.py --from-stage 1 --to-stage 3
  python Literature_Analysis_for_RTK_NRTK_Causality.py --stages 0,2,final
  python Literature_Analysis_for_RTK_NRTK_Causality.py --limit 20 --overwrite

Each stage reads the previous stage's output files and writes its own.
Stages 1, 2, and 3 checkpoint after every pair (progress + ETA). Resume with:
  python Literature_Analysis_for_RTK_NRTK_Causality.py --stage 1 --resume
  python Literature_Analysis_for_RTK_NRTK_Causality.py --stage 2 --resume
Use --overwrite to discard checkpoints and start a stage from scratch.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
import xml.etree.ElementTree as ET
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import pandas as pd
import requests

try:
    from dotenv import load_dotenv
except ImportError:  # optional
    def load_dotenv(*_a, **_k):  # type: ignore
        return False

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
ENV_FILE = SCRIPT_DIR / ".env"  # expected location for OPENAI_API_KEY

# Allow `from stage2_filter_engine import ...` when run from any cwd.
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from stage2_filter_engine import Stage2FilterEngine, contains_any as _contains_any


def load_project_env() -> list[Path]:
    """
    Load environment variables from local .env files.

    Order:
      1. Literature Analysis for Causality/.env  (next to this script; overrides)
      2. Project-root .env                       (fills in missing vars only)
    """
    loaded: list[Path] = []
    # Script-local .env is the project source of truth for OPENAI_API_KEY.
    if ENV_FILE.is_file():
        load_dotenv(dotenv_path=ENV_FILE, override=True)
        loaded.append(ENV_FILE)
    root_env = PROJECT_DIR / ".env"
    if root_env.is_file():
        load_dotenv(dotenv_path=root_env, override=False)
        loaded.append(root_env)
    return loaded


def get_openai_api_key() -> str:
    """Return OPENAI_API_KEY from the environment after loading .env files."""
    load_project_env()
    return os.getenv("OPENAI_API_KEY", "").strip()


SUMMARY_CSV = (
    PROJECT_DIR
    / "data"
    / "rtk_nrtk_full_list_causal_strength"
    / "full_list_causal_strength_significant_summary.csv"
)
GENE_MAPPING_JSON = (
    PROJECT_DIR / "data" / "RTK_NRTK_Gene_Mapping" / "rtk_nrtk_gene_mapping.json"
)
CURATED_EDGES_DIR = SCRIPT_DIR / "curated_edges"

OUT_ROOT = SCRIPT_DIR / "outputs"
STAGE0_DIR = OUT_ROOT / "stage0_curated_db"
STAGE1_DIR = OUT_ROOT / "stage1_retrieval"
STAGE2_DIR = OUT_ROOT / "stage2_filter"
STAGE3_DIR = OUT_ROOT / "stage3_extract_grade"
FINAL_DIR = OUT_ROOT / "final"

STAGE0_PAIRS = STAGE0_DIR / "pair_skeleton.json"
STAGE0_DB = STAGE0_DIR / "pair_db_annotations.json"
STAGE1_CANDIDATES = STAGE1_DIR / "candidates_by_pair.json"
STAGE1_JSONL = STAGE1_DIR / "candidates_by_pair.jsonl"
STAGE1_PROGRESS = STAGE1_DIR / "stage1_progress.json"
STAGE2_PASSED = STAGE2_DIR / "passed.json"
STAGE2_REJECTED = STAGE2_DIR / "rejected.json"
STAGE2_JSONL = STAGE2_DIR / "filter_by_pair.jsonl"
STAGE2_PROGRESS = STAGE2_DIR / "stage2_progress.json"
STAGE3_EXTRACTIONS = STAGE3_DIR / "per_pair_extractions.jsonl"
STAGE3_PROGRESS = STAGE3_DIR / "stage3_progress.json"
FINAL_JSON = FINAL_DIR / "survey_results.json"
FINAL_CSV = FINAL_DIR / "survey_results.csv"
STAGE2_FILTER_RESOURCES = SCRIPT_DIR / "stage2_filter_resources.json"

# Rewrite the large Stage-1 aggregate JSON every N newly saved pairs (JSONL is the live checkpoint).
STAGE1_FULL_JSON_EVERY = 25
# Rewrite Stage-2 passed/rejected aggregates every N newly filtered pairs.
STAGE2_FULL_JSON_EVERY = 25

ALL_STAGE_NAMES = ("0", "1", "2", "3", "final")

# ---------------------------------------------------------------------------
# Constants / rubrics
# ---------------------------------------------------------------------------

INTERVENTION_TERMS = (
    "inhibit", "inhibitor", "activate", "activation", "overexpress", "knockdown",
    "knock-out", "knockout", "ko ", "crisper", "crispr", "mutant", "mutation",
    "ligand", "siRNA", "shRNA", "pharmacologic", "pharmacological",
)
READOUT_TERMS = (
    "phosphorylat", "phosphorylation", "kinase activity", "co-ip", "coimmunoprecipitat",
    "complex", "recruitment", "expression", "activation of", "pY", "phosphotyrosine",
)
RELATIONAL_TERMS = (
    "downstream", "dependent", "requires", "require", "mediates", "mediated",
    "epistasis", "upstream", "regulates", "regulation of", "targets", "signaling to",
)
REJECT_MARKERS = (
    "kinome", "gene list", "heat map", "heatmap", "expression atlas",
    "co-mentioned", "coexpression survey",
)

ZEBRAFISH_TERMS = (
    "zebrafish", "danio rerio", "danio", "d. rerio",
)

CAUSAL_QUERY_TERMS = (
    "(inhibit OR knockdown OR knockout OR CRISPR OR activat* OR phosphorylat* "
    "OR downstream OR dependent OR mediates OR epistasis OR signaling)"
)

# Zebrafish → human search symbol heuristics (extend as needed).
HUMAN_ORTHOLOG_HINTS: dict[str, list[str]] = {
    "aatka": ["AATK"], "aatkb": ["AATK"],
    "egfra": ["EGFR"], "egfrb": ["EGFR"],
    "erbb2": ["ERBB2"], "erbb3a": ["ERBB3"], "erbb3b": ["ERBB3"],
    "erbb4a": ["ERBB4"], "erbb4b": ["ERBB4"], "ERBB4": ["ERBB4"],
    "fgfr1a": ["FGFR1"], "fgfr1b": ["FGFR1"], "fgfr1bl": ["FGFR1"],
    "fgfr2": ["FGFR2"], "fgfr3": ["FGFR3"], "fgfr4": ["FGFR4"],
    "igf1ra": ["IGF1R"], "igf1rb": ["IGF1R"],
    "insra": ["INSR"], "insrb": ["INSR"],
    "kdr": ["KDR"], "kdrl": ["FLT1", "KDR"], "flt1": ["FLT1"], "flt3": ["FLT3"], "flt4": ["FLT4"],
    "pdgfra": ["PDGFRA"], "pdgfrb": ["PDGFRB"],
    "csf1ra": ["CSF1R"], "csf1rb": ["CSF1R"],
    "kita": ["KIT"], "kitb": ["KIT"],
    "met": ["MET"], "ret": ["RET"], "ros1": ["ROS1"], "ror1": ["ROR1"], "ror2": ["ROR2"],
    "ryk": ["RYK"], "tek": ["TEK"], "tie1": ["TIE1"],
    "ntrk1": ["NTRK1"], "ntrk2a": ["NTRK2"], "ntrk2b": ["NTRK2"],
    "ntrk3a": ["NTRK3"], "ntrk3b": ["NTRK3"],
    "epha2a": ["EPHA2"], "epha2b": ["EPHA2"], "epha3": ["EPHA3"],
    "epha4a": ["EPHA4"], "epha4b": ["EPHA4"], "epha4l": ["EPHA4"],
    "epha6": ["EPHA6"], "epha7": ["EPHA7"], "epha8": ["EPHA8"],
    "ephb1": ["EPHB1"], "ephb2a": ["EPHB2"], "ephb2b": ["EPHB2"],
    "ephb3a": ["EPHB3"], "ephb3": ["EPHB3"], "ephb4a": ["EPHB4"], "ephb4b": ["EPHB4"],
    "ephb6": ["EPHB6"],
    "AXL": ["AXL"], "alk": ["ALK"], "ltk": ["LTK"], "musk": ["MUSK"],
    "mertka": ["MERTK"], "tyro3": ["TYRO3"], "ddr1": ["DDR1"],
    "ddr2a": ["DDR2"], "ddr2b": ["DDR2"], "ddr2l": ["DDR2"],
    "ptk7a": ["PTK7"], "lmtk2": ["LMTK2"], "mst1ra": ["MST1R"], "mst1rb": ["MST1R"],
    "abl1": ["ABL1"], "abl2": ["ABL2"], "blk": ["BLK"], "btk": ["BTK"],
    "csk": ["CSK"], "cskl": ["CSK"], "fer": ["FER"], "fes": ["FES"], "frk": ["FRK"],
    "fyna": ["FYN"], "fynb": ["FYN"], "hck": ["HCK"], "itk": ["ITK"],
    "jak1": ["JAK1"], "jak2a": ["JAK2"], "jak2b": ["JAK2"], "jak3": ["JAK3"],
    "lck": ["LCK"], "lyn": ["LYN"], "matk": ["MATK"],
    "pkdcca": ["PKDCC"], "pkdccb": ["PKDCC"],
    "ptk2aa": ["PTK2"], "ptk2ab": ["PTK2"], "ptk2ba": ["PTK2B"], "ptk2bb": ["PTK2B"],
    "ptk6a": ["PTK6"], "ptk6b": ["PTK6"],
    "src": ["SRC"], "srm": ["SRMS"], "syk": ["SYK"], "tyk2": ["TYK2"],
    "yes1": ["YES1"], "yrk": ["YES1"], "zap70": ["ZAP70"],
    "tnk2a": ["TNK2"], "tnk2b": ["TNK2"], "ackc": ["TNK2"],
}


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def ensure_dirs() -> None:
    for d in (STAGE0_DIR, STAGE1_DIR, STAGE2_DIR, STAGE3_DIR, FINAL_DIR, CURATED_EDGES_DIR):
        d.mkdir(parents=True, exist_ok=True)


def save_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"  Wrote {path}")


def save_json_atomic(
    path: Path,
    obj: Any,
    *,
    quiet: bool = False,
    retries: int = 10,
) -> bool:
    """
    Write JSON via a unique temp file, then replace the target.

    On Windows/OneDrive, os.replace often fails with PermissionError while the
    target is synced or open. Retries with backoff, then falls back to a direct
    write. Returns True on success, False if all strategies failed (does not raise
    by default for checkpoint use — caller may raise).
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(obj, indent=2, ensure_ascii=False)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}.{int(time.time() * 1000)}")
    try:
        tmp.write_text(payload, encoding="utf-8")
    except OSError as exc:
        print(f"  [WARN] Could not write temp checkpoint {tmp.name}: {exc}", flush=True)
        return False

    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            os.replace(str(tmp), str(path))
            if not quiet:
                print(f"  Wrote {path}")
            return True
        except PermissionError as exc:
            last_err = exc
            time.sleep(0.2 * (attempt + 1))
        except OSError as exc:
            last_err = exc
            time.sleep(0.2 * (attempt + 1))

    # Fallback: direct write (may briefly leave a partial file if interrupted)
    try:
        path.write_text(payload, encoding="utf-8")
        if not quiet:
            print(f"  Wrote {path} (direct fallback after replace lock)")
        try:
            if tmp.exists():
                tmp.unlink()
        except OSError:
            pass
        return True
    except OSError as exc:
        print(
            f"  [WARN] Checkpoint save failed for {path.name}: "
            f"replace_err={last_err}; direct_err={exc}",
            flush=True,
        )
        try:
            if tmp.exists():
                tmp.unlink()
        except OSError:
            pass
        return False


def append_jsonl(path: Path, obj: Any, *, retries: int = 8) -> bool:
    """Append one JSON object as a line; retry on Windows file locks."""
    path.parent.mkdir(parents=True, exist_ok=True)
    line = json.dumps(obj, ensure_ascii=False) + "\n"
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            with path.open("a", encoding="utf-8") as fh:
                fh.write(line)
                fh.flush()
                os.fsync(fh.fileno())
            return True
        except OSError as exc:
            last_err = exc
            time.sleep(0.2 * (attempt + 1))
    print(f"  [WARN] JSONL append failed for {path.name}: {last_err}", flush=True)
    return False


def load_jsonl_records(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    rows: list[dict] = []
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def load_json(path: Path) -> Any:
    if not path.is_file():
        raise FileNotFoundError(f"Required input missing: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def format_duration(seconds: float) -> str:
    if seconds < 0 or not (seconds == seconds):  # NaN guard
        return "?"
    if seconds < 60:
        return f"{seconds:.1f}s"
    if seconds < 3600:
        return f"{seconds / 60:.1f}m"
    h = int(seconds // 3600)
    m = int((seconds % 3600) // 60)
    return f"{h}h{m:02d}m"


def print_pair_progress(
    *,
    done: int,
    total: int,
    label: str,
    pair_seconds: float,
    elapsed_seconds: float,
    extra: str = "",
) -> None:
    """Print per-pair progress with average time and ETA."""
    pct = (100.0 * done / total) if total else 100.0
    avg = elapsed_seconds / done if done else 0.0
    remaining = max(total - done, 0)
    eta = avg * remaining
    msg = (
        f"  [{done}/{total}] ({pct:.1f}%) {label} | "
        f"this={format_duration(pair_seconds)} | "
        f"avg={format_duration(avg)}/pair | "
        f"elapsed={format_duration(elapsed_seconds)} | "
        f"ETA={format_duration(eta)} | "
        f"left={remaining}"
    )
    if extra:
        msg += f" | {extra}"
    print(msg, flush=True)


def stage_output_exists(stage: str) -> bool:
    mapping = {
        "0": STAGE0_DB,
        "1": STAGE1_CANDIDATES,
        "2": STAGE2_PASSED,
        "3": STAGE3_EXTRACTIONS,
        "final": FINAL_JSON,
    }
    return mapping[stage].is_file() and mapping[stage].stat().st_size > 0


def stage_is_complete(stage: str) -> bool:
    """True only when a stage finished fully (not an in-progress checkpoint)."""
    if not stage_output_exists(stage):
        # Stage 1 may be complete via progress sidecar + jsonl even if aggregate JSON is mid-write
        if stage == "1" and STAGE1_PROGRESS.is_file():
            try:
                return load_json(STAGE1_PROGRESS).get("status") == "complete"
            except Exception:
                return False
        if stage == "2" and STAGE2_PROGRESS.is_file():
            try:
                return load_json(STAGE2_PROGRESS).get("status") == "complete"
            except Exception:
                return False
        return False
    if stage == "1":
        try:
            if STAGE1_PROGRESS.is_file():
                return load_json(STAGE1_PROGRESS).get("status") == "complete"
            return load_json(STAGE1_CANDIDATES).get("status") == "complete"
        except Exception:
            return False
    if stage == "2":
        try:
            if STAGE2_PROGRESS.is_file():
                return load_json(STAGE2_PROGRESS).get("status") == "complete"
            # Legacy complete run: both aggregates present, no progress sidecar
            return STAGE2_PASSED.is_file() and STAGE2_REJECTED.is_file()
        except Exception:
            return False
    if stage == "3":
        try:
            meta_path = STAGE3_DIR / "stage3_progress.json"
            if meta_path.is_file():
                return load_json(meta_path).get("status") == "complete"
            return False
        except Exception:
            return False
    return True


def load_stage1_results_by_key() -> dict[tuple[str, str], dict]:
    """Prefer JSONL checkpoint (safe under OneDrive); fall back to aggregate JSON."""
    results: dict[tuple[str, str], dict] = {}
    if STAGE1_JSONL.is_file():
        for rec in load_jsonl_records(STAGE1_JSONL):
            results[(rec["rtk"], rec["nrtk"])] = rec
        return results
    if STAGE1_CANDIDATES.is_file():
        prior = load_json(STAGE1_CANDIDATES)
        for rec in prior.get("pairs") or []:
            results[(rec["rtk"], rec["nrtk"])] = rec
    return results


def write_stage1_aggregate(
    pairs_order: list[dict],
    results_by_key: dict[tuple[str, str], dict],
    *,
    status: str,
    n_with_citations: int,
    last_pair: str = "",
    quiet: bool = False,
) -> bool:
    ordered = [
        results_by_key[(p["rtk"], p["nrtk"])]
        for p in pairs_order
        if (p["rtk"], p["nrtk"]) in results_by_key
    ]
    payload = {
        "generated_at": utc_now(),
        "status": status,
        "n_pairs": len(ordered),
        "n_target": len(pairs_order),
        "n_pairs_with_citations": n_with_citations,
        "last_pair": last_pair,
        "pairs": ordered,
    }
    ok = save_json_atomic(STAGE1_CANDIDATES, payload, quiet=quiet)
    save_json_atomic(
        STAGE1_PROGRESS,
        {
            "generated_at": utc_now(),
            "status": status,
            "n_pairs": len(ordered),
            "n_target": len(pairs_order),
            "n_pairs_with_citations": n_with_citations,
            "last_pair": last_pair,
        },
        quiet=True,
    )
    return ok


# ---------------------------------------------------------------------------
# Ortholog / gene helpers
# ---------------------------------------------------------------------------

def load_gene_symbol_index() -> dict[str, dict]:
    """Map Sur/canonical symbols (lower) → gene record from mapping JSON."""
    if not GENE_MAPPING_JSON.is_file():
        return {}
    payload = json.loads(GENE_MAPPING_JSON.read_text(encoding="utf-8"))
    idx: dict[str, dict] = {}
    for g in payload.get("genes") or []:
        for key in (
            g.get("canonical_symbol"),
            (g.get("identifiers") or {}).get("sur2023_row_name"),
        ):
            if key:
                idx[str(key).lower()] = g
        for h in g.get("human_orthologs") or []:
            # keep available; usually empty in current mapping
            _ = h
    return idx


def human_search_symbols(zf_symbol: str, gene_idx: dict[str, dict]) -> list[str]:
    """Return human (and zebrafish) symbols to use in literature queries."""
    s = (zf_symbol or "").strip()
    out: list[str] = []
    seen: set[str] = set()

    def add(x: str) -> None:
        x = x.strip()
        if x and x.lower() not in seen:
            seen.add(x.lower())
            out.append(x)

    add(s)
    for h in HUMAN_ORTHOLOG_HINTS.get(s, []) + HUMAN_ORTHOLOG_HINTS.get(s.lower(), []):
        add(h)

    rec = gene_idx.get(s.lower())
    if rec:
        for h in rec.get("human_orthologs") or []:
            if isinstance(h, dict):
                add(str(h.get("symbol") or h.get("gene_symbol") or ""))
            else:
                add(str(h))
        # strip trailing a/b/l for mammalian guess
        base = re.sub(r"[abl]$", "", s, flags=re.I)
        if len(base) >= 3:
            add(base.upper())

    if s.lower() not in HUMAN_ORTHOLOG_HINTS and len(s) >= 3:
        add(re.sub(r"[ab]$", "", s, flags=re.I).upper())

    return out


# ---------------------------------------------------------------------------
# Stage 0 — pair skeleton + curated DB annotations
# ---------------------------------------------------------------------------

def build_pair_skeleton(limit: int | None = None) -> list[dict]:
    if not SUMMARY_CSV.is_file():
        raise FileNotFoundError(f"Source of truth missing: {SUMMARY_CSV}")

    df = pd.read_csv(SUMMARY_CSV)
    required = {"RTK", "NRTK", "Tissue", "stages"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Summary CSV missing columns: {sorted(missing)}")

    pairs: dict[tuple[str, str], dict] = {}
    for _, row in df.iterrows():
        rtk = str(row["RTK"]).strip()
        nrtk = str(row["NRTK"]).strip()
        tissue = str(row["Tissue"]).strip()
        stages_raw = str(row["stages"]).strip() if pd.notna(row["stages"]) else ""
        stages: list[str] = []
        for tok in stages_raw.split(","):
            tok = tok.strip()
            if tok:
                stages.append(tok)

        key = (rtk, nrtk)
        if key not in pairs:
            pairs[key] = {
                "rtk": rtk,
                "nrtk": nrtk,
                "computational_profile": {
                    "tissues": [],
                    "strata": [],
                },
            }
        prof = pairs[key]["computational_profile"]
        if tissue not in prof["tissues"]:
            prof["tissues"].append(tissue)
        # merge stages if tissue already present
        existing = next((s for s in prof["strata"] if s["tissue"] == tissue), None)
        if existing is None:
            prof["strata"].append({"tissue": tissue, "stages": stages, "sign": "unknown"})
        else:
            merged = sorted(set(existing["stages"]) | set(stages), key=_stage_sort_key)
            existing["stages"] = merged

    result = sorted(pairs.values(), key=lambda p: (p["nrtk"].lower(), p["rtk"].lower()))
    if limit is not None:
        result = result[:limit]
    return result


def _stage_sort_key(stage: str):
    try:
        return (0, float(stage))
    except (TypeError, ValueError):
        return (1, str(stage))


def load_local_curated_edges() -> list[dict]:
    """Optional local TSVs in curated_edges/: rtk,nrtk,tier,source,pmid,species,quote,..."""
    edges: list[dict] = []
    if not CURATED_EDGES_DIR.is_dir():
        return edges
    for path in sorted(CURATED_EDGES_DIR.glob("*.tsv")) + sorted(CURATED_EDGES_DIR.glob("*.csv")):
        sep = "\t" if path.suffix.lower() == ".tsv" else ","
        try:
            df = pd.read_csv(path, sep=sep)
        except Exception as exc:
            print(f"  [WARN] Could not read {path.name}: {exc}")
            continue
        cols = {c.lower(): c for c in df.columns}
        if "rtk" not in cols or "nrtk" not in cols:
            print(f"  [WARN] Skipping {path.name}: need rtk,nrtk columns")
            continue
        for _, row in df.iterrows():
            edges.append({
                "rtk": str(row[cols["rtk"]]).strip(),
                "nrtk": str(row[cols["nrtk"]]).strip(),
                "evidence_tier": str(row[cols["tier"]]).strip().upper() if "tier" in cols else "C",
                "source": str(row[cols["source"]]).strip() if "source" in cols else path.stem,
                "pmid": str(row[cols["pmid"]]).strip() if "pmid" in cols and pd.notna(row[cols["pmid"]]) else "",
                "db_id": (
                    str(row[cols["db_id"]]).strip()
                    if "db_id" in cols and pd.notna(row[cols["db_id"]])
                    else ""
                ),
                "species": str(row[cols["species"]]).strip() if "species" in cols and pd.notna(row[cols["species"]]) else "",
                "verbatim_quote": str(row[cols["quote"]]).strip() if "quote" in cols and pd.notna(row[cols["quote"]]) else "",
                "direction": str(row[cols["direction"]]).strip() if "direction" in cols and pd.notna(row[cols["direction"]]) else "unclear",
                "assay_type": str(row[cols["assay"]]).strip() if "assay" in cols and pd.notna(row[cols["assay"]]) else "",
                "supports_edge": "yes",
                "confidence": "medium",
                "context_resolution": "none",
                "context_terms": [],
            })
        print(f"  Loaded {len(df)} curated edges from {path.name}")
    return edges


def query_omnipath_optional(rtk_human: str, nrtk_human: str, timeout: int = 20) -> list[dict]:
    """Best-effort OmniPath Interactions lookup. Returns [] on any failure."""
    if not rtk_human or not nrtk_human:
        return []
    url = "https://omnipathdb.org/interactions"
    params = {
        "sources": "SIGNOR,PhosphoSite,PhosphoSitePlus,Reactome,KEGG",
        "fields": "sources,references",
        "genesymbols": 1,
        "source_genes": rtk_human,
        "target_genes": nrtk_human,
    }
    try:
        r = requests.get(url, params=params, timeout=timeout)
        if not r.ok or not r.text.strip():
            return []
        # OmniPath returns TSV
        lines = r.text.strip().splitlines()
        if len(lines) < 2:
            return []
        header = lines[0].split("\t")
        hits = []
        for line in lines[1:]:
            cols = line.split("\t")
            row = dict(zip(header, cols))
            refs = (row.get("references") or "").replace(";", ",")
            pmids = [p.strip() for p in re.split(r"[,;]", refs) if p.strip().isdigit()]
            is_directed = row.get("is_directed", "0") == "1"
            is_stimulation = row.get("is_stimulation", "0") == "1"
            is_inhibition = row.get("is_inhibition", "0") == "1"
            tier = "B" if is_directed else "C"
            direction = (
                "activating" if is_stimulation else
                "inhibitory" if is_inhibition else "unclear"
            )
            hits.append({
                "source": "OmniPath",
                "db_id": f"OmniPath:{rtk_human}->{nrtk_human}",
                "pmid": pmids[0] if pmids else "",
                "extra_pmids": pmids[1:],
                "evidence_tier": tier,
                "species": "Homo sapiens",
                "assay_type": "database_edge",
                "direction": direction,
                "supports_edge": "yes",
                "verbatim_quote": (
                    f"OmniPath curated interaction {rtk_human} -> {nrtk_human} "
                    f"(sources={row.get('sources','')})."
                ),
                "confidence": "medium",
                "context_resolution": "none",
                "context_terms": [],
                "title": "", "journal": "", "year": "",
            })
        return hits
    except Exception as exc:
        print(f"  [WARN] OmniPath query failed for {rtk_human}->{nrtk_human}: {exc}")
        return []


def run_stage0(*, limit: int | None, overwrite: bool, use_omnipath: bool) -> dict:
    print("\n=== STAGE 0: pair skeleton + curated DB annotations ===")
    ensure_dirs()
    if STAGE0_DB.exists() and not overwrite:
        print(f"  Existing {STAGE0_DB.name} found (use --overwrite to regenerate).")
        return load_json(STAGE0_DB)

    pairs = build_pair_skeleton(limit=limit)
    print(f"  Unique significant pairs from summary CSV: {len(pairs)}")
    save_json(STAGE0_PAIRS, {
        "generated_at": utc_now(),
        "source_of_truth": str(SUMMARY_CSV),
        "n_pairs": len(pairs),
        "pairs": pairs,
    })

    gene_idx = load_gene_symbol_index()
    local_edges = load_local_curated_edges()
    local_by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for e in local_edges:
        local_by_pair[(e["rtk"].lower(), e["nrtk"].lower())].append(e)

    annotations: list[dict] = []
    n_db_supported = 0
    for i, pair in enumerate(pairs, 1):
        rtk, nrtk = pair["rtk"], pair["nrtk"]
        citations: list[dict] = []
        citations.extend(local_by_pair.get((rtk.lower(), nrtk.lower()), []))

        if use_omnipath:
            r_humans = human_search_symbols(rtk, gene_idx)
            n_humans = human_search_symbols(nrtk, gene_idx)
            # try primary human symbols (skip zebrafish symbol itself if identical)
            for rh in r_humans[:2]:
                for nh in n_humans[:2]:
                    if rh.lower() == rtk.lower() and nh.lower() == nrtk.lower():
                        continue
                    hits = query_omnipath_optional(rh, nh)
                    citations.extend(hits)
                    if hits:
                        break
                if any(c.get("source") == "OmniPath" for c in citations):
                    break
            time.sleep(0.15)  # be polite

        best = _best_tier(citations)
        db_supported = best in {"A", "B", "C"}
        if db_supported:
            n_db_supported += 1

        annotations.append({
            "rtk": rtk,
            "nrtk": nrtk,
            "computational_profile": pair["computational_profile"],
            "db_citations": citations,
            "best_tier_db": best,
            "database_supported": db_supported,
            "needs_literature_mining": not db_supported,
            "human_search_symbols": {
                "rtk": human_search_symbols(rtk, gene_idx),
                "nrtk": human_search_symbols(nrtk, gene_idx),
            },
        })
        if i == 1 or i % 100 == 0 or i == len(pairs):
            print(f"  [{i}/{len(pairs)}] {rtk} -> {nrtk}  db_supported={db_supported}")

    payload = {
        "generated_at": utc_now(),
        "n_pairs": len(annotations),
        "n_database_supported": n_db_supported,
        "n_needs_literature_mining": len(annotations) - n_db_supported,
        "use_omnipath": use_omnipath,
        "pairs": annotations,
    }
    save_json(STAGE0_DB, payload)
    return payload


def _best_tier(citations: Iterable[dict]) -> str:
    order = {"A": 0, "B": 1, "C": 2, "D": 3, "E": 4}
    best = "E"
    for c in citations:
        t = str(c.get("evidence_tier") or "E").upper()
        if order.get(t, 4) < order.get(best, 4):
            best = t
    return best


# ---------------------------------------------------------------------------
# Stage 1 — PubMed / Europe PMC retrieval
# ---------------------------------------------------------------------------

def ncbi_params(extra: dict, email: str, api_key: str) -> dict:
    p = dict(extra)
    if email:
        p["email"] = email
    if api_key:
        p["api_key"] = api_key
    return p


def pubmed_esearch(term: str, retmax: int, email: str, api_key: str) -> list[str]:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    try:
        r = requests.get(
            url,
            params=ncbi_params(
                {"db": "pubmed", "term": term, "retmode": "json", "retmax": retmax},
                email, api_key,
            ),
            timeout=45,
        )
        if not r.ok:
            return []
        return r.json().get("esearchresult", {}).get("idlist", []) or []
    except Exception:
        return []


def pubmed_esummary(pmids: list[str], email: str, api_key: str) -> dict[str, dict]:
    if not pmids:
        return {}
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    try:
        r = requests.get(
            url,
            params=ncbi_params(
                {"db": "pubmed", "id": ",".join(pmids), "retmode": "json"},
                email, api_key,
            ),
            timeout=60,
        )
        if not r.ok:
            return {}
        data = r.json().get("result", {})
        out = {}
        for pid in pmids:
            rec = data.get(pid, {}) or {}
            pubdate = str(rec.get("pubdate") or "")
            year = ""
            m = re.search(r"(19|20)\d{2}", pubdate)
            if m:
                year = m.group(0)
            pubtypes = rec.get("pubtype") or []
            out[pid] = {
                "pmid": pid,
                "title": rec.get("title") or "",
                "journal": rec.get("fulljournalname") or rec.get("source") or "",
                "year": year,
                "pubtypes": pubtypes if isinstance(pubtypes, list) else [str(pubtypes)],
            }
        return out
    except Exception:
        return {}


def pubmed_efetch_abstracts(pmids: list[str], email: str, api_key: str) -> dict[str, str]:
    if not pmids:
        return {}
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    try:
        r = requests.get(
            url,
            params=ncbi_params(
                {"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"},
                email, api_key,
            ),
            timeout=90,
        )
        if not r.ok:
            return {}
        root = ET.fromstring(r.text)
        out: dict[str, str] = {}
        for art in root.findall(".//PubmedArticle"):
            pmid_el = art.find(".//PMID")
            if pmid_el is None or not pmid_el.text:
                continue
            abs_parts = [
                "".join(node.itertext()).strip()
                for node in art.findall(".//Abstract/AbstractText")
            ]
            out[pmid_el.text] = " ".join(p for p in abs_parts if p)
        return out
    except Exception:
        return {}


def build_causal_queries(rtk_syms: list[str], nrtk_syms: list[str]) -> list[str]:
    """Causal-template queries (not bare co-occurrence alone)."""
    queries: list[str] = []
    for r in rtk_syms[:3]:
        for n in nrtk_syms[:3]:
            queries.append(
                f'("{r}"[Title/Abstract]) AND ("{n}"[Title/Abstract]) AND {CAUSAL_QUERY_TERMS}'
            )
            queries.append(
                f'("{r}"[Title/Abstract]) AND ("{n}"[Title/Abstract]) AND '
                f'(zebrafish OR "Danio rerio") AND {CAUSAL_QUERY_TERMS}'
            )
            # MeSH-augmented
            queries.append(
                f'("{r}"[Title/Abstract]) AND ("{n}"[Title/Abstract]) AND '
                f'("Signal Transduction"[MeSH] OR "Phosphorylation"[MeSH] OR '
                f'"Protein-Tyrosine Kinases"[MeSH])'
            )
    # de-dupe preserve order
    seen: set[str] = set()
    uniq = []
    for q in queries:
        if q not in seen:
            seen.add(q)
            uniq.append(q)
    return uniq


def run_stage1(
    *,
    limit: int | None,
    overwrite: bool,
    resume: bool,
    email: str,
    api_key: str,
    retmax: int,
    mine_all: bool,
) -> dict:
    print("\n=== STAGE 1: smart PubMed retrieval ===")
    ensure_dirs()

    stage0 = load_json(STAGE0_DB)
    pairs = stage0["pairs"]
    if limit is not None:
        pairs = pairs[:limit]
    total = len(pairs)

    if overwrite:
        print("  --overwrite: restarting Stage 1 checkpoints")
        for p in (STAGE1_CANDIDATES, STAGE1_JSONL, STAGE1_PROGRESS):
            if p.exists():
                try:
                    p.unlink()
                except OSError as exc:
                    print(f"  [WARN] Could not remove {p.name}: {exc}")
        for leftover in STAGE1_DIR.glob("candidates_by_pair.json.tmp*"):
            try:
                leftover.unlink()
            except OSError:
                pass

    results_by_key = load_stage1_results_by_key() if not overwrite else {}

    # If we only have the large JSON (pre-JSONL run), seed JSONL once for safer resume
    if results_by_key and not STAGE1_JSONL.exists() and not overwrite:
        print(
            f"  Migrating {len(results_by_key)} saved pairs into {STAGE1_JSONL.name} "
            f"(OneDrive-safe checkpoint)..."
        )
        with STAGE1_JSONL.open("w", encoding="utf-8") as fh:
            for p in pairs:
                key = (p["rtk"], p["nrtk"])
                if key in results_by_key:
                    fh.write(json.dumps(results_by_key[key], ensure_ascii=False) + "\n")
            fh.flush()

    prior_status = "in_progress"
    if STAGE1_PROGRESS.is_file():
        try:
            prior_status = load_json(STAGE1_PROGRESS).get("status", "in_progress")
        except Exception:
            prior_status = "in_progress"
    elif STAGE1_CANDIDATES.is_file():
        try:
            prior_status = load_json(STAGE1_CANDIDATES).get("status", "complete")
        except Exception:
            prior_status = "in_progress"

    if results_by_key:
        if prior_status == "complete" and len(results_by_key) >= total and not resume and not overwrite:
            print(
                f"  Existing complete Stage 1 found ({len(results_by_key)} pairs). "
                f"Use --overwrite to regenerate, or --resume to refresh missing pairs."
            )
            if STAGE1_CANDIDATES.is_file():
                return load_json(STAGE1_CANDIDATES)
            write_stage1_aggregate(
                pairs, results_by_key,
                status="complete",
                n_with_citations=sum(1 for r in results_by_key.values() if r.get("candidates")),
            )
            return load_json(STAGE1_CANDIDATES)

        print(
            f"  Resuming Stage 1 from checkpoint: {len(results_by_key)}/{total} pairs already saved "
            f"(with_citations={sum(1 for r in results_by_key.values() if r.get('candidates'))})"
        )

    todo = [p for p in pairs if (p["rtk"], p["nrtk"]) not in results_by_key]
    already = total - len(todo)
    print(f"  Pairs to retrieve: {len(todo)}  (already done: {already}, total target: {total})")
    print(
        f"  Checkpointing: append {STAGE1_JSONL.name} every pair; "
        f"rewrite {STAGE1_CANDIDATES.name} every {STAGE1_FULL_JSON_EVERY} pairs + at end"
    )

    if not todo:
        n_cite = sum(1 for r in results_by_key.values() if r.get("candidates"))
        write_stage1_aggregate(
            pairs, results_by_key, status="complete", n_with_citations=n_cite
        )
        print("  Nothing left to do; marked Stage 1 complete.")
        return load_json(STAGE1_CANDIDATES)

    t0 = time.perf_counter()
    newly_done = 0
    n_with_citations = sum(
        1 for rec in results_by_key.values() if (rec.get("candidates") or [])
    )

    for pair in todo:
        pair_t0 = time.perf_counter()
        key = (pair["rtk"], pair["nrtk"])

        if not mine_all and not pair.get("needs_literature_mining", True):
            rec = {
                "rtk": pair["rtk"],
                "nrtk": pair["nrtk"],
                "skipped_reason": "database_supported",
                "queries": [],
                "candidates": [],
            }
        else:
            r_syms = pair.get("human_search_symbols", {}).get("rtk") or [pair["rtk"]]
            n_syms = pair.get("human_search_symbols", {}).get("nrtk") or [pair["nrtk"]]
            queries = build_causal_queries(r_syms, n_syms)

            pmid_set: list[str] = []
            seen: set[str] = set()
            used_queries: list[str] = []
            for q in queries:
                ids = pubmed_esearch(q, retmax=retmax, email=email, api_key=api_key)
                used_queries.append(q)
                for pid in ids:
                    if pid not in seen:
                        seen.add(pid)
                        pmid_set.append(pid)
                time.sleep(0.34 if not api_key else 0.12)
                if len(pmid_set) >= retmax * 2:
                    break

            pmid_set = pmid_set[: max(retmax * 2, retmax)]
            meta = pubmed_esummary(pmid_set, email=email, api_key=api_key)
            time.sleep(0.34 if not api_key else 0.12)
            abstracts = pubmed_efetch_abstracts(pmid_set, email=email, api_key=api_key)

            candidates = []
            for pid in pmid_set:
                m = meta.get(pid, {"pmid": pid, "title": "", "journal": "", "year": "", "pubtypes": []})
                candidates.append({
                    **m,
                    "abstract": abstracts.get(pid, ""),
                    "query_hit": True,
                })

            rec = {
                "rtk": pair["rtk"],
                "nrtk": pair["nrtk"],
                "skipped_reason": "",
                "queries": used_queries,
                "candidates": candidates,
            }

        results_by_key[key] = rec
        newly_done += 1
        if rec.get("candidates"):
            n_with_citations += 1
        done = already + newly_done
        pair_sec = time.perf_counter() - pair_t0
        elapsed = time.perf_counter() - t0
        avg_session = elapsed / newly_done if newly_done else 0.0
        eta_session = avg_session * (len(todo) - newly_done)

        # Live checkpoint: append one line (avoids rewriting multi-MB JSON on OneDrive)
        if not append_jsonl(STAGE1_JSONL, rec):
            print(
                "  [WARN] JSONL checkpoint failed; will retry aggregate JSON save",
                flush=True,
            )

        save_json_atomic(
            STAGE1_PROGRESS,
            {
                "generated_at": utc_now(),
                "status": "in_progress",
                "n_pairs": done,
                "n_target": total,
                "n_pairs_with_citations": n_with_citations,
                "last_pair": f"{pair['rtk']}->{pair['nrtk']}",
            },
            quiet=True,
        )

        # Periodic full JSON for Stage 2 compatibility / human inspection
        if newly_done % STAGE1_FULL_JSON_EVERY == 0:
            ok = write_stage1_aggregate(
                pairs,
                results_by_key,
                status="in_progress",
                n_with_citations=n_with_citations,
                last_pair=f"{pair['rtk']}->{pair['nrtk']}",
                quiet=True,
            )
            if not ok:
                print(
                    "  [WARN] Periodic aggregate JSON save failed (OneDrive lock?). "
                    "Progress is still in the JSONL checkpoint — safe to --resume.",
                    flush=True,
                )

        n_pmids = len(rec.get("candidates") or [])
        skip = rec.get("skipped_reason") or ""
        extra = f"PMIDs={n_pmids}" + (f" skipped={skip}" if skip else "")
        pct = 100.0 * done / total if total else 100.0
        print(
            f"  [{done}/{total}] ({pct:.1f}%) {pair['rtk']} -> {pair['nrtk']} | "
            f"this={format_duration(pair_sec)} | "
            f"avg={format_duration(avg_session)}/pair | "
            f"elapsed={format_duration(elapsed)} | "
            f"ETA={format_duration(eta_session)} | "
            f"left={len(todo) - newly_done} | "
            f"with_citations={n_with_citations}/{done} | {extra} | saved",
            flush=True,
        )

    n_with_citations = sum(1 for r in results_by_key.values() if r.get("candidates"))
    ok = write_stage1_aggregate(
        pairs,
        results_by_key,
        status="complete",
        n_with_citations=n_with_citations,
    )
    if not ok:
        # Last-resort: keep trying briefly so Stage 2 has a JSON file
        for attempt in range(5):
            time.sleep(1.0)
            if write_stage1_aggregate(
                pairs,
                results_by_key,
                status="complete",
                n_with_citations=n_with_citations,
                quiet=True,
            ):
                ok = True
                break
        if not ok:
            print(
                "  [WARN] Could not write final aggregate JSON due to file lock. "
                f"JSONL checkpoint is complete at {STAGE1_JSONL}. "
                "Re-run: python Literature_Analysis_for_RTK_NRTK_Causality.py --stage 1 --resume",
                flush=True,
            )

    total_elapsed = time.perf_counter() - t0
    print(
        f"  Stage 1 complete: {len(results_by_key)}/{total} pairs | "
        f"with_citations={n_with_citations}/{len(results_by_key)} | "
        f"session={format_duration(total_elapsed)} | "
        f"jsonl={STAGE1_JSONL.name} | json={STAGE1_CANDIDATES.name}"
    )
    if STAGE1_CANDIDATES.is_file():
        return load_json(STAGE1_CANDIDATES)
    return {
        "generated_at": utc_now(),
        "status": "complete" if ok else "in_progress",
        "n_pairs": len(results_by_key),
        "n_target": total,
        "n_pairs_with_citations": n_with_citations,
        "pairs": [
            results_by_key[(p["rtk"], p["nrtk"])]
            for p in pairs
            if (p["rtk"], p["nrtk"]) in results_by_key
        ],
    }


# ---------------------------------------------------------------------------
# Stage 2 — hard relevance filter (lexicon + lemmatization + embeddings)
# ---------------------------------------------------------------------------

_STAGE2_ENGINE: Stage2FilterEngine | None = None

_STAGE2_FLAG_KEYS = (
    "has_intervention",
    "has_readout",
    "has_relational",
    "mentions_zebrafish",
    "intervention_via",
    "readout_via",
    "relational_via",
    "intervention_embedding_sim",
    "readout_embedding_sim",
    "relational_embedding_sim",
    "lemma_backend",
    "embedding_backend",
    "embedding_threshold",
)


def init_stage2_engine(
    *,
    use_lemmatization: bool = True,
    use_embeddings: bool = True,
    embedding_threshold: float | None = None,
) -> Stage2FilterEngine:
    global _STAGE2_ENGINE
    _STAGE2_ENGINE = Stage2FilterEngine(
        use_lemmatization=use_lemmatization,
        use_embeddings=use_embeddings,
        embedding_threshold=embedding_threshold,
        resources_path=STAGE2_FILTER_RESOURCES,
    )
    return _STAGE2_ENGINE


def filter_candidate(cand: dict, rtk_syms: list[str], nrtk_syms: list[str]) -> dict:
    global _STAGE2_ENGINE
    if _STAGE2_ENGINE is None:
        _STAGE2_ENGINE = init_stage2_engine()
    return _STAGE2_ENGINE.filter_candidate(cand, rtk_syms, nrtk_syms)


def ensure_stage1_aggregate_json() -> dict:
    """Ensure candidates_by_pair.json exists for Stage 2 (rebuild from JSONL if needed)."""
    if STAGE1_CANDIDATES.is_file():
        try:
            data = load_json(STAGE1_CANDIDATES)
            if data.get("pairs"):
                return data
        except Exception:
            pass
    results = load_stage1_results_by_key()
    if not results:
        raise FileNotFoundError(
            f"Stage 1 outputs missing. Expected {STAGE1_CANDIDATES} or {STAGE1_JSONL}."
        )
    stage0 = load_json(STAGE0_DB)
    pairs = stage0["pairs"]
    n_cite = sum(1 for r in results.values() if r.get("candidates"))
    status = "complete"
    if STAGE1_PROGRESS.is_file():
        try:
            status = load_json(STAGE1_PROGRESS).get("status", "complete")
        except Exception:
            status = "complete"
    print(f"  Rebuilding {STAGE1_CANDIDATES.name} from JSONL ({len(results)} pairs)...")
    write_stage1_aggregate(pairs, results, status=status, n_with_citations=n_cite)
    return load_json(STAGE1_CANDIDATES)


def load_stage2_results_by_key() -> dict[tuple[str, str], dict]:
    """Prefer JSONL checkpoint; fall back to passed/rejected aggregates."""
    results: dict[tuple[str, str], dict] = {}
    if STAGE2_JSONL.is_file():
        for rec in load_jsonl_records(STAGE2_JSONL):
            if "rtk" in rec and "nrtk" in rec:
                results[(rec["rtk"], rec["nrtk"])] = rec
        return results

    passed_by: dict[tuple[str, str], dict] = {}
    rejected_by: dict[tuple[str, str], dict] = {}
    if STAGE2_PASSED.is_file():
        try:
            for p in load_json(STAGE2_PASSED).get("pairs") or []:
                passed_by[(p["rtk"], p["nrtk"])] = p
        except Exception:
            pass
    if STAGE2_REJECTED.is_file():
        try:
            for p in load_json(STAGE2_REJECTED).get("pairs") or []:
                rejected_by[(p["rtk"], p["nrtk"])] = p
        except Exception:
            pass
    keys = set(passed_by) | set(rejected_by)
    for key in keys:
        pp = passed_by.get(key) or {"rtk": key[0], "nrtk": key[1], "passed_papers": []}
        rp = rejected_by.get(key) or {"rtk": key[0], "nrtk": key[1], "rejected_papers": []}
        results[key] = {
            "rtk": key[0],
            "nrtk": key[1],
            "passed_papers": pp.get("passed_papers") or [],
            "rejected_papers": rp.get("rejected_papers") or [],
            "note": pp.get("note") or rp.get("note") or "",
            "n_passed": len(pp.get("passed_papers") or []),
            "n_rejected": len(rp.get("rejected_papers") or []),
        }
    return results


def write_stage2_aggregates(
    pairs_order: list[dict],
    results_by_key: dict[tuple[str, str], dict],
    *,
    filter_meta: dict,
    status: str,
    quiet: bool = False,
) -> bool:
    """Write passed.json / rejected.json from per-pair checkpoint dict."""
    passed_pairs: list[dict] = []
    rejected_pairs: list[dict] = []
    for p in pairs_order:
        key = (p["rtk"], p["nrtk"])
        rec = results_by_key.get(key)
        if rec is None:
            continue
        passed_rec: dict[str, Any] = {
            "rtk": rec["rtk"],
            "nrtk": rec["nrtk"],
            "passed_papers": rec.get("passed_papers") or [],
        }
        if rec.get("note"):
            passed_rec["note"] = rec["note"]
        passed_pairs.append(passed_rec)
        rejected_pairs.append({
            "rtk": rec["rtk"],
            "nrtk": rec["nrtk"],
            "rejected_papers": rec.get("rejected_papers") or [],
        })

    n_pass = sum(len(p.get("passed_papers") or []) for p in passed_pairs)
    n_rej = sum(len(p.get("rejected_papers") or []) for p in rejected_pairs)
    n_pairs_with_pass = sum(1 for p in passed_pairs if p.get("passed_papers"))
    payload_meta = {
        **filter_meta,
        "status": status,
        "n_pairs": len(passed_pairs),
        "n_papers_passed": n_pass,
        "n_papers_rejected": n_rej,
        "n_pairs_with_passed_paper": n_pairs_with_pass,
    }
    passed_payload = {
        "generated_at": utc_now(),
        "filter_meta": payload_meta,
        "status": status,
        "pairs": passed_pairs,
    }
    rejected_payload = {
        "generated_at": utc_now(),
        "filter_meta": payload_meta,
        "status": status,
        "pairs": rejected_pairs,
    }
    ok1 = save_json_atomic(STAGE2_PASSED, passed_payload, quiet=quiet)
    ok2 = save_json_atomic(STAGE2_REJECTED, rejected_payload, quiet=quiet)
    return bool(ok1 and ok2)


def run_stage2(
    *,
    overwrite: bool,
    resume: bool = False,
    use_lemmatization: bool = True,
    use_embeddings: bool = True,
    embedding_threshold: float | None = None,
) -> dict:
    print("\n=== STAGE 2: hard relevance filter ===")
    print("  Methods: expanded lexicon + lemmatization + embedding seed similarity")
    print(f"  Resources: {STAGE2_FILTER_RESOURCES.name}")
    ensure_dirs()

    if overwrite:
        print("  --overwrite: restarting Stage 2 checkpoints")
        for p in (STAGE2_PASSED, STAGE2_REJECTED, STAGE2_JSONL, STAGE2_PROGRESS):
            if p.exists():
                try:
                    p.unlink()
                except OSError as exc:
                    print(f"  [WARN] Could not remove {p.name}: {exc}")
        for leftover in STAGE2_DIR.glob("*.json.tmp*"):
            try:
                leftover.unlink()
            except OSError:
                pass

    engine = init_stage2_engine(
        use_lemmatization=use_lemmatization,
        use_embeddings=use_embeddings,
        embedding_threshold=embedding_threshold,
    )
    print(
        f"  Backends: lemma={engine.lemma_backend}  |  "
        f"embeddings={engine.embedding_backend}  |  "
        f"threshold={engine.embedding_threshold:.2f}"
    )

    stage0 = load_json(STAGE0_DB)
    stage1 = ensure_stage1_aggregate_json()
    s0_by_pair = {(p["rtk"], p["nrtk"]): p for p in stage0["pairs"]}
    pairs = stage1["pairs"]
    total = len(pairs)

    filter_meta = {
        "lemma_backend": engine.lemma_backend,
        "embedding_backend": engine.embedding_backend,
        "embedding_threshold": engine.embedding_threshold,
        "use_lemmatization": use_lemmatization,
        "use_embeddings": bool(engine.use_embeddings),
        "resources": STAGE2_FILTER_RESOURCES.name,
    }

    results_by_key = load_stage2_results_by_key() if not overwrite else {}

    # Migrate legacy aggregates into JSONL once for safer resume
    if results_by_key and not STAGE2_JSONL.exists() and not overwrite:
        print(
            f"  Migrating {len(results_by_key)} saved pairs into {STAGE2_JSONL.name} "
            f"(OneDrive-safe checkpoint)..."
        )
        with STAGE2_JSONL.open("w", encoding="utf-8") as fh:
            for p in pairs:
                key = (p["rtk"], p["nrtk"])
                if key in results_by_key:
                    fh.write(json.dumps(results_by_key[key], ensure_ascii=False) + "\n")
            fh.flush()

    prior_status = "in_progress"
    if STAGE2_PROGRESS.is_file():
        try:
            prior_status = load_json(STAGE2_PROGRESS).get("status", "in_progress")
        except Exception:
            prior_status = "in_progress"
    elif STAGE2_PASSED.is_file() and STAGE2_REJECTED.is_file() and not STAGE2_JSONL.is_file():
        prior_status = "complete"

    if results_by_key:
        if prior_status == "complete" and len(results_by_key) >= total and not resume and not overwrite:
            print(
                f"  Existing complete Stage 2 found ({len(results_by_key)} pairs). "
                f"Use --overwrite to regenerate, or --resume to refresh missing pairs."
            )
            if STAGE2_PASSED.is_file() and STAGE2_REJECTED.is_file():
                return {
                    "passed": load_json(STAGE2_PASSED),
                    "rejected": load_json(STAGE2_REJECTED),
                }
            write_stage2_aggregates(
                pairs, results_by_key, filter_meta=filter_meta, status="complete"
            )
            return {
                "passed": load_json(STAGE2_PASSED),
                "rejected": load_json(STAGE2_REJECTED),
            }

        n_pass_papers = sum(len(r.get("passed_papers") or []) for r in results_by_key.values())
        n_rej_papers = sum(len(r.get("rejected_papers") or []) for r in results_by_key.values())
        print(
            f"  Resuming Stage 2 from checkpoint: {len(results_by_key)}/{total} pairs already saved "
            f"(papers passed={n_pass_papers}, rejected={n_rej_papers})"
        )

    todo = [p for p in pairs if (p["rtk"], p["nrtk"]) not in results_by_key]
    already = total - len(todo)
    print(f"  Pairs to filter: {len(todo)}  (already done: {already}, total target: {total})")
    print(
        f"  Checkpointing: append {STAGE2_JSONL.name} every pair; "
        f"rewrite aggregates every {STAGE2_FULL_JSON_EVERY} pairs + at end"
    )

    n_papers_passed = sum(len(r.get("passed_papers") or []) for r in results_by_key.values())
    n_papers_rejected = sum(len(r.get("rejected_papers") or []) for r in results_by_key.values())
    n_pairs_with_pass = sum(1 for r in results_by_key.values() if r.get("passed_papers"))
    n_via_emb_int = 0
    n_via_emb_read = 0

    if not todo:
        write_stage2_aggregates(
            pairs, results_by_key, filter_meta=filter_meta, status="complete"
        )
        save_json_atomic(
            STAGE2_PROGRESS,
            {
                "generated_at": utc_now(),
                "status": "complete",
                "n_pairs": already,
                "n_target": total,
                "n_papers_passed": n_papers_passed,
                "n_papers_rejected": n_papers_rejected,
                "n_pairs_with_passed_paper": n_pairs_with_pass,
            },
            quiet=True,
        )
        print("  Nothing left to do; marked Stage 2 complete.")
        return {
            "passed": load_json(STAGE2_PASSED),
            "rejected": load_json(STAGE2_REJECTED),
        }

    t0 = time.perf_counter()
    newly_done = 0

    for rec in todo:
        pair_t0 = time.perf_counter()
        key = (rec["rtk"], rec["nrtk"])
        s0 = s0_by_pair.get(key, {})
        r_syms = (s0.get("human_search_symbols") or {}).get("rtk") or [rec["rtk"]]
        n_syms = (s0.get("human_search_symbols") or {}).get("nrtk") or [rec["nrtk"]]

        if rec.get("skipped_reason") == "database_supported":
            out = {
                "rtk": rec["rtk"],
                "nrtk": rec["nrtk"],
                "passed_papers": [],
                "rejected_papers": [],
                "note": "skipped_db_supported",
                "n_passed": 0,
                "n_rejected": 0,
                "n_candidates": 0,
                "generated_at": utc_now(),
            }
        else:
            passed_papers: list[dict] = []
            rejected_papers: list[dict] = []
            for cand in rec.get("candidates") or []:
                verdict = filter_candidate(cand, r_syms, n_syms)
                item = {
                    **cand,
                    "filter_reason": verdict["filter_reason"],
                    **{k: verdict.get(k) for k in _STAGE2_FLAG_KEYS},
                }
                if verdict["passed"]:
                    passed_papers.append(item)
                    via_i = str(verdict.get("intervention_via") or "")
                    via_r = str(verdict.get("readout_via") or "")
                    if "embedding" in via_i and "lexicon" not in via_i:
                        n_via_emb_int += 1
                    if "embedding" in via_r and "lexicon" not in via_r:
                        n_via_emb_read += 1
                else:
                    rejected_papers.append(item)
            out = {
                "rtk": rec["rtk"],
                "nrtk": rec["nrtk"],
                "passed_papers": passed_papers,
                "rejected_papers": rejected_papers,
                "note": "",
                "n_passed": len(passed_papers),
                "n_rejected": len(rejected_papers),
                "n_candidates": len(rec.get("candidates") or []),
                "generated_at": utc_now(),
            }

        results_by_key[key] = out
        newly_done += 1
        n_papers_passed += out["n_passed"]
        n_papers_rejected += out["n_rejected"]
        if out["n_passed"]:
            n_pairs_with_pass += 1
        done = already + newly_done
        pair_sec = time.perf_counter() - pair_t0
        elapsed = time.perf_counter() - t0
        avg_session = elapsed / newly_done
        eta_session = avg_session * (len(todo) - newly_done)

        if not append_jsonl(STAGE2_JSONL, out):
            print(
                "  [WARN] JSONL checkpoint failed; will retry aggregate JSON save",
                flush=True,
            )

        save_json_atomic(
            STAGE2_PROGRESS,
            {
                "generated_at": utc_now(),
                "status": "in_progress",
                "n_pairs": done,
                "n_target": total,
                "n_papers_passed": n_papers_passed,
                "n_papers_rejected": n_papers_rejected,
                "n_pairs_with_passed_paper": n_pairs_with_pass,
                "last_pair": f"{rec['rtk']}->{rec['nrtk']}",
            },
            quiet=True,
        )

        if newly_done % STAGE2_FULL_JSON_EVERY == 0:
            ok = write_stage2_aggregates(
                pairs,
                results_by_key,
                filter_meta=filter_meta,
                status="in_progress",
                quiet=True,
            )
            if not ok:
                print(
                    "  [WARN] Periodic aggregate JSON save failed (OneDrive lock?). "
                    "Progress is still in the JSONL checkpoint — safe to --resume.",
                    flush=True,
                )

        pct = 100.0 * done / total if total else 100.0
        note = out.get("note") or ""
        extra_note = f" skipped={note}" if note else ""
        print(
            f"  [{done}/{total}] ({pct:.1f}%) {rec['rtk']} -> {rec['nrtk']} | "
            f"this={format_duration(pair_sec)} | "
            f"avg={format_duration(avg_session)}/pair | "
            f"elapsed={format_duration(elapsed)} | "
            f"ETA={format_duration(eta_session)} | "
            f"left={len(todo) - newly_done} | "
            f"cand={out.get('n_candidates', 0)} | "
            f"pass={out['n_passed']} | fail={out['n_rejected']} | "
            f"cum_pass={n_papers_passed} | cum_fail={n_papers_rejected} | "
            f"pairs_w_pass={n_pairs_with_pass}/{done}"
            f"{extra_note} | saved",
            flush=True,
        )

    ok = write_stage2_aggregates(
        pairs, results_by_key, filter_meta=filter_meta, status="complete"
    )
    save_json_atomic(
        STAGE2_PROGRESS,
        {
            "generated_at": utc_now(),
            "status": "complete" if ok else "in_progress",
            "n_pairs": already + newly_done,
            "n_target": total,
            "n_papers_passed": n_papers_passed,
            "n_papers_rejected": n_papers_rejected,
            "n_pairs_with_passed_paper": n_pairs_with_pass,
        },
    )

    n_pass_rel = sum(
        1
        for r in results_by_key.values()
        for paper in (r.get("passed_papers") or [])
        if paper.get("has_relational")
    )
    n_pass_zf = sum(
        1
        for r in results_by_key.values()
        for paper in (r.get("passed_papers") or [])
        if paper.get("mentions_zebrafish")
    )
    print(
        f"  Stage 2 complete: {already + newly_done}/{total} pairs | "
        f"session={format_duration(time.perf_counter() - t0)}"
    )
    print(f"  Papers passed: {n_papers_passed}  |  rejected: {n_papers_rejected}")
    print(
        f"  Pairs with ≥1 passed paper: {n_pairs_with_pass}  |  "
        f"of passed papers: has_relational={n_pass_rel}  |  mentions_zebrafish={n_pass_zf}"
    )
    print(
        f"  Passed via embedding-only (no lexicon hit): "
        f"intervention={n_via_emb_int}  |  readout={n_via_emb_read}"
    )
    print(f"  Checkpoints: jsonl={STAGE2_JSONL.name} | json={STAGE2_PASSED.name},{STAGE2_REJECTED.name}")
    if not ok:
        print(
            "  [WARN] Final aggregate write failed. JSONL checkpoint is complete — "
            "re-run with --resume to rebuild passed/rejected JSON.",
            flush=True,
        )
    return {
        "passed": load_json(STAGE2_PASSED) if STAGE2_PASSED.is_file() else {"pairs": []},
        "rejected": load_json(STAGE2_REJECTED) if STAGE2_REJECTED.is_file() else {"pairs": []},
    }


# ---------------------------------------------------------------------------
# Stage 3 — extraction + grading
# ---------------------------------------------------------------------------

def rule_based_extract(rtk: str, nrtk: str, paper: dict, r_syms: list[str], n_syms: list[str]) -> dict:
    text = f"{paper.get('title','')} {paper.get('abstract','')}".strip()
    low = text.lower()

    # pick a short supporting quote: first sentence with both gene mentions if possible
    sentences = re.split(r"(?<=[.!?])\s+", text)
    quote = ""
    for sent in sentences:
        sl = sent.lower()
        if any(s.lower() in sl for s in r_syms) and any(s.lower() in sl for s in n_syms):
            quote = sent.strip()
            break
    if not quote and sentences:
        quote = sentences[0].strip()[:400]

    has_int = _contains_any(text, INTERVENTION_TERMS)
    has_read = _contains_any(text, READOUT_TERMS)
    has_rel = _contains_any(text, RELATIONAL_TERMS)
    has_direct_mod = any(k in low for k in ("phosphorylat", "co-ip", "binds", "binding", "complex"))

    if has_int and has_read and has_rel:
        tier = "A"
        supports = "yes"
    elif has_direct_mod and has_rel:
        tier = "B"
        supports = "yes"
    elif has_rel and (has_int or has_read):
        tier = "C"
        supports = "yes"
    else:
        tier = "D"
        supports = "unclear"

    if not quote:
        supports = "no"
        tier = "E"

    direction = "unclear"
    if any(w in low for w in ("inhibit", "suppress", "decrease", "reduce")):
        direction = "inhibitory"
    if any(w in low for w in ("activat", "induc", "stimulat", "increas", "phosphorylat")):
        # activating takes precedence if both appear; leave unclear if conflicting strongly
        if direction == "inhibitory" and ("activat" in low or "induc" in low):
            direction = "unclear"
        else:
            direction = "activating"

    species = "unclear"
    if "danio" in low or "zebrafish" in low:
        species = "Danio rerio"
    elif "mouse" in low or "murine" in low or "mus musculus" in low:
        species = "Mus musculus"
    elif "human" in low or "homo sapiens" in low or "hek293" in low or "hela" in low:
        species = "Homo sapiens"

    context_resolution = "none"
    context_terms: list[str] = []
    tissue_hints = (
        "eye", "retina", "neural", "brain", "heart", "muscle", "liver", "kidney",
        "pronephros", "epidermis", "fin", "blood", "hematopoietic", "glia", "glial",
    )
    for th in tissue_hints:
        if re.search(rf"\b{th}\b", low):
            context_terms.append(th)
            context_resolution = "tissue"
    stage_match = re.search(r"\b(\d+)\s*hpf\b", low)
    if stage_match:
        context_terms.append(f"{stage_match.group(1)} hpf")
        context_resolution = "stage" if context_resolution == "none" else "stage"

    support_rationale = build_rule_based_rationale(
        rtk=rtk,
        nrtk=nrtk,
        supports=supports,
        tier=tier if supports != "no" else "E",
        has_int=has_int,
        has_read=has_read,
        has_rel=has_rel,
        has_direct_mod=has_direct_mod,
        quote=quote[:200],
    )

    return {
        "rtk": rtk,
        "nrtk": nrtk,
        "source": "PubMed",
        "pmid": paper.get("pmid", ""),
        "db_id": "",
        "doi": "",
        "supports_edge": supports,
        "evidence_tier": tier if supports != "no" else "E",
        "species": species,
        "context_resolution": context_resolution,
        "context_terms": context_terms,
        "assay_type": "inferred_from_abstract",
        "direction": direction,
        "verbatim_quote": quote[:500],
        "support_rationale": support_rationale,
        "survey_excluded": False,
        "survey_exclude_reason": "none",
        "confidence": "low" if supports != "yes" else "medium",
        "title": paper.get("title", ""),
        "journal": paper.get("journal", ""),
        "year": paper.get("year", ""),
        "extraction_method": "rule_based",
    }


def build_rule_based_rationale(
    *,
    rtk: str,
    nrtk: str,
    supports: str,
    tier: str,
    has_int: bool,
    has_read: bool,
    has_rel: bool,
    has_direct_mod: bool,
    quote: str,
) -> str:
    """Deterministic 1–2 sentence rationale for rule-based extraction."""
    flags = []
    if has_int:
        flags.append("intervention language")
    if has_read:
        flags.append("readout language")
    if has_rel:
        flags.append("relational/pathway language")
    if has_direct_mod:
        flags.append("direct biochemical cues (e.g. phosphorylation/binding)")
    flag_txt = ", ".join(flags) if flags else "no clear causal-language flags"
    q = f' Quote: "{quote}"' if quote else ""
    if supports == "yes":
        return (
            f"Classified as supporting {rtk}→{nrtk} at tier {tier} because the abstract "
            f"contains {flag_txt}.{q}"
        )
    if supports == "unclear":
        return (
            f"Evidence for {rtk}→{nrtk} is unclear (tier {tier}); detected {flag_txt}, "
            f"but not enough for a firm causal call.{q}"
        )
    return (
        f"Does not support {rtk}→{nrtk} (tier {tier}): insufficient specific causal "
        f"evidence in the abstract ({flag_txt}).{q}"
    )


def llm_extract_optional(
    rtk: str, nrtk: str, paper: dict, model: str
) -> dict | None:
    """Optional OpenAI extraction; returns None if unavailable/fails."""
    api_key = get_openai_api_key()
    if not api_key:
        return None
    try:
        from openai import OpenAI
    except ImportError:
        return None

    client = OpenAI(api_key=api_key)
    prompt = f"""
You extract experimental evidence that RTK '{rtk}' causally affects NRTK '{nrtk}'.
Return ONLY valid JSON with keys:
supports_edge (yes|no|unclear), evidence_tier (A|B|C|D|E), species, assay_type,
direction (activating|inhibitory|unclear), context_resolution (organism|tissue|stage|cell_line|none),
context_terms (array of strings), verbatim_quote (one sentence from the text; empty if none),
support_rationale (1-2 sentences explaining WHY supports_edge is yes/no/unclear for this specific
RTK→NRTK pair; mention the assay/logic; do not merely repeat the quote),
survey_excluded (true|false),
survey_exclude_reason (none | cancer_expression_or_phosphoproteomics | cancer_small_molecule_intervention),
confidence (high|medium|low).

Evidence-tier rules:
- Tier A = perturb RTK -> measured change in NRTK.
- Tier B = direct biochemical modification/binding.
- Tier C = same pathway/cascade without direct R->N test.
- Tier D = associative/co-mention only.
- Tier E = none.
- If no supporting quote, supports_edge must be "no" and evidence_tier "E".
- support_rationale is required even when supports_edge is "no".

Survey exclusion policy (semantic judgment; NOT keyword matching):
Set survey_excluded=true AND supports_edge="no" AND evidence_tier="E" when the paper is
primarily one of the following (focus on CANCER contexts):
1) Gene/protein expression analysis or phosphoproteomic/proteomic profiling in cancer
   samples — including primary tumor/cancer patient samples OR cancer/tumor cell lines.
   Example style: "Quantitative Tyrosine Phosphoproteomic Analysis of Resistance to
   Radiotherapy in Nasopharyngeal Carcinoma Cells".
2) Small-molecule / pharmacologic / TKI / drug-compound intervention studies IN A CANCER
   or oncology context (cancer, tumor, carcinoma, leukemia, lymphoma, cancer cell lines,
   patient-derived cancer models, etc.).
   Example style: "Crizotinib acts as ABL1 inhibitor ... active against ... Ph+ leukemia".

Do NOT exclude solely because a small molecule, inhibitor, or drug was used, if the study
is NOT cancer/oncology-focused (e.g. developmental biology, zebrafish, basic signaling,
non-cancer physiology). For those, survey_excluded=false and survey_exclude_reason="none".
If survey_excluded=true, explain the exclusion briefly in support_rationale.

Title: {paper.get('title','')}
Abstract: {paper.get('abstract','')}
""".strip()
    try:
        resp = client.responses.create(model=model, input=prompt)
        text = getattr(resp, "output_text", None) or ""
        if not text and getattr(resp, "output", None):
            # fallback shape
            text = str(resp.output)
        m = re.search(r"\{.*\}", text, flags=re.S)
        if not m:
            return None
        data = json.loads(m.group(0))
        if not data.get("verbatim_quote"):
            data["supports_edge"] = "no"
            data["evidence_tier"] = "E"

        excluded_raw = data.get("survey_excluded", False)
        if isinstance(excluded_raw, str):
            survey_excluded = excluded_raw.strip().lower() in {"true", "yes", "1"}
        else:
            survey_excluded = bool(excluded_raw)
        exclude_reason = str(data.get("survey_exclude_reason") or "none").strip().lower()
        if exclude_reason in {"", "null", "none", "na", "n/a"}:
            exclude_reason = "none"
        if survey_excluded:
            data["supports_edge"] = "no"
            data["evidence_tier"] = "E"
            if exclude_reason == "none":
                exclude_reason = "cancer_related_exclusion"

        rationale = str(data.get("support_rationale") or "").strip()
        if not rationale:
            rationale = (
                f"Model labeled supports_edge={data.get('supports_edge', 'unclear')} "
                f"at tier {data.get('evidence_tier', 'E')} for {rtk}→{nrtk}, "
                f"but did not return an explicit rationale."
            )
        return {
            "rtk": rtk,
            "nrtk": nrtk,
            "source": "PubMed",
            "pmid": paper.get("pmid", ""),
            "db_id": "",
            "doi": "",
            "supports_edge": data.get("supports_edge", "unclear"),
            "evidence_tier": str(data.get("evidence_tier", "E")).upper(),
            "species": data.get("species", "unclear"),
            "context_resolution": data.get("context_resolution", "none"),
            "context_terms": data.get("context_terms") or [],
            "assay_type": data.get("assay_type", ""),
            "direction": data.get("direction", "unclear"),
            "verbatim_quote": data.get("verbatim_quote") or "",
            "support_rationale": rationale[:800],
            "survey_excluded": survey_excluded,
            "survey_exclude_reason": exclude_reason if survey_excluded else "none",
            "confidence": data.get("confidence", "medium"),
            "title": paper.get("title", ""),
            "journal": paper.get("journal", ""),
            "year": paper.get("year", ""),
            "extraction_method": f"llm:{model}",
        }
    except Exception as exc:
        print(f"  [WARN] LLM extract failed PMID={paper.get('pmid')}: {exc}")
        return None


def llm_support_rationale_optional(
    rtk: str,
    nrtk: str,
    paper: dict,
    extraction: dict,
    *,
    model: str,
) -> str | None:
    """Ask the LLM only for a support_rationale given an existing Stage 3 extraction."""
    api_key = get_openai_api_key()
    if not api_key:
        return None
    try:
        from openai import OpenAI
    except ImportError:
        return None

    client = OpenAI(api_key=api_key)
    prompt = f"""
You previously classified whether RTK '{rtk}' causally affects NRTK '{nrtk}' from a paper abstract.

Existing classification:
- supports_edge: {extraction.get('supports_edge')}
- evidence_tier: {extraction.get('evidence_tier')}
- direction: {extraction.get('direction')}
- assay_type: {extraction.get('assay_type')}
- species: {extraction.get('species')}
- verbatim_quote: {extraction.get('verbatim_quote')}

Write support_rationale: 1-2 sentences explaining WHY this abstract does or does not support a
causal {rtk}→{nrtk} relationship. Be specific to these genes and the experimental logic.
Do not merely repeat the quote. If supports_edge is no, explain the mismatch or gap.

Return ONLY valid JSON: {{"support_rationale": "..."}}

Title: {paper.get('title') or extraction.get('title') or ''}
Abstract: {paper.get('abstract') or ''}
""".strip()
    try:
        resp = client.responses.create(model=model, input=prompt)
        text = getattr(resp, "output_text", None) or ""
        if not text and getattr(resp, "output", None):
            text = str(resp.output)
        m = re.search(r"\{.*\}", text, flags=re.S)
        if not m:
            return None
        data = json.loads(m.group(0))
        rationale = str(data.get("support_rationale") or "").strip()
        return rationale[:800] if rationale else None
    except Exception as exc:
        print(f"  [WARN] LLM rationale failed PMID={paper.get('pmid') or extraction.get('pmid')}: {exc}")
        return None


def stage2_papers_by_pmid() -> dict[str, dict]:
    """Map PMID -> Stage 2 passed paper (for abstract lookup during rationale backfill)."""
    stage2 = load_json(STAGE2_PASSED)
    by_pmid: dict[str, dict] = {}
    for pair in stage2.get("pairs") or []:
        for paper in pair.get("passed_papers") or []:
            pmid = str(paper.get("pmid") or "").strip()
            if pmid and pmid not in by_pmid:
                by_pmid[pmid] = paper
    return by_pmid


def write_stage3_jsonl(rows: list[dict]) -> bool:
    """Rewrite Stage 3 JSONL from an in-memory list (used by rationale backfill)."""
    ensure_dirs()
    tmp = STAGE3_EXTRACTIONS.with_name(
        f"{STAGE3_EXTRACTIONS.name}.tmp.{os.getpid()}.{int(time.time() * 1000)}"
    )
    try:
        with tmp.open("w", encoding="utf-8") as fh:
            for row in rows:
                fh.write(json.dumps(row, ensure_ascii=False) + "\n")
            fh.flush()
    except OSError as exc:
        print(f"  [WARN] Could not write temp Stage 3 JSONL: {exc}", flush=True)
        return False
    try:
        os.replace(str(tmp), str(STAGE3_EXTRACTIONS))
        return True
    except OSError:
        try:
            STAGE3_EXTRACTIONS.write_text(tmp.read_text(encoding="utf-8"), encoding="utf-8")
            tmp.unlink(missing_ok=True)  # type: ignore[arg-type]
            return True
        except OSError as exc:
            print(f"  [WARN] Stage 3 JSONL replace failed: {exc}", flush=True)
            return False


def run_stage3_backfill_rationale(
    *,
    yes_only: bool = True,
    overwrite_existing: bool = False,
    model: str = "gpt-4o-mini",
) -> Path:
    """
    Add support_rationale to existing Stage 3 extractions without re-grading tiers.

    Default: only papers with supports_edge == yes (cheaper).
    Use yes_only=False to fill every extraction missing a rationale.
    """
    print("\n=== STAGE 3: backfill support_rationale ===")
    ensure_dirs()
    if not STAGE3_EXTRACTIONS.is_file():
        raise FileNotFoundError(
            f"Missing {STAGE3_EXTRACTIONS}. Run Stage 3 first, or use a full --stage 3 --overwrite."
        )

    api_key = get_openai_api_key()
    use_llm = bool(api_key)
    if use_llm:
        print(f"  OpenAI: using OPENAI_API_KEY from .env (model={model})")
    else:
        print(
            f"  [WARN] OPENAI_API_KEY not found ({ENV_FILE}). "
            f"Will use rule-based rationale templates only."
        )

    rows = load_stage3_jsonl()
    papers_by_pmid = stage2_papers_by_pmid()
    print(f"  Loaded {len(rows)} pairs; {len(papers_by_pmid)} unique Stage 2 PMIDs")

    # Collect work items: (row_idx, ext_idx)
    todo: list[tuple[int, int]] = []
    n_yes = n_missing = 0
    for i, row in enumerate(rows):
        for j, ext in enumerate(row.get("extractions") or []):
            if ext.get("supports_edge") == "yes":
                n_yes += 1
            has = bool(str(ext.get("support_rationale") or "").strip())
            if has and not overwrite_existing:
                continue
            if yes_only and ext.get("supports_edge") != "yes":
                continue
            if not has:
                n_missing += 1
            todo.append((i, j))

    scope = "supports_edge=yes only" if yes_only else "all extractions missing rationale"
    print(
        f"  Scope: {scope} | overwrite_existing={overwrite_existing} | "
        f"yes_papers={n_yes} | todo={len(todo)} (missing_before~={n_missing})"
    )
    if not todo:
        print("  Nothing to backfill.")
        return STAGE3_EXTRACTIONS

    t0 = time.perf_counter()
    newly_done = 0
    n_llm = 0
    n_rule = 0
    n_fail = 0

    for i, j in todo:
        pair_t0 = time.perf_counter()
        row = rows[i]
        ext = row["extractions"][j]
        rtk, nrtk = row["rtk"], row["nrtk"]
        pmid = str(ext.get("pmid") or "").strip()
        paper = papers_by_pmid.get(pmid) or {
            "pmid": pmid,
            "title": ext.get("title") or "",
            "abstract": "",
        }

        rationale = None
        if use_llm:
            rationale = llm_support_rationale_optional(
                rtk, nrtk, paper, ext, model=model
            )
            if rationale:
                n_llm += 1
                ext["support_rationale"] = rationale
                ext["rationale_method"] = f"llm:{model}"
            else:
                n_fail += 1
        if not str(ext.get("support_rationale") or "").strip():
            # Fallback template from existing fields
            supports = str(ext.get("supports_edge") or "unclear")
            tier = str(ext.get("evidence_tier") or "E")
            quote = str(ext.get("verbatim_quote") or "")[:200]
            ext["support_rationale"] = build_rule_based_rationale(
                rtk=rtk,
                nrtk=nrtk,
                supports=supports,
                tier=tier,
                has_int=True,
                has_read=True,
                has_rel=supports == "yes",
                has_direct_mod=tier == "B",
                quote=quote,
            )
            ext["rationale_method"] = "rule_based_fallback"
            n_rule += 1

        newly_done += 1
        pair_sec = time.perf_counter() - pair_t0
        elapsed = time.perf_counter() - t0
        avg = elapsed / newly_done
        eta = avg * (len(todo) - newly_done)

        # Checkpoint every 25 items + at end
        if newly_done % 25 == 0 or newly_done == len(todo):
            write_stage3_jsonl(rows)
            save_json_atomic(
                STAGE3_PROGRESS,
                {
                    "generated_at": utc_now(),
                    "status": "backfill_rationale_in_progress" if newly_done < len(todo) else "complete",
                    "backfill": "support_rationale",
                    "backfill_yes_only": yes_only,
                    "n_pairs": len(rows),
                    "n_target": len(rows),
                    "n_rationale_done": newly_done,
                    "n_rationale_todo": len(todo),
                    "n_llm": n_llm,
                    "n_rule_fallback": n_rule,
                    "last_pair": f"{rtk}->{nrtk}",
                    "last_pmid": pmid,
                },
                quiet=True,
            )

        pct = 100.0 * newly_done / len(todo) if todo else 100.0
        print(
            f"  [{newly_done}/{len(todo)}] ({pct:.1f}%) {rtk} -> {nrtk} | "
            f"PMID={pmid or 'NA'} | supports={ext.get('supports_edge')} | "
            f"tier={ext.get('evidence_tier')} | "
            f"this={format_duration(pair_sec)} | "
            f"avg={format_duration(avg)}/item | "
            f"elapsed={format_duration(elapsed)} | "
            f"ETA={format_duration(eta)} | "
            f"llm={n_llm} fallback={n_rule} | saved",
            flush=True,
        )
        # gentle pacing for API
        if use_llm:
            time.sleep(0.05)

    write_stage3_jsonl(rows)
    save_json_atomic(
        STAGE3_PROGRESS,
        {
            "generated_at": utc_now(),
            "status": "complete",
            "backfill": "support_rationale",
            "backfill_yes_only": yes_only,
            "n_pairs": len(rows),
            "n_target": len(rows),
            "n_rationale_done": newly_done,
            "n_rationale_todo": len(todo),
            "n_llm": n_llm,
            "n_rule_fallback": n_rule,
            "n_llm_fail": n_fail,
        },
    )
    print(
        f"  Rationale backfill complete: {newly_done}/{len(todo)} | "
        f"llm={n_llm} | fallback={n_rule} | "
        f"session={format_duration(time.perf_counter() - t0)}"
    )
    return STAGE3_EXTRACTIONS


def run_stage3(*, overwrite: bool, resume: bool, use_llm: bool, model: str) -> Path:
    print("\n=== STAGE 3: extract + grade ===")
    ensure_dirs()

    api_key = get_openai_api_key()
    if use_llm and api_key:
        print(f"  OpenAI: using OPENAI_API_KEY from .env (model={model})")
    elif use_llm and not api_key:
        print(
            f"  [WARN] --use-llm requested but OPENAI_API_KEY not found. "
            f"Expected in: {ENV_FILE}. Falling back to rule-based extraction."
        )
        use_llm = False
    else:
        print("  OpenAI: disabled; using rule-based extraction")

    stage0 = load_json(STAGE0_DB)
    stage2 = load_json(STAGE2_PASSED)
    s0_by_pair = {(p["rtk"], p["nrtk"]): p for p in stage0["pairs"]}
    target_pairs = stage2["pairs"]
    total = len(target_pairs)

    done_keys: set[tuple[str, str]] = set()
    if overwrite:
        if STAGE3_EXTRACTIONS.exists():
            print("  --overwrite: restarting Stage 3")
            STAGE3_EXTRACTIONS.unlink()
        if STAGE3_PROGRESS.exists():
            STAGE3_PROGRESS.unlink()
    else:
        for row in load_stage3_jsonl():
            done_keys.add((row["rtk"], row["nrtk"]))
        if done_keys and (resume or STAGE3_PROGRESS.exists() or not stage_is_complete("3")):
            print(f"  Resuming Stage 3: {len(done_keys)}/{total} pairs already saved")
        elif done_keys and stage_is_complete("3") and not resume:
            print(
                f"  Existing complete {STAGE3_EXTRACTIONS.name} found "
                f"(use --overwrite to regenerate, or --resume to continue/refresh)."
            )
            return STAGE3_EXTRACTIONS

    todo = [p for p in target_pairs if (p["rtk"], p["nrtk"]) not in done_keys]
    already = total - len(todo)
    print(f"  Pairs to extract: {len(todo)}  (already done: {already}, total: {total})")

    if not todo:
        save_json_atomic(
            STAGE3_PROGRESS,
            {
                "generated_at": utc_now(),
                "status": "complete",
                "n_pairs": already,
                "n_target": total,
            },
            quiet=True,
        )
        print("  Nothing left to do; marked Stage 3 complete.")
        return STAGE3_EXTRACTIONS

    t0 = time.perf_counter()
    newly_done = 0
    mode = "a" if STAGE3_EXTRACTIONS.exists() and done_keys else "w"
    with STAGE3_EXTRACTIONS.open(mode, encoding="utf-8") as fh:
        for rec in todo:
            pair_t0 = time.perf_counter()
            s0 = s0_by_pair.get((rec["rtk"], rec["nrtk"]), {})
            r_syms = (s0.get("human_search_symbols") or {}).get("rtk") or [rec["rtk"]]
            n_syms = (s0.get("human_search_symbols") or {}).get("nrtk") or [rec["nrtk"]]
            extractions = []
            for paper in rec.get("passed_papers") or []:
                item = None
                if use_llm:
                    item = llm_extract_optional(rec["rtk"], rec["nrtk"], paper, model=model)
                if item is None:
                    item = rule_based_extract(rec["rtk"], rec["nrtk"], paper, r_syms, n_syms)
                extractions.append(item)
            row = {
                "rtk": rec["rtk"],
                "nrtk": rec["nrtk"],
                "extractions": extractions,
                "generated_at": utc_now(),
            }
            fh.write(json.dumps(row, ensure_ascii=False) + "\n")
            fh.flush()
            newly_done += 1
            done = already + newly_done
            pair_sec = time.perf_counter() - pair_t0
            elapsed = time.perf_counter() - t0
            avg_session = elapsed / newly_done
            eta_session = avg_session * (len(todo) - newly_done)

            save_json_atomic(
                STAGE3_PROGRESS,
                {
                    "generated_at": utc_now(),
                    "status": "in_progress",
                    "n_pairs": done,
                    "n_target": total,
                    "last_pair": f"{rec['rtk']}->{rec['nrtk']}",
                },
                quiet=True,
            )
            pct = 100.0 * done / total if total else 100.0
            print(
                f"  [{done}/{total}] ({pct:.1f}%) {rec['rtk']} -> {rec['nrtk']} | "
                f"this={format_duration(pair_sec)} | "
                f"avg={format_duration(avg_session)}/pair | "
                f"elapsed={format_duration(elapsed)} | "
                f"ETA={format_duration(eta_session)} | "
                f"left={len(todo) - newly_done} | "
                f"papers={len(extractions)} | saved",
                flush=True,
            )

    save_json_atomic(
        STAGE3_PROGRESS,
        {
            "generated_at": utc_now(),
            "status": "complete",
            "n_pairs": already + newly_done,
            "n_target": total,
        },
    )
    print(
        f"  Stage 3 complete: {already + newly_done}/{total} pairs | "
        f"session={format_duration(time.perf_counter() - t0)}"
    )
    return STAGE3_EXTRACTIONS


def load_stage3_jsonl() -> list[dict]:
    if not STAGE3_EXTRACTIONS.is_file():
        return []
    rows = []
    with STAGE3_EXTRACTIONS.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


# ---------------------------------------------------------------------------
# Final merge (§11 schema)
# ---------------------------------------------------------------------------

def evidence_level_from_tier(tier: str) -> str:
    t = (tier or "E").upper()
    if t in {"A", "B"}:
        return "Confirmed"
    if t == "C":
        return "Supported"
    if t == "D":
        return "Mentioned only"
    return "Novel"


def novelty_from_tier(tier: str) -> str:
    return "not_novel" if (tier or "E").upper() in {"A", "B", "C"} else "novel"


def build_verified_contexts(citations: list[dict]) -> tuple[list[dict], list[dict]]:
    tissues: dict[str, set[str]] = defaultdict(set)
    stages: dict[tuple[str, str], set[str]] = defaultdict(set)

    for c in citations:
        if c.get("supports_edge") != "yes":
            continue
        pmid = str(c.get("pmid") or c.get("db_id") or "")
        if not pmid:
            continue
        terms = c.get("context_terms") or []
        resolution = c.get("context_resolution") or "none"
        if resolution in {"tissue", "stage"} or terms:
            for term in terms:
                t = str(term).strip()
                if not t:
                    continue
                if re.search(r"\bhpf\b", t, flags=re.I) or re.match(r"^\d+(\.\d+)?$", t):
                    stages[(t, "")].add(pmid)
                else:
                    tissues[t].add(pmid)

    verified_tissues = [
        {
            "tissue": tissue,
            "zfa_id": "",
            "citations": sorted(pmids),
            "computational_overlap": False,  # filled below if possible
        }
        for tissue, pmids in sorted(tissues.items())
    ]
    verified_stages = [
        {
            "stage": stage,
            "zfs_id": "",
            "tissue": tissue,
            "citations": sorted(pmids),
            "computational_overlap": False,
        }
        for (stage, tissue), pmids in sorted(stages.items())
    ]
    return verified_tissues, verified_stages


def mark_computational_overlap(record: dict) -> None:
    comp_tissues = {
        str(t).lower()
        for t in (record.get("computational_profile") or {}).get("tissues") or []
    }
    for vt in record.get("verified_tissues") or []:
        vt["computational_overlap"] = str(vt.get("tissue", "")).lower() in comp_tissues

    comp_stages = set()
    for stratum in (record.get("computational_profile") or {}).get("strata") or []:
        for s in stratum.get("stages") or []:
            comp_stages.add(str(s).strip())
    for vs in record.get("verified_stages") or []:
        st = str(vs.get("stage", ""))
        # match bare integers inside "24 hpf"
        m = re.search(r"(\d+)", st)
        vs["computational_overlap"] = bool(m and m.group(1) in comp_stages)


def reconcile(record: dict) -> str:
    if novelty_from_tier(record.get("best_tier", "E")) == "novel":
        return "no_experimental_evidence"
    tissues = record.get("verified_tissues") or []
    stages = record.get("verified_stages") or []
    if any(t.get("computational_overlap") for t in tissues) or any(
        s.get("computational_overlap") for s in stages
    ):
        return "context_overlap"
    if tissues or stages:
        # literature has context but no overlap, or coarser
        if any((c.get("context_resolution") in {"none", "organism", "cell_line"}) for c in record.get("citations") or []):
            return "literature_broader"
        return "literature_elsewhere"
    return "literature_broader"


def run_final(*, overwrite: bool) -> dict:
    print("\n=== FINAL: assemble survey results ===")
    ensure_dirs()
    if FINAL_JSON.exists() and FINAL_CSV.exists() and not overwrite:
        print("  Existing final outputs found (use --overwrite to regenerate).")
        return load_json(FINAL_JSON)

    stage0 = load_json(STAGE0_DB)
    stage3_rows = { (r["rtk"], r["nrtk"]): r for r in load_stage3_jsonl() }

    results: list[dict] = []
    for pair in stage0["pairs"]:
        key = (pair["rtk"], pair["nrtk"])
        citations: list[dict] = []
        # Stage 0 DB citations
        for c in pair.get("db_citations") or []:
            citations.append(dict(c))
        # Stage 3 literature extractions
        for c in (stage3_rows.get(key) or {}).get("extractions") or []:
            if c.get("survey_excluded"):
                continue
            if c.get("supports_edge") == "yes" and c.get("evidence_tier") in {"A", "B", "C", "D"}:
                citations.append(dict(c))

        # keep supporting citations for novelty; still store D but novelty ignores D
        supporting = [c for c in citations if c.get("supports_edge") == "yes"]
        best = _best_tier(supporting)
        verified_tissues, verified_stages = build_verified_contexts(supporting)

        record = {
            "rtk": pair["rtk"],
            "nrtk": pair["nrtk"],
            "novelty": novelty_from_tier(best),
            "evidence_level": evidence_level_from_tier(best),
            "best_tier": best,
            "n_citations": len(supporting),
            "citations": supporting,
            "verified_tissues": verified_tissues,
            "verified_stages": verified_stages,
            "computational_profile": pair.get("computational_profile") or {},
            "reconciliation": "",
            "sign_consistency": "not_comparable",
            "survey_status": (
                "database" if pair.get("database_supported") and not stage3_rows.get(key)
                else ("pubmed" if stage3_rows.get(key) else "database")
            ),
            "suggested_experiments": (
                "Perturb RTK (inhibitor/KO/CRISPR) and measure NRTK activity/phosphorylation/"
                "expression in the computationally significant tissue(s)."
                if novelty_from_tier(best) == "novel" else ""
            ),
            "audit": {
                "database_supported": pair.get("database_supported", False),
                "needs_literature_mining": pair.get("needs_literature_mining", True),
                "timestamp": utc_now(),
            },
        }
        mark_computational_overlap(record)
        record["reconciliation"] = reconcile(record)
        results.append(record)

    payload = {
        "generated_at": utc_now(),
        "source_of_truth": str(SUMMARY_CSV),
        "n_pairs": len(results),
        "n_novel": sum(1 for r in results if r["novelty"] == "novel"),
        "n_not_novel": sum(1 for r in results if r["novelty"] == "not_novel"),
        "pairs": results,
    }
    save_json(FINAL_JSON, payload)
    write_flat_csv(results, FINAL_CSV)
    print(
        f"  Final: {payload['n_pairs']} pairs | "
        f"not_novel={payload['n_not_novel']} | novel={payload['n_novel']}"
    )
    return payload


def write_flat_csv(results: list[dict], path: Path) -> None:
    fields = [
        "rtk", "nrtk", "novelty", "evidence_level", "best_tier", "n_citations",
        "sources", "all_pmids", "verified_tissues", "verified_stages",
        "computational_tissues", "reconciliation", "sign_consistency",
    ]
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for r in results:
            sources = sorted({str(c.get("source") or "") for c in r.get("citations") or [] if c.get("source")})
            pmids = []
            for c in r.get("citations") or []:
                if c.get("pmid"):
                    pmids.append(str(c["pmid"]))
                elif c.get("db_id"):
                    pmids.append(str(c["db_id"]))
            vt = []
            for t in r.get("verified_tissues") or []:
                cites = ",".join(t.get("citations") or [])
                vt.append(f"{t.get('tissue')}({cites})" if cites else str(t.get("tissue")))
            vs = []
            for s in r.get("verified_stages") or []:
                cites = ",".join(s.get("citations") or [])
                label = s.get("stage")
                if s.get("tissue"):
                    label = f"{s.get('tissue')}:{label}"
                vs.append(f"{label}({cites})" if cites else str(label))
            writer.writerow({
                "rtk": r["rtk"],
                "nrtk": r["nrtk"],
                "novelty": r["novelty"],
                "evidence_level": r["evidence_level"],
                "best_tier": r["best_tier"],
                "n_citations": r["n_citations"],
                "sources": ";".join(sources),
                "all_pmids": ";".join(dict.fromkeys(pmids)),
                "verified_tissues": ";".join(vt),
                "verified_stages": ";".join(vs),
                "computational_tissues": ";".join(
                    (r.get("computational_profile") or {}).get("tissues") or []
                ),
                "reconciliation": r.get("reconciliation", ""),
                "sign_consistency": r.get("sign_consistency", ""),
            })
    print(f"  Wrote {path}")


# ---------------------------------------------------------------------------
# CLI / orchestration
# ---------------------------------------------------------------------------

def parse_stages(args: argparse.Namespace) -> list[str]:
    if args.stages:
        selected = [s.strip().lower() for s in args.stages.split(",") if s.strip()]
    elif args.stage is not None:
        selected = [str(args.stage).lower()]
    elif args.from_stage is not None or args.to_stage is not None:
        order = list(ALL_STAGE_NAMES)
        start = str(args.from_stage) if args.from_stage is not None else "0"
        end = str(args.to_stage) if args.to_stage is not None else "final"
        if start not in order or end not in order:
            raise SystemExit(f"--from-stage/--to-stage must be one of {ALL_STAGE_NAMES}")
        selected = order[order.index(start): order.index(end) + 1]
    else:
        selected = list(ALL_STAGE_NAMES)

    for s in selected:
        if s not in ALL_STAGE_NAMES:
            raise SystemExit(f"Unknown stage '{s}'. Choose from {ALL_STAGE_NAMES}")
    return selected


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Staged RTK->NRTK literature survey for experimental causality. "
            "Default: run all stages (0->1->2->3->final)."
        )
    )
    g = p.add_mutually_exclusive_group()
    g.add_argument("--stage", choices=ALL_STAGE_NAMES, help="Run a single stage.")
    g.add_argument(
        "--stages",
        help="Comma-separated stages, e.g. 0,1,final",
    )
    p.add_argument("--from-stage", choices=ALL_STAGE_NAMES, help="First stage in a range.")
    p.add_argument("--to-stage", choices=ALL_STAGE_NAMES, help="Last stage in a range.")
    p.add_argument(
        "--limit", type=int, default=None,
        help="Process only the first N pairs (useful for testing).",
    )
    p.add_argument(
        "--overwrite", action="store_true",
        help="Regenerate stage outputs even if they already exist.",
    )
    p.add_argument(
        "--resume", action="store_true",
        help=(
            "Resume unfinished work. Stages 1, 2, and 3 continue from the last saved pair "
            "(checkpointed after every pair). Other stages are skipped only if already complete."
        ),
    )
    p.add_argument(
        "--use-omnipath", action="store_true",
        help="Stage 0: query OmniPath REST for human ortholog edges (network).",
    )
    p.add_argument(
        "--mine-all", action="store_true",
        help="Stage 1: retrieve literature for all pairs, not only needs_literature_mining.",
    )
    p.add_argument(
        "--retmax", type=int, default=8,
        help="Max PubMed IDs per query (Stage 1). Default 8.",
    )
    p.add_argument(
        "--email", default=os.getenv("NCBI_EMAIL", ""),
        help="Contact email for NCBI E-utilities (recommended).",
    )
    p.add_argument(
        "--ncbi-api-key", default=os.getenv("NCBI_API_KEY", ""),
        help="Optional NCBI API key.",
    )
    p.add_argument(
        "--use-llm",
        action="store_true",
        help=(
            "Stage 3: force OpenAI extraction. "
            "If OPENAI_API_KEY is in .env, LLM is used automatically unless --no-llm."
        ),
    )
    p.add_argument(
        "--no-llm",
        action="store_true",
        help="Stage 3: force rule-based extraction even if OPENAI_API_KEY is set in .env.",
    )
    p.add_argument(
        "--llm-model", default=os.getenv("OPENAI_MODEL", "gpt-4o-mini"),
        help="OpenAI model for Stage 3 (default gpt-4o-mini).",
    )
    p.add_argument(
        "--backfill-rationale",
        action="store_true",
        help=(
            "Stage 3: add support_rationale to existing extractions with supports_edge=yes "
            "(keeps tiers/quotes; cheaper than full --overwrite)."
        ),
    )
    p.add_argument(
        "--backfill-rationale-all",
        action="store_true",
        help=(
            "Stage 3: add support_rationale to every extraction missing it "
            "(includes supports_edge=no)."
        ),
    )
    p.add_argument(
        "--no-lemmatization",
        action="store_true",
        help="Stage 2: disable lemmatization (raw substring lexicon only).",
    )
    p.add_argument(
        "--no-embeddings",
        action="store_true",
        help="Stage 2: disable embedding seed similarity (lexicon+lemma only).",
    )
    p.add_argument(
        "--embedding-threshold",
        type=float,
        default=None,
        help=(
            "Stage 2: cosine similarity threshold for seed-sentence match "
            "(default from stage2_filter_resources.json, usually 0.42)."
        ),
    )
    return p.parse_args()


def resolve_use_llm(args: argparse.Namespace) -> bool:
    """Use LLM when key is in .env, unless --no-llm; --use-llm forces attempt."""
    if args.no_llm:
        return False
    if args.use_llm:
        return True
    return bool(get_openai_api_key())


def main() -> int:
    # NCBI_EMAIL and NCBI_API_KEY are read as argparse defaults. Load .env first.
    loaded_env = load_project_env()
    args = parse_args()
    ensure_dirs()
    stages = parse_stages(args)
    use_llm = resolve_use_llm(args)
    llm_model = args.llm_model
    if llm_model == "gpt-4o-mini":
        llm_model = os.getenv("OPENAI_MODEL", "gpt-4o-mini").strip() or "gpt-4o-mini"

    print("Literature Analysis for RTK->NRTK Causality")
    print(f"  Source of truth: {SUMMARY_CSV}")
    print(f"  Output root:     {OUT_ROOT}")
    print(f"  Stages to run:   {', '.join(stages)}")
    if loaded_env:
        print(f"  .env loaded:     {', '.join(str(p) for p in loaded_env)}")
    else:
        print(f"  .env loaded:     (none found; looked for {ENV_FILE})")
    print(f"  OPENAI_API_KEY:  {'found' if get_openai_api_key() else 'not found'}")
    print(f"  Stage 3 LLM:     {'enabled' if use_llm else 'disabled (rule-based)'}")

    for stage in stages:
        # Skip fully finished stages only when --resume is set (and not overwriting).
        # Stages 1, 2, and 3 always enter their runners so they can continue pair-level checkpoints.
        if (
            args.resume
            and not args.overwrite
            and stage not in {"1", "2", "3"}
            and stage_is_complete(stage)
        ):
            print(f"\n=== STAGE {stage}: skipped (--resume; already complete) ===")
            continue

        if stage == "0":
            run_stage0(
                limit=args.limit,
                overwrite=args.overwrite,
                use_omnipath=args.use_omnipath,
            )
        elif stage == "1":
            run_stage1(
                limit=args.limit,
                overwrite=args.overwrite,
                resume=args.resume,
                email=args.email,
                api_key=args.ncbi_api_key,
                retmax=args.retmax,
                mine_all=args.mine_all,
            )
        elif stage == "2":
            run_stage2(
                overwrite=args.overwrite,
                resume=args.resume,
                use_lemmatization=not args.no_lemmatization,
                use_embeddings=not args.no_embeddings,
                embedding_threshold=args.embedding_threshold,
            )
        elif stage == "3":
            if args.backfill_rationale or args.backfill_rationale_all:
                run_stage3_backfill_rationale(
                    yes_only=not args.backfill_rationale_all,
                    overwrite_existing=args.overwrite,
                    model=llm_model,
                )
            else:
                run_stage3(
                    overwrite=args.overwrite,
                    resume=args.resume,
                    use_llm=use_llm,
                    model=llm_model,
                )
        elif stage == "final":
            run_final(overwrite=args.overwrite)

    print("\nDone.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
