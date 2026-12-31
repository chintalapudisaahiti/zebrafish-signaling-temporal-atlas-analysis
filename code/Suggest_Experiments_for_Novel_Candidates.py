#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Suggest validation experiments for novel RTK -> NRTK pairs.

Unit of analysis: one RTK->NRTK pair (not one protocol per tissue).
Tissue/stage context from significant DeltaP strata is attached so GPT can
recommend WHERE (which tissues/stages) to run the experiments.

Inputs
------
1. code/outputs/final/survey_results.json  -- filter to novelty == "novel" (preferred)
2. data/rtk_nrtk_full_list_causal_strength/full_list_causal_strength_significant_summary.csv
   -- tissues + stages per pair
3. full_list_causal_strength_significant.csv for mean DeltaP / relation ranking
   (always loaded)

Outputs (code/outputs/suggested_experiments/)
--------------------------------------------
  novel_experiment_suggestions.jsonl
  novel_experiment_suggestions.json
  novel_experiment_suggestions.csv
  run_progress.json

The released copies of the JSON and CSV are in data/experiment_plans/.

Examples
--------
  # Resume is the default (skips pairs already in the JSONL checkpoint)
  python code/Suggest_Experiments_for_Novel_Candidates.py --limit 5

  # Force a full rerun from scratch
  python code/Suggest_Experiments_for_Novel_Candidates.py --overwrite

  # No survey yet
  python code/Suggest_Experiments_for_Novel_Candidates.py --assume-novel --limit 10
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

try:
    from dotenv import load_dotenv
except ImportError:  # pragma: no cover
    def load_dotenv(*_a, **_k):  # type: ignore
        return False

try:
    import pandas as pd
except ImportError as exc:  # pragma: no cover
    raise SystemExit(
        "pandas is required. Install with: pip install -r requirements.txt"
    ) from exc


# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SCRIPT_DIR.parent
ENV_FILE = SCRIPT_DIR / ".env"

SUMMARY_CSV = (
    PROJECT_DIR
    / "data"
    / "rtk_nrtk_full_list_causal_strength"
    / "full_list_causal_strength_significant_summary.csv"
)
SIGNIFICANT_CSV = (
    PROJECT_DIR
    / "data"
    / "rtk_nrtk_full_list_causal_strength"
    / "full_list_causal_strength_significant.csv"
)
FINAL_JSON = SCRIPT_DIR / "outputs" / "final" / "survey_results.json"

OUT_DIR = SCRIPT_DIR / "outputs" / "suggested_experiments"
OUT_JSONL = OUT_DIR / "novel_experiment_suggestions.jsonl"
OUT_JSON = OUT_DIR / "novel_experiment_suggestions.json"
OUT_CSV = OUT_DIR / "novel_experiment_suggestions.csv"
OUT_PROGRESS = OUT_DIR / "run_progress.json"

DEFAULT_MODEL = os.getenv("OPENAI_MODEL", "gpt-4o-mini")
TOP_TISSUES_IN_PROMPT = 8  # cap tissues sent to GPT per pair


# ---------------------------------------------------------------------------
# Env / OpenAI
# ---------------------------------------------------------------------------

def init_env() -> None:
    if ENV_FILE.is_file():
        load_dotenv(dotenv_path=ENV_FILE, override=True)
    root_env = PROJECT_DIR / ".env"
    if root_env.is_file():
        load_dotenv(dotenv_path=root_env, override=False)


def get_openai_api_key() -> str:
    init_env()
    return os.getenv("OPENAI_API_KEY", "").strip()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def ensure_out_dir() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)


def parse_stages(raw: Any) -> list[str]:
    if raw is None or (isinstance(raw, float) and pd.isna(raw)):
        return []
    text = str(raw).strip()
    if not text:
        return []
    parts = re.split(r"[,;/|\s]+", text)
    return [p.strip() for p in parts if p.strip()]


# ---------------------------------------------------------------------------
# Candidate construction (RTK -> NRTK pairs)
# ---------------------------------------------------------------------------

def load_novel_pair_keys(assume_novel: bool) -> set[tuple[str, str]] | None:
    """
    Return set of (rtk, nrtk) marked novel in survey_results.json.
    If assume_novel and no survey file, return None (= all pairs allowed).
    """
    if FINAL_JSON.is_file():
        payload = json.loads(FINAL_JSON.read_text(encoding="utf-8"))
        pairs = payload.get("pairs") or []
        explicit = {
            (str(p["rtk"]).strip(), str(p["nrtk"]).strip())
            for p in pairs
            if str(p.get("novelty", "")).lower() == "novel"
        }
        if explicit:
            print(f"  Survey file: {FINAL_JSON.name} | novel pairs: {len(explicit)}")
            return explicit
        # Fallback if novelty field missing but tiers present
        novel = {
            (str(p["rtk"]).strip(), str(p["nrtk"]).strip())
            for p in pairs
            if str(p.get("best_tier", "E")).upper() in {"D", "E"}
            or str(p.get("evidence_level", "")).lower() == "novel"
        }
        print(f"  Survey file: {FINAL_JSON.name} | novel-by-tier pairs: {len(novel)}")
        return novel

    if assume_novel:
        print("  No survey_results.json -- --assume-novel: treating all summary pairs as novel.")
        return None

    raise SystemExit(
        f"Missing {FINAL_JSON}. Run the literature survey final stage first, "
        "or pass --assume-novel to use the significant summary CSV alone."
    )


def load_summary_df() -> pd.DataFrame:
    if not SUMMARY_CSV.is_file():
        raise SystemExit(f"Missing source of truth: {SUMMARY_CSV}")
    df = pd.read_csv(SUMMARY_CSV)
    rename = {}
    for c in df.columns:
        cl = str(c).strip().lower()
        if cl == "rtk":
            rename[c] = "RTK"
        elif cl == "nrtk":
            rename[c] = "NRTK"
        elif cl == "tissue":
            rename[c] = "Tissue"
        elif cl == "stages":
            rename[c] = "stages"
    df = df.rename(columns=rename)
    required = {"RTK", "NRTK", "Tissue"}
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"Summary CSV missing columns: {sorted(missing)}")
    if "stages" not in df.columns:
        df["stages"] = ""
    return df


def load_pair_stats() -> dict[tuple[str, str], dict[str, Any]]:
    """
    Aggregate significant.csv to pair-level stats plus per-tissue ranking by |mean DeltaP|.
    """
    if not SIGNIFICANT_CSV.is_file():
        print("  [WARN] Significant CSV not found; tissue ranking will use summary only.")
        return {}

    print(f"  Loading stats from {SIGNIFICANT_CSV.name} ...")
    usecols = {"receptor", "target", "tissue", "stage", "relation"}
    # DeltaP column may be unicode; discover after a tiny read
    peek = pd.read_csv(SIGNIFICANT_CSV, nrows=1)
    delta_col = None
    for c in peek.columns:
        if str(c) == "ΔP" or str(c) == "DeltaP" or str(c).lower() == "deltap":
            delta_col = c
            break
    if delta_col is None:
        for c in peek.columns:
            if "P(target|receptor>0) - P(target|receptor=0)" in str(c):
                delta_col = c
                break
    cols = list(usecols)
    if delta_col:
        cols.append(delta_col)
    df = pd.read_csv(SIGNIFICANT_CSV, usecols=lambda c: c in cols)

    out: dict[tuple[str, str], dict[str, Any]] = {}
    for (rtk, nrtk), g in df.groupby(["receptor", "target"], sort=False):
        key = (str(rtk).strip(), str(nrtk).strip())
        tissue_rows: list[dict[str, Any]] = []
        for tissue, tg in g.groupby("tissue", sort=False):
            mean_dp = float(tg[delta_col].mean()) if delta_col and delta_col in tg.columns else None
            stages = sorted({str(s).strip() for s in tg["stage"].dropna().astype(str) if str(s).strip()})
            relations = [
                str(x).strip().lower()
                for x in tg["relation"].dropna().unique().tolist()
            ] if "relation" in tg.columns else []
            if mean_dp is None:
                sign = "unknown"
            elif mean_dp > 0:
                sign = "positive"
            elif mean_dp < 0:
                sign = "negative"
            else:
                sign = "zero"
            if len(set(relations)) > 1:
                sign = "mixed"
            tissue_rows.append({
                "tissue": str(tissue).strip(),
                "stages": stages,
                "mean_deltaP": None if mean_dp is None else round(mean_dp, 6),
                "abs_mean_deltaP": None if mean_dp is None else round(abs(mean_dp), 6),
                "computed_relation": sign,
                "n_significant_strata": int(len(tg)),
            })

        tissue_rows.sort(
            key=lambda r: (
                r["abs_mean_deltaP"] is not None,
                r["abs_mean_deltaP"] or 0.0,
                r["n_significant_strata"],
            ),
            reverse=True,
        )

        mean_all = None
        if delta_col and delta_col in g.columns:
            mean_all = float(g[delta_col].mean())
        signs = {t["computed_relation"] for t in tissue_rows}
        if "mixed" in signs or ({"positive", "negative"} <= signs):
            overall_sign = "mixed"
        elif mean_all is None:
            overall_sign = "unknown"
        elif mean_all > 0:
            overall_sign = "positive"
        elif mean_all < 0:
            overall_sign = "negative"
        else:
            overall_sign = "zero"

        out[key] = {
            "mean_deltaP": None if mean_all is None else round(mean_all, 6),
            "computed_relation": overall_sign,
            "n_significant_strata": int(len(g)),
            "n_tissues": len(tissue_rows),
            "priority_tissues": tissue_rows,
        }
    print(f"  Pair stats loaded: {len(out)}")
    return out


def build_candidates(
    *,
    novel_keys: set[tuple[str, str]] | None,
    limit: int | None,
    rtk_filter: str | None,
    nrtk_filter: str | None,
) -> list[dict[str, Any]]:
    df = load_summary_df()
    stats = load_pair_stats()


    # Aggregate summary to unique pairs with tissue/stage lists
    pair_map: dict[tuple[str, str], dict[str, Any]] = {}
    for _, row in df.iterrows():
        rtk = str(row["RTK"]).strip()
        nrtk = str(row["NRTK"]).strip()
        tissue = str(row["Tissue"]).strip()
        if not rtk or not nrtk:
            continue
        if novel_keys is not None and (rtk, nrtk) not in novel_keys:
            continue
        if rtk_filter and rtk.lower() != rtk_filter.lower():
            continue
        if nrtk_filter and nrtk.lower() != nrtk_filter.lower():
            continue

        key = (rtk, nrtk)
        if key not in pair_map:
            pair_map[key] = {
                "candidate_id": f"{rtk}||{nrtk}",
                "rtk": rtk,
                "nrtk": nrtk,
                "novelty": "novel",
                "tissues_from_summary": {},
            }
        stages = parse_stages(row.get("stages"))
        prev = pair_map[key]["tissues_from_summary"].setdefault(tissue, set())
        prev.update(stages)

    candidates: list[dict[str, Any]] = []
    for (rtk, nrtk), base in pair_map.items():
        summary_tissues = [
            {"tissue": t, "stages": sorted(stages)}
            for t, stages in sorted(base["tissues_from_summary"].items())
        ]
        st = stats.get((rtk, nrtk), {})
        priority = st.get("priority_tissues") or [
            {
                "tissue": t["tissue"],
                "stages": t["stages"],
                "mean_deltaP": None,
                "abs_mean_deltaP": None,
                "computed_relation": "unknown",
                "n_significant_strata": None,
            }
            for t in summary_tissues
        ]

        cand = {
            "candidate_id": base["candidate_id"],
            "rtk": rtk,
            "nrtk": nrtk,
            "novelty": "novel",
            "mean_deltaP": st.get("mean_deltaP"),
            "computed_relation": st.get("computed_relation", "unknown"),
            "n_significant_strata": st.get("n_significant_strata"),
            "n_tissues": st.get("n_tissues", len(summary_tissues)),
            # Full ranked list kept in output; prompt uses a truncated version
            "priority_tissues": priority,
            "priority_tissues_for_prompt": priority[:TOP_TISSUES_IN_PROMPT],
        }
        candidates.append(cand)

    # Prefer pairs with stronger |DeltaP|, then apply --limit
    candidates.sort(
        key=lambda c: (
            c.get("mean_deltaP") is not None,
            abs(c["mean_deltaP"]) if c.get("mean_deltaP") is not None else 0.0,
            c.get("n_significant_strata") or 0,
        ),
        reverse=True,
    )
    if limit is not None:
        candidates = candidates[:limit]

    print(f"  Built {len(candidates)} novel RTK->NRTK pair candidates")
    return candidates



# ---------------------------------------------------------------------------
# Checkpoint I/O
# ---------------------------------------------------------------------------

def load_completed_ids(jsonl_path: Path) -> dict[str, dict]:
    done: dict[str, dict] = {}
    if not jsonl_path.is_file():
        return done
    with jsonl_path.open(encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            cid = rec.get("candidate_id")
            if cid:
                done[cid] = rec
    return done


def append_jsonl(path: Path, record: dict) -> None:
    """Append one completed pair and flush immediately (pair-level checkpoint)."""
    with path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record, ensure_ascii=False) + "\n")
        fh.flush()
        try:
            os.fsync(fh.fileno())
        except OSError:
            pass


def write_progress(payload: dict) -> None:
    OUT_PROGRESS.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def format_duration(seconds: float) -> str:
    """Human-readable duration for progress / ETA lines."""
    if seconds < 0 or seconds != seconds:  # NaN
        return "unknown"
    seconds = int(round(seconds))
    h, rem = divmod(seconds, 3600)
    m, s = divmod(rem, 60)
    if h:
        return f"{h}h {m:02d}m {s:02d}s"
    if m:
        return f"{m}m {s:02d}s"
    return f"{s}s"


def format_eta(done: int, total: int, elapsed_sec: float) -> str:
    """ETA from average time per completed item this run."""
    if done <= 0 or total <= done:
        return "done" if total <= done else "calculating..."
    rate = elapsed_sec / done
    remaining = (total - done) * rate
    return format_duration(remaining)


def pair_label(cand: dict[str, Any]) -> str:
    return f"{cand.get('rtk', '?')}->{cand.get('nrtk', '?')}"


def log(msg: str = "") -> None:
    """Print and flush so progress appears immediately in terminals."""
    print(msg, flush=True)


def print_progress_banner(
    *,
    batch_i: int,
    n_batches: int,
    newly: int,
    n_pending: int,
    n_target: int,
    n_completed_total: int,
    n_ok: int,
    n_error: int,
    elapsed_sec: float,
    current_pairs: list[str],
    phase: str,
) -> None:
    pct_run = (100.0 * newly / n_pending) if n_pending else 100.0
    pct_all = (100.0 * n_completed_total / n_target) if n_target else 100.0
    eta = format_eta(newly, n_pending, elapsed_sec)
    rate = (newly / elapsed_sec) if elapsed_sec > 0 and newly > 0 else 0.0
    log("")
    log("=" * 72)
    log(f"  [{phase}] Batch {batch_i}/{n_batches}")
    log(f"  Working on: {', '.join(current_pairs)}")
    log(
        f"  This run:   {newly}/{n_pending} pending "
        f"({pct_run:.1f}%) | elapsed {format_duration(elapsed_sec)} | "
        f"ETA {eta} | {rate:.2f} pairs/s"
    )
    log(
        f"  Overall:    {n_completed_total}/{n_target} saved "
        f"({pct_all:.1f}%) | ok={n_ok} error={n_error}"
    )
    log("=" * 72)


# ---------------------------------------------------------------------------
# GPT prompting
# ---------------------------------------------------------------------------

SYSTEM_PROMPT = """\
You are a zebrafish developmental cell signaling experimentalist and methods expert.
You design rigorous, feasible experiments to test whether an RTK causally regulates an NRTK,
based on computational association (DeltaP / single-cell co-occurrence) that currently has
NO supporting experimental literature.

Rules:
- One experiment PACKAGE per RTK->NRTK pair (not a separate full protocol per tissue).
- Use the provided priority_tissues (ranked by |mean DeltaP|) to recommend WHERE to test
  (top tissues and stages). Prefer the strongest / most consistent contexts unless biology
  clearly suggests otherwise.
- Prefer Danio rerio genetic and pharmacologic RTK perturbations with orthogonal NRTK readouts.
- Be concrete: reagents when possible, assays, developmental timing (treat numeric stages as hpf
  if that is the Daniocell convention), and expected outcomes IF causal vs only correlative.
- Do NOT invent citations or claim prior experimental proof for this pair.
- Return ONLY valid JSON matching the requested schema.
"""


def build_user_prompt(batch: list[dict[str, Any]]) -> str:
    # Slim payload for the model
    slim = []
    for c in batch:
        slim.append({
            "candidate_id": c["candidate_id"],
            "rtk": c["rtk"],
            "nrtk": c["nrtk"],
            "computed_relation": c.get("computed_relation"),
            "mean_deltaP": c.get("mean_deltaP"),
            "n_tissues": c.get("n_tissues"),
            "priority_tissues": c.get("priority_tissues_for_prompt") or c.get("priority_tissues") or [],
        })

    schema = {
        "results": [
            {
                "candidate_id": "rtk||nrtk",
                "rtk": "string",
                "nrtk": "string",
                "hypothesis": "one sentence causal hypothesis matching computed_relation",
                "recommended_contexts": [
                    {
                        "tissue": "string",
                        "stages": ["..."],
                        "why_this_context": "tie to DeltaP strength / consistency / biology",
                        "priority": 1,
                    }
                ],
                "suggested_experiments": [
                    {
                        "priority": 1,
                        "title": "short name",
                        "approach": "genetic | pharmacologic | biochemical | imaging | multi-omics",
                        "system": "zebrafish embryo / larva / cell type",
                        "perturbation": "how to perturb the RTK",
                        "readout": "how to measure the NRTK",
                        "controls": "key controls",
                        "primary_tissues_stages": "where to run this assay first",
                        "expected_outcome_if_causal": "what should change",
                        "expected_outcome_if_not_causal": "what argues against causality",
                        "difficulty": "easy | moderate | hard",
                        "notes": "optional caveats",
                    }
                ],
                "overall_recommendation": "2-4 sentence prioritized plan including where to start",
                "risks_and_confounders": ["..."],
            }
        ]
    }
    return f"""
For each CANDIDATE RTK->NRTK pair below, propose 2-4 prioritized experiments to validate
causality. Candidates are NOVEL (no Tier A/B/C experimental literature).

IMPORTANT:
- Do NOT invent a separate protocol for every tissue.
- DO recommend which tissues/stages to start with, using priority_tissues (already ranked by
  |mean DeltaP| when available). Put those in recommended_contexts and reference them in
  each experiment's primary_tissues_stages.

CANDIDATES:
{json.dumps(slim, indent=2)}

Return ONLY JSON matching this schema (one entry per candidate_id):
{json.dumps(schema, indent=2)}
""".strip()


def extract_json_object(text: str) -> dict:
    text = text.strip()
    if text.startswith("```"):
        text = re.sub(r"^```(?:json)?\s*", "", text)
        text = re.sub(r"\s*```$", "", text)
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        m = re.search(r"\{.*\}", text, flags=re.S)
        if not m:
            raise
        return json.loads(m.group(0))


def call_gpt_batch(
    batch: list[dict[str, Any]],
    *,
    model: str,
    client: Any,
    max_retries: int = 3,
) -> list[dict[str, Any]]:
    prompt = build_user_prompt(batch)
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            resp = client.responses.create(
                model=model,
                input=[
                    {"role": "system", "content": SYSTEM_PROMPT},
                    {"role": "user", "content": prompt},
                ],
            )
            text = getattr(resp, "output_text", None) or ""
            if not text and getattr(resp, "output", None):
                text = str(resp.output)
            data = extract_json_object(text)
            results = data.get("results")
            if not isinstance(results, list):
                raise ValueError("Model JSON missing 'results' list")
            return results
        except Exception as exc:
            last_err = exc
            wait = 2 ** attempt
            print(f"  [WARN] GPT batch failed (attempt {attempt}/{max_retries}): {exc}")
            if attempt < max_retries:
                time.sleep(wait)
    raise RuntimeError(f"GPT batch failed after {max_retries} attempts: {last_err}")


def merge_model_result(
    candidate: dict[str, Any],
    model_item: dict[str, Any] | None,
    *,
    model: str,
) -> dict[str, Any]:
    out = {
        "candidate_id": candidate["candidate_id"],
        "rtk": candidate["rtk"],
        "nrtk": candidate["nrtk"],
        "novelty": candidate.get("novelty", "novel"),
        "mean_deltaP": candidate.get("mean_deltaP"),
        "computed_relation": candidate.get("computed_relation", "unknown"),
        "n_significant_strata": candidate.get("n_significant_strata"),
        "n_tissues": candidate.get("n_tissues"),
        "priority_tissues": candidate.get("priority_tissues") or [],
        "generated_at": utc_now(),
        "model": model,
    }
    if not model_item:
        out["status"] = "error"
        out["hypothesis"] = ""
        out["recommended_contexts"] = []
        out["suggested_experiments"] = []
        out["overall_recommendation"] = ""
        out["risks_and_confounders"] = []
        out["error"] = "No matching model result for candidate_id"
        return out

    out["status"] = "ok"
    out["hypothesis"] = str(model_item.get("hypothesis") or "").strip()
    ctx = model_item.get("recommended_contexts") or []
    out["recommended_contexts"] = ctx if isinstance(ctx, list) else []
    exps = model_item.get("suggested_experiments") or []
    out["suggested_experiments"] = exps if isinstance(exps, list) else []
    out["overall_recommendation"] = str(model_item.get("overall_recommendation") or "").strip()
    risks = model_item.get("risks_and_confounders") or []
    out["risks_and_confounders"] = risks if isinstance(risks, list) else [str(risks)]
    return out


# ---------------------------------------------------------------------------
# Assemble outputs
# ---------------------------------------------------------------------------

def assemble_outputs(records: list[dict[str, Any]], *, model: str, source: str) -> dict:
    payload = {
        "generated_at": utc_now(),
        "model": model,
        "source": source,
        "unit": "rtk_nrtk_pair",
        "n_candidates": len(records),
        "n_ok": sum(1 for r in records if r.get("status") == "ok"),
        "n_error": sum(1 for r in records if r.get("status") != "ok"),
        "candidates": records,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")

    fields = [
        "candidate_id", "rtk", "nrtk", "computed_relation", "mean_deltaP",
        "n_tissues", "hypothesis",
        "recommended_contexts",
        "exp_priority", "exp_title", "approach", "system",
        "perturbation", "readout", "controls", "primary_tissues_stages",
        "expected_outcome_if_causal", "expected_outcome_if_not_causal",
        "difficulty", "notes", "overall_recommendation", "status", "model",
    ]
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for rec in records:
            ctx = rec.get("recommended_contexts") or []
            ctx_str = "; ".join(
                f"{c.get('tissue', '')}@{'/'.join(c.get('stages') or [])}"
                for c in ctx if isinstance(c, dict)
            )
            exps = rec.get("suggested_experiments") or [None]
            for exp in exps:
                exp = exp or {}
                writer.writerow({
                    "candidate_id": rec.get("candidate_id", ""),
                    "rtk": rec.get("rtk", ""),
                    "nrtk": rec.get("nrtk", ""),
                    "computed_relation": rec.get("computed_relation", ""),
                    "mean_deltaP": rec.get("mean_deltaP", ""),
                    "n_tissues": rec.get("n_tissues", ""),
                    "hypothesis": rec.get("hypothesis", ""),
                    "recommended_contexts": ctx_str,
                    "exp_priority": exp.get("priority", ""),
                    "exp_title": exp.get("title", ""),
                    "approach": exp.get("approach", ""),
                    "system": exp.get("system", ""),
                    "perturbation": exp.get("perturbation", ""),
                    "readout": exp.get("readout", ""),
                    "controls": exp.get("controls", ""),
                    "primary_tissues_stages": exp.get("primary_tissues_stages", ""),
                    "expected_outcome_if_causal": exp.get("expected_outcome_if_causal", ""),
                    "expected_outcome_if_not_causal": exp.get("expected_outcome_if_not_causal", ""),
                    "difficulty": exp.get("difficulty", ""),
                    "notes": exp.get("notes", ""),
                    "overall_recommendation": rec.get("overall_recommendation", ""),
                    "status": rec.get("status", ""),
                    "model": rec.get("model", model),
                })
    return payload


# ---------------------------------------------------------------------------
# Main run
# ---------------------------------------------------------------------------

def chunked(items: list[Any], size: int) -> list[list[Any]]:
    if size < 1:
        size = 1
    return [items[i:i + size] for i in range(0, len(items), size)]


def save_pair_checkpoint(
    *,
    cand: dict[str, Any],
    rec: dict[str, Any],
    completed: dict[str, dict],
    model: str,
    n_target: int,
    n_pending: int,
    newly: int,
    n_ok: int,
    n_error: int,
    t0: float,
    batch_i: int,
    n_batches: int,
    last_batch_sec: float | None = None,
) -> None:
    """Persist one finished pair to JSONL + run_progress.json (resume point)."""
    append_jsonl(OUT_JSONL, rec)
    completed[cand["candidate_id"]] = rec
    elapsed = time.perf_counter() - t0
    eta = format_eta(newly, n_pending, elapsed)
    write_progress({
        "updated_at": utc_now(),
        "model": model,
        "unit": "rtk_nrtk_pair",
        "phase": "pair_saved",
        "resume_default": True,
        "last_pair": pair_label(cand),
        "last_candidate_id": cand["candidate_id"],
        "last_status": rec.get("status"),
        "batch": batch_i,
        "n_batches": n_batches,
        "n_target": n_target,
        "n_pending_total": n_pending,
        "n_completed": len(completed),
        "n_pending_left": max(0, n_pending - newly),
        "newly_this_run": newly,
        "n_ok": n_ok,
        "n_error": n_error,
        "elapsed_sec": round(elapsed, 1),
        "eta": eta,
        "last_batch_sec": None if last_batch_sec is None else round(last_batch_sec, 1),
        "pairs_per_sec": round((newly / elapsed) if elapsed > 0 else 0.0, 4),
        "checkpoint_file": str(OUT_JSONL),
    })


def run(args: argparse.Namespace) -> int:
    ensure_out_dir()
    api_key = get_openai_api_key()
    if not api_key:
        raise SystemExit(
            f"OPENAI_API_KEY missing. Add it to {ENV_FILE} or set the environment variable."
        )

    try:
        from openai import OpenAI
    except ImportError as exc:
        raise SystemExit(
            "openai package required. Install with: pip install openai python-dotenv"
        ) from exc

    client = OpenAI(api_key=api_key)
    model = args.model or DEFAULT_MODEL

    log("=== Suggest experiments for novel RTK->NRTK pairs ===")
    log(f"  Model:     {model}")
    log(f"  Output:    {OUT_DIR}")
    log("  Unit:      RTK->NRTK pair (tissues/stages recommended from DeltaP)")
    log("  Resume:    ON by default (checkpoint after every pair)")
    if args.overwrite:
        log("  Mode:      OVERWRITE (ignoring previous checkpoint)")

    novel_keys = load_novel_pair_keys(assume_novel=args.assume_novel)
    candidates = build_candidates(
        novel_keys=novel_keys,
        limit=args.limit,
        rtk_filter=args.rtk,
        nrtk_filter=args.nrtk,
    )
    if not candidates:
        log("  No candidates to process.")
        return 0

    if args.overwrite:
        for path in (OUT_JSONL, OUT_JSON, OUT_CSV, OUT_PROGRESS):
            if path.is_file():
                path.unlink()
                log(f"  Cleared {path.name} (--overwrite).")
        completed: dict[str, dict] = {}
    else:
        # Default: resume from any pairs already saved in the JSONL checkpoint
        completed = load_completed_ids(OUT_JSONL)
        if completed:
            log(
                f"  Resume: found {len(completed)} completed pair(s) in "
                f"{OUT_JSONL.name} — will skip them"
            )
        else:
            log("  Resume: no prior checkpoint — starting fresh")

    pending = [c for c in candidates if c["candidate_id"] not in completed]
    n_target = len(candidates)
    n_pending = len(pending)
    n_already = n_target - n_pending
    log("")
    log("-" * 72)
    log("  Queue summary")
    log(f"    Total pairs this run target : {n_target}")
    log(f"    Already completed (resume)  : {n_already}")
    log(f"    Pending GPT                 : {n_pending}")
    log(f"    Batch size                  : {args.batch_size}")
    log("    Checkpoint                 : after every pair -> JSONL")
    if pending:
        preview = ", ".join(pair_label(c) for c in pending[:5])
        more = f" ... (+{n_pending - 5} more)" if n_pending > 5 else ""
        log(f"    First pending               : {preview}{more}")
    log("-" * 72)

    if not pending:
        log("  Nothing pending — assembling outputs from checkpoint.")
        ordered = [completed[c["candidate_id"]] for c in candidates if c["candidate_id"] in completed]
        source = (
            f"survey:{FINAL_JSON.name}" if FINAL_JSON.is_file() and not args.assume_novel
            else f"summary:{SUMMARY_CSV.name}"
        )
        payload = assemble_outputs(ordered, model=model, source=source)
        log(f"  Wrote {OUT_JSON.name} ({payload['n_ok']} ok / {payload['n_error']} error)")
        return 0

    source = (
        f"survey:{FINAL_JSON.name}" if FINAL_JSON.is_file() and not args.assume_novel
        else f"summary:{SUMMARY_CSV.name}"
    )
    t0 = time.perf_counter()
    newly = 0
    n_ok = sum(1 for r in completed.values() if r.get("status") == "ok")
    n_error = sum(1 for r in completed.values() if r.get("status") != "ok")
    n_batches = max(1, (n_pending + args.batch_size - 1) // args.batch_size)
    batches = chunked(pending, args.batch_size)

    for bi, batch in enumerate(batches, start=1):
        labels = [pair_label(c) for c in batch]
        elapsed = time.perf_counter() - t0
        print_progress_banner(
            batch_i=bi,
            n_batches=n_batches,
            newly=newly,
            n_pending=n_pending,
            n_target=n_target,
            n_completed_total=len(completed),
            n_ok=n_ok,
            n_error=n_error,
            elapsed_sec=elapsed,
            current_pairs=labels,
            phase="START",
        )
        for i, cand in enumerate(batch, start=1):
            top = (cand.get("priority_tissues") or [])[:3]
            top_str = ", ".join(
                f"{t.get('tissue')}(|dP|={t.get('abs_mean_deltaP')})"
                for t in top
            ) or "n/a"
            log(
                f"    -> [{i}/{len(batch)}] {pair_label(cand)} | "
                f"relation={cand.get('computed_relation')} | "
                f"tissues={cand.get('n_tissues')} | top: {top_str}"
            )

        batch_t0 = time.perf_counter()
        log(f"  Calling GPT ({model}) for {len(batch)} pair(s)...")
        try:
            model_results = call_gpt_batch(batch, model=model, client=client)
            batch_dt = time.perf_counter() - batch_t0
            log(f"  GPT returned in {format_duration(batch_dt)} ({len(model_results)} result objects)")
        except Exception as exc:
            batch_dt = time.perf_counter() - batch_t0
            log(f"  [ERROR] Batch {bi}/{n_batches} failed after {format_duration(batch_dt)}: {exc}")
            for cand in batch:
                if cand["candidate_id"] in completed:
                    continue
                rec = merge_model_result(cand, None, model=model)
                rec["error"] = str(exc)
                newly += 1
                n_error += 1
                save_pair_checkpoint(
                    cand=cand,
                    rec=rec,
                    completed=completed,
                    model=model,
                    n_target=n_target,
                    n_pending=n_pending,
                    newly=newly,
                    n_ok=n_ok,
                    n_error=n_error,
                    t0=t0,
                    batch_i=bi,
                    n_batches=n_batches,
                    last_batch_sec=batch_dt,
                )
                log(f"    [error] checkpointed placeholder for {pair_label(cand)}")
            continue

        by_id = {
            str(r.get("candidate_id") or "").strip(): r
            for r in model_results
            if isinstance(r, dict)
        }
        unmatched_model = [r for r in model_results if isinstance(r, dict)]
        for cand in batch:
            if cand["candidate_id"] in completed:
                log(f"    [skip] already checkpointed: {pair_label(cand)}")
                continue
            mid = by_id.get(cand["candidate_id"])
            if mid is None:
                for r in unmatched_model:
                    if (
                        str(r.get("rtk", "")).strip().lower() == cand["rtk"].lower()
                        and str(r.get("nrtk", "")).strip().lower() == cand["nrtk"].lower()
                    ):
                        mid = r
                        break
            rec = merge_model_result(cand, mid, model=model)
            newly += 1
            if rec.get("status") == "ok":
                n_ok += 1
                n_exp = len(rec.get("suggested_experiments") or [])
                n_ctx = len(rec.get("recommended_contexts") or [])
                status_line = (
                    f"    [ok] {pair_label(cand)} | "
                    f"experiments={n_exp} | recommended_contexts={n_ctx} | "
                    f"progress {newly}/{n_pending} | checkpointed"
                )
            else:
                n_error += 1
                status_line = (
                    f"    [error] {pair_label(cand)} | "
                    f"{rec.get('error', 'unmatched model result')} | "
                    f"progress {newly}/{n_pending} | checkpointed"
                )
            save_pair_checkpoint(
                cand=cand,
                rec=rec,
                completed=completed,
                model=model,
                n_target=n_target,
                n_pending=n_pending,
                newly=newly,
                n_ok=n_ok,
                n_error=n_error,
                t0=t0,
                batch_i=bi,
                n_batches=n_batches,
                last_batch_sec=batch_dt,
            )
            log(status_line)

        elapsed = time.perf_counter() - t0
        eta = format_eta(newly, n_pending, elapsed)
        print_progress_banner(
            batch_i=bi,
            n_batches=n_batches,
            newly=newly,
            n_pending=n_pending,
            n_target=n_target,
            n_completed_total=len(completed),
            n_ok=n_ok,
            n_error=n_error,
            elapsed_sec=elapsed,
            current_pairs=labels,
            phase="DONE",
        )
        log(f"  ETA for remaining pending: {eta}")

    ordered = []
    for cand in candidates:
        ordered.append(
            completed.get(cand["candidate_id"])
            or merge_model_result(cand, None, model=model)
        )

    payload = assemble_outputs(ordered, model=model, source=source)
    total_elapsed = time.perf_counter() - t0
    log("")
    log("=" * 72)
    log("  RUN COMPLETE")
    log(
        f"  Results: {payload['n_ok']} ok / {payload['n_error']} error / "
        f"{payload['n_candidates']} pairs"
    )
    log(f"  Elapsed: {format_duration(total_elapsed)}")
    log(f"  Wrote:   {OUT_JSON}")
    log(f"           {OUT_CSV}")
    log(f"           {OUT_JSONL}")
    log("=" * 72)
    return 0


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "Use GPT to suggest validation experiments for novel RTK->NRTK pairs, "
            "including recommended tissues/stages from significant DeltaP. "
            "Resume from the JSONL checkpoint is ON by default; use --overwrite "
            "to force a full rerun."
        )
    )
    p.add_argument(
        "--limit", type=int, default=None,
        help="Process only the first N RTK->NRTK pairs (testing).",
    )
    p.add_argument(
        "--batch-size", type=int, default=1,
        help=(
            "Number of pairs per GPT call (default 1 so each pair is checkpointed "
            "before the next API call; raise for speed at the cost of redoing an "
            "in-flight batch if interrupted mid-call)."
        ),
    )
    p.add_argument(
        "--model", default=DEFAULT_MODEL,
        help=f"OpenAI model (default {DEFAULT_MODEL} or OPENAI_MODEL env).",
    )
    p.add_argument(
        "--resume", action="store_true",
        help="Deprecated/no-op: resume is the default. Kept for compatibility.",
    )
    p.add_argument(
        "--overwrite", action="store_true",
        help=(
            "Delete existing suggested-experiment outputs and regenerate all pairs "
            "from scratch (disables resume)."
        ),
    )
    p.add_argument(
        "--assume-novel", action="store_true",
        help=(
            "If survey_results.json is missing, treat all significant-summary "
            "pairs as novel. If survey exists, still prefer survey novelty."
        ),
    )
    p.add_argument(
        "--enrich-stats", action="store_true",
        help="Deprecated/no-op: DeltaP enrichment from significant.csv is always on.",
    )
    p.add_argument("--rtk", default=None, help="Only this RTK symbol.")
    p.add_argument("--nrtk", default=None, help="Only this NRTK symbol.")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    if args.resume and not args.overwrite:
        print("  Note: --resume is the default; you can omit it.", flush=True)
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
