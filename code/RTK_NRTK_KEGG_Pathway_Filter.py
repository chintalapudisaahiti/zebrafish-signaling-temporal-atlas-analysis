"""
Filter zebrafish KEGG pathway JSON files to those containing at least one
RTK or NRTK gene (KEGG BRITE dre01001).

Inputs (repo data/):
  - data/KEGG_Database_TK_List/kegg_dre_receptor_tyrosine_kinases_RTK.csv
  - data/KEGG_Database_TK_List/kegg_dre_non_receptor_tyrosine_kinases_NRTK.csv
  - data/pathway_json/*.json

Outputs (data/KEGG_pathways_filtered_RTK_NRTK/):
  - RTK_or_NRTK_KEGG_pathway_list.json    (manifest: pathways with >=1 RTK or >=1 NRTK)
  - dre#####.json                         (per pathway: rtks, nrtks, rtk_to_nrtk_flow_pairs;
                                           each pair records arrow_kinds and path_edges;
                                           pairs list empty if no RTK->NRTK path on map)
  - RTK_NRTK_KEGG_Flow_Pairs_Compiled.json  (all RTK->NRTK pairs + pathway metadata)

Optional legacy (data/):
  - RTK_NRTK_KEGG_pathway_list.txt / .tsv  (pathways with >=1 RTK or NRTK)
"""

from __future__ import annotations

import csv
import json
import os
import re
import time
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path


def log(msg: str) -> None:
    """Print immediately so progress is visible in terminal / IDE."""
    print(msg, flush=True)


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def save_json(path: Path, obj: object) -> None:
    """Write JSON to disk and flush immediately (safe if run is interrupted)."""
    text = json.dumps(obj, indent=2)
    with path.open("w", encoding="utf-8") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
DATA_DIR = REPO_ROOT / "data"
RTK_CSV = DATA_DIR / "KEGG_Database_TK_List" / "kegg_dre_receptor_tyrosine_kinases_RTK.csv"
NRTK_CSV = DATA_DIR / "KEGG_Database_TK_List" / "kegg_dre_non_receptor_tyrosine_kinases_NRTK.csv"
PATHWAY_DIR = DATA_DIR / "pathway_json"
OUT_FILTERED_DIR = DATA_DIR / "KEGG_pathways_filtered_RTK_NRTK"
OUT_MANIFEST_JSON = OUT_FILTERED_DIR / "RTK_or_NRTK_KEGG_pathway_list.json"
OUT_COMPILED_FLOW_PAIRS = OUT_FILTERED_DIR / "RTK_NRTK_KEGG_Flow_Pairs_Compiled.json"

OUT_TXT = DATA_DIR / "RTK_NRTK_KEGG_pathway_list.txt"
OUT_TSV = DATA_DIR / "RTK_NRTK_KEGG_pathway_list.tsv"

DRE_GENE_RE = re.compile(r"\b(dre:\d+)\b")
PARSE_ARTIFACTS = frozenset(
    {"si", "ephrin", "epidermal", "melanoma", "tyrosine-protein", "muscle", "skeletal"}
)


def norm(s: str) -> str:
    return s.strip().lower()


def is_artifact_symbol(raw: str) -> bool:
    return norm(raw) in PARSE_ARTIFACTS


@dataclass
class TkGene:
    kegg_gene_id: str
    gene_symbol: str
    gene_class: str  # RTK | NRTK
    family: str


def load_tk_genes() -> tuple[dict[str, TkGene], set[str]]:
    """Return mapping dre:ID -> TkGene and set of all TK dre: IDs (non-artifact symbols)."""
    by_id: dict[str, TkGene] = {}
    ids: set[str] = set()

    for path, gene_class in ((RTK_CSV, "RTK"), (NRTK_CSV, "NRTK")):
        with path.open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                raw_sym = row["gene_symbol"].strip()
                if is_artifact_symbol(raw_sym):
                    continue
                gid = row["kegg_gene_id"].strip()
                if not gid.startswith("dre:"):
                    continue
                entry = TkGene(
                    kegg_gene_id=gid,
                    gene_symbol=norm(raw_sym),
                    gene_class=gene_class,
                    family=row.get("family", ""),
                )
                by_id[gid] = entry
                ids.add(gid)

    return by_id, ids


def pathway_gene_ids(data: dict) -> set[str]:
    """Collect all dre: gene IDs referenced in a pathway JSON object."""
    found: set[str] = set()

    for node in data.get("nodes", []):
        name = node.get("name") or ""
        for gid in DRE_GENE_RE.findall(name):
            found.add(gid)

    for reaction in data.get("reactions", []):
        for side in ("substrates", "products"):
            for item in reaction.get(side, []):
                rname = item.get("name") or ""
                for gid in DRE_GENE_RE.findall(rname):
                    found.add(gid)

    return found


@dataclass
class PathwayHit:
    pathway_id: str
    filename: str
    pathway_title: str
    rtk_ids: list[str] = field(default_factory=list)
    nrtk_ids: list[str] = field(default_factory=list)

    def rtk_count(self) -> int:
        return len(self.rtk_ids)

    def nrtk_count(self) -> int:
        return len(self.nrtk_ids)


def analyze_pathway(
    json_path: Path, tk_ids: set[str], tk_by_id: dict[str, TkGene]
) -> PathwayHit | None:
    data = json.loads(json_path.read_text(encoding="utf-8"))
    pathway_id = data.get("pathway_id") or json_path.stem
    title = (
        (data.get("kgml_attributes") or {}).get("title")
        or data.get("pathway_name_from_list")
        or pathway_id
    )

    genes_in_path = pathway_gene_ids(data)
    hits = genes_in_path & tk_ids
    if not hits:
        return None

    rtk_ids: list[str] = []
    nrtk_ids: list[str] = []
    for gid in sorted(hits):
        entry = tk_by_id[gid]
        if entry.gene_class == "RTK":
            rtk_ids.append(gid)
        else:
            nrtk_ids.append(gid)

    return PathwayHit(
        pathway_id=pathway_id,
        filename=json_path.name,
        pathway_title=str(title),
        rtk_ids=rtk_ids,
        nrtk_ids=nrtk_ids,
    )


def write_outputs(hits: list[PathwayHit], tk_by_id: dict[str, TkGene]) -> None:
    log(f"[write] {OUT_TXT.name} and {OUT_TSV.name}...")
    hits = sorted(hits, key=lambda h: h.pathway_id)

    OUT_TXT.write_text(
        "\n".join(h.pathway_id for h in hits) + ("\n" if hits else ""),
        encoding="utf-8",
    )

    with OUT_TSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            [
                "pathway_id",
                "filename",
                "pathway_title",
                "n_rtk",
                "n_nrtk",
                "rtk_kegg_ids",
                "nrtk_kegg_ids",
                "rtk_symbols",
                "nrtk_symbols",
            ]
        )
        for h in hits:
            rtk_syms = sorted({tk_by_id[g].gene_symbol for g in h.rtk_ids})
            nrtk_syms = sorted({tk_by_id[g].gene_symbol for g in h.nrtk_ids})
            w.writerow(
                [
                    h.pathway_id,
                    h.filename,
                    h.pathway_title,
                    len(h.rtk_ids),
                    len(h.nrtk_ids),
                    ";".join(h.rtk_ids),
                    ";".join(h.nrtk_ids),
                    ";".join(rtk_syms),
                    ";".join(nrtk_syms),
                ]
            )


def _pathway_manifest_entry(
    h: PathwayHit, flow_pair_counts: dict[str, int]
) -> dict:
    done = h.pathway_id in flow_pair_counts
    n_pairs = flow_pair_counts.get(h.pathway_id, 0) if done else None
    return {
        "filename": h.filename,
        "pathway_id": h.pathway_id,
        "pathway_title": h.pathway_title,
        "extract_file": f"{h.pathway_id}.json",
        "extract_status": "done" if done else "pending",
        "n_rtk": len(h.rtk_ids),
        "n_nrtk": len(h.nrtk_ids),
        "has_rtk_and_nrtk": bool(h.rtk_ids and h.nrtk_ids),
        "has_rtk_to_nrtk_flow": (n_pairs > 0) if done else None,
        "n_rtk_to_nrtk_flow_pairs": n_pairs,
    }


def _pathway_meta_from_extract(data: dict, extract_path: Path) -> dict:
    """Pathway fields to attach to each compiled flow-pair entry."""
    pathway_id = data.get("pathway_id") or extract_path.stem
    return {
        "pathway_id": pathway_id,
        "pathway_title": data.get("pathway_title") or pathway_id,
        "extract_file": data.get("extract_file") or extract_path.name,
        "source_pathway_json": data.get("source_pathway_json") or f"{pathway_id}.json",
    }


def compile_rtk_nrtk_flow_pairs() -> list[dict]:
    """Collect all rtk_to_nrtk_flow_pairs from per-pathway extract JSONs."""
    compiled: list[dict] = []
    if not OUT_FILTERED_DIR.is_dir():
        raise FileNotFoundError(f"Missing filtered pathway dir: {OUT_FILTERED_DIR}")
    for path in sorted(OUT_FILTERED_DIR.glob("dre*.json")):
        data = load_json(path)
        pairs = data.get("rtk_to_nrtk_flow_pairs") or []
        if not pairs:
            continue
        pathway = _pathway_meta_from_extract(data, path)
        for pair in pairs:
            compiled.append({"pathway": pathway, **pair})
    return compiled


def write_compiled_flow_pairs() -> int:
    pairs = compile_rtk_nrtk_flow_pairs()
    save_json(OUT_COMPILED_FLOW_PAIRS, pairs)
    rel = OUT_COMPILED_FLOW_PAIRS.relative_to(REPO_ROOT)
    log(f"  Compiled RTK->NRTK flow pairs: {len(pairs)} -> {rel}")
    return len(pairs)


def write_manifest_json(
    filtered_hits: list[PathwayHit],
    flow_pair_counts: dict[str, int],
    *,
    run_status: str = "complete",
) -> None:
    """Write manifest JSON; updated after each extract when run_status='in_progress'."""
    OUT_FILTERED_DIR.mkdir(parents=True, exist_ok=True)
    n_done = len(flow_pair_counts)
    n_with_flow = sum(1 for n in flow_pair_counts.values() if n > 0)
    total_pairs = sum(flow_pair_counts.values())

    manifest = {
        "description": (
            "KEGG zebrafish pathways (dre) containing at least one RTK or at least "
            "one NRTK (KEGG BRITE dre01001). Each entry has a matching extract file "
            "in this folder: {pathway_id}.json."
        ),
        "filter": "RTK_or_NRTK",
        "run_status": run_status,
        "extracts_completed": n_done,
        "extracts_total": len(filtered_hits),
        "source_pathway_dir": "data/pathway_json",
        "count": len(filtered_hits),
        "summary": {
            "pathways_with_rtk_to_nrtk_flow": n_with_flow,
            "pathways_without_rtk_to_nrtk_flow": n_done - n_with_flow,
            "total_rtk_to_nrtk_flow_pairs": total_pairs,
        },
        "pathway_files": [h.filename for h in filtered_hits],
        "pathways": [_pathway_manifest_entry(h, flow_pair_counts) for h in filtered_hits],
    }
    save_json(OUT_MANIFEST_JSON, manifest)
    if run_status == "in_progress":
        log(
            f"[manifest] updated ({n_done}/{len(filtered_hits)} extracts done, "
            f"{n_with_flow} with RTK->NRTK flow)"
        )
    else:
        log(
            f"[manifest] final -> {OUT_MANIFEST_JSON.name} ({len(filtered_hits)} pathways, "
            f"{n_with_flow} with RTK->NRTK flows, {total_pairs} total pairs)"
        )


def gene_to_dict(gid: str, tk_by_id: dict[str, TkGene]) -> dict:
    g = tk_by_id[gid]
    return {
        "kegg_gene_id": g.kegg_gene_id,
        "gene_symbol": g.gene_symbol,
        "family": g.family,
        "gene_class": g.gene_class,
    }


# Stable order for arrow labels stored on each flow pair.
ARROW_KIND_ORDER = (
    "activation",
    "expression",
    "phosphorylation",
    "indirect_effect",
    "compound",
    "inhibition",
    "untyped",
)


def edge_arrow_kinds(edge: dict) -> list[str]:
    """Arrow kinds that make this KEGG relation a directed signaling edge.

    Indirect effect uses KEGG's dotted arrow ``..>`` (``-->`` is also accepted).
    Inhibition is kept and labeled, not dropped. Binding and dephosphorylation
    do not qualify an edge on their own. An empty list means the edge is unused.
    """
    subtypes = edge.get("subtypes") or []
    found: set[str] = set()
    if not subtypes:
        if edge.get("relation_type") in ("PPrel", "GErel", "PCrel"):
            found.add("untyped")
    else:
        for st in subtypes:
            name = (st.get("name") or "").lower()
            val = st.get("value") or ""
            if name == "activation" and val == "-->":
                found.add("activation")
            elif name == "expression" and val == "-->":
                found.add("expression")
            elif name == "indirect effect" and val in ("..>", "-->"):
                found.add("indirect_effect")
            elif name == "phosphorylation" and val in ("+p", "-->"):
                found.add("phosphorylation")
            elif name == "compound":
                found.add("compound")
            elif name == "inhibition" and val in ("--|", "-|"):
                found.add("inhibition")
    return [kind for kind in ARROW_KIND_ORDER if kind in found]


def is_forward_flow_edge(edge: dict) -> bool:
    """True when the relation is a directed signaling edge (source -> target)."""
    return bool(edge_arrow_kinds(edge))


def resolve_entry_tk_sets(
    entry_id: str,
    nodes_by_id: dict[str, dict],
    tk_by_id: dict[str, TkGene],
    memo: dict[str, tuple[list[str], list[str]]],
) -> tuple[list[str], list[str]]:
    if entry_id in memo:
        return memo[entry_id]

    node = nodes_by_id.get(entry_id)
    if node is None:
        memo[entry_id] = ([], [])
        return memo[entry_id]

    rtk: set[str] = set()
    nrtk: set[str] = set()
    ntype = node.get("type", "")

    if ntype == "group":
        for comp in node.get("components") or []:
            cr, cn = resolve_entry_tk_sets(
                comp["entry_id"], nodes_by_id, tk_by_id, memo
            )
            rtk.update(cr)
            nrtk.update(cn)
    elif ntype == "gene":
        for gid in DRE_GENE_RE.findall(node.get("name") or ""):
            entry = tk_by_id.get(gid)
            if entry is None:
                continue
            if entry.gene_class == "RTK":
                rtk.add(gid)
            else:
                nrtk.add(gid)

    out = (sorted(rtk), sorted(nrtk))
    memo[entry_id] = out
    return out


def build_forward_adjacency(
    data: dict,
) -> tuple[dict[str, list[str]], dict[tuple[str, str], list[str]]]:
    """Directed signaling graph plus the arrow kinds on each source -> target link."""
    kinds_by_edge: dict[tuple[str, str], set[str]] = {}
    for edge in data.get("edges") or []:
        kinds = edge_arrow_kinds(edge)
        if not kinds:
            continue
        src = edge.get("source_entry_id")
        tgt = edge.get("target_entry_id")
        if not src or not tgt:
            continue
        kinds_by_edge.setdefault((src, tgt), set()).update(kinds)
    adj: dict[str, set[str]] = {}
    labeled: dict[tuple[str, str], list[str]] = {}
    for (src, tgt), kinds in kinds_by_edge.items():
        adj.setdefault(src, set()).add(tgt)
        labeled[(src, tgt)] = [kind for kind in ARROW_KIND_ORDER if kind in kinds]
    return {k: sorted(v) for k, v in adj.items()}, labeled


def _path_edges(
    path_ids: list[str], kinds_by_edge: dict[tuple[str, str], list[str]]
) -> list[dict]:
    hops: list[dict] = []
    for src, tgt in zip(path_ids, path_ids[1:]):
        hops.append(
            {
                "source_entry_id": src,
                "target_entry_id": tgt,
                "arrow_kinds": kinds_by_edge.get((src, tgt), []),
            }
        )
    return hops


def _path_arrow_kinds(hops: list[dict]) -> list[str]:
    found = {kind for hop in hops for kind in hop["arrow_kinds"]}
    return [kind for kind in ARROW_KIND_ORDER if kind in found]


def _path_from_parent(end: str, parent: dict[str, str | None]) -> list[str]:
    path: list[str] = []
    cur: str | None = end
    while cur is not None:
        path.append(cur)
        cur = parent.get(cur)
    path.reverse()
    return path


def find_rtk_to_nrtk_flow_pairs(
    data: dict,
    tk_by_id: dict[str, TkGene],
    pathway_id: str = "",
    verbose: bool = False,
) -> list[dict]:
    """
    Directed reachability on KEGG signaling edges: RTK gene -> NRTK gene.
    Keeps the shortest path per (RTK, NRTK) pair and records the arrow
    kind on each hop (activation, indirect_effect, inhibition, and so on).
    """
    nodes_by_id = {n["entry_id"]: n for n in data.get("nodes") or [] if n.get("entry_id")}
    memo: dict[str, tuple[list[str], list[str]]] = {}
    entry_rtk: dict[str, list[str]] = {}
    entry_nrtk: dict[str, list[str]] = {}

    for eid in nodes_by_id:
        rtk, nrtk = resolve_entry_tk_sets(eid, nodes_by_id, tk_by_id, memo)
        if rtk:
            entry_rtk[eid] = rtk
        if nrtk:
            entry_nrtk[eid] = nrtk

    if not entry_rtk or not entry_nrtk:
        if verbose:
            log(
                f"    {pathway_id}: no RTK->NRTK flow search "
                f"(rtk_entries={len(entry_rtk)} nrtk_entries={len(entry_nrtk)})"
            )
        return []

    adj, kinds_by_edge = build_forward_adjacency(data)
    if verbose:
        log(
            f"    {pathway_id}: nodes={len(nodes_by_id)} forward_edges="
            f"{sum(len(v) for v in adj.values())} rtk_entries={len(entry_rtk)} "
            f"nrtk_entries={len(entry_nrtk)}"
        )

    best: dict[tuple[str, str], dict] = {}
    starts = list(entry_rtk.keys())
    n_starts = len(starts)

    for si, start in enumerate(starts, 1):
        if verbose and (n_starts > 1 or si == 1):
            log(f"    {pathway_id}: BFS from RTK entry {si}/{n_starts} (id={start})")

        parent: dict[str, str | None] = {start: None}
        queue: deque[tuple[str, int]] = deque([(start, 0)])
        visited: dict[str, int] = {start: 0}

        while queue:
            node, depth = queue.popleft()
            for nbr in adj.get(node, []):
                nd = depth + 1
                if nbr in visited and visited[nbr] <= nd:
                    continue
                visited[nbr] = nd
                parent[nbr] = node

                if nbr in entry_nrtk:
                    path_ids = _path_from_parent(nbr, parent)
                    for rtk_gid in entry_rtk[start]:
                        for nrtk_gid in entry_nrtk[nbr]:
                            key = (rtk_gid, nrtk_gid)
                            prev = best.get(key)
                            if prev is None or nd < prev["path_length"]:
                                hops = _path_edges(path_ids, kinds_by_edge)
                                best[key] = {
                                    "rtk": gene_to_dict(rtk_gid, tk_by_id),
                                    "nrtk": gene_to_dict(nrtk_gid, tk_by_id),
                                    "path_length": nd,
                                    "path_entry_ids": path_ids,
                                    "arrow_kinds": _path_arrow_kinds(hops),
                                    "path_edges": hops,
                                }

                queue.append((nbr, nd))

    return sorted(
        best.values(),
        key=lambda p: (p["rtk"]["gene_symbol"], p["nrtk"]["gene_symbol"], p["path_length"]),
    )


def build_pathway_extract(
    data: dict, hit: PathwayHit, tk_by_id: dict[str, TkGene], verbose: bool = False
) -> dict:
    rtks = [gene_to_dict(g, tk_by_id) for g in sorted(hit.rtk_ids)]
    nrtks = [gene_to_dict(g, tk_by_id) for g in sorted(hit.nrtk_ids)]
    pairs = find_rtk_to_nrtk_flow_pairs(
        data, tk_by_id, pathway_id=hit.pathway_id, verbose=verbose
    )

    return {
        "pathway_id": hit.pathway_id,
        "pathway_title": hit.pathway_title,
        "source_pathway_json": hit.filename,
        "rtks": rtks,
        "nrtks": nrtks,
        "rtk_to_nrtk_flow_pairs": pairs,
    }


def write_pathway_extracts(
    filtered_hits: list[PathwayHit], tk_by_id: dict[str, TkGene]
) -> dict[str, int]:
    """Write each extract JSON as soon as that pathway finishes; refresh manifest."""
    OUT_FILTERED_DIR.mkdir(parents=True, exist_ok=True)
    n = len(filtered_hits)
    flow_pair_counts: dict[str, int] = {}
    log(f"[extract] Writing {n} pathway extract JSON files to {OUT_FILTERED_DIR}")
    write_manifest_json(filtered_hits, flow_pair_counts, run_status="in_progress")

    for i, hit in enumerate(filtered_hits, 1):
        t0 = time.perf_counter()
        log(f"[extract] {i}/{n} {hit.filename} - loading...")
        src = PATHWAY_DIR / hit.filename
        data = json.loads(src.read_text(encoding="utf-8"))
        log(f"[extract] {i}/{n} {hit.pathway_id} - computing RTK->NRTK flows...")
        extract = build_pathway_extract(data, hit, tk_by_id, verbose=False)
        extract["extract_file"] = f"{hit.pathway_id}.json"
        n_pairs = len(extract["rtk_to_nrtk_flow_pairs"])
        out_path = OUT_FILTERED_DIR / f"{hit.pathway_id}.json"
        save_json(out_path, extract)
        flow_pair_counts[hit.pathway_id] = n_pairs
        elapsed = time.perf_counter() - t0
        log(
            f"[extract] {i}/{n} SAVED {out_path.name} - "
            f"RTK={len(extract['rtks'])} NRTK={len(extract['nrtks'])} "
            f"flow_pairs={n_pairs} ({elapsed:.1f}s)"
        )
        write_manifest_json(filtered_hits, flow_pair_counts, run_status="in_progress")

    log(f"[extract] Finished - {n} extract files in {OUT_FILTERED_DIR}")
    return flow_pair_counts


def main() -> None:
    t_start = time.perf_counter()
    log("=" * 60)
    log("RTK_NRTK_KEGG_Pathway_Filter - starting")
    log("=" * 60)

    if not PATHWAY_DIR.is_dir():
        raise FileNotFoundError(f"Pathway directory not found: {PATHWAY_DIR}")
    if not RTK_CSV.is_file() or not NRTK_CSV.is_file():
        raise FileNotFoundError("KEGG RTK/NRTK CSV files missing under data/KEGG_Database_TK_List/")

    log("[1/4] Loading KEGG RTK/NRTK gene lists...")
    tk_by_id, tk_ids = load_tk_genes()
    log(f"      Loaded {len(tk_ids)} TK gene IDs (RTK + NRTK)")

    json_files = sorted(PATHWAY_DIR.glob("*.json"))
    if not json_files:
        raise FileNotFoundError(f"No JSON files in {PATHWAY_DIR}")

    total = len(json_files)
    log(f"[2/4] Scanning {total} pathway JSON files in {PATHWAY_DIR.name}/ ...")

    hits: list[PathwayHit] = []
    skipped = 0
    both_count = 0

    for i, jpath in enumerate(json_files, 1):
        try:
            hit = analyze_pathway(jpath, tk_ids, tk_by_id)
        except (json.JSONDecodeError, OSError) as e:
            log(f"      [scan] {i}/{total} {jpath.name} -> ERROR: {e}")
            skipped += 1
            continue
        if hit:
            hits.append(hit)
            if hit.rtk_ids and hit.nrtk_ids:
                both_count += 1
            log(
                f"      [scan] {i}/{total} {jpath.name} -> "
                f"RTK={len(hit.rtk_ids)} NRTK={len(hit.nrtk_ids)}"
            )
        else:
            log(f"      [scan] {i}/{total} {jpath.name} -> no RTK/NRTK")

    log(
        f"      Scan complete: {len(hits)} with RTK or NRTK, "
        f"{both_count} with RTK and NRTK, {skipped} skipped"
    )

    log("[3/4] Writing legacy RTK-or-NRTK lists (data/)...")
    write_outputs(hits, tk_by_id)
    filtered_hits = sorted(hits, key=lambda h: h.pathway_id)
    both_count = sum(1 for h in filtered_hits if h.rtk_ids and h.nrtk_ids)

    log(f"[4/4] Filtered outputs -> {OUT_FILTERED_DIR.name}/ ({len(filtered_hits)} pathways)")
    flow_pair_counts = write_pathway_extracts(filtered_hits, tk_by_id)
    write_manifest_json(filtered_hits, flow_pair_counts, run_status="complete")
    write_compiled_flow_pairs()

    elapsed = time.perf_counter() - t_start
    log("=" * 60)
    log("Summary")
    log(f"  TK gene IDs: {len(tk_ids)}")
    log(f"  Pathways scanned: {total}")
    log(f"  Pathways with RTK or NRTK: {len(hits)}")
    log(f"  Pathways with RTK and NRTK on map: {both_count}")
    log(f"  Pathways with >=1 RTK->NRTK flow pair: {sum(1 for n in flow_pair_counts.values() if n > 0)}")
    log(f"  Total RTK->NRTK flow pairs (all pathways): {sum(flow_pair_counts.values())}")
    log(f"  Extract JSON files written: {len(filtered_hits)}")
    log(f"  Pathways without RTK/NRTK: {total - len(hits) - skipped}")
    if skipped:
        log(f"  Skipped (errors): {skipped}")
    log(f"  Filtered folder: {OUT_FILTERED_DIR}")
    log(f"  Manifest: {OUT_MANIFEST_JSON.name}")
    log(f"  Compiled flow pairs: {OUT_COMPILED_FLOW_PAIRS.name}")
    log(f"  Total time: {elapsed:.1f}s")
    log("=" * 60)
    log("Done.")


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1 and sys.argv[1] == "--compile-flow-pairs":
        n = write_compiled_flow_pairs()
        log(f"Done. Wrote {n} flow pair entries.")
    else:
        main()
