"""
Build a cross-source RTK / NRTK gene mapping JSON for zebrafish (Danio rerio).

Sources integrated
--------------------
1. KEGG Brite dre01001 lists (local CSVs)
2. Curated pipeline lists (RTK_NRTK_CuratedLists_ChallaAndSur2023_Gaps.md)
3. Sur2023 / DanioCell matrix row names (GSE223922_Sur2023_counts_rows_genes.txt)
4. ZFIN gene.txt download (symbol, ZFIN ID, Entrez)
5. Ensembl BioMart drerio_gene_ensembl (Entrez, synonyms, coordinates, paralogs, human orthologs)
6. org.Dr.eg.db (optional, via R/AnnotationDbi when Rscript + package are available)

Output
------
data/RTK_NRTK_Gene_Mapping/rtk_nrtk_gene_mapping.json

Usage
-----
python RTK_NRTK_List_Mapping_From_Multiple_Sources.py
python RTK_NRTK_List_Mapping_From_Multiple_Sources.py --refresh   # re-download ZFIN cache
python RTK_NRTK_List_Mapping_From_Multiple_Sources.py --no-network  # local files only
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = SCRIPT_DIR.parent / "data"
OUT_DIR = DATA_DIR / "RTK_NRTK_Gene_Mapping"
CACHE_DIR = OUT_DIR / "cache"
OUT_JSON = OUT_DIR / "rtk_nrtk_gene_mapping.json"

KEGG_RTK_CSV = DATA_DIR / "KEGG_Database_TK_List" / "kegg_dre_receptor_tyrosine_kinases_RTK.csv"
KEGG_NRTK_CSV = DATA_DIR / "KEGG_Database_TK_List" / "kegg_dre_non_receptor_tyrosine_kinases_NRTK.csv"
CURATED_MD = SCRIPT_DIR / "RTK_NRTK_CuratedLists_ChallaAndSur2023_Gaps.md"
SUR_GENE_PATH = SCRIPT_DIR.parent / "data" / "daniocell" / "GSE223922_Sur2023_counts_rows_genes.txt"
DELTAP_PIPELINE = DATA_DIR / "RTK_NRTK_Gene_Mapping_Inputs" / "RTK_NRTK_DeltaP_2026_4_29.py"

ZFIN_GENE_URL = "https://zfin.org/downloads/gene.txt"
BIOMART_URL = "https://www.ensembl.org/biomart/martservice"
ENSEMBL_LOOKUP_URL = "https://rest.ensembl.org/lookup/symbol/danio_rerio/{symbol}"

ZFIN_ACC_RE = re.compile(r"ZDB-GENE-\d+-\d+", re.IGNORECASE)
SI_CLONE_RE = re.compile(r"si:[^\s;,]+", re.IGNORECASE)
KEGG_DRE_RE = re.compile(r"^dre:(\d+)$", re.IGNORECASE)

MANUAL_ALIASES = {
    "tie2": "tek",
    "erbb4": "erbb4a",
    "ephb3": "ephb3b",  # chr22 (ZFIN ephb3b); ephb3a is on chr2
    # High-confidence unresolved-seed fixes (see RTK_NRTK_List_Mapping_From_Multiple_Sources.md)
    "ackb": "tnk2b",
    "axla": "axl",
    "axlb": "axl",
    "cska": "csk",
    "cskb": "csk",
    "mertkb": "mertka",
}

# Records identified by hand, keyed by DanioCell row name. Applied after the
# automatic lookup, which cannot match these names.
#
# ERBB4: the matrix has two rows for one gene, si:ch73-383l1.1. `ERBB4` holds only
# Drop-seq cells (3-12 hpf) and `ERBB4 (1 of many)` only 10x cells (14-120 hpf).
# The second row is listed so the screen reads both; with the first row alone the
# gene is untested after 12 hpf. The KEGG list has this gene with its symbol cut to
# "si", so it is dropped as a parse artifact. Evidence and the reasons for combining
# the rows: docs/Gene_Identity_ERBB4_and_ephb3b.md.
MANUAL_ANNOTATIONS = {
    "ERBB4": {
        "identifiers": {
            "ensembl_gene_id": "ENSDARG00000090408",
            "entrez_gene_id": ["101885162"],
            "zfin_id": ["ZDB-GENE-121214-64"],
            "kegg_gene_id": ["dre:101885162"],
            "sur2023_additional_rows": ["ERBB4 (1 of many)"],
        },
        "kegg_families": ["EGFR family [OT]"],
    },
}

# Pipeline / KEGG symbols that are parse artifacts or absent from zebrafish annotation.
# Excluded at seed ingest (not emitted as gene records).
SEED_EXCLUDE = frozenset({
    "epidermal",
    "melanoma",
    "tyrosine-protein",
    "egfrb",
    "styk1c",
})

KEGG_PARSE_ARTIFACTS = frozenset({
    "si",
    "ephrin",
    "epidermal",
    "melanoma",
    "tyrosine-protein",
})


def is_excluded_seed(symbol: str) -> bool:
    """True if symbol should not become a seed bucket."""
    if not symbol:
        return True
    primary = norm_symbol(primary_token(symbol))
    return norm_symbol(symbol) in SEED_EXCLUDE or primary in SEED_EXCLUDE


def manual_alias_target(symbol: str) -> str:
    """Return MANUAL_ALIASES target for symbol, trying normalized and raw forms."""
    return MANUAL_ALIASES.get(norm_symbol(symbol), MANUAL_ALIASES.get(symbol, ""))


def entrez_ids_from_kegg(kegg_gene_ids: list[str]) -> set[str]:
    """Extract NCBI Entrez IDs embedded in KEGG dre:##### gene IDs."""
    out: set[str] = set()
    for kid in kegg_gene_ids:
        match = KEGG_DRE_RE.match(kid.strip())
        if match:
            out.add(match.group(1))
    return out


def kegg_sur_symbol_consensus(entry: SeedGene, sur_name: str | None) -> bool:
    """True when a Sur2023 row name matches a KEGG Brite gene_symbol."""
    if not sur_name or not entry.kegg_entries:
        return False
    sur_norm = norm_symbol(sur_name)
    return any(
        norm_symbol(k.get("gene_symbol", "")) == sur_norm
        for k in entry.kegg_entries
        if k.get("gene_symbol")
    )


def normalize_and_filter_seeds(seeds: dict[str, SeedGene]) -> dict[str, SeedGene]:
    """
    Drop excluded symbols and collapse parenthetical duplicate keys
    (e.g. mertkb (CU570987.1-201) -> mertkb).
    """
    filtered: dict[str, SeedGene] = {}
    for key, entry in seeds.items():
        if is_excluded_seed(key):
            continue
        if any(is_excluded_seed(s) for s in entry.query_symbols):
            entry.query_symbols = {s for s in entry.query_symbols if not is_excluded_seed(s)}
            if not entry.query_symbols and not entry.kegg_entries:
                continue
        canon_key = norm_symbol(primary_token(key))
        if is_excluded_seed(canon_key):
            continue
        if canon_key not in filtered:
            filtered[canon_key] = SeedGene(
                gene_class=entry.gene_class,
                query_symbols=set(entry.query_symbols),
                pipeline_strings=set(entry.pipeline_strings),
                kegg_entries=list(entry.kegg_entries),
                sur_resolved_name=entry.sur_resolved_name,
                sur_missing=entry.sur_missing,
                sources=set(entry.sources),
            )
        else:
            dst = filtered[canon_key]
            dst.query_symbols |= entry.query_symbols
            dst.pipeline_strings |= entry.pipeline_strings
            dst.kegg_entries.extend(entry.kegg_entries)
            dst.sources |= entry.sources
            if entry.sur_resolved_name and not dst.sur_resolved_name:
                dst.sur_resolved_name = entry.sur_resolved_name
            dst.sur_missing = dst.sur_missing and entry.sur_missing
            if entry.gene_class in {"RTK", "NRTK"}:
                dst.gene_class = entry.gene_class
    return filtered


@dataclass
class SeedGene:
    gene_class: str  # RTK | NRTK | unknown
    query_symbols: set[str] = field(default_factory=set)
    pipeline_strings: set[str] = field(default_factory=set)
    kegg_entries: list[dict] = field(default_factory=list)
    sur_resolved_name: str | None = None
    sur_missing: bool = False
    sources: set[str] = field(default_factory=set)


def norm_symbol(value: str) -> str:
    return str(value).strip().lower()


def primary_token(value: str) -> str:
    text = str(value).strip()
    if "(" in text:
        text = text.split("(", 1)[0].strip()
    return text


def unique_sorted(values: set[str]) -> list[str]:
    return sorted(values, key=lambda x: (x.lower(), x))


def download_file(url: str, dest: Path, refresh: bool) -> None:
    if dest.exists() and not refresh:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "rtk-nrtk-mapping/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp:
        dest.write_bytes(resp.read())


def load_sur_gene_names() -> tuple[list[str], dict[str, str], dict[str, str]]:
    if not SUR_GENE_PATH.exists():
        return [], {}, {}
    names = SUR_GENE_PATH.read_text(encoding="utf-8").splitlines()
    exact = {n: n for n in names}
    lower = {n.lower(): n for n in names}
    return names, exact, lower


def resolve_sur_name(query: str, exact: dict[str, str], lower: dict[str, str]) -> str | None:
    if query in exact:
        return exact[query]
    lq = query.lower()
    if lq in lower:
        return lower[lq]
    base = primary_token(query)
    if base in exact:
        return exact[base]
    if base.lower() in lower:
        return lower[base.lower()]
    return None


def sur_rows_differ(left: str | None, right: str | None) -> bool:
    """True when both names are DanioCell rows and they are not the same row."""
    return bool(left and right and left != right)


def repair_kegg_symbol(raw_symbol: str, description: str) -> tuple[str, list[str]]:
    """Repair KEGG CSV symbols split on commas (e.g. si:ch73-340m8.2)."""
    alt: list[str] = []
    sym = raw_symbol.strip()
    desc = description or ""
    si = SI_CLONE_RE.search(sym) or SI_CLONE_RE.search(desc)
    if si:
        sym = si.group(0).lower()
        alt.append(sym)
    if sym in KEGG_PARSE_ARTIFACTS:
        if "epha10" in desc.lower():
            sym = "epha10"
            alt.append("epha10")
        else:
            return "", alt
    if is_excluded_seed(sym):
        return "", alt
    return sym, unique_sorted(set(alt))


def load_kegg_seeds() -> dict[str, SeedGene]:
    seeds: dict[str, SeedGene] = {}

    def ingest(path: Path, gene_class: str) -> None:
        if not path.exists():
            return
        with path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                sym, _ = repair_kegg_symbol(
                    row.get("gene_symbol", ""),
                    row.get("description", ""),
                )
                if not sym or is_excluded_seed(sym):
                    continue
                key = norm_symbol(sym)
                entry = seeds.setdefault(
                    key,
                    SeedGene(gene_class=gene_class, sources={"kegg"}),
                )
                entry.gene_class = gene_class
                entry.query_symbols.add(sym)
                entry.sources.add("kegg")
                entry.kegg_entries.append(
                    {
                        "kegg_gene_id": row.get("kegg_gene_id", ""),
                        "gene_symbol": sym,
                        "raw_gene_symbol": row.get("gene_symbol", ""),
                        "family": row.get("family", ""),
                        "description": (row.get("description") or "")[:240],
                    }
                )

    ingest(KEGG_RTK_CSV, "RTK")
    ingest(KEGG_NRTK_CSV, "NRTK")
    return seeds


def parse_curated_md(path: Path) -> dict[str, SeedGene]:
    if not path.exists():
        return {}
    text = path.read_text(encoding="utf-8")
    seeds: dict[str, SeedGene] = {}
    section: str | None = None

    for line in text.splitlines():
        if line.startswith("## 1."):
            section = "RTK"
            continue
        if line.startswith("## 2."):
            section = "NRTK"
            continue
        if line.startswith("## 3."):
            break
        m = re.match(
            r"^\|\s*\d+\s*\|\s*`([^`]+)`\s*\|\s*`?([^`|*][^`|]*)`?\s*\|",
            line,
        )
        if not m or section is None:
            continue
        pipeline = m.group(1).strip()
        sur_cell = m.group(2).strip()
        if is_excluded_seed(pipeline):
            continue
        missing = sur_cell.startswith("*missing")
        sur_name = None if missing else sur_cell.strip("`")

        for token in {pipeline, primary_token(pipeline), sur_name or ""}:
            if not token:
                continue
            key = norm_symbol(token)
            entry = seeds.setdefault(
                key,
                SeedGene(gene_class=section, sources={"pipeline_curated"}),
            )
            entry.gene_class = section
            entry.pipeline_strings.add(pipeline)
            entry.query_symbols.add(primary_token(pipeline))
            entry.sources.add("pipeline_curated")
            if missing:
                entry.sur_missing = True
            else:
                entry.sur_resolved_name = sur_name
                entry.query_symbols.add(sur_name)

    return seeds


def parse_deltap_lists(path: Path) -> dict[str, SeedGene]:
    if not path.exists():
        return {}
    text = path.read_text(encoding="utf-8")
    seeds: dict[str, SeedGene] = {}

    def grab_list(name: str, gene_class: str) -> list[str]:
        items: list[str] = []
        mode = False
        for line in text.splitlines():
            if line.startswith(name):
                mode = True
                continue
            if mode and line.strip() == "]":
                break
            if mode and line.strip().startswith('"'):
                items.append(eval(line.strip().rstrip(",")))  # noqa: S307 - trusted local file
        return items

    for gene_class, items in (
        ("RTK", grab_list("RECEPTOR_TKS", "RTK")),
        ("NRTK", grab_list("NONRECEPTOR_TKS", "NRTK")),
    ):
        for pipeline in items:
            if is_excluded_seed(pipeline):
                continue
            key = norm_symbol(primary_token(pipeline))
            entry = seeds.setdefault(
                key,
                SeedGene(gene_class=gene_class, sources={"pipeline_python"}),
            )
            entry.gene_class = gene_class
            entry.pipeline_strings.add(pipeline)
            entry.query_symbols.add(primary_token(pipeline))
            entry.sources.add("pipeline_python")
    return seeds


def merge_seeds(*maps: dict[str, SeedGene]) -> dict[str, SeedGene]:
    merged: dict[str, SeedGene] = {}
    for src in maps:
        for key, entry in src.items():
            if key not in merged:
                merged[key] = SeedGene(
                    gene_class=entry.gene_class,
                    query_symbols=set(entry.query_symbols),
                    pipeline_strings=set(entry.pipeline_strings),
                    kegg_entries=list(entry.kegg_entries),
                    sur_resolved_name=entry.sur_resolved_name,
                    sur_missing=entry.sur_missing,
                    sources=set(entry.sources),
                )
                continue
            dst = merged[key]
            if dst.gene_class == "unknown" and entry.gene_class != "unknown":
                dst.gene_class = entry.gene_class
            dst.query_symbols |= entry.query_symbols
            dst.pipeline_strings |= entry.pipeline_strings
            dst.kegg_entries.extend(entry.kegg_entries)
            dst.sources |= entry.sources
            if entry.sur_resolved_name:
                dst.sur_resolved_name = entry.sur_resolved_name
            dst.sur_missing = dst.sur_missing and entry.sur_missing
    return merged


def collect_query_symbols(seeds: dict[str, SeedGene]) -> list[str]:
    symbols: set[str] = set()
    for entry in seeds.values():
        symbols |= entry.query_symbols
        for kegg in entry.kegg_entries:
            if kegg.get("gene_symbol"):
                symbols.add(kegg["gene_symbol"])
        if entry.sur_resolved_name:
            symbols.add(entry.sur_resolved_name)
    for alias_from, alias_to in MANUAL_ALIASES.items():
        if alias_from in {norm_symbol(s) for s in symbols}:
            symbols.add(alias_to)
    return unique_sorted({s for s in symbols if s})


def load_zfin_genes(cache_path: Path) -> dict[str, dict]:
    by_symbol: dict[str, dict] = {}
    if not cache_path.exists():
        return by_symbol
    for line in cache_path.read_text(encoding="utf-8").splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 4:
            continue
        zfin_id, _so, symbol, entrez = parts[0], parts[1], parts[2], parts[3]
        if not symbol:
            continue
        rec = {
            "zfin_id": zfin_id,
            "symbol": symbol,
            "entrez_gene_id": entrez if entrez else None,
        }
        by_symbol[norm_symbol(symbol)] = rec
        if SI_CLONE_RE.fullmatch(symbol):
            by_symbol[norm_symbol(symbol)] = rec
    return by_symbol


def biomart_query(query_xml: str) -> list[dict[str, str]]:
    url = BIOMART_URL + "?" + urllib.parse.urlencode({"query": query_xml})
    req = urllib.request.Request(url, headers={"User-Agent": "rtk-nrtk-mapping/1.0"})
    with urllib.request.urlopen(req, timeout=240) as resp:
        body = resp.read().decode("utf-8")
    if body.startswith("Query ERROR"):
        raise RuntimeError(body.strip())
    lines = body.strip().splitlines()
    if not lines:
        return []
    headers = lines[0].split("\t")
    rows: list[dict[str, str]] = []
    for line in lines[1:]:
        if not line.strip():
            continue
        values = line.split("\t")
        rows.append({headers[i]: values[i] if i < len(values) else "" for i in range(len(headers))})
    return rows


def chunked(values: list[str], size: int) -> list[list[str]]:
    return [values[i : i + size] for i in range(0, len(values), size)]


def fetch_ensembl_biomart(symbols: list[str]) -> tuple[dict[str, dict], dict[str, list[dict]], dict[str, list[dict]]]:
    basic_by_symbol: dict[str, dict] = {}
    paralogs_by_symbol: dict[str, list[dict]] = defaultdict(list)
    human_by_symbol: dict[str, list[dict]] = defaultdict(list)

    for batch in chunked(symbols, 80):
        joined = ",".join(batch)
        basic_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6">
  <Dataset name="drerio_gene_ensembl" interface="default">
    <Filter name="external_gene_name" value="{joined}"/>
    <Attribute name="ensembl_gene_id"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="entrezgene_id"/>
    <Attribute name="description"/>
    <Attribute name="external_synonym"/>
    <Attribute name="chromosome_name"/>
    <Attribute name="start_position"/>
    <Attribute name="end_position"/>
    <Attribute name="gene_biotype"/>
  </Dataset>
</Query>"""
        for row in biomart_query(basic_xml):
            sym = row.get("Gene name") or row.get("external_gene_name") or ""
            if not sym:
                continue
            key = norm_symbol(sym)
            bucket = basic_by_symbol.setdefault(key, {
                "ensembl_gene_id": row.get("Gene stable ID", ""),
                "symbol": sym,
                "entrez_gene_id": row.get("NCBI gene (formerly Entrezgene) ID", ""),
                "description": row.get("Gene description", ""),
                "synonyms": set(),
                "chromosome": row.get("Chromosome/scaffold name", ""),
                "start": row.get("Gene start (bp)", ""),
                "end": row.get("Gene end (bp)", ""),
                "biotype": row.get("Gene type", "") or row.get("gene_biotype", ""),
                "zfin_accessions": set(),
            })
            synonym = row.get("Gene Synonym", "").strip()
            if synonym:
                bucket["synonyms"].add(synonym)
            zfin_match = ZFIN_ACC_RE.search(bucket["description"])
            if zfin_match:
                bucket["zfin_accessions"].add(zfin_match.group(0))
        time.sleep(0.3)

        paralog_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6">
  <Dataset name="drerio_gene_ensembl" interface="default">
    <Filter name="external_gene_name" value="{joined}"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="drerio_paralog_associated_gene_name"/>
    <Attribute name="drerio_paralog_orthology_type"/>
    <Attribute name="drerio_paralog_perc_id"/>
  </Dataset>
</Query>"""
        for row in biomart_query(paralog_xml):
            sym = row.get("Gene name") or row.get("external_gene_name") or ""
            paralog = row.get("Zebrafish paralogue associated gene name", "").strip()
            if sym and paralog:
                paralogs_by_symbol[norm_symbol(sym)].append(
                    {
                        "symbol": paralog,
                        "orthology_type": row.get("Zebrafish paralogue homology type", ""),
                        "percent_identity": row.get(
                            "Paralogue %id. target Zebrafish gene identical to query gene", ""
                        ),
                    }
                )
        time.sleep(0.3)

        human_xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6">
  <Dataset name="drerio_gene_ensembl" interface="default">
    <Filter name="external_gene_name" value="{joined}"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="hsapiens_homolog_associated_gene_name"/>
    <Attribute name="hsapiens_homolog_orthology_type"/>
    <Attribute name="hsapiens_homolog_ensembl_gene"/>
  </Dataset>
</Query>"""
        for row in biomart_query(human_xml):
            sym = row.get("Gene name") or row.get("external_gene_name") or ""
            human = row.get("Human gene name", "").strip()
            if sym and human:
                human_by_symbol[norm_symbol(sym)].append(
                    {
                        "symbol": human,
                        "orthology_type": row.get("Human homology type", ""),
                        "ensembl_gene_id": row.get("Human gene stable ID", ""),
                    }
                )
        time.sleep(0.3)

    return basic_by_symbol, paralogs_by_symbol, human_by_symbol


def fetch_org_dr_eg_db(symbols: list[str]) -> dict[str, dict]:
    """
    Optional org.Dr.eg.db lookup via R AnnotationDbi.
    Returns mapping keyed by lowercase SYMBOL with ENTREZID, ENSEMBL, UNIPROT, ALIAS.
    """
    rscript = shutil.which("Rscript")
    if not rscript:
        return {}

    r_code = r"""
args <- commandArgs(trailingOnly = TRUE)
symbols <- strsplit(args[1], "\t")[[1]]
out_path <- args[2]
suppressPackageStartupMessages({
  if (!requireNamespace("org.Dr.eg.db", quietly = TRUE)) {
    writeLines("{}", out_path)
    quit(save = "no", status = 0)
  }
  library(org.Dr.eg.db)
  library(AnnotationDbi)
})
cols <- c("ENTREZID", "ENSEMBL", "UNIPROT", "ALIAS", "GENENAME")
res <- suppressMessages(select(org.Dr.eg.db, keys = unique(symbols), keytype = "SYMBOL", columns = cols))
if (nrow(res) == 0) {
  writeLines("{}", out_path)
} else {
  split_rows <- split(res, res$SYMBOL)
  out <- lapply(names(split_rows), function(sym) {
    rows <- split_rows[[sym]]
    list(
      SYMBOL = sym,
      ENTREZID = unique(na.omit(rows$ENTREZID)),
      ENSEMBL = unique(na.omit(rows$ENSEMBL)),
      UNIPROT = unique(na.omit(rows$UNIPROT)),
      ALIAS = unique(na.omit(unlist(strsplit(paste(rows$ALIAS, collapse = ","), ",")))),
      GENENAME = unique(na.omit(rows$GENENAME))
    )
  })
  names(out) <- tolower(names(split_rows))
  jsonlite::write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
}
"""
    tmp_r = CACHE_DIR / "_org_dr_eg_db_lookup.R"
    tmp_json = CACHE_DIR / "_org_dr_eg_db_lookup.json"
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    tmp_r.write_text(r_code, encoding="utf-8")
    try:
        subprocess.run(
            [rscript, str(tmp_r), "\t".join(symbols), str(tmp_json)],
            check=False,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if tmp_json.exists() and tmp_json.stat().st_size > 2:
            payload = json.loads(tmp_json.read_text(encoding="utf-8"))
            if isinstance(payload, dict):
                return payload
    except (subprocess.SubprocessError, json.JSONDecodeError, OSError):
        pass
    return {}


def ensembl_rest_lookup(symbol: str) -> dict | None:
    url = ENSEMBL_LOOKUP_URL.format(symbol=urllib.parse.quote(symbol))
    req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            return json.loads(resp.read())
    except Exception:
        return None


def choose_canonical_symbol(entry: SeedGene, ensembl: dict | None, zfin: dict | None) -> str:
    if ensembl and ensembl.get("symbol"):
        return ensembl["symbol"]
    if entry.sur_resolved_name:
        return entry.sur_resolved_name
    if zfin and zfin.get("symbol"):
        return zfin["symbol"]
    if entry.kegg_entries:
        return entry.kegg_entries[0]["gene_symbol"]
    if entry.query_symbols:
        return sorted(entry.query_symbols, key=lambda x: x.lower())[0]
    return "unknown"


def _union_texts(left: list[str], right: list[str]) -> list[str]:
    return unique_sorted(set(left) | set(right))


def _union_dicts(left: list[dict], right: list[dict]) -> list[dict]:
    merged: list[dict] = []
    seen: set[str] = set()
    for item in list(left) + list(right):
        key = json.dumps(item, sort_keys=True, ensure_ascii=False)
        if key in seen:
            continue
        seen.add(key)
        merged.append(item)
    return merged


def _merge_gene_record(dst: dict, src: dict) -> None:
    """Fold a second seed that resolved to the same Ensembl gene into dst."""
    if dst.get("gene_class") not in {"RTK", "NRTK"} and src.get("gene_class") in {"RTK", "NRTK"}:
        dst["gene_class"] = src["gene_class"]
    elif (
        dst.get("gene_class") in {"RTK", "NRTK"}
        and src.get("gene_class") in {"RTK", "NRTK"}
        and dst["gene_class"] != src["gene_class"]
    ):
        src.setdefault("conflicts", []).append(
            f"gene_class_disagreement:{dst['gene_class']},{src['gene_class']}"
        )

    dst_ids = dst["identifiers"]
    src_ids = src["identifiers"]
    dst_ids["entrez_gene_id"] = _union_texts(dst_ids.get("entrez_gene_id") or [], src_ids.get("entrez_gene_id") or [])
    dst_ids["zfin_id"] = _union_texts(dst_ids.get("zfin_id") or [], src_ids.get("zfin_id") or [])
    dst_ids["kegg_gene_id"] = _union_texts(dst_ids.get("kegg_gene_id") or [], src_ids.get("kegg_gene_id") or [])
    dst_ids["uniprot_ids"] = _union_texts(dst_ids.get("uniprot_ids") or [], src_ids.get("uniprot_ids") or [])
    if not dst_ids.get("ensembl_gene_id") and src_ids.get("ensembl_gene_id"):
        dst_ids["ensembl_gene_id"] = src_ids["ensembl_gene_id"]
    if not dst_ids.get("sur2023_row_name") and src_ids.get("sur2023_row_name"):
        dst_ids["sur2023_row_name"] = src_ids["sur2023_row_name"]

    canonical = dst.get("canonical_symbol") or ""
    nom_d = dst["nomenclature"]
    nom_s = src["nomenclature"]
    nom_d["pipeline_strings"] = _union_texts(nom_d.get("pipeline_strings") or [], nom_s.get("pipeline_strings") or [])
    nom_d["query_symbols"] = _union_texts(nom_d.get("query_symbols") or [], nom_s.get("query_symbols") or [])
    nom_d["synonyms"] = unique_sorted(
        (set(nom_d.get("synonyms") or []) | set(nom_s.get("synonyms") or []) | set(nom_s.get("query_symbols") or []))
        - {canonical}
    )
    nom_d["aliases"] = unique_sorted(
        (set(nom_d.get("aliases") or []) | set(nom_s.get("aliases") or [])) - {canonical}
    )
    nom_d["manual_alias_targets"] = _union_dicts(
        nom_d.get("manual_alias_targets") or [],
        nom_s.get("manual_alias_targets") or [],
    )

    kegg_d = dst["kegg"]
    kegg_s = src["kegg"]
    kegg_d["families"] = _union_texts(kegg_d.get("families") or [], kegg_s.get("families") or [])
    kegg_d["entries"] = _union_dicts(kegg_d.get("entries") or [], kegg_s.get("entries") or [])

    dst["paralogs"] = _union_dicts(dst.get("paralogs") or [], src.get("paralogs") or [])
    dst["human_orthologs"] = _union_dicts(dst.get("human_orthologs") or [], src.get("human_orthologs") or [])
    if dst.get("org_dr_eg_db") is None and src.get("org_dr_eg_db") is not None:
        dst["org_dr_eg_db"] = src["org_dr_eg_db"]
    if dst.get("zfin") is None and src.get("zfin") is not None:
        dst["zfin"] = src["zfin"]

    for key, value in (src.get("source_presence") or {}).items():
        dst["source_presence"][key] = bool(dst["source_presence"].get(key)) or bool(value)

    sur_d = dst["sur2023"]
    sur_s = src["sur2023"]
    if not sur_d.get("resolved") and sur_s.get("resolved"):
        sur_d["resolved"] = True
        sur_d["resolved_row_name"] = sur_s.get("resolved_row_name")
    sur_d["curated_marked_missing"] = bool(sur_d.get("curated_marked_missing")) or bool(
        sur_s.get("curated_marked_missing")
    )

    conflicts: list[str] = []
    seen_conflicts: set[str] = set()
    for item in (dst.get("conflicts") or []) + (src.get("conflicts") or []):
        if item.startswith("multiple_entrez_ids:") or item.startswith("multiple_zfin_ids:"):
            continue
        if item not in seen_conflicts:
            seen_conflicts.add(item)
            conflicts.append(item)
    entrez_ids = dst_ids["entrez_gene_id"]
    zfin_ids = dst_ids["zfin_id"]
    if len(entrez_ids) > 1:
        conflicts.append(f"multiple_entrez_ids:{','.join(entrez_ids)}")
    if len(zfin_ids) > 1:
        conflicts.append(f"multiple_zfin_ids:{','.join(zfin_ids)}")
    dst["conflicts"] = conflicts
    if conflicts and dst.get("mapping_status") != "unresolved":
        dst["mapping_status"] = "needs_review"


def apply_manual_annotations(records: list[dict], unresolved: list[dict]) -> None:
    """Fill the MANUAL_ANNOTATIONS records and take them off the unresolved list."""
    for rec in records:
        row_name = rec["identifiers"].get("sur2023_row_name")
        manual = MANUAL_ANNOTATIONS.get(row_name)
        if not manual:
            continue
        rec["mapping_status"] = "resolved_by_annotation"
        rec["identifiers"].update(manual["identifiers"])
        rec["kegg"]["families"] = list(manual["kegg_families"])
        unresolved[:] = [u for u in unresolved if row_name not in u["query_symbols"]]


def build_gene_records(
    seeds: dict[str, SeedGene],
    sur_exact: dict[str, str],
    sur_lower: dict[str, str],
    zfin_by_symbol: dict[str, dict],
    ensembl_basic: dict[str, dict],
    paralogs: dict[str, list[dict]],
    human_orthologs: dict[str, list[dict]],
    org_dr_eg: dict[str, dict],
) -> tuple[list[dict], list[dict]]:
    records: list[dict] = []
    unresolved: list[dict] = []
    records_by_ensembl: dict[str, int] = {}

    for seed_key, entry in sorted(seeds.items(), key=lambda kv: kv[0]):
        def sur_row(symbol: str) -> str | None:
            return resolve_sur_name(symbol, sur_exact, sur_lower)

        own_symbols = set(entry.query_symbols)
        if entry.sur_resolved_name:
            own_symbols.add(entry.sur_resolved_name)
        own_rows = {row for row in (sur_row(s) for s in own_symbols) if row}
        own_row = entry.sur_resolved_name if entry.sur_resolved_name in own_rows else (
            sorted(own_rows)[0] if len(own_rows) == 1 else None
        )

        alias_targets: set[str] = set()
        for src in entry.query_symbols:
            target = manual_alias_target(src)
            if not target:
                continue
            if sur_rows_differ(sur_row(src) or own_row, sur_row(target)):
                continue
            alias_targets.add(target)

        lookup_symbols = unique_sorted(
            entry.query_symbols
            | {primary_token(s) for s in entry.query_symbols}
            | alias_targets
            - {""}
        )

        def belongs_to_other_row(db_symbol: str) -> bool:
            if not own_row or not db_symbol:
                return False
            return sur_rows_differ(own_row, sur_row(db_symbol))

        ensembl = None
        zfin = None
        for sym in lookup_symbols:
            if ensembl is None:
                hit_ensembl = ensembl_basic.get(norm_symbol(sym))
                if hit_ensembl and not belongs_to_other_row(hit_ensembl.get("symbol") or ""):
                    ensembl = hit_ensembl
            if zfin is None:
                hit_zfin = zfin_by_symbol.get(norm_symbol(sym))
                if hit_zfin and not belongs_to_other_row(hit_zfin.get("symbol") or ""):
                    zfin = hit_zfin
            if ensembl and zfin:
                break

        if ensembl is None:
            for sym in lookup_symbols:
                hit = ensembl_rest_lookup(sym)
                if hit:
                    display = hit.get("display_name", sym)
                    if not belongs_to_other_row(display):
                        ensembl = {
                            "ensembl_gene_id": hit.get("id", ""),
                            "symbol": display,
                            "entrez_gene_id": "",
                            "description": hit.get("description", ""),
                            "synonyms": set(hit.get("synonyms", []) or []),
                            "chromosome": "",
                            "start": "",
                            "end": "",
                            "biotype": hit.get("biotype", ""),
                            "zfin_accessions": set(ZFIN_ACC_RE.findall(hit.get("description", ""))),
                        }
                        break
                time.sleep(0.15)

        sur_name = entry.sur_resolved_name if entry.sur_resolved_name in own_rows else None
        if not sur_name:
            for sym in lookup_symbols:
                resolved = sur_row(sym)
                if resolved and (own_row is None or resolved == own_row):
                    sur_name = resolved
                    break
        if sur_name and own_row is None:
            own_row = sur_name

        canonical = choose_canonical_symbol(entry, ensembl, zfin)
        if sur_name and belongs_to_other_row(canonical):
            canonical = sur_name
        canonical_key = norm_symbol(canonical)

        entrez_ids: set[str] = set()
        if ensembl and ensembl.get("entrez_gene_id"):
            entrez_ids.add(str(ensembl["entrez_gene_id"]))
        if zfin and zfin.get("entrez_gene_id"):
            entrez_ids.add(str(zfin["entrez_gene_id"]))

        zfin_ids: set[str] = set()
        if zfin and zfin.get("zfin_id"):
            zfin_ids.add(zfin["zfin_id"])
        if ensembl:
            zfin_ids |= set(ensembl.get("zfin_accessions", set()))

        synonyms: set[str] = set()
        aliases: set[str] = set()
        if ensembl:
            synonyms |= set(ensembl.get("synonyms", set()))
        synonyms |= entry.query_symbols
        synonyms |= entry.pipeline_strings
        if sur_name:
            synonyms = {
                name for name in synonyms
                if not sur_rows_differ(sur_name, sur_row(name))
            }
        for pipe in entry.pipeline_strings:
            if "(" in pipe and ")" in pipe:
                inner = pipe.split("(", 1)[1].rsplit(")", 1)[0]
                for part in re.split(r"[,;]\s*", inner):
                    part = part.strip()
                    if part:
                        aliases.add(part)

        org = None
        for sym in lookup_symbols:
            org = org_dr_eg.get(norm_symbol(sym))
            if org:
                break
        if org:
            entrez_ids |= {str(x) for x in org.get("ENTREZID", [])}
            aliases |= {str(x) for x in org.get("ALIAS", []) if x}
        if sur_name:
            aliases = {
                name for name in aliases
                if not sur_rows_differ(sur_name, sur_row(name))
            }

        ensembl_id = ensembl.get("ensembl_gene_id") if ensembl else ""

        paralog_list = []
        for sym in lookup_symbols:
            for item in paralogs.get(norm_symbol(sym), []):
                if item not in paralog_list:
                    paralog_list.append(item)

        human_list = []
        for sym in lookup_symbols:
            for item in human_orthologs.get(norm_symbol(sym), []):
                if item not in human_list:
                    human_list.append(item)

        kegg_ids = unique_sorted({k.get("kegg_gene_id", "") for k in entry.kegg_entries if k.get("kegg_gene_id")})
        families = unique_sorted({k.get("family", "") for k in entry.kegg_entries if k.get("family")})
        kegg_entrez = entrez_ids_from_kegg(kegg_ids)
        zfin_entrez = {str(zfin["entrez_gene_id"])} if zfin and zfin.get("entrez_gene_id") else set()
        agreed_entrez = kegg_entrez & zfin_entrez
        if agreed_entrez:
            entrez_ids = set(agreed_entrez)
        else:
            entrez_ids |= kegg_entrez
        kegg_sur_consensus = kegg_sur_symbol_consensus(entry, sur_name)

        conflicts: list[str] = []
        if len(entrez_ids) > 1:
            conflicts.append(f"multiple_entrez_ids:{','.join(sorted(entrez_ids))}")
        if len(zfin_ids) > 1:
            conflicts.append(f"multiple_zfin_ids:{','.join(sorted(zfin_ids))}")
        if entry.sur_missing and sur_name:
            conflicts.append("curated_marked_missing_but_sur_resolved")
        if not ensembl and not zfin and not sur_name:
            conflicts.append("not_found_in_primary_annotations")

        status = "verified_multi_source"
        if conflicts:
            status = "needs_review"
        if not ensembl and not zfin:
            if kegg_sur_consensus and not conflicts:
                status = "verified_multi_source"
            elif not kegg_sur_consensus:
                status = "unresolved"
                unresolved.append(
                    {
                        "seed_key": seed_key,
                        "gene_class": entry.gene_class,
                        "query_symbols": unique_sorted(entry.query_symbols),
                        "pipeline_strings": unique_sorted(entry.pipeline_strings),
                    }
                )

        record = {
                "gene_class": entry.gene_class,
                "canonical_symbol": canonical,
                "mapping_status": status,
                "identifiers": {
                    "ensembl_gene_id": ensembl_id or None,
                    "entrez_gene_id": sorted(entrez_ids) if entrez_ids else [],
                    "zfin_id": sorted(zfin_ids) if zfin_ids else [],
                    "kegg_gene_id": kegg_ids,
                    "sur2023_row_name": sur_name,
                    "uniprot_ids": sorted({str(x) for x in (org or {}).get("UNIPROT", [])}),
                },
                "nomenclature": {
                    "pipeline_strings": unique_sorted(entry.pipeline_strings),
                    "query_symbols": unique_sorted(entry.query_symbols),
                    "synonyms": unique_sorted(synonyms - {canonical}),
                    "aliases": unique_sorted(aliases - {canonical}),
                    "manual_alias_targets": [
                        {"from": k, "to": v}
                        for k, v in MANUAL_ALIASES.items()
                        if k in {norm_symbol(s) for s in entry.query_symbols}
                        and not sur_rows_differ(sur_row(k), sur_row(v))
                    ],
                },
                "kegg": {
                    "families": families,
                    "entries": entry.kegg_entries,
                },
                "ensembl": {
                    "description": (ensembl or {}).get("description"),
                    "biotype": (ensembl or {}).get("biotype"),
                    "location": {
                        "chromosome": (ensembl or {}).get("chromosome"),
                        "start": (ensembl or {}).get("start"),
                        "end": (ensembl or {}).get("end"),
                    },
                },
                "zfin": zfin,
                "org_dr_eg_db": org,
                "paralogs": paralog_list,
                "human_orthologs": human_list,
                "source_presence": {
                    "kegg": "kegg" in entry.sources,
                    "pipeline_curated": "pipeline_curated" in entry.sources,
                    "pipeline_python": "pipeline_python" in entry.sources,
                    "zfin": zfin is not None,
                    "ensembl_biomart": ensembl is not None,
                    "sur2023": sur_name is not None,
                    "org_dr_eg_db": org is not None,
                    "kegg_sur_consensus": kegg_sur_consensus,
                },
                "sur2023": {
                    "resolved": sur_name is not None,
                    "curated_marked_missing": entry.sur_missing,
                    "resolved_row_name": sur_name,
                },
                "conflicts": conflicts,
        }

        if ensembl_id and ensembl_id in records_by_ensembl:
            dst = records[records_by_ensembl[ensembl_id]]
            dst_sur = (dst.get("identifiers") or {}).get("sur2023_row_name")
            if not sur_rows_differ(dst_sur, sur_name):
                _merge_gene_record(dst, record)
                continue
        elif ensembl_id:
            records_by_ensembl[ensembl_id] = len(records)
        records.append(record)

    apply_manual_annotations(records, unresolved)
    return records, unresolved


def _count(
    records: list[dict],
    gene_class: str | None = None,
    predicate=None,
) -> int:
    total = 0
    for rec in records:
        if gene_class is not None and rec.get("gene_class") != gene_class:
            continue
        if predicate is None or predicate(rec):
            total += 1
    return total


def summarize(records: list[dict], unresolved: list[dict], org_loaded: bool) -> dict:
    def is_verified(r: dict) -> bool:
        return r.get("mapping_status") == "verified_multi_source"

    def is_needs_review(r: dict) -> bool:
        return r.get("mapping_status") == "needs_review"

    def is_unresolved(r: dict) -> bool:
        return r.get("mapping_status") == "unresolved"

    def is_by_annotation(r: dict) -> bool:
        return r.get("mapping_status") == "resolved_by_annotation"

    # Counted from the identifiers, so MANUAL_ANNOTATIONS records are included.
    def has_kegg(r: dict) -> bool:
        return bool(r["identifiers"].get("kegg_gene_id"))

    def has_sur(r: dict) -> bool:
        return bool(r.get("sur2023", {}).get("resolved"))

    def has_ensembl(r: dict) -> bool:
        return bool(r["identifiers"].get("ensembl_gene_id"))

    def has_zfin(r: dict) -> bool:
        return bool(r["identifiers"].get("zfin_id"))

    return {
        "n_records": len(records),
        "n_rtk": _count(records, gene_class="RTK"),
        "n_nrtk": _count(records, gene_class="NRTK"),
        "n_verified_multi_source": _count(records, predicate=is_verified),
        "n_verified_multi_source_RTK": _count(records, gene_class="RTK", predicate=is_verified),
        "n_verified_multi_source_NRTK": _count(records, gene_class="NRTK", predicate=is_verified),
        "n_needs_review": _count(records, predicate=is_needs_review),
        "n_needs_review_RTK": _count(records, gene_class="RTK", predicate=is_needs_review),
        "n_needs_review_NRTK": _count(records, gene_class="NRTK", predicate=is_needs_review),
        "n_unresolved": len(unresolved),
        "n_unresolved_RTK": _count(records, gene_class="RTK", predicate=is_unresolved),
        "n_unresolved_NRTK": _count(records, gene_class="NRTK", predicate=is_unresolved),
        "n_resolved_by_annotation": _count(records, predicate=is_by_annotation),
        "n_resolved_by_annotation_RTK": _count(records, gene_class="RTK", predicate=is_by_annotation),
        "n_resolved_by_annotation_NRTK": _count(records, gene_class="NRTK", predicate=is_by_annotation),
        "n_with_kegg": _count(records, predicate=has_kegg),
        "n_with_kegg_RTK": _count(records, gene_class="RTK", predicate=has_kegg),
        "n_with_kegg_NRTK": _count(records, gene_class="NRTK", predicate=has_kegg),
        "n_with_sur2023_row": _count(records, predicate=has_sur),
        "n_with_sur2023_row_RTK": _count(records, gene_class="RTK", predicate=has_sur),
        "n_with_sur2023_row_NRTK": _count(records, gene_class="NRTK", predicate=has_sur),
        "n_with_ensembl": _count(records, predicate=has_ensembl),
        "n_with_ensembl_RTK": _count(records, gene_class="RTK", predicate=has_ensembl),
        "n_with_ensembl_NRTK": _count(records, gene_class="NRTK", predicate=has_ensembl),
        "n_with_zfin": _count(records, predicate=has_zfin),
        "n_with_zfin_RTK": _count(records, gene_class="RTK", predicate=has_zfin),
        "n_with_zfin_NRTK": _count(records, gene_class="NRTK", predicate=has_zfin),
        "org_dr_eg_db_loaded": org_loaded,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build cross-source RTK/NRTK zebrafish gene mapping JSON."
    )
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="Re-download cached ZFIN gene.txt",
    )
    parser.add_argument(
        "--no-network",
        action="store_true",
        help="Skip Ensembl BioMart / REST and org.Dr.eg.db network lookups",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading seed gene lists...")
    seeds = normalize_and_filter_seeds(
        merge_seeds(
            load_kegg_seeds(),
            parse_curated_md(CURATED_MD),
            parse_deltap_lists(DELTAP_PIPELINE),
        )
    )
    print(f"  Seed buckets: {len(seeds)}")

    _, sur_exact, sur_lower = load_sur_gene_names()

    zfin_cache = CACHE_DIR / "zfin_gene.txt"
    if not args.no_network:
        print("Downloading ZFIN gene.txt...")
        try:
            download_file(ZFIN_GENE_URL, zfin_cache, refresh=args.refresh)
        except Exception as exc:
            print(f"  [WARN] ZFIN download failed: {exc}")
    zfin_by_symbol = load_zfin_genes(zfin_cache)
    print(f"  ZFIN genes indexed: {len(zfin_by_symbol)}")

    query_symbols = collect_query_symbols(seeds)
    print(f"  Unique query symbols for annotation lookup: {len(query_symbols)}")

    ensembl_basic: dict[str, dict] = {}
    paralogs: dict[str, list[dict]] = {}
    human_orthologs: dict[str, list[dict]] = {}
    org_dr_eg: dict[str, dict] = {}

    if not args.no_network:
        print("Querying Ensembl BioMart (drerio_gene_ensembl)...")
        try:
            ensembl_basic, paralogs, human_orthologs = fetch_ensembl_biomart(query_symbols)
            print(f"  Ensembl symbols returned: {len(ensembl_basic)}")
        except Exception as exc:
            print(f"  [WARN] BioMart query failed: {exc}")

        print("Querying org.Dr.eg.db via R (optional)...")
        org_dr_eg = fetch_org_dr_eg_db(query_symbols)
        print(f"  org.Dr.eg.db symbols returned: {len(org_dr_eg)}")

    print("Building merged gene records...")
    records, unresolved = build_gene_records(
        seeds,
        sur_exact,
        sur_lower,
        zfin_by_symbol,
        ensembl_basic,
        paralogs,
        human_orthologs,
        org_dr_eg,
    )

    # Finalize lists for JSON serialization
    for rec in records:
        rec["identifiers"]["entrez_gene_id"] = list(rec["identifiers"]["entrez_gene_id"])
        rec["identifiers"]["zfin_id"] = list(rec["identifiers"]["zfin_id"])

    payload = {
        "metadata": {
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "species": "Danio rerio",
            "sources": [
                str(KEGG_RTK_CSV.relative_to(SCRIPT_DIR.parent)),
                str(KEGG_NRTK_CSV.relative_to(SCRIPT_DIR.parent)),
                str(CURATED_MD.name),
                str(SUR_GENE_PATH),
                ZFIN_GENE_URL,
                "Ensembl BioMart drerio_gene_ensembl",
                "org.Dr.eg.db via R AnnotationDbi (optional)",
            ],
            "notes": [
                "Primary crosswalk uses Ensembl BioMart entrezgene_id as org.Dr.eg.db ENTREZID equivalent.",
                "ZFIN accessions are parsed from ZFIN gene.txt and Ensembl descriptions.",
                "Paralogs and human orthologs come from separate BioMart homology attribute pages.",
            ],
            "manual_aliases": MANUAL_ALIASES,
            "seed_exclude": sorted(SEED_EXCLUDE),
        },
        "summary": summarize(records, unresolved, bool(org_dr_eg)),
        "genes": sorted(records, key=lambda r: (r["gene_class"], r["canonical_symbol"].lower())),
        "unresolved_seeds": unresolved,
    }

    OUT_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n=== DONE ===")
    print(f"Wrote {OUT_JSON}")
    print(json.dumps(payload["summary"], indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
