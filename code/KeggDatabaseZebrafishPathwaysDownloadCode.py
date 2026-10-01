import json
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests


# ============================================================
# CONFIG
# ============================================================

ORG = "dre"
BASE_URL = "https://rest.kegg.jp"

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
OUTPUT_DIR = REPO_ROOT / "data"

RAW_KGML_DIR = OUTPUT_DIR / "raw_kgml"
JSON_DIR = OUTPUT_DIR / "pathway_json"
METADATA_DIR = OUTPUT_DIR / "metadata"

REQUEST_SLEEP_SECONDS = 1.0
MAX_RETRIES = 5


# ============================================================
# HTTP HELPERS WITH RETRY
# ============================================================

def get_text(url: str) -> str | None:
    """
    Download text from URL with retries.
    Returns None if all retries fail.
    """
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            time.sleep(REQUEST_SLEEP_SECONDS)

            response = requests.get(
                url,
                timeout=90,
                headers={
                    "User-Agent": "zebrafish-kegg-pathway-downloader/1.0"
                }
            )

            response.raise_for_status()
            return response.text

        except requests.exceptions.RequestException as e:
            wait_seconds = attempt * 5
            print(f"[WARN] Attempt {attempt}/{MAX_RETRIES} failed for:")
            print(f"       {url}")
            print(f"       Error: {e}")

            if attempt < MAX_RETRIES:
                print(f"       Waiting {wait_seconds} seconds before retrying...")
                time.sleep(wait_seconds)
            else:
                print(f"[ERROR] Giving up on {url}")

    return None


# ============================================================
# DIRECTORY SETUP
# ============================================================

def ensure_dirs() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    RAW_KGML_DIR.mkdir(parents=True, exist_ok=True)
    JSON_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# DOWNLOAD PATHWAY LIST
# ============================================================

def get_zebrafish_pathway_list() -> list[dict]:
    url = f"{BASE_URL}/list/pathway/{ORG}"
    text = get_text(url)

    if text is None:
        raise RuntimeError("Could not download zebrafish pathway list from KEGG.")

    pathways = []

    for line in text.strip().splitlines():
        if not line.strip():
            continue

        pathway_raw, pathway_name = line.split("\t", 1)
        pathway_id = pathway_raw.replace("path:", "").strip()

        pathways.append({
            "pathway_id": pathway_id,
            "pathway_name": pathway_name.strip(),
            "kegg_url": f"https://www.kegg.jp/pathway/{pathway_id}",
            "kgml_url": f"{BASE_URL}/get/{pathway_id}/kgml"
        })

    return pathways


# ============================================================
# DOWNLOAD KGML
# ============================================================

def download_kgml(pathway_id: str) -> str | None:
    """
    Download KGML for one pathway.
    If the file already exists, reuse it.
    """
    kgml_path = RAW_KGML_DIR / f"{pathway_id}.kgml"

    if kgml_path.exists() and kgml_path.stat().st_size > 0:
        print(f"[SKIP] Already downloaded KGML: {pathway_id}")
        return kgml_path.read_text(encoding="utf-8")

    url = f"{BASE_URL}/get/{pathway_id}/kgml"
    kgml_text = get_text(url)

    if kgml_text is None:
        print(f"[FAILED] Could not download KGML for {pathway_id}")
        return None

    if "<pathway" not in kgml_text:
        print(f"[WARN] Response for {pathway_id} does not look like KGML.")
        return None

    kgml_path.write_text(kgml_text, encoding="utf-8")
    print(f"[OK] Downloaded KGML: {pathway_id}")

    return kgml_text


# ============================================================
# KGML PARSING
# ============================================================

def parse_graphics(entry_element: ET.Element) -> dict | None:
    graphics = entry_element.find("graphics")
    if graphics is None:
        return None

    parsed = dict(graphics.attrib)

    for key in ["x", "y", "width", "height"]:
        if key in parsed:
            try:
                parsed[key] = int(parsed[key])
            except ValueError:
                pass

    return parsed


def parse_entries(root: ET.Element) -> list[dict]:
    entries = []

    for entry in root.findall("entry"):
        node = {
            "entry_id": entry.attrib.get("id"),
            "name": entry.attrib.get("name", ""),
            "type": entry.attrib.get("type", ""),
            "link": entry.attrib.get("link", ""),
            "reaction": entry.attrib.get("reaction", ""),
            "graphics": parse_graphics(entry),
            "components": []
        }

        for component in entry.findall("component"):
            node["components"].append({
                "entry_id": component.attrib.get("id")
            })

        entries.append(node)

    return entries


def parse_relations(root: ET.Element) -> list[dict]:
    relations = []

    for relation in root.findall("relation"):
        edge = {
            "source_entry_id": relation.attrib.get("entry1"),
            "target_entry_id": relation.attrib.get("entry2"),
            "relation_type": relation.attrib.get("type", ""),
            "subtypes": []
        }

        for subtype in relation.findall("subtype"):
            edge["subtypes"].append({
                "name": subtype.attrib.get("name", ""),
                "value": subtype.attrib.get("value", "")
            })

        relations.append(edge)

    return relations


def parse_reactions(root: ET.Element) -> list[dict]:
    reactions = []

    for reaction in root.findall("reaction"):
        parsed_reaction = {
            "reaction_id": reaction.attrib.get("id"),
            "name": reaction.attrib.get("name", ""),
            "type": reaction.attrib.get("type", ""),
            "substrates": [],
            "products": []
        }

        for substrate in reaction.findall("substrate"):
            parsed_reaction["substrates"].append({
                "id": substrate.attrib.get("id"),
                "name": substrate.attrib.get("name", "")
            })

        for product in reaction.findall("product"):
            parsed_reaction["products"].append({
                "id": product.attrib.get("id"),
                "name": product.attrib.get("name", "")
            })

        reactions.append(parsed_reaction)

    return reactions


def kgml_to_json_object(kgml_text: str, pathway_metadata: dict) -> dict:
    root = ET.fromstring(kgml_text)

    return {
        "pathway_id": pathway_metadata["pathway_id"],
        "pathway_name_from_list": pathway_metadata["pathway_name"],
        "kegg_url": pathway_metadata["kegg_url"],
        "kgml_url": pathway_metadata["kgml_url"],

        "kgml_attributes": {
            "name": root.attrib.get("name", ""),
            "org": root.attrib.get("org", ""),
            "number": root.attrib.get("number", ""),
            "title": root.attrib.get("title", ""),
            "image": root.attrib.get("image", ""),
            "link": root.attrib.get("link", "")
        },

        "nodes": parse_entries(root),
        "edges": parse_relations(root),
        "reactions": parse_reactions(root)
    }


# ============================================================
# MAIN
# ============================================================

def main() -> None:
    print("Starting zebrafish KEGG pathway download...")
    print(f"Output folder: {OUTPUT_DIR}")

    ensure_dirs()

    pathways = get_zebrafish_pathway_list()

    print(f"Found {len(pathways)} zebrafish pathways.")

    pathway_list_path = METADATA_DIR / "zebrafish_kegg_pathway_list.json"
    pathway_list_path.write_text(
        json.dumps(pathways, indent=2),
        encoding="utf-8"
    )

    successful = []
    failed = []

    for i, pathway in enumerate(pathways, start=1):
        pathway_id = pathway["pathway_id"]
        json_path = JSON_DIR / f"{pathway_id}.json"

        print(f"\n[{i}/{len(pathways)}] Processing {pathway_id}: {pathway['pathway_name']}")

        if json_path.exists() and json_path.stat().st_size > 0:
            print(f"[SKIP] Already converted to JSON: {pathway_id}")
            successful.append(pathway_id)
            continue

        kgml_text = download_kgml(pathway_id)

        if kgml_text is None:
            failed.append(pathway)
            continue

        try:
            pathway_json = kgml_to_json_object(kgml_text, pathway)
        except ET.ParseError as e:
            print(f"[ERROR] Could not parse KGML for {pathway_id}: {e}")
            failed.append(pathway)
            continue

        json_path.write_text(
            json.dumps(pathway_json, indent=2),
            encoding="utf-8"
        )

        print(f"[OK] Saved JSON: {json_path}")
        successful.append(pathway_id)

    summary = {
        "organism": ORG,
        "organism_name": "Danio rerio / zebrafish",
        "total_pathways_found": len(pathways),
        "successful_json_files": len(successful),
        "failed_downloads_or_parses": len(failed),
        "output_directory": str(OUTPUT_DIR),
        "json_directory": str(JSON_DIR),
        "raw_kgml_directory": str(RAW_KGML_DIR),
        "failed": failed
    }

    summary_path = METADATA_DIR / "download_summary.json"
    summary_path.write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8"
    )

    print("\n==============================")
    print("Done.")
    print(f"Successful JSON files: {len(successful)}")
    print(f"Failed: {len(failed)}")
    print(f"Summary file: {summary_path}")
    print("==============================")


if __name__ == "__main__":
    main()