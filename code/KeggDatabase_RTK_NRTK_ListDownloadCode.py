import csv
import re
import time
import urllib.request
import urllib.error
from pathlib import Path


# ============================================================
# CONFIG
# ============================================================

BRITE_ID = "dre01001"
BRITE_URL = f"https://rest.kegg.jp/get/br:{BRITE_ID}"

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
OUTPUT_DIR = REPO_ROOT / "data" / "KEGG_Database_TK_List"

RTK_OUT_FILE = OUTPUT_DIR / "kegg_dre_receptor_tyrosine_kinases_RTK.csv"
NRTK_OUT_FILE = OUTPUT_DIR / "kegg_dre_non_receptor_tyrosine_kinases_NRTK.csv"


# ============================================================
# DOWNLOAD HELPER
# ============================================================

def download_text(url: str, max_retries: int = 5, sleep_seconds: float = 1.0) -> str:
    """
    Download text using only built-in Python libraries.
    No requests module required.
    """
    headers = {
        "User-Agent": "zebrafish-kegg-brite-downloader/1.0"
    }

    for attempt in range(1, max_retries + 1):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=90) as response:
                return response.read().decode("utf-8")

        except urllib.error.URLError as e:
            print(f"[WARN] Attempt {attempt}/{max_retries} failed.")
            print(f"       URL: {url}")
            print(f"       Error: {e}")

            if attempt < max_retries:
                wait_time = sleep_seconds * attempt * 5
                print(f"       Waiting {wait_time:.1f} seconds before retrying...")
                time.sleep(wait_time)
            else:
                raise RuntimeError(f"Failed to download after {max_retries} attempts: {url}")

    raise RuntimeError(f"Failed to download: {url}")


# ============================================================
# PARSING HELPERS
# ============================================================

def get_level_and_content(line: str):
    """
    KEGG BRITE text lines often begin with hierarchy letters:
        A
        B
        C
        D
        E

    Example conceptual lines:
        C    Receptor tyrosine kinases
        D      EGFR family
        E        dre:12345 egfra; epidermal growth factor receptor a

    This function returns:
        level = A/B/C/D/E/etc.
        content = rest of line
    """
    if not line:
        return None, ""

    first_char = line[0]

    if first_char.isalpha() and first_char.isupper():
        return first_char, line[1:].strip()

    return None, line.strip()


def parse_gene_entry(content: str):
    """
    Extract KEGG zebrafish gene ID and gene symbol from one BRITE line.

    Handles both possible formats:

        dre:562176 ephb2a; ...
        562176 (ephb2a) ...
        562176 ephb2a; ...

    Returns:
        {
            "kegg_gene_id": "dre:562176",
            "gene_symbol": "ephb2a",
            "description": "..."
        }

    or None if the line does not contain a zebrafish KEGG gene entry.
    """

    # Remove any remaining HTML-like tags
    content = re.sub(r"<[^>]+>", "", content).strip()

    # --------------------------------------------------------
    # Case 1: Entry already has dre:#### format
    # --------------------------------------------------------
    match = re.search(r"\b(dre:\d+)\b", content)
    if match:
        kegg_gene_id = match.group(1)
        after_id = content[match.end():].strip()

        if ";" in after_id:
            symbol_part, description = after_id.split(";", 1)
            gene_symbol = symbol_part.strip().split()[0] if symbol_part.strip() else ""
            description = description.strip()
        else:
            parts = after_id.split(maxsplit=1)
            gene_symbol = parts[0].strip() if len(parts) >= 1 else ""
            description = parts[1].strip() if len(parts) >= 2 else ""

        gene_symbol = gene_symbol.strip("(),;").lower()

        return {
            "kegg_gene_id": kegg_gene_id,
            "gene_symbol": gene_symbol,
            "description": description
        }

    # --------------------------------------------------------
    # Case 2: KEGG BRITE gives numeric ID with symbol in parentheses
    # Example:
    #     562176 (ephb2a)
    # --------------------------------------------------------
    match = re.search(r"\b(\d+)\s+\(([^)]+)\)", content)
    if match:
        numeric_id = match.group(1)
        gene_symbol = match.group(2).strip().lower()
        kegg_gene_id = f"dre:{numeric_id}"

        description = content[match.end():].strip()
        description = description.strip("; ")

        return {
            "kegg_gene_id": kegg_gene_id,
            "gene_symbol": gene_symbol,
            "description": description
        }

    # --------------------------------------------------------
    # Case 3: KEGG BRITE gives numeric ID followed by plain symbol
    # Example:
    #     562176 ephb2a; ephrin type-B receptor 2a
    # --------------------------------------------------------
    match = re.search(r"\b(\d+)\s+([A-Za-z0-9_.-]+)", content)
    if match:
        numeric_id = match.group(1)
        gene_symbol = match.group(2).strip().lower()
        kegg_gene_id = f"dre:{numeric_id}"

        description = content[match.end():].strip()
        description = description.strip("; ")

        return {
            "kegg_gene_id": kegg_gene_id,
            "gene_symbol": gene_symbol,
            "description": description
        }

    return None


def clean_family_name(content: str) -> str:
    """
    Clean family/category heading text.
    """
    content = re.sub(r"<[^>]+>", "", content)  # remove HTML-like tags if present
    content = content.strip()
    return content


# ============================================================
# MAIN BRITE PARSER
# ============================================================

def extract_rtk_nrtk_from_brite(brite_text: str):
    """
    Extract RTK and NRTK entries from KEGG BRITE dre01001.

    The parser watches for section headings:
        Receptor tyrosine kinases
        Non-receptor tyrosine kinases

    Then it captures all dre:#### gene entries underneath each section
    until the next same/higher-level section starts.
    """

    rtk_rows = []
    nrtk_rows = []

    current_section = None   # "RTK", "NRTK", or None
    section_level = None     # usually C
    current_family = ""

    for raw_line in brite_text.splitlines():
        line = raw_line.rstrip("\n")
        if not line.strip():
            continue

        level, content = get_level_and_content(line)
        content_clean = clean_family_name(content)
        content_lower = content_clean.lower()

        # Detect RTK / NRTK section headings.
        # Check NRTK first because it contains "receptor tyrosine kinases" as a substring.
        if "non-receptor tyrosine kinases" in content_lower:
            current_section = "NRTK"
            section_level = level
            current_family = ""
            print(f"[FOUND SECTION] NRTK: {content_clean}")
            continue

        if "receptor tyrosine kinases" in content_lower and "non-receptor" not in content_lower:
            current_section = "RTK"
            section_level = level
            current_family = ""
            print(f"[FOUND SECTION] RTK: {content_clean}")
            continue

        # If we are inside RTK/NRTK and reach another same-or-higher level section,
        # then we are done with that section.
        if current_section is not None and level is not None and section_level is not None:
            if level <= section_level:
                current_section = None
                section_level = None
                current_family = ""

        if current_section is None:
            continue

        gene = parse_gene_entry(content_clean)

        if gene is None:
            # Treat non-gene child headings as family names.
            # Usually these are one level below the RTK/NRTK section.
            if level is not None:
                current_family = content_clean
            continue

        row = {
            "gene_class": current_section,
            "family": current_family,
            "kegg_gene_id": gene["kegg_gene_id"],
            "gene_symbol": gene["gene_symbol"],
            "description": gene["description"],
            "source_brite": BRITE_ID,
            "source_url": BRITE_URL
        }

        if current_section == "RTK":
            rtk_rows.append(row)
        elif current_section == "NRTK":
            nrtk_rows.append(row)

    # Remove duplicates, just in case
    rtk_rows = deduplicate_rows(rtk_rows)
    nrtk_rows = deduplicate_rows(nrtk_rows)

    return rtk_rows, nrtk_rows


def deduplicate_rows(rows):
    seen = set()
    unique_rows = []

    for row in rows:
        key = (row["gene_class"], row["kegg_gene_id"], row["gene_symbol"])
        if key not in seen:
            seen.add(key)
            unique_rows.append(row)

    return unique_rows


def write_csv(rows, out_file: Path):
    fieldnames = [
        "gene_class",
        "family",
        "kegg_gene_id",
        "gene_symbol",
        "description",
        "source_brite",
        "source_url"
    ]

    with open(out_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fieldnames
        )
        writer.writeheader()
        writer.writerows(rows)


# ============================================================
# MAIN
# ============================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    print("Downloading KEGG BRITE zebrafish Protein Kinases...")
    print(f"Source: {BRITE_URL}")
    print(f"Output directory: {OUTPUT_DIR}")

    brite_text = download_text(BRITE_URL)

    print("Parsing RTK and NRTK sections...")
    rtk_rows, nrtk_rows = extract_rtk_nrtk_from_brite(brite_text)

    write_csv(rtk_rows, RTK_OUT_FILE)
    write_csv(nrtk_rows, NRTK_OUT_FILE)

    print("\nDone.")
    print(f"RTK genes found:  {len(rtk_rows)}")
    print(f"NRTK genes found: {len(nrtk_rows)}")
    print(f"RTK file saved to:")
    print(RTK_OUT_FILE)
    print(f"NRTK file saved to:")
    print(NRTK_OUT_FILE)

    if len(rtk_rows) == 0 or len(nrtk_rows) == 0:
        print("\nWARNING:")
        print("One of the output files has zero rows.")
        print("This may mean KEGG changed the BRITE text formatting or section names.")
        print("Open the source manually and check the exact section headings:")
        print(BRITE_URL)


if __name__ == "__main__":
    main()