#!/usr/bin/env python3
"""
Download saturation genome editing (SGE) score sets from MaveDB
and unify them into a single CSV table with GRCh38 genomic coordinates.

Each row is one variant with its functional score and gnomAD-style
coordinate (chrom-pos-ref-alt).

Raw downloads are cached under data/cache/; delete that directory to re-fetch.
"""

import csv
import io
import json
import os
import urllib.request

MAVEDB_API = "https://api.mavedb.org/api/v1"

SGE_DATASETS = {
    "BAP1":   ("urn:mavedb:00000662-0-1", "HAP1"),
    "BARD1":  ("urn:mavedb:00001250-a-1", "HAP1"),
    "BRCA1":  ("urn:mavedb:00000097-0-2", "HAP1"),
    "BRCA2":  ("urn:mavedb:00001225-a-1", "HAP1"),
    "CARD11": ("urn:mavedb:00001215-a-1", "TMD8"),
    "CTCF":   ("urn:mavedb:00001262-a-1", "HAP1"),
    "DDX3X":  ("urn:mavedb:00000658-0-1", "HAP1"),
    "PALB2":  ("urn:mavedb:00001259-a-1", "HAP1"),
    "RAD51C": ("urn:mavedb:00000673-0-1", "HAP1"),
    "RAD51D": ("urn:mavedb:00001260-a-1", "HAP1"),
    "SFPQ":   ("urn:mavedb:00001265-a-1", "HAP1"),
    "VHL":    ("urn:mavedb:00000675-a-1", "HAP1"),
    "XRCC2":  ("urn:mavedb:00001264-a-1", "HAP1"),
}

ACCESSION_TO_CHROM = {
    "NC_000001.11": "1",  "NC_000002.12": "2",  "NC_000003.12": "3",
    "NC_000004.12": "4",  "NC_000005.10": "5",  "NC_000006.12": "6",
    "NC_000007.14": "7",  "NC_000008.11": "8",  "NC_000009.12": "9",
    "NC_000010.11": "10", "NC_000011.10": "11", "NC_000012.12": "12",
    "NC_000013.11": "13", "NC_000014.9": "14",  "NC_000015.10": "15",
    "NC_000016.10": "16", "NC_000017.11": "17", "NC_000018.10": "18",
    "NC_000019.10": "19", "NC_000020.11": "20", "NC_000021.9": "21",
    "NC_000022.11": "22", "NC_000023.11": "X",  "NC_000024.10": "Y",
}

OUT_COLS = [
    "gene", "cell_line", "variant_id",
    "hgvs_nt", "hgvs_pro", "score",
]


def cached_download(url: str, cache_path: str) -> bytes:
    if os.path.exists(cache_path):
        with open(cache_path, "rb") as f:
            return f.read()
    print(f"    fetching {url}")
    with urllib.request.urlopen(url) as resp:
        data = resp.read()
    with open(cache_path, "wb") as f:
        f.write(data)
    return data


def load_scores(urn: str, cache_dir: str) -> dict[str, dict]:
    safe_name = urn.replace(":", "_").replace("/", "_")
    cache_path = os.path.join(cache_dir, f"{safe_name}_scores.csv")
    raw = cached_download(f"{MAVEDB_API}/score-sets/{urn}/scores", cache_path)
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8")))
    return {row["accession"]: row for row in reader}


def load_mapped_coords(urn: str, cache_dir: str) -> dict[str, dict]:
    safe_name = urn.replace(":", "_").replace("/", "_")
    cache_path = os.path.join(cache_dir, f"{safe_name}_mapped.json")
    raw = cached_download(f"{MAVEDB_API}/score-sets/{urn}/mapped-variants", cache_path)
    data = json.loads(raw)
    coords = {}
    for v in data:
        if not v.get("current", False):
            continue
        variant_urn = v.get("variantUrn", "")
        post = v.get("postMapped")
        if not post:
            continue
        loc = post.get("location", {})
        seq_ref = loc.get("sequenceReference", {})
        chrom_acc = seq_ref.get("label", "")
        chrom = ACCESSION_TO_CHROM.get(chrom_acc, chrom_acc)
        pos = loc.get("start", 0) + 1
        alt = post.get("state", {}).get("sequence", "")
        ref_exts = [e for e in post.get("extensions", [])
                    if e.get("name") == "vrs_ref_allele_seq"]
        ref = ref_exts[0]["value"] if ref_exts else ""
        coords[variant_urn] = {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt}
    return coords


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    cache_dir = os.path.join(base_dir, "data", "cache")
    out_file = os.path.join(base_dir, "data", "sge_unified.csv")
    os.makedirs(cache_dir, exist_ok=True)

    total = 0
    with open(out_file, "w", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=OUT_COLS)
        writer.writeheader()

        for gene in sorted(SGE_DATASETS):
            urn, cell_line = SGE_DATASETS[gene]
            print(f"  {gene}:")
            scores = load_scores(urn, cache_dir)
            coords = load_mapped_coords(urn, cache_dir)

            # Keep only SNVs with mapped genomic coords. Drops:
            #  - intronic/UTR variants (MaveDB mapper can't resolve them)
            #  - deletions, insertions, delins/MNVs
            count = 0
            skipped = 0
            for acc, row in scores.items():
                c = coords.get(acc)
                if not c:
                    skipped += 1
                    continue
                ref, alt = c.get("ref", ""), c.get("alt", "")
                if len(ref) != 1 or len(alt) != 1:
                    skipped += 1
                    continue
                hgvs_pro = row.get("hgvs_pro", "")
                if hgvs_pro == "NA":
                    hgvs_pro = ""
                variant_id = f"{c['chrom']}-{c['pos']}-{ref}-{alt}"
                writer.writerow({
                    "gene": gene,
                    "cell_line": cell_line,
                    "variant_id": variant_id,
                    "hgvs_nt": row.get("hgvs_nt", ""),
                    "hgvs_pro": hgvs_pro,
                    "score": row.get("score", ""),
                })
                count += 1
            total += count
            print(f"    {count} SNVs ({skipped} non-SNV/unmapped skipped)")

    print(f"\nTotal: {total} coding SNVs -> {out_file}")


if __name__ == "__main__":
    main()
