#!/usr/bin/env python3
"""
Annotate SGE variants via the Ensembl VEP REST API.

Reads data/sge_unified.csv, queries VEP in batches of 200, and writes
data/vep_annotations.json — a dict keyed by gnomAD-style variant ID
(e.g. "3-10141959-T-A") with the full VEP response per variant.

Per-batch API responses are cached under data/cache/vep/.
"""

import csv
import hashlib
import json
import os
import time
import urllib.request

VEP_URL = "https://rest.ensembl.org/vep/human/region"
BATCH_SIZE = 200

INPUT_FILE = "data/sge_unified.csv"
OUTPUT_FILE = "data/vep_annotations.json"
CACHE_DIR = "data/cache/vep"

VEP_PARAMS = {
    "CADD": 1,
    "AlphaMissense": 1,
    "REVEL": 1,
    "SpliceAI": 1,
    "Conservation": 1,
    "canonical": 1,
    "pick": 1,
    "hgvs": 1,
    "protein": 1,
    "domains": 1,
}


def variant_id_to_vcf(variant_id: str) -> str:
    chrom, pos, ref, alt = variant_id.split("-")
    return f"{chrom} {pos} . {ref} {alt} . . ."


def vcf_to_variant_id(vcf_line: str) -> str:
    parts = vcf_line.split()
    return f"{parts[0]}-{parts[1]}-{parts[3]}-{parts[4]}"


def cache_path_for_batch(batch_variants: list[str]) -> str:
    key = hashlib.md5("\n".join(batch_variants).encode()).hexdigest()
    return os.path.join(CACHE_DIR, f"{key}.json")


def query_vep(vcf_lines: list[str]) -> list[dict]:
    payload = dict(VEP_PARAMS)
    payload["variants"] = vcf_lines
    body = json.dumps(payload).encode()
    req = urllib.request.Request(
        VEP_URL,
        data=body,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read())


def query_vep_cached(vcf_lines: list[str], retries: int = 3) -> list[dict]:
    cp = cache_path_for_batch(vcf_lines)
    if os.path.exists(cp):
        with open(cp) as f:
            return json.load(f)
    for attempt in range(retries):
        try:
            results = query_vep(vcf_lines)
            with open(cp, "w") as f:
                json.dump(results, f)
            return results
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            if attempt < retries - 1:
                wait = 5 * (attempt + 1)
                print(f"    retry {attempt + 1}/{retries} after error: {e} (waiting {wait}s)")
                time.sleep(wait)
            else:
                raise


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(base_dir, CACHE_DIR), exist_ok=True)
    input_path = os.path.join(base_dir, INPUT_FILE)
    output_path = os.path.join(base_dir, OUTPUT_FILE)

    with open(input_path) as f:
        variant_ids = [row["variant_id"] for row in csv.DictReader(f)]
    print(f"Loaded {len(variant_ids)} variants from {INPUT_FILE}")

    vcf_lines = [variant_id_to_vcf(vid) for vid in variant_ids]

    all_results = {}
    n_batches = (len(vcf_lines) + BATCH_SIZE - 1) // BATCH_SIZE
    for i in range(0, len(vcf_lines), BATCH_SIZE):
        batch = vcf_lines[i:i + BATCH_SIZE]
        batch_num = i // BATCH_SIZE + 1
        cached = os.path.exists(cache_path_for_batch(batch))
        if batch_num % 25 == 0 or batch_num == 1 or not cached:
            status = "cached" if cached else "querying VEP"
            print(f"  Batch {batch_num}/{n_batches}: {status} ({len(batch)} variants)")
        results = query_vep_cached(batch)
        for r in results:
            vid = vcf_to_variant_id(r.get("input", ""))
            all_results[vid] = r
        if not cached:
            time.sleep(0.5)

    with open(output_path, "w") as f:
        json.dump(all_results, f)

    n_missing = len(variant_ids) - len(all_results)
    print(f"\nWrote {len(all_results)} annotations -> {output_path}")
    if n_missing:
        print(f"  ({n_missing} variants with no VEP result)")


if __name__ == "__main__":
    main()
