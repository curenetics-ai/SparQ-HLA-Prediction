#!/usr/bin/env python3
"""
Week 3, step 1: collect the UniProt accessions referenced by the HLA class I
elution data and download their sequences.

A cleavage model needs the source protein, not just the ligand: the C-terminus of
an eluted ligand is a proteasomal cut site, and scoring it requires the residues
on both sides of that bond. Those downstream residues exist only in the parent
protein, so every ligand must be located inside its source sequence.

Writes:
    data/interim/processing/source_protein_accessions.txt
    data/interim/processing/source_proteins.fasta
    data/interim/processing/source_proteins_fetch_state.json

The fetch is resumable: accessions already present in the FASTA are skipped, so
re-running after an interruption continues where it stopped.

Run from the repository root:
    python ./scripts/processing_fetch_source_proteins.py
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]      # repository root
TASK_ROOT = REPO_ROOT                                # kept as an alias

ELUTION = [
    REPO_ROOT / "data/processed/elution/iedb_hla_i_elution_train.csv.gz",
    REPO_ROOT / "data/processed/elution/iedb_hla_i_elution_holdout_netmhcpan_disjoint.csv.gz",
    REPO_ROOT / "data/processed/elution/iedb_hla_i_elution_holdout.csv.gz",
]

OUT_DIR = TASK_ROOT / "data/interim/processing"
ACC_FILE = OUT_DIR / "source_protein_accessions.txt"
FASTA = OUT_DIR / "source_proteins.fasta"
STATE = OUT_DIR / "source_proteins_fetch_state.json"

# UniProt asks automated clients to identify themselves. A generic tool name is
# used deliberately - no personal or project-identifying information is sent.
USER_AGENT = "cleavage-benchmark-pipeline/1.0 (academic use)"
# The /accessions endpoint takes an explicit accession list. The /stream endpoint
# with an "OR" query was tried first and rejects long queries with HTTP 400.
ACCESSIONS_URL = "https://rest.uniprot.org/uniprotkb/accessions"
BATCH = 100          # ~1.1 kB of URL, comfortably inside the length limit
PAUSE = 1.0          # UniProt returns 429 under sustained fast polling
MAX_RETRY = 6


def collect_accessions() -> list[str]:
    acc: set[str] = set()
    for path in ELUTION:
        if not path.exists():
            print(f"  skip (absent): {path.name}")
            continue
        n = 0
        with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                iri = (row.get("parent_source_antigen_iri") or "").strip()
                if iri.startswith("UNIPROT:"):
                    a = iri.split(":", 1)[1].strip()
                    if a:
                        acc.add(a)
                        n += 1
        print(f"  {path.name}: {n:,} rows carried an accession")
    return sorted(acc)


def already_have() -> set[str]:
    """Accessions already in the FASTA, so an interrupted run can resume."""
    have: set[str] = set()
    if not FASTA.exists():
        return have
    with FASTA.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                parts = line[1:].split("|")
                if len(parts) >= 2:
                    have.add(parts[1])
    return have


def fetch_batch(batch: list[str]) -> str:
    params = {"accessions": ",".join(batch), "format": "fasta"}
    url = f"{ACCESSIONS_URL}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    delay = 5.0
    for attempt in range(1, MAX_RETRY + 1):
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                return resp.read().decode("utf-8")
        except urllib.error.HTTPError as exc:
            if exc.code == 429:
                # Honour Retry-After when the server sends it.
                wait = float(exc.headers.get("Retry-After") or delay)
                print(f"    rate limited, waiting {wait:.0f}s "
                      f"(attempt {attempt}/{MAX_RETRY})")
                time.sleep(wait)
                delay = min(delay * 2, 120)
                continue
            if attempt == MAX_RETRY:
                raise
            print(f"    HTTP {exc.code}, retry {attempt}/{MAX_RETRY}")
            time.sleep(delay)
            delay = min(delay * 2, 120)
        except (urllib.error.URLError, TimeoutError) as exc:
            if attempt == MAX_RETRY:
                raise
            print(f"    {exc}, retry {attempt}/{MAX_RETRY}")
            time.sleep(delay)
            delay = min(delay * 2, 120)
    raise RuntimeError(f"batch failed after {MAX_RETRY} attempts")


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Collecting accessions from the elution tables")
    accessions = collect_accessions()
    ACC_FILE.write_text("\n".join(accessions) + "\n", encoding="utf-8")
    print(f"  {len(accessions):,} distinct accessions -> {ACC_FILE.name}\n")

    have = already_have()
    todo = [a for a in accessions if a not in have]
    print(f"Already downloaded : {len(have):,}")
    print(f"To fetch           : {len(todo):,}")
    if not todo:
        print("Nothing to do.")
        return 0

    n_batches = (len(todo) + BATCH - 1) // BATCH
    written = 0
    started = time.time()

    with FASTA.open("a", encoding="utf-8") as out:
        for i in range(0, len(todo), BATCH):
            batch = todo[i:i + BATCH]
            idx = i // BATCH + 1
            text = fetch_batch(batch)
            if text:
                out.write(text if text.endswith("\n") else text + "\n")
                out.flush()
                written += text.count(">")
            if idx % 10 == 0 or idx == n_batches:
                rate = (time.time() - started) / idx
                left = (n_batches - idx) * rate
                print(f"  batch {idx:>4}/{n_batches}  sequences {written:,}  "
                      f"~{left/60:.1f} min left")
            time.sleep(PAUSE)

    final = already_have()
    missing = [a for a in accessions if a not in final]
    STATE.write_text(json.dumps({
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%S+00:00", time.gmtime()),
        "source": "UniProtKB REST /uniprotkb/accessions endpoint",
        "batch_size": BATCH,
        "accessions_requested": len(accessions),
        "sequences_retrieved": len(final),
        "accessions_missing": len(missing),
        "missing_examples": missing[:25],
        "note": "Missing accessions are typically obsolete, demerged or "
                "deleted UniProt entries. Ligands from them are dropped at "
                "the mapping step and counted there.",
    }, indent=2) + "\n", encoding="utf-8")

    print(f"\nRetrieved {len(final):,} / {len(accessions):,} sequences")
    print(f"Missing   {len(missing):,}")
    print(f"FASTA     {FASTA}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
