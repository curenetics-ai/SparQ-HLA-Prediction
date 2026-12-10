#!/usr/bin/env python3
"""
Week 3, step 2: turn eluted ligands into labelled C-terminal cleavage sites.

Each eluted ligand is located inside its UniProt source protein. The position of
its last residue is a bond the proteasome cut, so it becomes a positive cleavage
site. Negatives are sampled from other positions in the same proteins.

Two things are deliberate and are counted rather than hidden:

  * A ligand that occurs more than once in its source protein has an ambiguous
    C-terminal position. Those are dropped and counted, not guessed at.
  * A negative means "not observed as a ligand C-terminus", not "not cleaved".
    MS detects a fraction of what is presented, so the negative class carries
    unknown false negatives. Precision measured against it is a floor.

The split is by SOURCE PROTEIN, not by peptide. A cleavage model reads a window
of residues around a position, so two ligands from the same protein region give
near-identical windows. Splitting by peptide would leak.

Writes to totan_task/data/processed/week3/:
    cleavage_sites_train.csv.gz
    cleavage_sites_test.csv.gz
    cleavage_dataset_build_report.json

Run from the repository root:
    python ./totan_task/scripts/week3_build_cleavage_dataset.py
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import random
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

TASK_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[2]

FASTA = TASK_ROOT / "data/interim/week3/source_proteins.fasta"
ELUTION = REPO_ROOT / "data/processed/elution/iedb_hla_i_elution_train.csv.gz"
ELUTION_HOLDOUT = REPO_ROOT / "data/processed/elution/iedb_hla_i_elution_holdout_netmhcpan_disjoint.csv.gz"

OUT_DIR = TASK_ROOT / "data/processed/week3"
TRAIN_OUT = OUT_DIR / "cleavage_sites_train.csv.gz"
TEST_OUT = OUT_DIR / "cleavage_sites_test.csv.gz"
REPORT = OUT_DIR / "cleavage_dataset_build_report.json"

# Window around the cleaved bond. NetChop scores a comparable span, so the
# in-house model is not handed a wider view of the sequence than its reference.
UPSTREAM = 10      # residues ending at the cleavage position (P10..P1)
DOWNSTREAM = 10    # residues after it (P1'..P10')
PAD = "X"

# Canonical MHC class I ligand lengths. Longer entries in IEDB are frequently
# class II contamination or incompletely trimmed, and their C-termini are not
# reliable proteasome products.
MIN_LEN, MAX_LEN = 8, 14

NEG_PER_POS = 1    # negatives sampled per positive, within the same protein
TEST_FRACTION = 0.20
SEED = 20261201


def load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    acc = None
    buf: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(buf)
                parts = line[1:].split("|")
                acc = parts[1] if len(parts) >= 2 else line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def protein_split(acc: str) -> str:
    """Assign a protein to train or test by a stable hash of its accession."""
    h = hashlib.sha256(f"{SEED}:{acc}".encode()).hexdigest()
    return "test" if (int(h[:8], 16) / 0xFFFFFFFF) < TEST_FRACTION else "train"


def window(seq: str, pos: int) -> str:
    """Residue window around a cleavage after 1-based position `pos`."""
    left = seq[max(0, pos - UPSTREAM):pos]
    left = PAD * (UPSTREAM - len(left)) + left
    right = seq[pos:pos + DOWNSTREAM]
    right = right + PAD * (DOWNSTREAM - len(right))
    return left + right


def main() -> int:
    if not FASTA.exists():
        sys.exit(f"missing {FASTA} - run week3_fetch_source_proteins.py first")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)

    print("Loading source proteins")
    proteins = load_fasta(FASTA)
    print(f"  {len(proteins):,} sequences\n")

    stats = Counter()
    # accession -> set of 1-based positions that are observed ligand C-termini
    pos_sites: dict[str, set[int]] = defaultdict(set)
    peptides_used: dict[str, set[str]] = defaultdict(set)

    print("Mapping ligands into source proteins")
    for path, tag in ((ELUTION, "train_pool"), (ELUTION_HOLDOUT, "holdout_pool")):
        if not path.exists():
            print(f"  skip (absent): {path.name}")
            continue
        with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                stats["rows_read"] += 1

                if not (row.get("qualitative_measure") or "").startswith("Positive"):
                    stats["dropped_not_positive"] += 1
                    continue

                pep = (row.get("linear_sequence") or "").strip().upper()
                if not pep or not pep.isalpha():
                    stats["dropped_bad_sequence"] += 1
                    continue
                if not (MIN_LEN <= len(pep) <= MAX_LEN):
                    stats["dropped_length_out_of_range"] += 1
                    continue

                iri = (row.get("parent_source_antigen_iri") or "").strip()
                if not iri.startswith("UNIPROT:"):
                    stats["dropped_no_accession"] += 1
                    continue
                acc = iri.split(":", 1)[1].strip()

                seq = proteins.get(acc)
                if seq is None:
                    stats["dropped_protein_not_retrieved"] += 1
                    continue

                first = seq.find(pep)
                if first < 0:
                    stats["dropped_peptide_not_in_protein"] += 1
                    continue
                if seq.find(pep, first + 1) >= 0:
                    # Ambiguous: the ligand occurs more than once, so its
                    # C-terminal position cannot be determined. Counted, dropped.
                    stats["dropped_ambiguous_multiple_occurrence"] += 1
                    continue

                cterm = first + len(pep)          # 1-based position of last residue
                if cterm >= len(seq):
                    # The ligand ends at the protein's own C-terminus; that end
                    # is not a proteasomal cut.
                    stats["dropped_at_protein_cterminus"] += 1
                    continue

                pos_sites[acc].add(cterm)
                peptides_used[acc].add(pep)
                stats["ligands_mapped"] += 1

    print(f"  read              {stats['rows_read']:,} rows")
    print(f"  mapped            {stats['ligands_mapped']:,} ligands")
    print(f"  distinct proteins {len(pos_sites):,}")
    print(f"  positive sites    {sum(len(v) for v in pos_sites.values()):,}\n")

    print("Sampling negatives and writing split by source protein")
    counts = Counter()
    writers = {}
    handles = {}
    for name, path in (("train", TRAIN_OUT), ("test", TEST_OUT)):
        fh = gzip.open(path, "wt", encoding="utf-8", newline="")
        handles[name] = fh
        w = csv.writer(fh)
        w.writerow(["accession", "position", "window", "label", "split",
                    "protein_length", "n_positives_in_protein"])
        writers[name] = w

    for acc, sites in pos_sites.items():
        seq = proteins[acc]
        split = protein_split(acc)
        # Candidate negatives: any position with a following bond that is not an
        # observed ligand C-terminus.
        candidates = [p for p in range(1, len(seq)) if p not in sites]
        n_neg = min(len(candidates), len(sites) * NEG_PER_POS)
        negatives = rng.sample(candidates, n_neg) if n_neg else []

        for p in sorted(sites):
            writers[split].writerow([acc, p, window(seq, p), 1, split,
                                     len(seq), len(sites)])
            counts[f"{split}_pos"] += 1
        for p in sorted(negatives):
            writers[split].writerow([acc, p, window(seq, p), 0, split,
                                     len(seq), len(sites)])
            counts[f"{split}_neg"] += 1
        counts[f"{split}_proteins"] += 1

    for fh in handles.values():
        fh.close()

    report = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%S+00:00", time.gmtime()),
        "target": "C-terminal proteasomal cleavage",
        "positive_definition": "position of the last residue of an eluted ligand, located in its UniProt source protein",
        "negative_definition": "position in the same proteins not observed as a ligand C-terminus",
        "negative_caveat": "a negative means 'not observed as a ligand C-terminus', not 'not cleaved'; MS detection is partial, so the negative class carries unknown false negatives and measured precision is a floor",
        "window": {"upstream": UPSTREAM, "downstream": DOWNSTREAM,
                   "total_residues": UPSTREAM + DOWNSTREAM, "pad_symbol": PAD},
        "peptide_length_filter": [MIN_LEN, MAX_LEN],
        "negatives_per_positive": NEG_PER_POS,
        "class_balance_note": "negatives are sampled at a fixed ratio, so prevalence is artificial by construction and PPV is not a natural-prevalence estimate",
        "split": {"method": "by source protein, stable sha256 hash of accession",
                  "test_fraction": TEST_FRACTION, "seed": SEED,
                  "rationale": "windows from the same protein overlap, so a peptide-level split leaks"},
        "row_accounting": dict(stats),
        "output_counts": dict(counts),
    }
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"  train : {counts['train_pos']:,} pos / {counts['train_neg']:,} neg "
          f"from {counts['train_proteins']:,} proteins")
    print(f"  test  : {counts['test_pos']:,} pos / {counts['test_neg']:,} neg "
          f"from {counts['test_proteins']:,} proteins")
    print(f"\nwrote {TRAIN_OUT.name}, {TEST_OUT.name}, {REPORT.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
