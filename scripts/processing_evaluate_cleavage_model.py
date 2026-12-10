#!/usr/bin/env python3
"""
Week 3, step 4: evaluate the in-house model on held-out proteins and compare it
against its reference, NetChop 3.1 C-term.

Two things make this comparison fair, and one makes it unfair in NetChop's
favour. All three are recorded rather than argued away:

  fair    - both score the same held-out positions in the same proteins
  fair    - both use their own untuned default threshold of 0.5
  unfair  - NetChop reads the whole protein; the in-house model sees only a
            20-residue window. NetChop has the wider view, not less.

Reported separately:
  * all test sites
  * test sites whose exact window never appears in training (homologues and
    shared domains survive a protein-level split)

Confidence intervals are a cluster bootstrap over SOURCE PROTEINS, because
positions within one protein are not independent.

Writes to results/tables/:
    classical_processing_vs_netchop.csv
    classical_processing_scored_sites.csv.gz

Run from the repository root:
    python ./scripts/processing_evaluate_cleavage_model.py
"""

from __future__ import annotations

import csv
import gzip
import json
import re
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import joblib
from sklearn.metrics import matthews_corrcoef, roc_auc_score

TASK_ROOT = Path(__file__).resolve().parents[1]   # repository root

TEST = TASK_ROOT / "data/processed/processing/cleavage_sites_test.csv.gz"
TRAIN = TASK_ROOT / "data/processed/processing/cleavage_sites_train.csv.gz"
FASTA = TASK_ROOT / "data/interim/processing/source_proteins.fasta"
MODEL = TASK_ROOT / "models/processing/classical_processing_cleavage_model.joblib"

WORK = TASK_ROOT / "data/interim/processing"
NETCHOP_FASTA = WORK / "test_proteins.fasta"
NETCHOP_RAW = WORK / "netchop_cterm_scored_sites.txt.gz"

OUT_DIR = TASK_ROOT / "results/tables"
OUT_METRICS = OUT_DIR / "classical_processing_vs_netchop.csv"
OUT_SITES = OUT_DIR / "classical_processing_scored_sites.csv.gz"
RUN_CONFIG = TASK_ROOT / "results/tables/classical_processing_netchop_run_manifest.json"

IMAGE = "sparq/netchop:3.1"
NETWORK_FLAG = "0"            # -v 0 = Cterm-3.0, per the binary's man page
THRESHOLD = 0.5
N_BOOT = 2000
SEED = 20261201

ROW_RE = re.compile(r"^\s*(?P<pos>\d+)\s+(?P<aa>[A-Za-z])\s+(?P<flag>[S.])\s+"
                    r"(?P<score>[0-9.]+)\s+(?P<ident>\S+).*$")


def load_fasta(path: Path) -> dict[str, str]:
    seqs, acc, buf = {}, None, []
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


def load_sites(path: Path):
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    return rows


def encode(windows, alphabet, n_sym):
    from scipy import sparse
    idx = {a: i for i, a in enumerate(alphabet)}
    n, width = len(windows), len(windows[0])
    indptr = np.arange(n + 1, dtype=np.int64) * width
    indices = np.empty(n * width, dtype=np.int32)
    k = 0
    for w in windows:
        for p, ch in enumerate(w):
            indices[k] = p * n_sym + idx.get(ch, idx["X"])
            k += 1
    return sparse.csr_matrix((np.ones(n * width, dtype=np.float32),
                              indices, indptr), shape=(n, width * n_sym))


CHUNK = 400   # proteins per NetChop invocation


def run_netchop(accessions: set[str], proteins: dict[str, str],
                needed: set[tuple[str, int]]) -> dict:
    """Score whole test proteins with NetChop C-term; return (acc,pos) -> score.

    Run in chunks: one invocation over 6,000 proteins is several million
    positions, and only the ~138k evaluated sites are kept, so scores are
    filtered as each chunk is parsed instead of held in full.
    """
    WORK.mkdir(parents=True, exist_ok=True)

    # Reuse a previous run when it already covers every position needed.
    # Scoring 6,000 proteins takes ~13 minutes, and nothing about it changes
    # between reruns of the evaluation.
    if NETCHOP_RAW.exists():
        cached = {}
        with gzip.open(NETCHOP_RAW, "rt", encoding="utf-8") as fh:
            for line in fh:
                m = ROW_RE.match(line)
                if m:
                    cached[(m.group("ident"), int(m.group("pos")))] = (
                        float(m.group("score")), m.group("aa").upper())
        if needed <= cached.keys():
            print(f"  reusing cached NetChop output ({len(cached):,} positions) "
                  f"- delete {NETCHOP_RAW.name} to force a rescore")
            return cached
        print(f"  cached output covers {len(needed & cached.keys()):,}/"
              f"{len(needed):,} needed positions - rescoring")

    ordered = sorted(accessions)
    n_chunks = (len(ordered) + CHUNK - 1) // CHUNK
    scores: dict[tuple[str, int], tuple[float, str]] = {}
    banner = ""
    total_rows = 0
    t0 = time.time()
    print(f"  {len(ordered):,} proteins in {n_chunks} chunks")

    with gzip.open(NETCHOP_RAW, "wt", encoding="utf-8") as raw:
        for ci in range(n_chunks):
            batch = ordered[ci * CHUNK:(ci + 1) * CHUNK]
            # Each sequence goes on ONE line, deliberately.
            #
            # NetChop's FASTA reader inserts a spurious X residue at every line
            # break in a wrapped sequence. With 60-character wrapping, protein
            # P49720 came back with X at position 61, shifting every later
            # position by one AND changing the scores either side of the break
            # (position 60 scored 0.470 wrapped against 0.864 unwrapped).
            # Writing sequences unwrapped avoids it entirely. The residue
            # identity assertion in the join is what caught this.
            with NETCHOP_FASTA.open("w", encoding="utf-8") as fh:
                for acc in batch:
                    fh.write(f">{acc}\n{proteins[acc]}\n")

            cmd = ["docker", "run", "--rm",
                   "-v", f"{TASK_ROOT.as_posix()}:/work", IMAGE,
                   "netChop", "-t", f"{THRESHOLD:.6f}", "-v", NETWORK_FLAG,
                   f"/work/data/interim/processing/{NETCHOP_FASTA.name}"]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode != 0:
                sys.exit(f"NetChop failed on chunk {ci+1}:\n{proc.stderr[:1500]}")

            for line in proc.stdout.splitlines():
                m = ROW_RE.match(line)
                if m:
                    total_rows += 1
                    key = (m.group("ident"), int(m.group("pos")))
                    if key in needed:
                        scores[key] = (float(m.group("score")),
                                       m.group("aa").upper())
                        raw.write(line + "\n")
                elif not banner and ("Cterm" in line or "20S" in line):
                    banner = line.strip()

            if (ci + 1) % 5 == 0 or ci + 1 == n_chunks:
                el = time.time() - t0
                print(f"    chunk {ci+1:>3}/{n_chunks}  kept {len(scores):,}  "
                      f"~{el/(ci+1)*(n_chunks-ci-1)/60:.1f} min left")

    print(f"  {time.time()-t0:.0f}s, scored {total_rows:,} positions, "
          f"kept {len(scores):,}")

    RUN_CONFIG.write_text(json.dumps({
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%S+00:00", time.gmtime()),
        "tool": "NetChop 3.1 (IEDB_NetChop-3.0 distribution)",
        "container_image": IMAGE,
        "network_flag": f"-v {NETWORK_FLAG}",
        "network_intended": "Cterm-3.0",
        "banner_line": banner,
        "threshold": THRESHOLD,
        "n_proteins_scored": len(accessions),
        "n_positions_parsed": len(scores),
        "why_cterm_not_20S": "the Week 3 target is C-terminal cleavage derived "
                             "from eluted ligands, which is what Cterm-3.0 was "
                             "trained on; Week 2 used 20S because its target was "
                             "in vitro all-bond digestion",
        "overlap_caveat": "NetChop Cterm training data is not distributed and is "
                          "described inconsistently; it may include MHC-I ligands "
                          "present in this holdout. Verdict carried from Week 2: "
                          "CANNOT_BE_ESTABLISHED",
        "fasta_must_be_unwrapped": True,
        "vendor_defect": "NetChop's FASTA reader inserts a spurious X residue at "
                         "every line break in a wrapped sequence. This shifts all "
                         "later positions by one and alters the scores around each "
                         "break (P49720 position 60: 0.470 wrapped vs 0.864 "
                         "unwrapped). Sequences are therefore written one per line. "
                         "Detected by the residue-identity assertion in the join, "
                         "which failed on 113,571 of 138,284 sites before the fix.",
    }, indent=2) + "\n", encoding="utf-8")
    return scores


def metrics(y, score, groups, threshold=THRESHOLD, n_boot=N_BOOT):
    y = np.asarray(y)
    score = np.asarray(score)
    pred = (score >= threshold).astype(np.int8)
    tp = int(((pred == 1) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())

    # Cluster bootstrap over proteins
    by_group = defaultdict(list)
    for i, g in enumerate(groups):
        by_group[g].append(i)
    keys = list(by_group)
    rng = np.random.default_rng(SEED)
    aucs, mccs = [], []
    for _ in range(n_boot):
        pick = rng.integers(0, len(keys), len(keys))
        idx = np.concatenate([by_group[keys[k]] for k in pick])
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        aucs.append(roc_auc_score(yy, score[idx]))
        mccs.append(matthews_corrcoef(yy, pred[idx]))
    lo_a, hi_a = (np.percentile(aucs, [2.5, 97.5]) if aucs else (np.nan, np.nan))
    lo_m, hi_m = (np.percentile(mccs, [2.5, 97.5]) if mccs else (np.nan, np.nan))

    return {
        "n_sites": len(y), "n_proteins": len(keys),
        "n_positive": int(y.sum()), "n_negative": int((y == 0).sum()),
        "auc": roc_auc_score(y, score),
        "auc_ci95_low": lo_a, "auc_ci95_high": hi_a,
        "mcc": matthews_corrcoef(y, pred),
        "mcc_ci95_low": lo_m, "mcc_ci95_high": hi_m,
        "sensitivity": tp / (tp + fn) if tp + fn else 0.0,
        "specificity": tn / (tn + fp) if tn + fp else 0.0,
        "ppv": tp / (tp + fp) if tp + fp else 0.0,
        "npv": tn / (tn + fn) if tn + fn else 0.0,
        "accuracy": (tp + tn) / len(y),
        "majority_class_accuracy": max(y.mean(), 1 - y.mean()),
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "bootstrap_replicates": n_boot, "threshold": threshold,
    }


def main() -> int:
    for p in (TEST, MODEL, FASTA):
        if not p.exists():
            sys.exit(f"missing {p}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading")
    bundle = joblib.load(MODEL)
    model, alphabet, n_sym = bundle["model"], bundle["alphabet"], bundle["n_symbols"]
    test = load_sites(TEST)
    proteins = load_fasta(FASTA)
    print(f"  {len(test):,} test sites, model = {bundle['kind']}")

    print("\nScoring with the in-house model")
    X = encode([r["window"] for r in test], alphabet, n_sym)
    inhouse = model.predict_proba(X)[:, 1]

    print("\nScoring with NetChop C-term")
    accs = {r["accession"] for r in test}
    needed = {(r["accession"], int(r["position"])) for r in test}
    netchop = run_netchop(accs, proteins, needed)

    # Join, asserting the residue NetChop reports matches the protein sequence.
    # This is the check that caught NetChop's line-break defect, so it stays
    # strict. The one tolerated difference is a non-standard residue: NetChop's
    # alphabet has no U (selenocysteine) or O, and reports X for them. That is an
    # encoding difference at the correct position, not a misalignment.
    STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
    rows, mismatches, missing, nonstandard = [], 0, 0, 0
    for r, s in zip(test, inhouse):
        key = (r["accession"], int(r["position"]))
        hit = netchop.get(key)
        if hit is None:
            missing += 1
            continue
        nc_score, nc_aa = hit
        true_aa = proteins[r["accession"]][int(r["position"]) - 1].upper()
        if nc_aa != true_aa:
            if nc_aa == "X" and true_aa not in STANDARD:
                nonstandard += 1          # benign: NetChop has no symbol for it
            else:
                mismatches += 1
                print(f"    MISMATCH {r['accession']} pos {r['position']}: "
                      f"NetChop {nc_aa} vs sequence {true_aa}")
                continue
        rows.append({**r, "inhouse_score": float(s), "netchop_score": nc_score})

    print(f"  joined {len(rows):,} sites (missing {missing:,}, "
          f"non-standard residue {nonstandard:,}, mismatch {mismatches:,})")
    if mismatches:
        sys.exit("position convention mismatch - aborting")

    train_windows = {r["window"] for r in load_sites(TRAIN)}
    for r in rows:
        r["window_seen_in_train"] = int(r["window"] in train_windows)

    with gzip.open(OUT_SITES, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    subsets = {
        "all_test_sites": rows,
        "windows_unseen_in_train": [r for r in rows
                                    if not r["window_seen_in_train"]],
    }

    out = []
    print()
    for subset_name, sub in subsets.items():
        y = [int(r["label"]) for r in sub]
        g = [r["accession"] for r in sub]
        for model_name, col in (("inhouse_" + bundle["kind"], "inhouse_score"),
                                ("netchop_cterm", "netchop_score")):
            m = metrics(y, [r[col] for r in sub], g)
            out.append({"subset": subset_name, "model": model_name, **m})
            print(f"  {subset_name:26s} {model_name:28s} "
                  f"AUC {m['auc']:.4f} [{m['auc_ci95_low']:.4f}-{m['auc_ci95_high']:.4f}]  "
                  f"MCC {m['mcc']:.4f}")

    with OUT_METRICS.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    print(f"\nwrote {OUT_METRICS.name} and {OUT_SITES.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
