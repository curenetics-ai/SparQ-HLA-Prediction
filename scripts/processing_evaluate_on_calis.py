#!/usr/bin/env python3
"""
Week 3, step 5: the independent check - score CALIS with the in-house model.

Why this matters more than the main holdout comparison.

The Week 3 test set and the Week 3 training set come from the same source:
IEDB eluted ligands, the same mass-spectrometry methods, the same biases. A
model trained on that data can learn the quirks of how the labels were
generated - MS detectability, ligand length preferences, allele representation -
and not only proteasome biology. NetChop never saw that data, so it cannot.

Part of the in-house model's margin on the holdout may therefore be domain match
rather than better cleavage prediction.

CALIS 2015 is a different measurement entirely: in vitro digestion of synthetic
HIV peptides, read out by Edman sequencing, not mass spectrometry, and labelled
for every internal bond rather than only C-termini. It is also disjoint from the
in-house training data at the source-protein level - the model was trained on
human proteins and CALIS is HIV-1 GAG/TAT.

So if the in-house advantage survives here, it is cleavage specificity. If it
collapses, it was an artefact of the label-generation process.

Two things count against the in-house model here and are not corrected:
  * Its windows are heavily X-padded. CALIS peptides are 17-30 residues, so a
    20-residue window around a bond runs off the end. The model was trained on
    full proteins and rarely saw padding except at protein termini.
  * Its target was C-terminal cleavage from ligands. CALIS labels every internal
    bond from in vitro digestion. Related, but not the same question.

Writes to results/tables/:
    classical_processing_calis_crosscheck.csv
    classical_processing_calis_scored_sites.csv

Run from the repository root:
    python ./scripts/processing_evaluate_on_calis.py
"""

from __future__ import annotations

import csv
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import joblib
from sklearn.metrics import matthews_corrcoef, roc_auc_score

REPO_ROOT = Path(__file__).resolve().parents[1]
TASK_ROOT = REPO_ROOT

LABELS = REPO_ROOT / "data/processed/cleavage/calis_2015_cleavage_site_labels.csv"
NETCHOP = TASK_ROOT / "data/processed/processing/netchop_predictions.csv"
MODEL = TASK_ROOT / "models/processing/classical_processing_cleavage_model.joblib"
BUILD_REPORT = TASK_ROOT / "data/processed/processing/cleavage_dataset_build_report.json"

OUT_DIR = TASK_ROOT / "results/tables"
OUT_METRICS = OUT_DIR / "classical_processing_calis_crosscheck.csv"
OUT_SITES = OUT_DIR / "classical_processing_calis_scored_sites.csv"

PAD = "X"
THRESHOLD = 0.5
N_BOOT = 2000
SEED = 20261201


def window(seq: str, pos: int, up: int, down: int) -> str:
    """Window around a cleavage after 1-based position `pos`, padded at the ends."""
    left = seq[max(0, pos - up):pos]
    left = PAD * (up - len(left)) + left
    right = seq[pos:pos + down]
    right = right + PAD * (down - len(right))
    return left + right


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


def metrics(y, score, groups, threshold=THRESHOLD):
    y = np.asarray(y)
    score = np.asarray(score, dtype=float)
    pred = (score >= threshold).astype(np.int8)
    tp = int(((pred == 1) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())

    by = defaultdict(list)
    for i, g in enumerate(groups):
        by[g].append(i)
    keys = list(by)
    rng = np.random.default_rng(SEED)
    aucs, mccs = [], []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(keys), len(keys))
        idx = np.concatenate([by[keys[k]] for k in pick])
        yy = y[idx]
        if yy.min() == yy.max():
            continue
        aucs.append(roc_auc_score(yy, score[idx]))
        mccs.append(matthews_corrcoef(yy, pred[idx]))
    lo_a, hi_a = (np.percentile(aucs, [2.5, 97.5]) if aucs else (np.nan, np.nan))
    lo_m, hi_m = (np.percentile(mccs, [2.5, 97.5]) if mccs else (np.nan, np.nan))

    n_pos = int(y.sum())
    return {
        "n_peptides": len(keys), "n_sites": len(y),
        "n_cleaved": n_pos, "n_not_cleaved": int((y == 0).sum()),
        "auc": roc_auc_score(y, score),
        "auc_ci95_low": lo_a, "auc_ci95_high": hi_a,
        "mcc": matthews_corrcoef(y, pred),
        "mcc_ci95_low": lo_m, "mcc_ci95_high": hi_m,
        "sensitivity": tp / (tp + fn) if tp + fn else 0.0,
        "specificity": tn / (tn + fp) if tn + fp else 0.0,
        "ppv": tp / (tp + fp) if tp + fp else 0.0,
        "npv": tn / (tn + fn) if tn + fn else 0.0,
        "accuracy": (tp + tn) / len(y),
        "never_cut_baseline_accuracy": (len(y) - n_pos) / len(y),
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "bootstrap_replicates": N_BOOT, "threshold": THRESHOLD,
    }


def main() -> int:
    for p in (LABELS, NETCHOP, MODEL, BUILD_REPORT):
        if not p.exists():
            sys.exit(f"missing {p}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    build = json.loads(BUILD_REPORT.read_text(encoding="utf-8"))
    up = build["window"]["upstream"]
    down = build["window"]["downstream"]

    bundle = joblib.load(MODEL)
    model, alphabet, n_sym = bundle["model"], bundle["alphabet"], bundle["n_symbols"]

    with LABELS.open("r", encoding="utf-8-sig", newline="") as fh:
        labels = list(csv.DictReader(fh))
    print(f"CALIS labels: {len(labels):,}")

    # Week 2 NetChop predictions, keyed by (peptide, network, position).
    netchop = {}
    with NETCHOP.open("r", encoding="utf-8-sig", newline="") as fh:
        for r in csv.DictReader(fh):
            netchop[(r["peptide_name"], r["network"],
                     int(r["position_1based"]))] = r

    rows = []
    for lab in labels:
        pep = lab["sequence"].upper()
        pos = int(lab["candidate_cleavage_after_residue_position_1based"])
        if pep[pos - 1].upper() != lab["left_residue"].upper():
            sys.exit(f"residue mismatch {lab['peptide_name']} pos {pos} "
                     "- position convention is misaligned")
        row = {
            "peptide_name": lab["peptide_name"],
            "proteasome_type": lab["proteasome_type"],
            "position_1based": pos,
            "left_residue": lab["left_residue"],
            "observed_cleaved": int(lab["is_cleaved"]),
            "window": window(pep, pos, up, down),
        }
        for net in ("Cterm", "20S"):
            hit = netchop.get((lab["peptide_name"], net, pos))
            row[f"netchop_{net}_score"] = float(hit["netchop_score"]) if hit else None
        rows.append(row)

    missing = [r for r in rows if r["netchop_Cterm_score"] is None]
    if missing:
        sys.exit(f"{len(missing)} sites have no NetChop score")

    print("Scoring with the in-house model")
    X = encode([r["window"] for r in rows], alphabet, n_sym)
    for r, s in zip(rows, model.predict_proba(X)[:, 1]):
        r["inhouse_score"] = float(s)

    pad_frac = np.mean([r["window"].count(PAD) / len(r["window"]) for r in rows])
    print(f"  mean padding in CALIS windows: {pad_frac*100:.1f}% "
          f"(training windows came from full proteins)")

    with OUT_SITES.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    out = []
    print()
    for ptype in ("immunoproteasome", "constitutive_proteasome"):
        sub = [r for r in rows if r["proteasome_type"] == ptype]
        if not sub:
            continue
        y = [r["observed_cleaved"] for r in sub]
        g = [r["peptide_name"] for r in sub]
        for name, col in (("inhouse_" + bundle["kind"], "inhouse_score"),
                          ("netchop_cterm", "netchop_Cterm_score"),
                          ("netchop_20S", "netchop_20S_score")):
            m = metrics(y, [r[col] for r in sub], g)
            out.append({"proteasome_type": ptype, "model": name, **m})
            print(f"  {ptype:24s} {name:28s} "
                  f"AUC {m['auc']:.4f} [{m['auc_ci95_low']:.4f}-{m['auc_ci95_high']:.4f}]  "
                  f"MCC {m['mcc']:.4f}")

    with OUT_METRICS.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    print(f"\nwrote {OUT_METRICS.name} and {OUT_SITES.name}")
    print("\nNote: CALIS totals are the literal Table S1 transcription "
          "(I=140, C=139). The article reports 148/150 and 150/148; that "
          "discrepancy is preserved from Week 2, not reconciled. If the article "
          "is correct, roughly 6-8% of positive labels are missing here and "
          "every sensitivity figure above is a floor.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
