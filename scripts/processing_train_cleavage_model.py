#!/usr/bin/env python3
"""
Week 3, step 3: train the in-house classical cleavage model.

"Classical" here means the non-quantum arm of the project, so any conventional
method is fair. Two are trained and the better one on a held-out validation
split is kept:

    logistic regression  - linear, interpretable, gives a per-position residue
                           weight matrix that can be read directly
    gradient boosting    - captures position interactions a linear model cannot

Features are a one-hot encoding of the 20-residue window around the bond
(20 positions x 21 symbols = 420 binary features). No evolutionary or structural
information is used, so the model depends on nothing but the sequence NetChop
also sees.

The validation split is carved out of training BY PROTEIN, for the same reason
the test split is: windows from one protein overlap.

Writes to models/processing/:
    cleavage_model.joblib
    cleavage_model_config.json
    validation_metrics.csv
    logreg_position_weights.csv

Run from the repository root:
    python ./scripts/processing_train_cleavage_model.py
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import matthews_corrcoef, roc_auc_score
import joblib
import lightgbm as lgb

TASK_ROOT = Path(__file__).resolve().parents[1]   # repository root

TRAIN = TASK_ROOT / "data/processed/processing/cleavage_sites_train.csv.gz"
BUILD_REPORT = TASK_ROOT / "data/processed/processing/cleavage_dataset_build_report.json"
OUT_DIR = TASK_ROOT / "models/processing"

ALPHABET = "ACDEFGHIKLMNPQRSTVWY" + "X"
AA_INDEX = {a: i for i, a in enumerate(ALPHABET)}
N_SYM = len(ALPHABET)

VAL_FRACTION = 0.15
SEED = 20261201


def val_split(acc: str) -> bool:
    """True if this protein goes to validation. Hash-stable, protein-level."""
    h = hashlib.sha256(f"val:{SEED}:{acc}".encode()).hexdigest()
    return (int(h[:8], 16) / 0xFFFFFFFF) < VAL_FRACTION


def load(path: Path):
    windows, labels, accs = [], [], []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            windows.append(row["window"])
            labels.append(int(row["label"]))
            accs.append(row["accession"])
    return windows, np.asarray(labels, dtype=np.int8), accs


def encode(windows: list[str]) -> sparse.csr_matrix:
    """One-hot encode a list of fixed-length windows into a sparse matrix."""
    n = len(windows)
    width = len(windows[0])
    indptr = np.arange(n + 1, dtype=np.int64) * width
    indices = np.empty(n * width, dtype=np.int32)
    k = 0
    for w in windows:
        for p, ch in enumerate(w):
            indices[k] = p * N_SYM + AA_INDEX.get(ch, AA_INDEX["X"])
            k += 1
    data = np.ones(n * width, dtype=np.float32)
    return sparse.csr_matrix((data, indices, indptr),
                             shape=(n, width * N_SYM))


def metrics(y, score, threshold=0.5) -> dict:
    pred = (score >= threshold).astype(np.int8)
    tp = int(((pred == 1) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())
    return {
        "auc": float(roc_auc_score(y, score)),
        "mcc": float(matthews_corrcoef(y, pred)),
        "sensitivity": tp / (tp + fn) if tp + fn else 0.0,
        "specificity": tn / (tn + fp) if tn + fp else 0.0,
        "ppv": tp / (tp + fp) if tp + fp else 0.0,
        "npv": tn / (tn + fn) if tn + fn else 0.0,
        "accuracy": (tp + tn) / len(y),
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
    }


def main() -> int:
    if not TRAIN.exists():
        sys.exit(f"missing {TRAIN} - run processing_build_cleavage_dataset.py first")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading training sites")
    windows, y, accs = load(TRAIN)
    print(f"  {len(windows):,} rows, {len(set(accs)):,} proteins")

    is_val = np.array([val_split(a) for a in accs])
    print(f"  fit    {int((~is_val).sum()):,} rows / "
          f"{len({a for a, v in zip(accs, is_val) if not v}):,} proteins")
    print(f"  val    {int(is_val.sum()):,} rows / "
          f"{len({a for a, v in zip(accs, is_val) if v}):,} proteins")

    print("\nEncoding windows")
    X = encode(windows)
    print(f"  {X.shape[0]:,} x {X.shape[1]} sparse one-hot")

    X_fit, y_fit = X[~is_val], y[~is_val]
    X_val, y_val = X[is_val], y[is_val]

    results = {}

    print("\nTraining logistic regression")
    t0 = time.time()
    lr = LogisticRegression(C=1.0, max_iter=400, solver="lbfgs", n_jobs=-1)
    lr.fit(X_fit, y_fit)
    s_lr = lr.predict_proba(X_val)[:, 1]
    results["logistic_regression"] = metrics(y_val, s_lr)
    print(f"  {time.time()-t0:.0f}s  AUC {results['logistic_regression']['auc']:.4f}"
          f"  MCC {results['logistic_regression']['mcc']:.4f}")

    print("\nTraining gradient boosting")
    t0 = time.time()
    # n_estimators is a ceiling, not a target: early stopping on the validation
    # split decides where to stop. An earlier run capped at 600 and was still
    # improving, so the ceiling is set high enough to let it converge.
    gbm = lgb.LGBMClassifier(
        n_estimators=4000, learning_rate=0.08, num_leaves=63,
        min_child_samples=40, subsample=0.9, subsample_freq=1,
        colsample_bytree=0.8, random_state=SEED, n_jobs=-1, verbose=-1)
    gbm.fit(X_fit, y_fit, eval_set=[(X_val, y_val)], eval_metric="auc",
            callbacks=[lgb.early_stopping(40, verbose=False)])
    s_gbm = gbm.predict_proba(X_val)[:, 1]
    results["gradient_boosting"] = metrics(y_val, s_gbm)
    print(f"  {time.time()-t0:.0f}s  AUC {results['gradient_boosting']['auc']:.4f}"
          f"  MCC {results['gradient_boosting']['mcc']:.4f}"
          f"  (best iter {gbm.best_iteration_})")

    best = max(results, key=lambda k: results[k]["auc"])
    model = lr if best == "logistic_regression" else gbm
    print(f"\nSelected: {best}  (AUC {results[best]['auc']:.4f})")

    joblib.dump({"model": model, "alphabet": ALPHABET,
                 "n_symbols": N_SYM, "kind": best},
                OUT_DIR / "classical_processing_cleavage_model.joblib")

    with (OUT_DIR / "classical_processing_validation_metrics.csv").open("w", newline="",
                                                   encoding="utf-8") as fh:
        cols = ["model", "auc", "mcc", "sensitivity", "specificity", "ppv",
                "npv", "accuracy", "tp", "fp", "tn", "fn"]
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for name, m in results.items():
            w.writerow({"model": name, **{k: m[k] for k in cols[1:]}})

    # The linear model's coefficients are a readable cleavage motif: one weight
    # per (position, residue). Exported whether or not it was selected.
    build = json.loads(BUILD_REPORT.read_text(encoding="utf-8"))
    up = build["window"]["upstream"]
    coefs = lr.coef_.ravel()
    with (OUT_DIR / "classical_processing_position_weights.csv").open("w", newline="",
                                                        encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["position_label", "offset_from_bond", "residue", "weight"])
        for p in range(up + build["window"]["downstream"]):
            offset = p - up + 1 if p >= up else p - up
            label = f"P{up - p}" if p < up else f"P{p - up + 1}'"
            for a in ALPHABET:
                w.writerow([label, offset, a, f"{coefs[p * N_SYM + AA_INDEX[a]]:.6f}"])

    (OUT_DIR / "classical_processing_model_manifest.json").write_text(json.dumps({
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%S+00:00", time.gmtime()),
        "target": "C-terminal proteasomal cleavage",
        "selected_model": best,
        "candidates": list(results),
        "features": {"encoding": "one-hot", "alphabet": ALPHABET,
                     "window_residues": X.shape[1] // N_SYM,
                     "n_features": int(X.shape[1])},
        "logistic_regression": {"C": 1.0, "solver": "lbfgs", "max_iter": 400},
        "gradient_boosting": {"n_estimators_ceiling": 4000, "learning_rate": 0.08,
                              "num_leaves": 63, "min_child_samples": 40,
                              "subsample": 0.9, "colsample_bytree": 0.8,
                              "best_iteration": int(gbm.best_iteration_ or 0)},
        "validation_split": {"method": "by source protein, sha256 of accession",
                             "fraction": VAL_FRACTION, "seed": SEED},
        "validation_metrics": results,
        "threshold": 0.5,
        "note": "threshold left at 0.5 and not tuned; tuning on validation and "
                "reporting on test would still be a fitted choice and is recorded "
                "as untuned for comparability with NetChop's own default",
    }, indent=2) + "\n", encoding="utf-8")

    print(f"\nwrote model, config, validation metrics and position weights to "
          f"{OUT_DIR}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
