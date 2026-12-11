#!/usr/bin/env python
"""Prepare reproducible numerical peptide-HLA features for the binding QNN.

This script is a standalone data-loading and feature-encoding step. It reuses
Week 3's validated dataset loader and biological feature generator, then fits a
320-feature chi-square selector and MaxAbsScaler on the training split only.
The fitted transformations are applied unchanged to the untouched holdout.

The resulting NPZ files contain the numerical matrix, binary labels, row
identifiers and feature names. A provisional angle array theta = pi * X is
also included for teams considering angle encoding; the quantum team may
replace this adapter if its final encoding scheme differs.

This script does NOT train a classifier, build a quantum circuit, or establish
that 320 features / 40 qubits / eight re-upload blocks are the final design.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import joblib
import numpy as np
from sklearn.feature_extraction import DictVectorizer
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.preprocessing import MaxAbsScaler

ROOT = Path(__file__).resolve().parents[1]
TRAIN_PATH = ROOT / "data/processed/binding/iedb_2chain_train.csv"
HOLDOUT_PATH = ROOT / "data/processed/binding/iedb_2chain_holdout_netmhcpan_disjoint.csv"
OUTPUT_DIR = ROOT / "data/processed/binding/qnn_features"
MODEL_DIR = ROOT / "models/binding"
TABLE_DIR = ROOT / "results/tables"
DEFAULT_K = 320
MIN_NETMHCPAN_LENGTH = 8
ANGLE_MAX = float(np.pi)
RANDOM_STATE = 42  # recorded for provenance; feature selection itself is deterministic


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def import_week3_feature_functions():
    scripts_dir = str(ROOT / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    try:
        from train_classical_binding import load_dataset, make_features
    except Exception as exc:  # pragma: no cover - path-specific diagnostic
        raise RuntimeError(
            "Could not import load_dataset() and make_features() from "
            "scripts/train_classical_binding.py. Run this script from the "
            "repository structure with that Week 3 script present."
        ) from exc
    return load_dataset, make_features


def dense_float32(matrix: Any, name: str) -> np.ndarray:
    """Convert sparse/dense sklearn output to a finite float32 matrix."""
    dense = matrix.toarray() if hasattr(matrix, "toarray") else np.asarray(matrix)
    dense = np.asarray(dense, dtype=np.float32)
    if dense.ndim != 2:
        raise RuntimeError(f"{name} must be 2-D; got shape {dense.shape}")
    if not np.isfinite(dense).all():
        raise RuntimeError(f"{name} contains NaN or infinite values")
    return dense


def save_npz(
    path: Path,
    X: np.ndarray,
    X_maxabs: np.ndarray,
    rows: list[dict],
    feature_names: np.ndarray,
) -> None:
    y = np.asarray([int(row["binary_label"]) for row in rows], dtype=np.int8)
    peptides = np.asarray([row["peptide"] for row in rows], dtype=str)
    alleles = np.asarray([row["hla_allele"] for row in rows], dtype=str)
    lengths = np.asarray([len(row["peptide"]) for row in rows], dtype=np.int16)
    loci = np.asarray([row["hla_allele"][4] for row in rows], dtype=str)
    theta = (np.pi * X).astype(np.float32, copy=False)

    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path,
        X=X,
        X_maxabs=X_maxabs,
        theta=theta,
        y=y,
        peptide=peptides,
        hla_allele=alleles,
        locus=loci,
        peptide_length=lengths,
        feature_names=np.asarray(feature_names, dtype=str),
    )


def write_feature_names(path: Path, feature_names: np.ndarray, selector: SelectKBest) -> None:
    scores = np.asarray(selector.scores_, dtype=float)
    support_indices = selector.get_support(indices=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["selected_index", "feature_name", "chi2_score", "chi2_p_value"],
        )
        writer.writeheader()
        for selected_index, original_index in enumerate(support_indices, start=0):
            pvalues = getattr(selector, "pvalues_", None)
            pvalue = None if pvalues is None else float(pvalues[original_index])
            score = float(scores[original_index])
            writer.writerow({
                "selected_index": selected_index,
                "feature_name": str(feature_names[selected_index]),
                "chi2_score": score if np.isfinite(score) else "",
                "chi2_p_value": pvalue if pvalue is not None and np.isfinite(pvalue) else "",
            })


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k", type=int, default=DEFAULT_K,
                        help=f"Number of supervised features to select (default: {DEFAULT_K}).")
    args = parser.parse_args()
    k = args.k
    if k < 1:
        raise SystemExit("--k must be a positive integer")

    print("========== BINDING QNN FEATURE PREPARATION ==========")
    print("Target: experimentally measured peptide-HLA class I binding only.")
    print("This script loads and encodes features; it does not train a predictor or quantum circuit.")
    print(f"Selected dimensions: {k}; feature scaling: [0, 1]; provisional angle map: theta = pi * x")

    if not TRAIN_PATH.exists() or not HOLDOUT_PATH.exists():
        raise FileNotFoundError(
            "Required processed binding datasets were not found. Expected:\n"
            f"  {TRAIN_PATH}\n  {HOLDOUT_PATH}"
        )

    load_dataset, make_features = import_week3_feature_functions()
    train_rows = load_dataset(TRAIN_PATH, "training")
    holdout_rows = load_dataset(HOLDOUT_PATH, "holdout")

    train_sequences = {row["peptide"] for row in train_rows}
    holdout_sequences = {row["peptide"] for row in holdout_rows}
    overlap = train_sequences & holdout_sequences
    if overlap:
        raise RuntimeError(f"Train/holdout peptide overlap detected: {len(overlap)} sequences")

    y_train = np.asarray([int(row["binary_label"]) for row in train_rows], dtype=np.int64)
    X_train_dicts = [make_features(row) for row in train_rows]
    X_holdout_dicts = [make_features(row) for row in holdout_rows]

    print(f"Training rows: {len(train_rows):,}; unique peptides: {len(train_sequences):,}; "
          f"alleles: {len({r['hla_allele'] for r in train_rows})}; "
          f"positive/negative: {int(y_train.sum()):,}/{int((y_train == 0).sum()):,}")
    print(f"Holdout rows: {len(holdout_rows):,}; unique peptides: {len(holdout_sequences):,}; "
          f"alleles: {len({r['hla_allele'] for r in holdout_rows})}; "
          f"positive/negative: {sum(int(r['binary_label']) for r in holdout_rows):,}/"
          f"{sum(1-int(r['binary_label']) for r in holdout_rows):,}")
    print(f"Shared training/holdout peptide sequences: {len(overlap)}")

    # Fit vocabulary, supervised feature selection and scaling on training data only.
    vectorizer = DictVectorizer(sparse=True, dtype=np.float64)
    X_train_sparse = vectorizer.fit_transform(X_train_dicts)
    all_feature_names = vectorizer.get_feature_names_out()
    original_dimensions = int(X_train_sparse.shape[1])
    if k > original_dimensions:
        raise RuntimeError(f"Requested k={k}, but only {original_dimensions} features exist")

    selector = SelectKBest(score_func=chi2, k=k)
    X_train_selected = selector.fit_transform(X_train_sparse, y_train)
    scaler = MaxAbsScaler()
    X_train_scaled_sparse = scaler.fit_transform(X_train_selected)

    selected_feature_names = all_feature_names[selector.get_support()]
    if len(selected_feature_names) != k:
        raise RuntimeError(f"Expected {k} selected features; got {len(selected_feature_names)}")

    X_holdout_sparse = vectorizer.transform(X_holdout_dicts)
    X_holdout_selected = selector.transform(X_holdout_sparse)
    X_holdout_scaled_sparse = scaler.transform(X_holdout_selected)

    X_train_maxabs = dense_float32(X_train_scaled_sparse, "X_train_maxabs")
    X_holdout_maxabs = dense_float32(X_holdout_scaled_sparse, "X_holdout_maxabs")

    # MaxAbsScaler is fitted on training data. An unseen holdout value can
    # legitimately exceed the training maximum for a feature, so preserve the
    # raw scaled values and separately clip the shared model input to [0, 1].
    tolerance = 1e-6
    if X_train_maxabs.min(initial=0.0) < -tolerance or X_holdout_maxabs.min(initial=0.0) < -tolerance:
        raise RuntimeError("Encoded features contain values below zero")
    if X_train_maxabs.max(initial=0.0) > 1.0 + tolerance:
        raise RuntimeError("Training MaxAbs-scaled features unexpectedly exceed [0, 1]")

    X_train = np.clip(X_train_maxabs, 0.0, 1.0).astype(np.float32, copy=False)
    X_holdout = np.clip(X_holdout_maxabs, 0.0, 1.0).astype(np.float32, copy=False)
    holdout_clipped_values = int(np.count_nonzero(X_holdout_maxabs > 1.0))

    common_indices = np.asarray(
        [i for i, row in enumerate(holdout_rows) if len(row["peptide"]) >= MIN_NETMHCPAN_LENGTH],
        dtype=int,
    )
    if len(common_indices) != 3285:
        raise RuntimeError(
            "Expected 3,285 NetMHCpan-length-eligible holdout observations; "
            f"found {len(common_indices)}. Inspect the holdout and eligibility definition."
        )
    common_rows = [holdout_rows[i] for i in common_indices]
    X_common = X_holdout[common_indices]

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    MODEL_DIR.mkdir(parents=True, exist_ok=True)

    train_npz = OUTPUT_DIR / f"binding_qnn_{k}_train.npz"
    holdout_npz = OUTPUT_DIR / f"binding_qnn_{k}_holdout.npz"
    common_npz = OUTPUT_DIR / f"binding_qnn_{k}_holdout_netmhcpan_common.npz"


    #potential issue!
    # FIX: Original loop attempted to unpack 4 values into 3 variables.
    # Added X_maxabs to resolve the ValueError during dataset export.
    #for path, X, rows in [
    for path, X, X_maxabs, rows in [    
        (train_npz, X_train, X_train_maxabs, train_rows),
        (holdout_npz, X_holdout, X_holdout_maxabs, holdout_rows),
        (common_npz, X_common, X_holdout_maxabs[common_indices], common_rows),
    ]:
        save_npz(path, X, X_maxabs, rows, selected_feature_names)

    preprocessing_path = MODEL_DIR / f"binding_qnn_{k}_preprocessor.joblib"
    joblib.dump({
        "vectorizer": vectorizer,
        "selector": selector,
        "scaler": scaler,
        "feature_names": selected_feature_names,
        "n_features": k,
        "angle_mapping": "theta = pi * x (provisional adapter; change if final circuit specifies another encoding)",
    }, preprocessing_path)

    feature_names_path = TABLE_DIR / f"binding_qnn_{k}_feature_names.csv"
    write_feature_names(feature_names_path, selected_feature_names, selector)

    manifest = {
        "project": "SparQ-HLA-Prediction",
        "experiment": "Week 4 HLA-I binding numerical feature export for quantum/classical experiments",
        "status": "prepared_input_representation_not_quantum_model_or_matched_control",
        "prediction_target": "binary outcomes derived from experimentally measured peptide-HLA class I binding assays",
        "not_prediction_targets": [
            "natural peptide presentation / eluted-ligand detection",
            "T-cell immunogenicity",
            "clinical immunotherapy response",
        ],
        "source_feature_generator": "scripts/train_classical_binding.py:make_features",
        "source_dataset_loader": "scripts/train_classical_binding.py:load_dataset",
        "training_file": str(TRAIN_PATH.relative_to(ROOT)).replace("/", "\\"),
        "training_sha256": sha256_file(TRAIN_PATH),
        "holdout_file": str(HOLDOUT_PATH.relative_to(ROOT)).replace("/", "\\"),
        "holdout_sha256": sha256_file(HOLDOUT_PATH),
        "training_rows": len(train_rows),
        "training_unique_peptides": len(train_sequences),
        "training_positive": int(y_train.sum()),
        "training_negative": int((y_train == 0).sum()),
        "holdout_rows": len(holdout_rows),
        "holdout_unique_peptides": len(holdout_sequences),
        "holdout_positive": int(sum(int(r["binary_label"]) for r in holdout_rows)),
        "holdout_negative": int(sum(1-int(r["binary_label"]) for r in holdout_rows)),
        "shared_train_holdout_peptide_sequences": len(overlap),
        "original_sparse_feature_dimensions": original_dimensions,
        "selection": {
            "method": "SelectKBest(score_func=chi2)",
            "selected_feature_count": k,
            "fit_scope": "training split only, after grouped-CV model/feature-count selection",
            "label_used_for_feature_selection": "training binary_label only",
            "selected_feature_names_file": str(feature_names_path.relative_to(ROOT)).replace("/", "\\"),
        },
        "scaling": {
            "method": "MaxAbsScaler fitted on training selected features",
            "raw_scaled_values_key": "X_maxabs",
            "shared_model_input_key": "X",
            "shared_model_input_postprocessing": "clip X_maxabs to [0, 1]; apply identically to the classical control and quantum adapter",
            "quantum_angle_adapter": "theta = pi * X after clipping to [0, 1]; provisional only",
            "holdout_values_above_training_max_clipped": holdout_clipped_values,
        },
        "row_identity_fields": ["peptide", "hla_allele", "locus", "peptide_length"],
        "label_encoding": {"0": "experimentally classified non-binder", "1": "experimentally classified binder"},
        "matrix_format": "NumPy compressed NPZ; X float32, y int8, string row identifiers and feature_names",
        "shapes": {
            "X_train": list(X_train.shape),
            "X_holdout": list(X_holdout.shape),
            "X_holdout_netmhcpan_common": list(X_common.shape),
        },
        "outputs": {
            "train_npz": str(train_npz.relative_to(ROOT)).replace("/", "\\"),
            "holdout_npz": str(holdout_npz.relative_to(ROOT)).replace("/", "\\"),
            "holdout_netmhcpan_common_npz": str(common_npz.relative_to(ROOT)).replace("/", "\\"),
            "preprocessor_joblib": str(preprocessing_path.relative_to(ROOT)).replace("/", "\\"),
            "feature_names_csv": str(feature_names_path.relative_to(ROOT)).replace("/", "\\"),
        },
        "provisional_qubit_mapping": {
            "planning_floor_qubits": 40,
            "features_per_block": 40,
            "conceptual_reupload_blocks_for_320_features": 8,
            "warning": "This is a data-layout proposal only. Final mapping depends on the quantum team's confirmed encoding and circuit specification.",
        },
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "random_state_recorded": RANDOM_STATE,
        "scientific_note": "These arrays encode measured peptide-HLA binding examples only. Eluted-ligand identification, natural presentation and T-cell immunogenicity are distinct outcomes.",
    }
    manifest_path = TABLE_DIR / f"binding_qnn_{k}_feature_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print("\n========== ENCODING SUMMARY ==========")
    print(f"Original sparse feature dimensions: {original_dimensions:,}")
    print(f"Selected features: {k:,}")
    print(f"X_train shape: {X_train.shape}; clipped shared-input range=[{X_train.min():.4f}, {X_train.max():.4f}]")
    print(f"X_holdout shape: {X_holdout.shape}; clipped shared-input range=[{X_holdout.min():.4f}, {X_holdout.max():.4f}]")
    print(f"Holdout scaled values clipped at 1.0: {holdout_clipped_values:,}")
    print(f"Common NetMHCpan rows: {len(common_rows):,}")
    print(f"Provisional angle range: [0, {np.pi:.6f}] radians")

    print("\nOUTPUTS")
    for path in [train_npz, holdout_npz, common_npz, preprocessing_path, feature_names_path, manifest_path]:
        print(f"  {path.relative_to(ROOT)} ({path.stat().st_size / (1024 * 1024):.2f} MB)")

    print("\nPASS: feature generation reused the Week 3 make_features() function.")
    print("PASS: vectorizer, chi-square selector and scaler fitted on training data only.")
    print("PASS: holdout transformed with the frozen training-fitted transformations.")
    print("PASS: no shared peptide sequences between training and holdout.")
    print("NOTE: 320 features / 40 qubits / 8 blocks is provisional; the quantum team's final circuit specification governs the final adapter.")


if __name__ == "__main__":
    main()
