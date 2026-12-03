#!/usr/bin/env python3
"""Train and evaluate the in-house classical HLA-I binding baseline.

Prediction target: binary outcomes from experimentally measured peptide-HLA
binding assays only. This is NOT a natural peptide-presentation or T-cell
immunogenicity model.

Run from the repository root:
    python scripts/train_classical_binding.py

Method:
- Sparse peptide features: amino-acid composition, N/C terminal positions,
  peptide length, HLA identity and allele-by-position interactions.
- L2-regularised logistic regression.
- Five-fold StratifiedGroupKFold CV grouped by peptide sequence.
- Hyperparameter selection uses training data only; the final holdout is used
  once after model selection.

Compatibility note:
- scikit-learn 1.9.x's liblinear/sag/saga logistic-regression solvers require
  32-bit sparse matrix indices. DictVectorizer/SciPy may produce int64 indices.
- lbfgs supports sparse input with 64-bit indices and is used here.
- In scikit-learn >=1.8, L2 is selected with l1_ratio=0.0; penalty='l2' is
  deprecated and intentionally omitted.
"""
from __future__ import annotations

import csv
import hashlib
import json
import platform
import sys
import warnings
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import joblib
import numpy as np
import scipy
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import GridSearchCV, StratifiedGroupKFold
from sklearn.pipeline import Pipeline

ROOT = Path(__file__).resolve().parents[1]
TRAIN_PATH = ROOT / "data/processed/binding/iedb_2chain_train.csv"
HOLDOUT_PATH = ROOT / "data/processed/binding/iedb_2chain_holdout_netmhcpan_disjoint.csv"

MODEL_DIR = ROOT / "models/binding"
RESULTS_DIR = ROOT / "results/tables"
PREDICTIONS_DIR = ROOT / "results/predictions"
MODEL_PATH = MODEL_DIR / "classical_binding_logistic_regression.joblib"

SEED = 42
N_SPLITS = 5
MAX_TERMINAL_POSITIONS = 12
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWYX"
VALID_AMINO_ACIDS = set(AMINO_ACIDS)
C_GRID = [0.01, 0.1, 1.0, 10.0]
CLASS_WEIGHT_GRID = [None, "balanced"]
PROBABILITY_THRESHOLD = 0.5
LOW_SUPPORT_N = 20


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_dataset(path: Path, dataset_name: str) -> list[dict]:
    if not path.exists():
        raise FileNotFoundError(f"{dataset_name} dataset not found: {path}")

    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"hla_allele", "peptide", "binary_label"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise RuntimeError(
                f"{dataset_name} is missing required columns: {sorted(missing)}"
            )
        rows = list(reader)

    if not rows:
        raise RuntimeError(f"{dataset_name} dataset is empty: {path}")

    seen_pairs: set[tuple[str, str]] = set()
    cleaned: list[dict] = []

    for csv_row_number, row in enumerate(rows, start=2):
        allele = (row.get("hla_allele") or "").strip()
        peptide = (row.get("peptide") or "").strip().upper()
        label = (row.get("binary_label") or "").strip()

        if not allele.startswith(("HLA-A*", "HLA-B*", "HLA-C*")):
            raise RuntimeError(
                f"Unexpected HLA class I allele at {dataset_name} row "
                f"{csv_row_number}: {allele!r}"
            )
        invalid = sorted(set(peptide) - VALID_AMINO_ACIDS)
        if not peptide or invalid:
            raise RuntimeError(
                f"Invalid peptide at {dataset_name} row {csv_row_number}: "
                f"{peptide!r}; invalid symbols={invalid}"
            )
        if label not in {"0", "1"}:
            raise RuntimeError(
                f"binary_label must be 0 or 1 at {dataset_name} row "
                f"{csv_row_number}; found {label!r}"
            )

        pair = (allele, peptide)
        if pair in seen_pairs:
            raise RuntimeError(
                f"Duplicate peptide-allele pair in {dataset_name}: {pair}"
            )
        seen_pairs.add(pair)

        row["hla_allele"] = allele
        row["peptide"] = peptide
        row["binary_label"] = int(label)
        row["peptide_length"] = len(peptide)
        cleaned.append(row)

    return cleaned


def make_features(row: dict) -> dict[str, float]:
    """Return sparse sequence and allele-aware motif features."""
    peptide = row["peptide"]
    allele = row["hla_allele"]
    length = len(peptide)
    features: dict[str, float] = {
        f"allele={allele}": 1.0,
        f"length={length}": 1.0,
        f"allele={allele}|length={length}": 1.0,
    }

    # Global composition, expressed as residue proportions.
    counts = Counter(peptide)
    for amino_acid, count in counts.items():
        features[f"composition:AA={amino_acid}"] = count / length

    # N-terminal residue positions and allele-specific interactions.
    for position, amino_acid in enumerate(
        peptide[:MAX_TERMINAL_POSITIONS], start=1
    ):
        features[f"N:{position}:AA={amino_acid}"] = 1.0
        features[f"allele={allele}|N:{position}:AA={amino_acid}"] = 1.0

    # C-terminal residue positions counted inward from the C terminus.
    for position, amino_acid in enumerate(
        peptide[::-1][:MAX_TERMINAL_POSITIONS], start=1
    ):
        features[f"C:{position}:AA={amino_acid}"] = 1.0
        features[f"allele={allele}|C:{position}:AA={amino_acid}"] = 1.0

    return features


def safe_auc(y_true: np.ndarray, scores: np.ndarray) -> float:
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(roc_auc_score(y_true, scores))


def safe_average_precision(y_true: np.ndarray, scores: np.ndarray) -> float:
    # AP is reported only when both experimental classes are represented,
    # keeping single-class allele strata explicitly non-estimable.
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(average_precision_score(y_true, scores))


def calculate_metrics(y_true, probabilities) -> dict:
    y = np.asarray(y_true, dtype=int)
    probability = np.asarray(probabilities, dtype=float)
    predicted = (probability >= PROBABILITY_THRESHOLD).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, predicted, labels=[0, 1]).ravel()

    sensitivity = tp / (tp + fn) if (tp + fn) else float("nan")
    specificity = tn / (tn + fp) if (tn + fp) else float("nan")
    balanced_acc = (
        (sensitivity + specificity) / 2
        if np.isfinite(sensitivity) and np.isfinite(specificity)
        else float("nan")
    )

    return {
        "n": int(len(y)),
        "positives": int(np.sum(y == 1)),
        "negatives": int(np.sum(y == 0)),
        "roc_auc": safe_auc(y, probability),
        "average_precision": safe_average_precision(y, probability),
        "accuracy_at_0_5": float(accuracy_score(y, predicted)),
        "precision_at_0_5": float(precision_score(y, predicted, zero_division=0)),
        "sensitivity_at_0_5": float(sensitivity),
        "specificity_at_0_5": float(specificity),
        "balanced_accuracy_at_0_5": float(balanced_acc),
        "f1_at_0_5": float(f1_score(y, predicted, zero_division=0)),
        "mcc_at_0_5": (
            float(matthews_corrcoef(y, predicted))
            if len(np.unique(y)) == 2
            else float("nan")
        ),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
    }


def write_csv(path: Path, rows: list[dict], fieldnames=None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        if not rows:
            raise ValueError(f"Cannot infer CSV columns for empty file: {path}")
        fieldnames = list(dict.fromkeys(k for row in rows for k in row))

    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, extrasaction="ignore", restval=""
        )
        writer.writeheader()
        writer.writerows(rows)


def json_safe(value):
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def main() -> int:
    print("========== CLASSICAL HLA-I BINDING MODEL ==========")
    print("Target: experimentally measured peptide-HLA binding only.")
    print("Natural peptide presentation and T-cell immunogenicity are separate outcomes.")

    train_rows = load_dataset(TRAIN_PATH, "Training")
    holdout_rows = load_dataset(HOLDOUT_PATH, "Reference-disjoint holdout")

    train_sequences = {row["peptide"] for row in train_rows}
    holdout_sequences = {row["peptide"] for row in holdout_rows}
    overlap = train_sequences & holdout_sequences
    if overlap:
        raise RuntimeError(
            f"Training/holdout sequence overlap detected: {len(overlap)} sequences. "
            f"Examples: {sorted(overlap)[:10]}"
        )

    train_y = np.asarray([row["binary_label"] for row in train_rows], dtype=int)
    holdout_y = np.asarray([row["binary_label"] for row in holdout_rows], dtype=int)
    groups = np.asarray([row["peptide"] for row in train_rows], dtype=object)

    print(
        f"Training: {len(train_rows):,} rows; {len(train_sequences):,} unique peptides; "
        f"{len({r['hla_allele'] for r in train_rows})} alleles; "
        f"{int(np.sum(train_y == 1)):,} positive / {int(np.sum(train_y == 0)):,} negative"
    )
    print(
        f"Holdout:  {len(holdout_rows):,} rows; {len(holdout_sequences):,} unique peptides; "
        f"{len({r['hla_allele'] for r in holdout_rows})} alleles; "
        f"{int(np.sum(holdout_y == 1)):,} positive / {int(np.sum(holdout_y == 0)):,} negative"
    )
    print(f"Shared peptide sequences: {len(overlap)}")

    # Build dictionary features once. DictVectorizer is inside the pipeline,
    # so its vocabulary is still fitted separately within each CV training fold.
    X_train = [make_features(row) for row in train_rows]
    X_holdout = [make_features(row) for row in holdout_rows]

    pipeline = Pipeline(
        steps=[
            ("vectorizer", DictVectorizer(sparse=True, sort=True)),
            (
                "classifier",
                LogisticRegression(
                    solver="lbfgs",
                    l1_ratio=0.0,  # L2 regularisation; avoids deprecated penalty arg.
                    max_iter=5000,
                    random_state=SEED,
                ),
            ),
        ]
    )

    cross_validation = StratifiedGroupKFold(
        n_splits=N_SPLITS, shuffle=True, random_state=SEED
    )
    parameter_grid = {
        "classifier__C": C_GRID,
        "classifier__class_weight": CLASS_WEIGHT_GRID,
    }

    print("\n========== INTERNAL MODEL SELECTION ==========")
    print(
        f"Fitting {N_SPLITS}-fold StratifiedGroupKFold; "
        "groups=peptide sequence; scoring=average_precision"
    )
    print(f"C grid: {C_GRID}")
    print(f"class_weight grid: {CLASS_WEIGHT_GRID}")
    print("Final holdout is not used for model selection.")

    search = GridSearchCV(
        estimator=pipeline,
        param_grid=parameter_grid,
        scoring="average_precision",
        cv=cross_validation,
        n_jobs=-1,
        pre_dispatch="2*n_jobs",
        refit=True,
        return_train_score=True,
        error_score="raise",
        verbose=1,
    )

    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        search.fit(X_train, train_y, groups=groups)

    convergence_warnings = [
        str(item.message)
        for item in caught_warnings
        if issubclass(item.category, ConvergenceWarning)
    ]

    # CV results and selected estimator.
    cv_rows = []
    for index, params in enumerate(search.cv_results_["params"]):
        cv_rows.append(
            {
                "rank": int(search.cv_results_["rank_test_score"][index]),
                "mean_cv_average_precision": float(
                    search.cv_results_["mean_test_score"][index]
                ),
                "std_cv_average_precision": float(
                    search.cv_results_["std_test_score"][index]
                ),
                "mean_train_average_precision": float(
                    search.cv_results_["mean_train_score"][index]
                ),
                "C": params["classifier__C"],
                "class_weight": params["classifier__class_weight"],
            }
        )

    best_model: Pipeline = search.best_estimator_
    best_classifier: LogisticRegression = best_model.named_steps["classifier"]
    best_vectorizer: DictVectorizer = best_model.named_steps["vectorizer"]

    # This is the first and only evaluation of the final holdout in this run.
    probabilities = best_model.predict_proba(X_holdout)[:, 1]
    predicted_labels = (probabilities >= PROBABILITY_THRESHOLD).astype(int)

    prediction_rows = []
    for row, probability, predicted in zip(
        holdout_rows, probabilities, predicted_labels
    ):
        prediction_rows.append(
            {
                "hla_allele": row["hla_allele"],
                "locus": row["hla_allele"].split("-")[1][0],
                "peptide": row["peptide"],
                "peptide_length": len(row["peptide"]),
                "binary_label": row["binary_label"],
                "predicted_probability": float(probability),
                "predicted_label_at_0_5": int(predicted),
                "probability_threshold": PROBABILITY_THRESHOLD,
            }
        )

    # Allele-level support and metrics. Single-class strata have non-estimable AUC/AP.
    train_by_allele: dict[str, list[dict]] = defaultdict(list)
    holdout_by_allele: dict[str, list[dict]] = defaultdict(list)
    for row in train_rows:
        train_by_allele[row["hla_allele"]].append(row)
    for row in prediction_rows:
        holdout_by_allele[row["hla_allele"]].append(row)

    allele_metrics_rows = []
    allele_support_rows = []
    for allele in sorted(holdout_by_allele):
        training = train_by_allele.get(allele, [])
        testing = holdout_by_allele[allele]
        y = [row["binary_label"] for row in testing]
        p = [row["predicted_probability"] for row in testing]
        result = calculate_metrics(y, p)

        training_labels = [row["binary_label"] for row in training]
        train_positive = sum(label == 1 for label in training_labels)
        train_negative = sum(label == 0 for label in training_labels)
        holdout_unique_peptides = len({row["peptide"] for row in testing})

        allele_support_rows.append(
            {
                "hla_allele": allele,
                "locus": allele.split("-")[1][0],
                "train_rows": len(training),
                "train_unique_peptides": len({row["peptide"] for row in training}),
                "train_positives": train_positive,
                "train_negatives": train_negative,
                "holdout_rows": len(testing),
                "holdout_unique_peptides": holdout_unique_peptides,
                "holdout_positives": result["positives"],
                "holdout_negatives": result["negatives"],
                "allele_seen_in_training": bool(training),
                "training_has_both_classes": bool(train_positive and train_negative),
                "low_training_support_lt_20": len(training) < LOW_SUPPORT_N,
                "low_holdout_support_lt_20": len(testing) < LOW_SUPPORT_N,
                "auc_estimable": bool(result["positives"] and result["negatives"]),
            }
        )

        allele_metrics_rows.append(
            {
                "hla_allele": allele,
                "locus": allele.split("-")[1][0],
                **result,
                "train_rows": len(training),
                "train_positives": train_positive,
                "train_negatives": train_negative,
                "holdout_unique_peptides": holdout_unique_peptides,
                "allele_seen_in_training": bool(training),
                "low_training_support_lt_20": len(training) < LOW_SUPPORT_N,
                "low_holdout_support_lt_20": len(testing) < LOW_SUPPORT_N,
                "metric_note": (
                    "AUC/AP not estimable: holdout contains only one class"
                    if not (result["positives"] and result["negatives"])
                    else ""
                ),
            }
        )

    # Locus summaries are descriptive; allele-level results remain primary.
    locus_metrics_rows = []
    for locus in ("A", "B", "C"):
        locus_rows = [
            row for row in prediction_rows
            if row["hla_allele"].startswith(f"HLA-{locus}*")
        ]
        if not locus_rows:
            continue
        result = calculate_metrics(
            [row["binary_label"] for row in locus_rows],
            [row["predicted_probability"] for row in locus_rows],
        )
        locus_metrics_rows.append(
            {
                "locus": f"HLA-{locus}",
                "alleles": len({row["hla_allele"] for row in locus_rows}),
                "unique_peptides": len({row["peptide"] for row in locus_rows}),
                **result,
                "interpretation": (
                    "Pooled within locus; descriptive. Per-allele results are primary."
                ),
            }
        )

    overall_metrics = calculate_metrics(holdout_y, probabilities)
    overall_row = {
        "evaluation": "reference_disjoint_binding_holdout_all_rows",
        **overall_metrics,
        "alleles": len({row["hla_allele"] for row in holdout_rows}),
        "unique_peptides": len(holdout_sequences),
        "threshold": PROBABILITY_THRESHOLD,
        "best_cv_average_precision": float(search.best_score_),
        "best_C": best_classifier.C,
        "best_class_weight": best_classifier.class_weight,
        "interpretation": (
            "Pooled across alleles; descriptive, not a replacement for stratified results."
        ),
    }

    # Prepare output directories and save model/results.
    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    PREDICTIONS_DIR.mkdir(parents=True, exist_ok=True)

    model_bundle = {
        "pipeline": best_model,
        "feature_definition": {
            "amino_acid_composition": True,
            "N_terminal_position_features": MAX_TERMINAL_POSITIONS,
            "C_terminal_position_features": MAX_TERMINAL_POSITIONS,
            "HLA_allele_identity": True,
            "allele_by_position_amino_acid_interactions": True,
            "allele_by_length_interactions": True,
            "amino_acid_alphabet": AMINO_ACIDS,
        },
        "probability_threshold": PROBABILITY_THRESHOLD,
        "random_seed": SEED,
    }
    joblib.dump(model_bundle, MODEL_PATH, compress=3)

    write_csv(RESULTS_DIR / "classical_binding_cv_results.csv", cv_rows)
    write_csv(RESULTS_DIR / "classical_binding_per_allele.csv", allele_metrics_rows)
    write_csv(RESULTS_DIR / "classical_binding_per_locus.csv", locus_metrics_rows)
    write_csv(RESULTS_DIR / "classical_binding_overall.csv", [overall_row])
    write_csv(RESULTS_DIR / "classical_binding_allele_support.csv", allele_support_rows)
    write_csv(
        RESULTS_DIR / "classical_binding_feature_inventory.csv",
        [
            {"feature_index": index, "feature_name": str(name)}
            for index, name in enumerate(best_vectorizer.get_feature_names_out())
        ],
    )
    write_csv(
        PREDICTIONS_DIR / "classical_binding_holdout_predictions.csv",
        prediction_rows,
    )

    # NetMHCpan only returned results for the 3,285 server-length-eligible rows.
    # This common-length file is for subsequent pairwise comparison; all 3,299
    # remain in the model's own full holdout evaluation above.
    common_rows = [row for row in prediction_rows if row["peptide_length"] >= 8]
    write_csv(
        PREDICTIONS_DIR / "classical_binding_holdout_predictions_netmhcpan_common.csv",
        common_rows,
    )

    manifest = {
        "project": "SparQ-HLA-Prediction",
        "model_name": "classical HLA class I binding logistic regression baseline",
        "prediction_target": (
            "Binary outcomes from experimentally measured peptide-HLA binding assays"
        ),
        "not_prediction_targets": [
            "natural peptide presentation / HLA-eluted ligand detection",
            "T-cell immunogenicity",
            "clinical immunotherapy response",
        ],
        "algorithm": "LogisticRegression with L2 regularisation",
        "solver": "lbfgs",
        "l1_ratio": 0.0,
        "features": (
            "Amino-acid composition; N/C-terminal position-specific amino-acid "
            "indicators; peptide length; HLA allele identity; allele-by-position/residue "
            "interactions; allele-by-length interactions."
        ),
        "training_file": str(TRAIN_PATH.relative_to(ROOT)),
        "training_sha256": sha256_file(TRAIN_PATH),
        "training_rows": len(train_rows),
        "training_unique_peptides": len(train_sequences),
        "training_alleles": len({row["hla_allele"] for row in train_rows}),
        "training_positives": int(np.sum(train_y == 1)),
        "training_negatives": int(np.sum(train_y == 0)),
        "holdout_file": str(HOLDOUT_PATH.relative_to(ROOT)),
        "holdout_sha256": sha256_file(HOLDOUT_PATH),
        "holdout_rows": len(holdout_rows),
        "holdout_unique_peptides": len(holdout_sequences),
        "holdout_alleles": len({row["hla_allele"] for row in holdout_rows}),
        "holdout_positives": int(np.sum(holdout_y == 1)),
        "holdout_negatives": int(np.sum(holdout_y == 0)),
        "shared_train_holdout_peptide_sequences": len(overlap),
        "cross_validation": {
            "method": "StratifiedGroupKFold",
            "folds": N_SPLITS,
            "groups": "peptide sequence",
            "shuffle": True,
            "seed": SEED,
            "scoring": "average_precision",
            "C_grid": C_GRID,
            "class_weight_grid": CLASS_WEIGHT_GRID,
            "best_parameters": {
                "C": best_classifier.C,
                "class_weight": best_classifier.class_weight,
            },
            "best_mean_average_precision": float(search.best_score_),
        },
        "classifier_settings": {
            "regularisation": "L2",
            "l1_ratio": 0.0,
            "solver": "lbfgs",
            "max_iter": 5000,
            "probability_threshold": PROBABILITY_THRESHOLD,
        },
        "software_versions": {
            "python": platform.python_version(),
            "scikit_learn": sklearn.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "joblib": joblib.__version__,
        },
        "convergence_warnings": convergence_warnings,
        "model_file": str(MODEL_PATH.relative_to(ROOT)),
        "holdout_predictions": str(
            (PREDICTIONS_DIR / "classical_binding_holdout_predictions.csv").relative_to(ROOT)
        ),
        "netmhcpan_common_predictions": str(
            (PREDICTIONS_DIR / "classical_binding_holdout_predictions_netmhcpan_common.csv").relative_to(ROOT)
        ),
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "scientific_note": (
            "This model predicts measured HLA binding outcomes only. It is not a "
            "natural peptide presentation or T-cell immunogenicity model. Pooled "
            "metrics are descriptive; per-allele metrics with support counts are primary."
        ),
    }
    (RESULTS_DIR / "classical_binding_model_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False), encoding="utf-8"
    )

    print("\n========== MODEL SELECTION ==========")
    print("Best parameters:", manifest["cross_validation"]["best_parameters"])
    print(f"Best grouped-CV average precision: {search.best_score_:.4f}")
    print("Convergence warnings:", len(convergence_warnings))

    print("\n========== FINAL HOLDOUT RESULTS ==========")
    print(f"Rows evaluated: {overall_metrics['n']:,}")
    print(f"ROC-AUC: {overall_metrics['roc_auc']:.4f}")
    print(f"Average precision: {overall_metrics['average_precision']:.4f}")
    print(
        "Balanced accuracy at 0.5: "
        f"{overall_metrics['balanced_accuracy_at_0_5']:.4f}"
    )
    print(f"Alleles evaluated: {len(allele_metrics_rows)}")
    print(
        "Alleles with estimable AUC: "
        f"{sum(1 for row in allele_metrics_rows if np.isfinite(row['roc_auc']))}"
    )
    print(
        "Alleles with <20 holdout rows: "
        f"{sum(1 for row in allele_support_rows if row['low_holdout_support_lt_20'])}"
    )
    print(
        "Alleles with <20 training rows: "
        f"{sum(1 for row in allele_support_rows if row['low_training_support_lt_20'])}"
    )

    print("\nOUTPUTS")
    output_paths = [
        MODEL_PATH,
        RESULTS_DIR / "classical_binding_cv_results.csv",
        RESULTS_DIR / "classical_binding_per_allele.csv",
        RESULTS_DIR / "classical_binding_per_locus.csv",
        RESULTS_DIR / "classical_binding_overall.csv",
        RESULTS_DIR / "classical_binding_allele_support.csv",
        RESULTS_DIR / "classical_binding_feature_inventory.csv",
        RESULTS_DIR / "classical_binding_model_manifest.json",
        PREDICTIONS_DIR / "classical_binding_holdout_predictions.csv",
        PREDICTIONS_DIR / "classical_binding_holdout_predictions_netmhcpan_common.csv",
    ]
    for output_path in output_paths:
        print(f"  {output_path.relative_to(ROOT)}")

    print("\nPASS: Model fitted using training data; final holdout evaluated after CV.")
    print("Use allele-level results and sample support counts as primary evidence.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        sys.exit(1)
