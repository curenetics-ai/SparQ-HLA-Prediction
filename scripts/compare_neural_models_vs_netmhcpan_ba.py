#!/usr/bin/env python3
"""Exact matched-pair comparison of SparQ LR/MLP/CNN against NetMHCpan 4.1b BA.

Run from the repository root:
    python scripts/compare_neural_models_vs_netmhcpan_ba.py

The script requires identical one-to-one (hla_allele, peptide) target pairs and
identical experimental labels in all inputs before calculating any metrics.
NetMHCpan's continuous BA score is -%Rank_BA (higher means stronger predicted
binding); its weak-or-strong threshold is %Rank_BA <= 2.0. SparQ models use
predicted_probability >= 0.5 for their descriptive threshold metrics.

Primary comparisons are ROC-AUC and average precision. Binary metrics are
reported with a threshold caveat because the operating thresholds differ.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    precision_score,
    roc_auc_score,
)

KEYS = ["hla_allele", "peptide"]
MODEL_NAMES = ["NetMHCpan_4.1b_BA", "Logistic_regression", "MLP", "1D_CNN"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--netmhcpan",
        default="data/processed/binding/netmhcpan41_ba_target_pair_predictions.csv",
    )
    parser.add_argument(
        "--lr",
        default="results/predictions/classical_binding_holdout_predictions_netmhcpan_common.csv",
    )
    parser.add_argument(
        "--mlp",
        default="results/predictions/neural_binding_holdout_predictions_netmhcpan_common.csv",
    )
    parser.add_argument(
        "--cnn",
        default="results/predictions/neural_binding_cnn_holdout_predictions_netmhcpan_common.csv",
    )
    parser.add_argument("--tables", default="results/tables")
    parser.add_argument("--predictions", default="results/predictions")
    return parser.parse_args()


def stop(message: str) -> None:
    raise SystemExit(f"\nERROR: {message}")


def read_csv(path: Path, label: str) -> pd.DataFrame:
    if not path.is_file():
        stop(
            f"Cannot find {label} file:\n  {path}\n"
            "Check that the model run completed and that the expected CSV exists."
        )
    try:
        frame = pd.read_csv(path, low_memory=False)
    except Exception as exc:
        stop(f"Could not read {label} CSV {path}: {exc}")
    if frame.empty:
        stop(f"{label} CSV is empty: {path}")
    return frame


def normalise_prediction_frame(frame: pd.DataFrame, label: str) -> pd.DataFrame:
    required = {"hla_allele", "peptide", "binary_label", "predicted_probability"}
    missing = sorted(required - set(frame.columns))
    if missing:
        stop(f"{label} predictions are missing required columns: {missing}")

    out = frame.copy()
    out["hla_allele"] = out["hla_allele"].astype(str).str.strip().str.upper()
    out["peptide"] = out["peptide"].astype(str).str.strip().str.upper()
    if "locus" in out.columns:
        out["locus"] = out["locus"].astype(str).str.strip().str.upper()
    else:
        out["locus"] = out["hla_allele"].str.extract(r"^HLA-([ABC])\*")[0]

    out["binary_label"] = pd.to_numeric(out["binary_label"], errors="coerce")
    if out["binary_label"].isna().any() or not set(out["binary_label"].unique()).issubset({0, 1}):
        stop(f"{label}: binary_label must contain only 0 and 1, without missing values")
    out["binary_label"] = out["binary_label"].astype(int)

    out["predicted_probability"] = pd.to_numeric(out["predicted_probability"], errors="coerce")
    if out["predicted_probability"].isna().any():
        stop(f"{label}: predicted_probability contains missing/non-numeric values")
    if not out["predicted_probability"].between(0, 1).all():
        stop(f"{label}: predicted_probability must be between 0 and 1")

    if "peptide_length" not in out.columns:
        out["peptide_length"] = out["peptide"].str.len()
    else:
        out["peptide_length"] = pd.to_numeric(out["peptide_length"], errors="coerce")
        if out["peptide_length"].isna().any():
            stop(f"{label}: peptide_length contains invalid values")
        out["peptide_length"] = out["peptide_length"].astype(int)

    if (out[KEYS].isna().any().any() or (out[KEYS] == "").any().any()):
        stop(f"{label}: found missing or empty HLA allele/peptide keys")
    if out.duplicated(KEYS).any():
        examples = out.loc[out.duplicated(KEYS, keep=False), KEYS].head(10)
        stop(f"{label}: duplicate (hla_allele, peptide) keys found:\n{examples.to_string(index=False)}")

    inferred_locus = out["hla_allele"].str.extract(r"^HLA-([ABC])\*")[0]
    bad_locus = out["locus"].isna() | (out["locus"] != inferred_locus)
    if bad_locus.any():
        stop(f"{label}: locus field disagrees with HLA allele for {int(bad_locus.sum())} rows")
    return out


def normalise_netmhcpan(frame: pd.DataFrame) -> pd.DataFrame:
    required = {"hla_allele", "peptide", "binary_label", "rank_ba_percent"}
    missing = sorted(required - set(frame.columns))
    if missing:
        stop(f"NetMHCpan CSV is missing required columns: {missing}")
    out = frame.copy()
    out["hla_allele"] = out["hla_allele"].astype(str).str.strip().str.upper()
    out["peptide"] = out["peptide"].astype(str).str.strip().str.upper()
    if "locus" in out.columns:
        out["locus"] = out["locus"].astype(str).str.strip().str.upper()
    else:
        out["locus"] = out["hla_allele"].str.extract(r"^HLA-([ABC])\*")[0]
    out["binary_label"] = pd.to_numeric(out["binary_label"], errors="coerce")
    out["rank_ba_percent"] = pd.to_numeric(out["rank_ba_percent"], errors="coerce")
    if out["binary_label"].isna().any() or not set(out["binary_label"].unique()).issubset({0, 1}):
        stop("NetMHCpan binary_label must contain only 0 and 1, without missing values")
    if out["rank_ba_percent"].isna().any():
        stop("NetMHCpan rank_ba_percent contains missing/non-numeric values")
    out["binary_label"] = out["binary_label"].astype(int)
    out["peptide_length"] = out["peptide"].str.len()
    if (out[KEYS].isna().any().any() or (out[KEYS] == "").any().any()):
        stop("NetMHCpan: found missing or empty HLA allele/peptide keys")
    if out.duplicated(KEYS).any():
        stop("NetMHCpan: duplicate (hla_allele, peptide) keys found")
    inferred_locus = out["hla_allele"].str.extract(r"^HLA-([ABC])\*")[0]
    if out["locus"].isna().any() or (out["locus"] != inferred_locus).any():
        stop("NetMHCpan locus field disagrees with HLA allele")
    return out


def validate_exact_pairs(reference: pd.DataFrame, candidate: pd.DataFrame, label: str) -> dict[str, Any]:
    ref_keys = reference[KEYS + ["locus", "binary_label"]].rename(
        columns={"locus": "locus_reference", "binary_label": "label_reference"}
    )
    cand_keys = candidate[KEYS + ["locus", "binary_label"]].rename(
        columns={"locus": f"locus_{label}", "binary_label": f"label_{label}"}
    )
    joined = ref_keys.merge(cand_keys, on=KEYS, how="outer", indicator=True, validate="one_to_one")
    mismatches = joined.loc[joined["_merge"] != "both"].copy()
    if not mismatches.empty:
        return {
            "valid": False,
            "candidate": label,
            "reference_rows": int(len(reference)),
            "candidate_rows": int(len(candidate)),
            "missing_or_extra_pairs": int(len(mismatches)),
            "label_mismatches": None,
            "locus_mismatches": None,
            "examples": mismatches.head(10).drop(columns=["_merge"]).to_dict(orient="records"),
        }
    label_col = f"label_{label}"
    locus_col = f"locus_{label}"
    label_mismatches = int((joined["label_reference"] != joined[label_col]).sum())
    locus_mismatches = int((joined["locus_reference"] != joined[locus_col]).sum())
    return {
        "valid": label_mismatches == 0 and locus_mismatches == 0,
        "candidate": label,
        "reference_rows": int(len(reference)),
        "candidate_rows": int(len(candidate)),
        "missing_or_extra_pairs": 0,
        "label_mismatches": label_mismatches,
        "locus_mismatches": locus_mismatches,
        "examples": [],
    }


def metric_block(y: np.ndarray, score: np.ndarray, predicted: np.ndarray) -> dict[str, Any]:
    positives = int((y == 1).sum())
    negatives = int((y == 0).sum())
    tn, fp, fn, tp = confusion_matrix(y, predicted, labels=[0, 1]).ravel()
    return {
        "n": int(len(y)),
        "positives": positives,
        "negatives": negatives,
        "roc_auc": float(roc_auc_score(y, score)) if positives and negatives else None,
        "average_precision": float(average_precision_score(y, score)) if positives else None,
        "accuracy": float(accuracy_score(y, predicted)),
        "precision": float(precision_score(y, predicted, zero_division=0)),
        "sensitivity": float(tp / (tp + fn)) if positives else None,
        "specificity": float(tn / (tn + fp)) if negatives else None,
        "balanced_accuracy": float(balanced_accuracy_score(y, predicted)) if positives and negatives else None,
        "f1": float(f1_score(y, predicted, zero_division=0)),
        "mcc": float(matthews_corrcoef(y, predicted)) if positives and negatives else None,
        "tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp),
    }


def calculate_model_metrics(frame: pd.DataFrame) -> dict[str, dict[str, Any]]:
    y = frame["binary_label"].to_numpy(dtype=int)
    metrics: dict[str, dict[str, Any]] = {}

    net_rank = frame["rank_ba_percent"].to_numpy(dtype=float)
    metrics["NetMHCpan_4.1b_BA"] = metric_block(y, -net_rank, (net_rank <= 2.0).astype(int))

    for model, column in [
        ("Logistic_regression", "predicted_probability_lr"),
        ("MLP", "predicted_probability_mlp"),
        ("1D_CNN", "predicted_probability_cnn"),
    ]:
        probabilities = frame[column].to_numpy(dtype=float)
        metrics[model] = metric_block(y, probabilities, (probabilities >= 0.5).astype(int))

    return metrics


def comparison_row(frame: pd.DataFrame, scope: str, group_value: str | None = None) -> dict[str, Any]:
    results = calculate_model_metrics(frame)
    ref = results["NetMHCpan_4.1b_BA"]
    row: dict[str, Any] = {"scope": scope}
    if group_value is not None:
        row["group"] = group_value
    row.update({key: ref[key] for key in ("n", "positives", "negatives")})

    comparison_metrics = ["roc_auc", "average_precision", "accuracy", "balanced_accuracy", "precision", "sensitivity", "specificity", "f1", "mcc"]
    for model in MODEL_NAMES:
        for metric in comparison_metrics:
            row[f"{model}_{metric}"] = results[model][metric]
    for model in MODEL_NAMES[1:]:
        for metric in comparison_metrics:
            a, b = results[model][metric], ref[metric]
            row[f"{model}_minus_NetMHCpan_{metric}"] = (a - b) if a is not None and b is not None else None
    return row


def main() -> int:
    args = parse_args()
    net_path = Path(args.netmhcpan)
    lr_path = Path(args.lr)
    mlp_path = Path(args.mlp)
    cnn_path = Path(args.cnn)
    table_dir = Path(args.tables)
    prediction_dir = Path(args.predictions)

    net = normalise_netmhcpan(read_csv(net_path, "NetMHCpan target-pair"))
    lr = normalise_prediction_frame(read_csv(lr_path, "logistic-regression common-subset"), "Logistic regression")
    mlp = normalise_prediction_frame(read_csv(mlp_path, "MLP common-subset"), "MLP")
    cnn = normalise_prediction_frame(read_csv(cnn_path, "CNN common-subset"), "1D-CNN")

    if (net["peptide_length"] < 8).any():
        stop("NetMHCpan target-pair file contains peptides shorter than the server's minimum length")
    for name, frame in [("Logistic regression", lr), ("MLP", mlp), ("1D-CNN", cnn)]:
        if (frame["peptide_length"] < 8).any():
            stop(f"{name} common-subset file contains peptides shorter than 8 residues")

    validation = {
        "comparison": "NetMHCpan 4.1b BA vs SparQ logistic regression, MLP and 1D-CNN",
        "matching_keys": KEYS,
        "reference_rows": int(len(net)),
        "reference_alleles": int(net["hla_allele"].nunique()),
        "reference_unique_peptides": int(net["peptide"].nunique()),
        "reference_positives": int(net["binary_label"].sum()),
        "reference_negatives": int((net["binary_label"] == 0).sum()),
        "candidates": [],
        "validation_rule": "Each SparQ prediction file must have exactly the same one-to-one allele-peptide pairs, loci and experimental labels as the NetMHCpan BA target table.",
        "threshold_note": "NetMHCpan class threshold is %Rank_BA <= 2.0; SparQ model threshold is probability >= 0.5. ROC-AUC and average precision are primary threshold-free comparisons; binary metrics are descriptive.",
        "biological_scope": "Experimentally measured peptide-HLA binding only; not natural antigen presentation or T-cell immunogenicity.",
    }

    for name, frame in [("Logistic_regression", lr), ("MLP", mlp), ("1D_CNN", cnn)]:
        result = validate_exact_pairs(net, frame, name)
        validation["candidates"].append(result)
        if not result["valid"]:
            mismatch_path = table_dir / f"{name.lower()}_netmhcpan_pair_mismatches.csv"
            table_dir.mkdir(parents=True, exist_ok=True)
            ref = net[KEYS + ["locus", "binary_label"]].copy()
            cand = frame[KEYS + ["locus", "binary_label"]].copy()
            diff = ref.merge(cand, on=KEYS, how="outer", indicator=True, suffixes=("_net", "_model"))
            diff = diff.loc[(diff["_merge"] != "both") | (diff["binary_label_net"] != diff["binary_label_model"]) | (diff["locus_net"] != diff["locus_model"])]
            diff.to_csv(mismatch_path, index=False)
            validation_path = table_dir / "neural_vs_netmhcpan_ba_pair_validation.json"
            validation_path.write_text(json.dumps(validation, indent=2), encoding="utf-8")
            stop(f"Exact validation failed for {name}. See {mismatch_path}")

    # Construct a validated wide prediction table from a one-to-one merge.
    merged = net[["hla_allele", "locus", "peptide", "peptide_length", "binary_label", "rank_ba_percent"]].copy()
    for name, frame, suffix in [("lr", lr, "lr"), ("mlp", mlp, "mlp"), ("cnn", cnn, "cnn")]:
        selected = frame[KEYS + ["predicted_probability"]].rename(
            columns={"predicted_probability": f"predicted_probability_{suffix}"}
        )
        merged = merged.merge(selected, on=KEYS, how="inner", validate="one_to_one")
    if len(merged) != len(net):
        stop(f"Unexpected row loss: joined {len(merged)} rows, expected {len(net)}")

    overall = pd.DataFrame([comparison_row(merged, "overall")])
    by_locus = pd.DataFrame([
        comparison_row(subset, "locus", locus)
        for locus, subset in merged.groupby("locus", sort=True)
    ])
    by_allele = pd.DataFrame([
        comparison_row(subset, "allele", allele)
        for allele, subset in merged.groupby("hla_allele", sort=True)
    ])

    table_dir.mkdir(parents=True, exist_ok=True)
    prediction_dir.mkdir(parents=True, exist_ok=True)
    overall_path = table_dir / "neural_vs_netmhcpan_ba_overall.csv"
    locus_path = table_dir / "neural_vs_netmhcpan_ba_per_locus.csv"
    allele_path = table_dir / "neural_vs_netmhcpan_ba_per_allele.csv"
    validation_path = table_dir / "neural_vs_netmhcpan_ba_pair_validation.json"
    matched_path = prediction_dir / "lr_mlp_cnn_vs_netmhcpan_ba_matched_predictions.csv"

    overall.to_csv(overall_path, index=False)
    by_locus.to_csv(locus_path, index=False)
    by_allele.to_csv(allele_path, index=False)
    validation["status"] = "PASS"
    validation["exact_pairs_matched"] = int(len(merged))
    validation["unique_alleles"] = int(merged["hla_allele"].nunique())
    validation["unique_peptides"] = int(merged["peptide"].nunique())
    validation["positives"] = int(merged["binary_label"].sum())
    validation["negatives"] = int((merged["binary_label"] == 0).sum())
    validation_path.write_text(json.dumps(validation, indent=2), encoding="utf-8")

    merged.to_csv(matched_path, index=False)

    print("========== MATCHED NEURAL / NETMHCPAN BA COMPARISON ==========")
    print(f"Exact target-pair matches: {len(merged):,}")
    print(f"Alleles: {merged['hla_allele'].nunique()}; unique peptides: {merged['peptide'].nunique()}")
    print(f"Labels: {int(merged['binary_label'].sum()):,} positive / {int((merged['binary_label'] == 0).sum()):,} negative")
    print("\nPAIR VALIDATION")
    for candidate in validation["candidates"]:
        print(f"{candidate['candidate']}: {'PASS' if candidate['valid'] else 'FAIL'}; exact pairs={candidate['reference_rows']:,}; label mismatches={candidate['label_mismatches']}; locus mismatches={candidate['locus_mismatches']}")
    print("\nOVERALL (primary metrics)")
    overall_metrics = calculate_model_metrics(merged)
    summary_rows = []
    for model in MODEL_NAMES:
        item = overall_metrics[model]
        summary_rows.append({
            "model": model,
            "n": item["n"],
            "ROC_AUC": item["roc_auc"],
            "average_precision": item["average_precision"],
            "balanced_accuracy": item["balanced_accuracy"],
        })
    print(pd.DataFrame(summary_rows).to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    print("\nBY LOCUS (ROC-AUC / AP)")
    locus_rows = []
    for locus, subset in merged.groupby("locus", sort=True):
        locus_metrics = calculate_model_metrics(subset)
        row = {"locus": locus, "n": len(subset)}
        for model in MODEL_NAMES:
            row[f"{model}_AUC"] = locus_metrics[model]["roc_auc"]
            row[f"{model}_AP"] = locus_metrics[model]["average_precision"]
        locus_rows.append(row)
    print(pd.DataFrame(locus_rows).to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print("\nOUTPUTS")
    for path in [overall_path, locus_path, allele_path, validation_path, matched_path]:
        print(f"  {path}")
    print("\nPASS: LR, MLP and CNN pair/label sets exactly match NetMHCpan BA.")
    print("Primary ranking metrics: ROC-AUC and average precision.")
    print("Threshold-based metrics are descriptive because model thresholds differ.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, KeyError, pd.errors.ParserError) as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
