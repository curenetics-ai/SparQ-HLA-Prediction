#!/usr/bin/env python3
"""Compare SparQ's classical HLA-I binding model with NetMHCpan 4.1b BA.

Run from the repository root after placing this file in scripts/:
    python scripts/compare_classical_vs_netmhcpan_ba.py

The script verifies exact (hla_allele, peptide) pair equality and experimental
label equality before calculating metrics. NetMHCpan's continuous score is
negative rank_ba_percent (higher = stronger predicted binding); its standard
weak-or-strong classification threshold is rank_ba_percent <= 2.0.
"""
from __future__ import annotations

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
    recall_score,
    roc_auc_score,
)


ROOT = Path(__file__).resolve().parents[1]
NETMHC_PATH = ROOT / "data" / "processed" / "binding" / "netmhcpan41_ba_target_pair_predictions.csv"
CLASSICAL_PATH = ROOT / "results" / "predictions" / "classical_binding_holdout_predictions_netmhcpan_common.csv"
TABLE_DIR = ROOT / "results" / "tables"
PREDICTION_DIR = ROOT / "results" / "predictions"

KEYS = ["hla_allele", "peptide"]


def fail(message: str) -> None:
    raise SystemExit(f"ERROR: {message}")


def normalise_inputs(net: pd.DataFrame, classical: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    required_net = {"hla_allele", "peptide", "locus", "binary_label", "rank_ba_percent"}
    required_classical = {"hla_allele", "peptide", "locus", "binary_label", "predicted_probability"}
    missing_net = sorted(required_net - set(net.columns))
    missing_classical = sorted(required_classical - set(classical.columns))
    if missing_net:
        fail(f"NetMHCpan CSV is missing columns: {missing_net}")
    if missing_classical:
        fail(f"Classical prediction CSV is missing columns: {missing_classical}")

    for frame in (net, classical):
        frame["hla_allele"] = frame["hla_allele"].astype(str).str.strip().str.upper()
        frame["peptide"] = frame["peptide"].astype(str).str.strip().str.upper()
        frame["locus"] = frame["locus"].astype(str).str.strip().str.upper()
        frame["binary_label"] = pd.to_numeric(frame["binary_label"], errors="coerce")
        if frame["binary_label"].isna().any() or not set(frame["binary_label"].unique()).issubset({0, 1}):
            fail("binary_label must contain only 0 and 1 with no missing values")
        frame["binary_label"] = frame["binary_label"].astype(int)
        if frame[KEYS].isna().any().any() or (frame[KEYS] == "").any().any():
            fail("Found missing or empty HLA allele/peptide key")
        if frame.duplicated(KEYS).any():
            examples = frame.loc[frame.duplicated(KEYS, keep=False), KEYS].head(10)
            fail("Duplicate (hla_allele, peptide) keys found:\n" + examples.to_string(index=False))

    net["rank_ba_percent"] = pd.to_numeric(net["rank_ba_percent"], errors="coerce")
    classical["predicted_probability"] = pd.to_numeric(classical["predicted_probability"], errors="coerce")
    if net["rank_ba_percent"].isna().any():
        fail("NetMHCpan rank_ba_percent contains missing or non-numeric values")
    if classical["predicted_probability"].isna().any():
        fail("Classical predicted_probability contains missing or non-numeric values")
    if not classical["predicted_probability"].between(0, 1).all():
        fail("Classical predicted_probability values must lie between 0 and 1")
    return net, classical


def calculate_metrics(y: np.ndarray, score: np.ndarray, predicted: np.ndarray) -> dict[str, Any]:
    positives = int(np.sum(y == 1))
    negatives = int(np.sum(y == 0))
    auc = float(roc_auc_score(y, score)) if positives and negatives else float("nan")
    ap = float(average_precision_score(y, score)) if positives else float("nan")
    tn, fp, fn, tp = confusion_matrix(y, predicted, labels=[0, 1]).ravel()
    precision = float(tp / (tp + fp)) if (tp + fp) else 0.0
    sensitivity = float(tp / (tp + fn)) if positives else float("nan")
    specificity = float(tn / (tn + fp)) if negatives else float("nan")
    balanced = float((sensitivity + specificity) / 2) if positives and negatives else float("nan")
    f1_denom = 2 * tp + fp + fn
    f1 = float((2 * tp) / f1_denom) if f1_denom else 0.0
    mcc_denom = float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)) ** 0.5
    mcc = float((tp * tn - fp * fn) / mcc_denom) if mcc_denom else 0.0
    return {
        "n": int(len(y)),
        "positives": positives,
        "negatives": negatives,
        "roc_auc": auc,
        "average_precision": ap,
        "accuracy": float((tp + tn) / len(y)) if len(y) else float("nan"),
        "precision": precision,
        "sensitivity": sensitivity,
        "specificity": specificity,
        "balanced_accuracy": balanced,
        "f1": f1,
        "mcc": mcc,
        "tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp),
    }


def model_metrics(frame: pd.DataFrame, method: str) -> dict[str, Any]:
    y = frame["binary_label"].to_numpy(dtype=int)
    if method == "NetMHCpan_4.1b_BA":
        score = -frame["rank_ba_percent"].to_numpy(dtype=float)
        predicted = (frame["rank_ba_percent"].to_numpy(dtype=float) <= 2.0).astype(int)
    elif method == "SparQ_classical":
        score = frame["predicted_probability"].to_numpy(dtype=float)
        predicted = (score >= 0.5).astype(int)
    else:
        raise ValueError(method)
    return calculate_metrics(y, score, predicted)


def make_comparison(frame: pd.DataFrame, group_cols: list[str]) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    grouped = [("ALL", frame)] if not group_cols else frame.groupby(group_cols, sort=True, dropna=False)
    for group_key, subset in grouped:
        if group_cols:
            if not isinstance(group_key, tuple):
                group_key = (group_key,)
            group_info = dict(zip(group_cols, group_key))
        else:
            group_info = {"scope": "overall"}

        nm = model_metrics(subset, "NetMHCpan_4.1b_BA")
        cl = model_metrics(subset, "SparQ_classical")
        row: dict[str, Any] = {**group_info, "n": nm["n"], "positives": nm["positives"], "negatives": nm["negatives"]}
        for metric in ("roc_auc", "average_precision", "accuracy", "precision", "sensitivity", "specificity", "balanced_accuracy", "f1", "mcc"):
            row[f"netmhcpan_{metric}"] = nm[metric]
            row[f"classical_{metric}"] = cl[metric]
            row[f"delta_classical_minus_netmhcpan_{metric}"] = cl[metric] - nm[metric]
        for metric in ("tn", "fp", "fn", "tp"):
            row[f"netmhcpan_{metric}"] = nm[metric]
            row[f"classical_{metric}"] = cl[metric]
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    if not NETMHC_PATH.exists():
        fail(f"Could not find {NETMHC_PATH}")
    if not CLASSICAL_PATH.exists():
        fail(f"Could not find {CLASSICAL_PATH}")

    net = pd.read_csv(NETMHC_PATH)
    classical = pd.read_csv(CLASSICAL_PATH)
    net, classical = normalise_inputs(net, classical)

    # Validate exact pair equality, not only matching row counts.
    net_keys = net[KEYS + ["locus", "binary_label"]].rename(
        columns={"locus": "locus_netmhcpan", "binary_label": "label_netmhcpan"}
    )
    cl_keys = classical[KEYS + ["locus", "binary_label"]].rename(
        columns={"locus": "locus_classical", "binary_label": "label_classical"}
    )
    joined = net_keys.merge(cl_keys, on=KEYS, how="outer", indicator=True, validate="one_to_one")
    unmatched = joined.loc[joined["_merge"] != "both"].copy()
    if not unmatched.empty:
        mismatch_path = TABLE_DIR / "classical_vs_netmhcpan_ba_pair_mismatches.csv"
        TABLE_DIR.mkdir(parents=True, exist_ok=True)
        unmatched.to_csv(mismatch_path, index=False)
        fail(f"The two files do not contain identical target pairs. See {mismatch_path}")

    label_mismatch = joined.loc[joined["label_netmhcpan"] != joined["label_classical"]]
    locus_mismatch = joined.loc[joined["locus_netmhcpan"] != joined["locus_classical"]]
    if not label_mismatch.empty:
        fail(f"Experimental labels differ for {len(label_mismatch)} matched pairs")
    if not locus_mismatch.empty:
        fail(f"Locus labels differ for {len(locus_mismatch)} matched pairs")

    merged = net.merge(
        classical,
        on=KEYS,
        how="inner",
        suffixes=("_netmhcpan", "_classical"),
        validate="one_to_one",
    )
    if len(merged) != len(net) or len(merged) != len(classical):
        fail("Unexpected row loss during validated inner join")
    if not (merged["binary_label_netmhcpan"] == merged["binary_label_classical"]).all():
        fail("Experimental labels differ after merge")
    if not (merged["locus_netmhcpan"] == merged["locus_classical"]).all():
        fail("Locus values differ after merge")
    merged["locus"] = merged["locus_netmhcpan"]
    merged["binary_label"] = merged["binary_label_netmhcpan"]

    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    PREDICTION_DIR.mkdir(parents=True, exist_ok=True)

    overall = make_comparison(merged, [])
    by_locus = make_comparison(merged, ["locus"])
    by_allele = make_comparison(merged, ["hla_allele", "locus"])

    overall.to_csv(TABLE_DIR / "classical_vs_netmhcpan_ba_overall.csv", index=False)
    by_locus.to_csv(TABLE_DIR / "classical_vs_netmhcpan_ba_per_locus.csv", index=False)
    by_allele.to_csv(TABLE_DIR / "classical_vs_netmhcpan_ba_per_allele.csv", index=False)

    # Keep a compact reproducible paired prediction table for later analysis.
    paired_cols = [
        "hla_allele", "locus", "peptide", "peptide_length", "binary_label",
        "rank_ba_percent", "affinity_nm", "nearest_neighbor_allele", "distance_to_training_data",
        "predicted_probability", "predicted_label_at_0_5",
    ]
    paired_cols = [c for c in paired_cols if c in merged.columns]
    merged[paired_cols].to_csv(PREDICTION_DIR / "classical_vs_netmhcpan_ba_matched_predictions.csv", index=False)

    manifest = {
        "comparison": "SparQ classical HLA-I measured-binding model vs NetMHCpan 4.1b BA",
        "netmhcpan_input": str(NETMHC_PATH.relative_to(ROOT)),
        "classical_input": str(CLASSICAL_PATH.relative_to(ROOT)),
        "matching_keys": KEYS,
        "pair_validation": "exact one-to-one key match required; experimental labels and locus must agree",
        "matched_pairs": int(len(merged)),
        "unique_alleles": int(merged["hla_allele"].nunique()),
        "unique_peptides": int(merged["peptide"].nunique()),
        "positives": int(merged["binary_label"].sum()),
        "negatives": int((merged["binary_label"] == 0).sum()),
        "netmhcpan_continuous_score": "-rank_ba_percent (higher is stronger predicted binding)",
        "netmhcpan_binary_threshold": "rank_ba_percent <= 2.0 (weak or strong binder)",
        "classical_binary_threshold": "predicted_probability >= 0.5",
        "threshold_comparison_caveat": "The binary thresholds are different operating rules; compare ROC-AUC and average precision as the primary threshold-free metrics.",
        "biological_scope": "Experimentally measured peptide-HLA binding; not natural presentation or T-cell immunogenicity.",
    }
    with (TABLE_DIR / "classical_vs_netmhcpan_ba_pair_validation.json").open("w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)

    print("========== MATCHED NETMHCPAN BA COMPARISON ==========")
    print(f"Exact target-pair matches: {len(merged):,}")
    print(f"Alleles: {manifest['unique_alleles']}; unique peptides: {manifest['unique_peptides']}")
    print(f"Labels: {manifest['positives']:,} positive / {manifest['negatives']:,} negative")
    print("\nOVERALL")
    print(overall.to_string(index=False))
    print("\nBY LOCUS")
    print(by_locus.to_string(index=False))
    print("\nOUTPUTS")
    print("  results\\tables\\classical_vs_netmhcpan_ba_overall.csv")
    print("  results\\tables\\classical_vs_netmhcpan_ba_per_locus.csv")
    print("  results\\tables\\classical_vs_netmhcpan_ba_per_allele.csv")
    print("  results\\tables\\classical_vs_netmhcpan_ba_pair_validation.json")
    print("  results\\predictions\\classical_vs_netmhcpan_ba_matched_predictions.csv")
    print("\nPASS: Exact allele-peptide pair and label matching verified.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, pd.errors.ParserError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
