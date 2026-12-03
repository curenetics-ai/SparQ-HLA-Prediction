#!/usr/bin/env python3
"""Train and evaluate a compact 1D-CNN for measured HLA-I peptide binding.

Run from the repository root:
    python scripts/train_cnn_binding.py

Inputs (unchanged from the LR and MLP baselines):
    data/processed/binding/iedb_2chain_train.csv
    data/processed/binding/iedb_2chain_holdout_netmhcpan_disjoint.csv

The CNN processes the full peptide sequence with parallel 1D convolution
kernels (3, 5 and 7 residues), then combines the sequence representation with
an HLA-allele embedding, amino-acid composition and peptide length.

The 5-fold outer CV is grouped by peptide sequence. Within each outer-training
fold, a separate grouped validation split is used only for early stopping.
The final reference-disjoint holdout is not used for model selection, early
stopping, or epoch selection; it is evaluated once after final training.

Target: binary outcomes from experimentally measured peptide-HLA binding
assays only. This is not an eluted-ligand, natural-presentation, T-cell
immunogenicity, or clinical immunotherapy-response model.
"""
from __future__ import annotations

import copy
import csv
import hashlib
import json
import os
import platform
import random
import sys
import time
import warnings
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

try:
    import numpy as np
    import scipy
    import sklearn
    import torch
    from sklearn.exceptions import ConvergenceWarning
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
    from sklearn.model_selection import StratifiedGroupKFold
    from torch import nn
    from torch.utils.data import DataLoader, TensorDataset
except ImportError as exc:
    missing = getattr(exc, "name", "a required package")
    if missing == "torch":
        raise SystemExit(
            "PyTorch is not installed. For CPU, run:\n"
            "python -m pip install torch --index-url https://download.pytorch.org/whl/cpu"
        ) from exc
    raise SystemExit(
        f"Missing required package '{missing}'. Install the project dependencies and rerun."
    ) from exc

ROOT = Path(__file__).resolve().parents[1]
TRAIN_PATH = ROOT / "data/processed/binding/iedb_2chain_train.csv"
HOLDOUT_PATH = ROOT / "data/processed/binding/iedb_2chain_holdout_netmhcpan_disjoint.csv"

MODEL_DIR = ROOT / "models/binding"
RESULTS_DIR = ROOT / "results/tables"
PREDICTIONS_DIR = ROOT / "results/predictions"
MODEL_PATH = MODEL_DIR / "classical_binding_cnn.pt"

SEED = 42
N_SPLITS = 5
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWYX"
AA_TO_INDEX = {aa: index + 1 for index, aa in enumerate(AMINO_ACIDS)}
VALID_AMINO_ACIDS = set(AMINO_ACIDS)

# Deliberately small, predeclared pilot architecture to limit CPU runtime.
AA_EMBEDDING_DIM = 24
ALLELE_EMBEDDING_DIM = 12
CONV_FILTERS = 32
KERNEL_SIZES = (3, 5, 7)
HIDDEN_DIM = 96
DROPOUT = 0.25
LEARNING_RATE = 1e-3
WEIGHT_DECAY = 1e-4
BATCH_SIZE = 512
MAX_EPOCHS = 30
EARLY_STOPPING_PATIENCE = 5
MIN_DELTA = 1e-5
PROBABILITY_THRESHOLD = 0.5
LOW_SUPPORT_N = 20


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_dataset(path: Path, dataset_name: str) -> list[dict[str, Any]]:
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
    cleaned: list[dict[str, Any]] = []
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
            raise RuntimeError(f"Duplicate peptide-allele pair in {dataset_name}: {pair}")
        seen_pairs.add(pair)
        row["hla_allele"] = allele
        row["peptide"] = peptide
        row["binary_label"] = int(label)
        cleaned.append(row)
    return cleaned


def build_allele_map(rows: list[dict[str, Any]]) -> dict[str, int]:
    return {allele: i + 1 for i, allele in enumerate(sorted({r["hla_allele"] for r in rows}))}


def encode_rows(
    rows: list[dict[str, Any]], allele_to_index: dict[str, int], max_length: int
) -> dict[str, np.ndarray]:
    """Encode sequences; allele index zero is reserved for unseen alleles."""
    n_rows = len(rows)
    sequence = np.zeros((n_rows, max_length), dtype=np.int64)
    lengths = np.zeros(n_rows, dtype=np.int64)
    allele_indices = np.zeros(n_rows, dtype=np.int64)
    composition = np.zeros((n_rows, len(AMINO_ACIDS)), dtype=np.float32)
    normalised_length = np.zeros((n_rows, 1), dtype=np.float32)

    for i, row in enumerate(rows):
        peptide = row["peptide"]
        length = len(peptide)
        if length > max_length:
            raise ValueError(
                f"Peptide length {length} exceeds encoded maximum {max_length}: {peptide}"
            )
        sequence[i, :length] = [AA_TO_INDEX[aa] for aa in peptide]
        lengths[i] = length
        allele_indices[i] = allele_to_index.get(row["hla_allele"], 0)
        counts = Counter(peptide)
        for aa, count in counts.items():
            composition[i, AMINO_ACIDS.index(aa)] = count / length
        normalised_length[i, 0] = np.log1p(length) / np.log1p(30.0)

    return {
        "sequence": sequence,
        "lengths": lengths,
        "allele_index": allele_indices,
        "composition": composition,
        "normalised_length": normalised_length,
    }


class PeptideAlleleCNN(nn.Module):
    """Parallel-kernel 1D CNN with masked max/mean sequence pooling."""

    def __init__(self, n_alleles: int) -> None:
        super().__init__()
        self.aa_embedding = nn.Embedding(
            num_embeddings=len(AMINO_ACIDS) + 1,
            embedding_dim=AA_EMBEDDING_DIM,
            padding_idx=0,
        )
        self.allele_embedding = nn.Embedding(
            num_embeddings=n_alleles + 1,
            embedding_dim=ALLELE_EMBEDDING_DIM,
            padding_idx=0,
        )
        self.convolutions = nn.ModuleList(
            [
                nn.Sequential(
                    nn.Conv1d(
                        in_channels=AA_EMBEDDING_DIM,
                        out_channels=CONV_FILTERS,
                        kernel_size=kernel,
                        padding=kernel // 2,
                    ),
                    nn.GELU(),
                )
                for kernel in KERNEL_SIZES
            ]
        )
        pooled_sequence_dim = len(KERNEL_SIZES) * CONV_FILTERS * 2
        combined_dim = (
            pooled_sequence_dim
            + ALLELE_EMBEDDING_DIM
            + len(AMINO_ACIDS)
            + 1
        )
        self.head = nn.Sequential(
            nn.Linear(combined_dim, HIDDEN_DIM),
            nn.LayerNorm(HIDDEN_DIM),
            nn.GELU(),
            nn.Dropout(DROPOUT),
            nn.Linear(HIDDEN_DIM, HIDDEN_DIM // 2),
            nn.GELU(),
            nn.Dropout(DROPOUT),
            nn.Linear(HIDDEN_DIM // 2, 1),
        )

    def forward(
        self,
        sequence: torch.Tensor,
        lengths: torch.Tensor,
        allele_index: torch.Tensor,
        composition: torch.Tensor,
        normalised_length: torch.Tensor,
    ) -> torch.Tensor:
        embedded = self.aa_embedding(sequence).transpose(1, 2)  # [batch, channels, length]
        positions = torch.arange(sequence.shape[1], device=sequence.device).unsqueeze(0)
        mask = positions < lengths.unsqueeze(1)
        mask_channels = mask.unsqueeze(1)

        pooled: list[torch.Tensor] = []
        for convolution in self.convolutions:
            features = convolution(embedded)
            # Ignore padding positions for both pooling operations.
            masked_for_max = features.masked_fill(
                ~mask_channels, torch.finfo(features.dtype).min
            )
            max_pool = masked_for_max.amax(dim=2)
            valid_mask = mask_channels.to(features.dtype)
            mean_pool = (features * valid_mask).sum(dim=2) / lengths.clamp_min(1).unsqueeze(1)
            pooled.extend([max_pool, mean_pool])

        sequence_features = torch.cat(pooled, dim=1)
        allele_features = self.allele_embedding(allele_index)
        combined = torch.cat(
            [sequence_features, allele_features, composition, normalised_length], dim=1
        )
        return self.head(combined).squeeze(1)


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    if hasattr(torch.backends, "cudnn"):
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False


def make_loader(
    encoded: dict[str, np.ndarray],
    labels: np.ndarray,
    indices: np.ndarray,
    shuffle: bool,
    seed: int,
) -> DataLoader:
    tensors = [
        torch.from_numpy(encoded["sequence"][indices]),
        torch.from_numpy(encoded["lengths"][indices]),
        torch.from_numpy(encoded["allele_index"][indices]),
        torch.from_numpy(encoded["composition"][indices]),
        torch.from_numpy(encoded["normalised_length"][indices]),
        torch.from_numpy(labels[indices].astype(np.float32)),
    ]
    generator = torch.Generator()
    generator.manual_seed(seed)
    return DataLoader(
        TensorDataset(*tensors),
        batch_size=BATCH_SIZE,
        shuffle=shuffle,
        num_workers=0,
        generator=generator if shuffle else None,
        pin_memory=torch.cuda.is_available(),
    )


def predict_probabilities(
    model: PeptideAlleleCNN, loader: DataLoader, device: torch.device
) -> np.ndarray:
    model.eval()
    outputs: list[np.ndarray] = []
    with torch.no_grad():
        for batch in loader:
            sequence, lengths, allele_index, composition, normalised_length, _ = [
                tensor.to(device) for tensor in batch
            ]
            logits = model(sequence, lengths, allele_index, composition, normalised_length)
            outputs.append(torch.sigmoid(logits).cpu().numpy())
    return np.concatenate(outputs) if outputs else np.asarray([], dtype=float)


def fit_with_early_stopping(
    train_loader: DataLoader,
    validation_loader: DataLoader,
    validation_y: np.ndarray,
    n_alleles: int,
    seed: int,
    device: torch.device,
) -> tuple[PeptideAlleleCNN, int, float, list[dict[str, float]]]:
    set_seed(seed)
    model = PeptideAlleleCNN(n_alleles=n_alleles).to(device)
    optimizer = torch.optim.AdamW(
        model.parameters(), lr=LEARNING_RATE, weight_decay=WEIGHT_DECAY
    )
    criterion = nn.BCEWithLogitsLoss()
    best_ap = -np.inf
    best_epoch = 1
    best_state = copy.deepcopy(model.state_dict())
    epochs_without_improvement = 0
    history: list[dict[str, float]] = []

    for epoch in range(1, MAX_EPOCHS + 1):
        model.train()
        running_loss = 0.0
        seen = 0
        for batch in train_loader:
            sequence, lengths, allele_index, composition, normalised_length, y = [
                tensor.to(device) for tensor in batch
            ]
            optimizer.zero_grad(set_to_none=True)
            logits = model(sequence, lengths, allele_index, composition, normalised_length)
            loss = criterion(logits, y)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=5.0)
            optimizer.step()
            running_loss += float(loss.item()) * len(y)
            seen += len(y)

        validation_probabilities = predict_probabilities(model, validation_loader, device)
        if len(np.unique(validation_y)) == 2:
            validation_ap = float(average_precision_score(validation_y, validation_probabilities))
        else:
            validation_ap = float("nan")
        history.append(
            {
                "epoch": float(epoch),
                "training_loss": running_loss / max(seen, 1),
                "validation_average_precision": validation_ap,
            }
        )
        improved = np.isfinite(validation_ap) and validation_ap > best_ap + MIN_DELTA
        if improved:
            best_ap = validation_ap
            best_epoch = epoch
            best_state = copy.deepcopy(model.state_dict())
            epochs_without_improvement = 0
        else:
            epochs_without_improvement += 1
        if epochs_without_improvement >= EARLY_STOPPING_PATIENCE:
            break

    model.load_state_dict(best_state)
    return model, best_epoch, float(best_ap), history


def fit_fixed_epochs(
    loader: DataLoader,
    n_alleles: int,
    n_epochs: int,
    seed: int,
    device: torch.device,
) -> tuple[PeptideAlleleCNN, list[dict[str, float]]]:
    set_seed(seed)
    model = PeptideAlleleCNN(n_alleles=n_alleles).to(device)
    optimizer = torch.optim.AdamW(
        model.parameters(), lr=LEARNING_RATE, weight_decay=WEIGHT_DECAY
    )
    criterion = nn.BCEWithLogitsLoss()
    history: list[dict[str, float]] = []
    for epoch in range(1, n_epochs + 1):
        model.train()
        running_loss = 0.0
        seen = 0
        for batch in loader:
            sequence, lengths, allele_index, composition, normalised_length, y = [
                tensor.to(device) for tensor in batch
            ]
            optimizer.zero_grad(set_to_none=True)
            logits = model(sequence, lengths, allele_index, composition, normalised_length)
            loss = criterion(logits, y)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=5.0)
            optimizer.step()
            running_loss += float(loss.item()) * len(y)
            seen += len(y)
        history.append(
            {
                "epoch": float(epoch),
                "training_loss": running_loss / max(seen, 1),
                "validation_average_precision": float("nan"),
            }
        )
    return model, history


def choose_inner_split(
    y: np.ndarray, groups: np.ndarray, seed: int
) -> tuple[np.ndarray, np.ndarray]:
    splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    fallback: tuple[np.ndarray, np.ndarray] | None = None
    for train_indices, validation_indices in splitter.split(np.zeros(len(y)), y, groups):
        fallback = (train_indices, validation_indices)
        if len(np.unique(y[train_indices])) == 2 and len(np.unique(y[validation_indices])) == 2:
            return train_indices, validation_indices
    if fallback is None:
        raise RuntimeError("Could not construct inner grouped validation split.")
    train_indices, validation_indices = fallback
    if len(np.unique(y[validation_indices])) < 2:
        raise RuntimeError("Inner validation split contains only one class; cannot early-stop.")
    return train_indices, validation_indices


def safe_auc(y_true: np.ndarray, scores: np.ndarray) -> float:
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(roc_auc_score(y_true, scores))


def safe_average_precision(y_true: np.ndarray, scores: np.ndarray) -> float:
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(average_precision_score(y_true, scores))


def calculate_metrics(y_true: np.ndarray, probabilities: np.ndarray) -> dict[str, Any]:
    y = np.asarray(y_true, dtype=int)
    probs = np.asarray(probabilities, dtype=float)
    predicted = (probs >= PROBABILITY_THRESHOLD).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, predicted, labels=[0, 1]).ravel()
    sensitivity = tp / (tp + fn) if (tp + fn) else float("nan")
    specificity = tn / (tn + fp) if (tn + fp) else float("nan")
    balanced = (
        (sensitivity + specificity) / 2
        if np.isfinite(sensitivity) and np.isfinite(specificity)
        else float("nan")
    )
    return {
        "n": int(len(y)),
        "positives": int(np.sum(y == 1)),
        "negatives": int(np.sum(y == 0)),
        "roc_auc": safe_auc(y, probs),
        "average_precision": safe_average_precision(y, probs),
        "accuracy_at_0_5": float(accuracy_score(y, predicted)),
        "precision_at_0_5": float(precision_score(y, predicted, zero_division=0)),
        "sensitivity_at_0_5": float(sensitivity),
        "specificity_at_0_5": float(specificity),
        "balanced_accuracy_at_0_5": float(balanced),
        "f1_at_0_5": float(f1_score(y, predicted, zero_division=0)),
        "mcc_at_0_5": (
            float(matthews_corrcoef(y, predicted)) if len(np.unique(y)) == 2 else float("nan")
        ),
        "tn": int(tn),
        "fp": int(fp),
        "fn": int(fn),
        "tp": int(tp),
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"Refusing to write an empty CSV without columns: {path}")
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore", restval="")
        writer.writeheader()
        writer.writerows(rows)


def json_safe(value: Any) -> Any:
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
    started = time.time()
    print("========== 1D-CNN HLA-I BINDING MODEL ==========")
    print("Target: experimentally measured peptide-HLA binding only.")
    print("This model does not predict natural presentation or T-cell immunogenicity.")
    print(f"PyTorch: {torch.__version__}; scikit-learn: {sklearn.__version__}")

    set_seed(SEED)
    if torch.cuda.is_available():
        device = torch.device("cuda")
    else:
        device = torch.device("cpu")
        torch.set_num_threads(max(1, min(4, os.cpu_count() or 1)))

    train_rows = load_dataset(TRAIN_PATH, "Training")
    holdout_rows = load_dataset(HOLDOUT_PATH, "Reference-disjoint holdout")
    train_sequences = {row["peptide"] for row in train_rows}
    holdout_sequences = {row["peptide"] for row in holdout_rows}
    overlap = train_sequences & holdout_sequences
    if overlap:
        raise RuntimeError(
            f"Training/holdout peptide sequence overlap: {len(overlap)}; examples={sorted(overlap)[:10]}"
        )

    train_y = np.asarray([row["binary_label"] for row in train_rows], dtype=np.int64)
    holdout_y = np.asarray([row["binary_label"] for row in holdout_rows], dtype=np.int64)
    groups = np.asarray([row["peptide"] for row in train_rows], dtype=object)
    train_alleles = sorted({row["hla_allele"] for row in train_rows})
    holdout_alleles = sorted({row["hla_allele"] for row in holdout_rows})
    unseen_alleles = sorted(set(holdout_alleles) - set(train_alleles))
    max_length = max(len(row["peptide"]) for row in train_rows + holdout_rows)

    print(
        f"Training: {len(train_rows):,} rows; {len(train_sequences):,} unique peptides; "
        f"{len(train_alleles)} alleles; {int((train_y == 1).sum()):,} positive / "
        f"{int((train_y == 0).sum()):,} negative"
    )
    print(
        f"Holdout:  {len(holdout_rows):,} rows; {len(holdout_sequences):,} unique peptides; "
        f"{len(holdout_alleles)} alleles; {int((holdout_y == 1).sum()):,} positive / "
        f"{int((holdout_y == 0).sum()):,} negative"
    )
    print(f"Shared peptide sequences: {len(overlap)}")
    print(f"Unseen holdout alleles: {unseen_alleles}")
    print(f"Compute device: {device}; maximum encoded peptide length: {max_length}")
    print(
        f"Architecture: AA embedding ({AA_EMBEDDING_DIM}); parallel Conv1D kernels {KERNEL_SIZES} "
        f"({CONV_FILTERS} filters each); masked max/mean pooling; HLA embedding "
        f"({ALLELE_EMBEDDING_DIM}); dense head ({HIDDEN_DIM})"
    )

    outer_cv = StratifiedGroupKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED)
    outer_splits = list(outer_cv.split(np.zeros(len(train_y)), train_y, groups))
    cv_rows: list[dict[str, Any]] = []
    history_rows: list[dict[str, Any]] = []
    oof_rows: list[dict[str, Any]] = []
    best_epochs: list[int] = []

    print("\n========== GROUPED CROSS-VALIDATION ==========")
    print(
        f"{N_SPLITS}-fold StratifiedGroupKFold grouped by peptide; a separate grouped "
        "inner split is used only for early stopping. Architecture is fixed in advance; "
        "no holdout-based tuning."
    )
    print(
        f"Max epochs={MAX_EPOCHS}; patience={EARLY_STOPPING_PATIENCE}; batch={BATCH_SIZE}; "
        f"filters={CONV_FILTERS}; dropout={DROPOUT}"
    )

    for fold_number, (outer_train_idx, outer_valid_idx) in enumerate(outer_splits, start=1):
        y_outer_train = train_y[outer_train_idx]
        groups_outer_train = groups[outer_train_idx]
        inner_train_local, inner_valid_local = choose_inner_split(
            y_outer_train, groups_outer_train, seed=SEED + 100 * fold_number
        )
        inner_train_idx = outer_train_idx[inner_train_local]
        inner_valid_idx = outer_train_idx[inner_valid_local]

        # Build allele vocabulary from the actual inner-training rows only.
        fold_allele_map = build_allele_map([train_rows[i] for i in inner_train_idx])
        fold_encoded = encode_rows(train_rows, fold_allele_map, max_length)
        train_loader = make_loader(
            fold_encoded, train_y, inner_train_idx, True, SEED + 1000 * fold_number
        )
        validation_loader = make_loader(
            fold_encoded, train_y, inner_valid_idx, False, SEED
        )
        model, best_epoch, inner_best_ap, fold_history = fit_with_early_stopping(
            train_loader,
            validation_loader,
            train_y[inner_valid_idx],
            n_alleles=len(fold_allele_map),
            seed=SEED + 10000 * fold_number,
            device=device,
        )
        best_epochs.append(best_epoch)
        for item in fold_history:
            history_rows.append({"fold": fold_number, **item})

        outer_loader = make_loader(fold_encoded, train_y, outer_valid_idx, False, SEED)
        outer_probabilities = predict_probabilities(model, outer_loader, device)
        outer_metrics = calculate_metrics(train_y[outer_valid_idx], outer_probabilities)
        cv_rows.append(
            {
                "fold": fold_number,
                "outer_validation_rows": len(outer_valid_idx),
                "outer_validation_unique_peptides": len({groups[i] for i in outer_valid_idx}),
                "outer_validation_roc_auc": outer_metrics["roc_auc"],
                "outer_validation_average_precision": outer_metrics["average_precision"],
                "outer_validation_balanced_accuracy": outer_metrics["balanced_accuracy_at_0_5"],
                "inner_best_epoch": best_epoch,
                "inner_best_average_precision": inner_best_ap,
                "alleles_in_inner_training": len(fold_allele_map),
                "outer_validation_alleles_unseen_in_inner_training": len(
                    {train_rows[i]["hla_allele"] for i in outer_valid_idx} - set(fold_allele_map)
                ),
            }
        )
        for index, probability in zip(outer_valid_idx, outer_probabilities):
            row = train_rows[int(index)]
            oof_rows.append(
                {
                    "fold": fold_number,
                    "hla_allele": row["hla_allele"],
                    "locus": row["hla_allele"].split("-")[1][0],
                    "peptide": row["peptide"],
                    "binary_label": row["binary_label"],
                    "predicted_probability": float(probability),
                }
            )
        print(
            f"  fold {fold_number}/{N_SPLITS} | outer AP={outer_metrics['average_precision']:.4f} | "
            f"outer AUC={outer_metrics['roc_auc']:.4f} | early-stop epoch={best_epoch} | "
            f"inner alleles={len(fold_allele_map)}"
        )
        del model, train_loader, validation_loader, outer_loader

    cv_ap = np.asarray([row["outer_validation_average_precision"] for row in cv_rows], dtype=float)
    cv_auc = np.asarray([row["outer_validation_roc_auc"] for row in cv_rows], dtype=float)
    cv_summary = [
        {
            "model": "parallel_kernel_1d_cnn",
            "folds": N_SPLITS,
            "mean_grouped_cv_average_precision": float(np.nanmean(cv_ap)),
            "sd_grouped_cv_average_precision": float(np.nanstd(cv_ap, ddof=1)),
            "mean_grouped_cv_roc_auc": float(np.nanmean(cv_auc)),
            "sd_grouped_cv_roc_auc": float(np.nanstd(cv_auc, ddof=1)),
            "median_inner_best_epoch": int(np.median(best_epochs)),
            "inner_best_epochs": ";".join(str(x) for x in best_epochs),
            "architecture_tuning": "None; predeclared pilot architecture",
        }
    ]
    final_epochs = max(1, int(np.median(best_epochs)))
    print(
        f"Mean grouped-CV AP={cv_summary[0]['mean_grouped_cv_average_precision']:.4f} "
        f"(+/- {cv_summary[0]['sd_grouped_cv_average_precision']:.4f} SD); "
        f"mean AUC={cv_summary[0]['mean_grouped_cv_roc_auc']:.4f}"
    )
    print(f"CV-derived final epoch count: {final_epochs}")

    print("\n========== FINAL TRAINING ==========")
    final_allele_map = build_allele_map(train_rows)
    final_encoded_train = encode_rows(train_rows, final_allele_map, max_length)
    final_encoded_holdout = encode_rows(holdout_rows, final_allele_map, max_length)
    all_train_indices = np.arange(len(train_rows), dtype=np.int64)
    final_train_loader = make_loader(
        final_encoded_train, train_y, all_train_indices, True, SEED + 99999
    )
    final_model, final_history = fit_fixed_epochs(
        final_train_loader,
        n_alleles=len(final_allele_map),
        n_epochs=final_epochs,
        seed=SEED,
        device=device,
    )
    for item in final_history:
        history_rows.append({"fold": "final_refit", **item})

    print("\n========== FINAL HOLDOUT EVALUATION ==========")
    holdout_loader = make_loader(
        final_encoded_holdout,
        holdout_y,
        np.arange(len(holdout_rows), dtype=np.int64),
        False,
        SEED,
    )
    probabilities = predict_probabilities(final_model, holdout_loader, device)
    holdout_metrics = calculate_metrics(holdout_y, probabilities)
    prediction_rows: list[dict[str, Any]] = []
    for row, probability in zip(holdout_rows, probabilities):
        prediction_rows.append(
            {
                "hla_allele": row["hla_allele"],
                "locus": row["hla_allele"].split("-")[1][0],
                "peptide": row["peptide"],
                "peptide_length": len(row["peptide"]),
                "binary_label": row["binary_label"],
                "predicted_probability": float(probability),
                "predicted_label_at_0_5": int(probability >= PROBABILITY_THRESHOLD),
                "probability_threshold": PROBABILITY_THRESHOLD,
                "allele_seen_in_training": row["hla_allele"] in final_allele_map,
            }
        )

    train_by_allele: dict[str, list[dict[str, Any]]] = defaultdict(list)
    holdout_by_allele: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in train_rows:
        train_by_allele[row["hla_allele"]].append(row)
    for row in prediction_rows:
        holdout_by_allele[row["hla_allele"]].append(row)

    allele_metrics_rows: list[dict[str, Any]] = []
    allele_support_rows: list[dict[str, Any]] = []
    for allele in sorted(holdout_by_allele):
        training = train_by_allele.get(allele, [])
        testing = holdout_by_allele[allele]
        y = np.asarray([r["binary_label"] for r in testing], dtype=int)
        p = np.asarray([r["predicted_probability"] for r in testing], dtype=float)
        metrics = calculate_metrics(y, p)
        train_pos = sum(r["binary_label"] == 1 for r in training)
        train_neg = sum(r["binary_label"] == 0 for r in training)
        holdout_pos = metrics["positives"]
        holdout_neg = metrics["negatives"]
        allele_support_rows.append(
            {
                "hla_allele": allele,
                "locus": allele.split("-")[1][0],
                "train_rows": len(training),
                "train_positives": train_pos,
                "train_negatives": train_neg,
                "holdout_rows": len(testing),
                "holdout_unique_peptides": len({r["peptide"] for r in testing}),
                "holdout_positives": holdout_pos,
                "holdout_negatives": holdout_neg,
                "allele_seen_in_training": bool(training),
                "low_training_support_lt_20": len(training) < LOW_SUPPORT_N,
                "low_holdout_support_lt_20": len(testing) < LOW_SUPPORT_N,
                "auc_estimable": bool(holdout_pos and holdout_neg),
            }
        )
        allele_metrics_rows.append(
            {
                "hla_allele": allele,
                "locus": allele.split("-")[1][0],
                **metrics,
                "train_rows": len(training),
                "train_positives": train_pos,
                "train_negatives": train_neg,
                "allele_seen_in_training": bool(training),
                "low_training_support_lt_20": len(training) < LOW_SUPPORT_N,
                "low_holdout_support_lt_20": len(testing) < LOW_SUPPORT_N,
                "metric_note": (
                    "AUC/AP not estimable: holdout contains only one class"
                    if not (holdout_pos and holdout_neg)
                    else ""
                ),
            }
        )

    locus_metrics_rows: list[dict[str, Any]] = []
    for locus in ("A", "B", "C"):
        locus_rows = [r for r in prediction_rows if r["hla_allele"].startswith(f"HLA-{locus}*")]
        if not locus_rows:
            continue
        y = np.asarray([r["binary_label"] for r in locus_rows], dtype=int)
        p = np.asarray([r["predicted_probability"] for r in locus_rows], dtype=float)
        locus_metrics_rows.append(
            {
                "locus": f"HLA-{locus}",
                "alleles": len({r["hla_allele"] for r in locus_rows}),
                "unique_peptides": len({r["peptide"] for r in locus_rows}),
                **calculate_metrics(y, p),
                "interpretation": "Pooled within locus; descriptive. Allele-level support must also be reviewed.",
            }
        )

    overall_row = {
        "evaluation": "reference_disjoint_binding_holdout_all_rows",
        **holdout_metrics,
        "alleles": len(holdout_alleles),
        "unique_peptides": len(holdout_sequences),
        "unseen_holdout_alleles": ";".join(unseen_alleles),
        "threshold": PROBABILITY_THRESHOLD,
        "cv_mean_average_precision": cv_summary[0]["mean_grouped_cv_average_precision"],
        "cv_sd_average_precision": cv_summary[0]["sd_grouped_cv_average_precision"],
        "cv_mean_roc_auc": cv_summary[0]["mean_grouped_cv_roc_auc"],
        "final_epochs": final_epochs,
        "interpretation": "Pooled across alleles; descriptive, not a replacement for stratified results.",
    }

    # Model architecture inventory and exact parameter count.
    parameter_count = sum(parameter.numel() for parameter in final_model.parameters())
    architecture_rows = [
        {
            "component": "amino_acid_embedding",
            "configuration": f"vocab={len(AMINO_ACIDS) + 1}; dim={AA_EMBEDDING_DIM}",
            "parameter_count": sum(p.numel() for p in final_model.aa_embedding.parameters()),
        },
        {
            "component": "allele_embedding",
            "configuration": f"alleles={len(final_allele_map)} + unknown; dim={ALLELE_EMBEDDING_DIM}",
            "parameter_count": sum(p.numel() for p in final_model.allele_embedding.parameters()),
        },
    ]
    for kernel, conv in zip(KERNEL_SIZES, final_model.convolutions):
        architecture_rows.append(
            {
                "component": f"conv1d_kernel_{kernel}",
                "configuration": f"in={AA_EMBEDDING_DIM}; out={CONV_FILTERS}; kernel={kernel}",
                "parameter_count": sum(p.numel() for p in conv.parameters()),
            }
        )
    architecture_rows.append(
        {
            "component": "dense_head",
            "configuration": f"input={len(KERNEL_SIZES) * CONV_FILTERS * 2 + ALLELE_EMBEDDING_DIM + len(AMINO_ACIDS) + 1}; hidden={HIDDEN_DIM}",
            "parameter_count": sum(p.numel() for p in final_model.head.parameters()),
        }
    )
    architecture_rows.append(
        {
            "component": "TOTAL",
            "configuration": "All trainable parameters in the final full-training model",
            "parameter_count": parameter_count,
        }
    )

    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    PREDICTIONS_DIR.mkdir(parents=True, exist_ok=True)
    checkpoint = {
        "model_state_dict": final_model.state_dict(),
        "architecture": {
            "model_name": "parallel_kernel_1d_cnn",
            "aa_embedding_dim": AA_EMBEDDING_DIM,
            "allele_embedding_dim": ALLELE_EMBEDDING_DIM,
            "conv_filters": CONV_FILTERS,
            "kernel_sizes": list(KERNEL_SIZES),
            "hidden_dim": HIDDEN_DIM,
            "dropout": DROPOUT,
            "max_sequence_length": max_length,
            "parameter_count": parameter_count,
        },
        "allele_to_index": final_allele_map,
        "aa_to_index": AA_TO_INDEX,
        "amino_acid_alphabet": AMINO_ACIDS,
        "probability_threshold": PROBABILITY_THRESHOLD,
        "seed": SEED,
    }
    torch.save(checkpoint, MODEL_PATH)

    write_csv(RESULTS_DIR / "neural_binding_cnn_cv_results.csv", cv_rows)
    write_csv(RESULTS_DIR / "neural_binding_cnn_cv_summary.csv", cv_summary)
    write_csv(RESULTS_DIR / "neural_binding_cnn_per_allele.csv", allele_metrics_rows)
    write_csv(RESULTS_DIR / "neural_binding_cnn_per_locus.csv", locus_metrics_rows)
    write_csv(RESULTS_DIR / "neural_binding_cnn_overall.csv", [overall_row])
    write_csv(RESULTS_DIR / "neural_binding_cnn_allele_support.csv", allele_support_rows)
    write_csv(RESULTS_DIR / "neural_binding_cnn_training_history.csv", history_rows)
    write_csv(RESULTS_DIR / "neural_binding_cnn_architecture.csv", architecture_rows)
    write_csv(PREDICTIONS_DIR / "neural_binding_cnn_cv_oof_predictions.csv", oof_rows)
    write_csv(PREDICTIONS_DIR / "neural_binding_cnn_holdout_predictions.csv", prediction_rows)
    common_rows = [r for r in prediction_rows if r["peptide_length"] >= 8]
    write_csv(
        PREDICTIONS_DIR / "neural_binding_cnn_holdout_predictions_netmhcpan_common.csv",
        common_rows,
    )

    manifest = {
        "project": "SparQ-HLA-Prediction",
        "model_name": "parallel-kernel 1D CNN for HLA class I binding",
        "prediction_target": "Binary outcomes from experimentally measured peptide-HLA binding assays",
        "not_prediction_targets": [
            "natural peptide presentation / HLA-eluted ligand detection",
            "T-cell immunogenicity",
            "clinical immunotherapy response",
        ],
        "training_file": str(TRAIN_PATH.relative_to(ROOT)),
        "training_sha256": sha256_file(TRAIN_PATH),
        "training_rows": len(train_rows),
        "training_unique_peptides": len(train_sequences),
        "training_alleles": len(train_alleles),
        "training_positives": int((train_y == 1).sum()),
        "training_negatives": int((train_y == 0).sum()),
        "holdout_file": str(HOLDOUT_PATH.relative_to(ROOT)),
        "holdout_sha256": sha256_file(HOLDOUT_PATH),
        "holdout_rows": len(holdout_rows),
        "holdout_unique_peptides": len(holdout_sequences),
        "holdout_alleles": len(holdout_alleles),
        "holdout_positives": int((holdout_y == 1).sum()),
        "holdout_negatives": int((holdout_y == 0).sum()),
        "shared_train_holdout_peptide_sequences": len(overlap),
        "unseen_holdout_alleles": unseen_alleles,
        "max_sequence_length": max_length,
        "cross_validation": {
            "method": "StratifiedGroupKFold",
            "outer_folds": N_SPLITS,
            "group": "peptide sequence",
            "inner_validation": "5-fold StratifiedGroupKFold split within each outer-training fold; used only for early stopping",
            "selection_metric": "average_precision",
            "architecture_tuning": "None; predeclared compact pilot architecture",
            "outer_cv_mean_average_precision": cv_summary[0]["mean_grouped_cv_average_precision"],
            "outer_cv_sd_average_precision": cv_summary[0]["sd_grouped_cv_average_precision"],
            "outer_cv_mean_roc_auc": cv_summary[0]["mean_grouped_cv_roc_auc"],
            "outer_cv_sd_roc_auc": cv_summary[0]["sd_grouped_cv_roc_auc"],
            "inner_best_epochs": best_epochs,
            "final_refit_epochs": final_epochs,
        },
        "architecture": checkpoint["architecture"],
        "optimisation": {
            "optimizer": "AdamW",
            "learning_rate": LEARNING_RATE,
            "weight_decay": WEIGHT_DECAY,
            "batch_size": BATCH_SIZE,
            "max_epochs": MAX_EPOCHS,
            "early_stopping_patience": EARLY_STOPPING_PATIENCE,
            "dropout": DROPOUT,
            "loss": "BCEWithLogitsLoss",
            "gradient_norm_clip": 5.0,
            "threshold": PROBABILITY_THRESHOLD,
        },
        "parameter_count": parameter_count,
        "software_versions": {
            "python": platform.python_version(),
            "pytorch": torch.__version__,
            "scikit_learn": sklearn.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "device": str(device),
        "seed": SEED,
        "model_file": str(MODEL_PATH.relative_to(ROOT)),
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "runtime_seconds": round(time.time() - started, 2),
        "scientific_note": (
            "The model predicts measured peptide-HLA binding labels only. It does not predict "
            "natural presentation or T-cell immunogenicity. Pooled metrics are descriptive; "
            "per-allele metrics and support counts should be reviewed. HLA alleles absent from "
            "training map to the reserved unknown-allele embedding and are not evidence of "
            "reliable unseen-allele generalisation."
        ),
    }
    (RESULTS_DIR / "neural_binding_cnn_model_manifest.json").write_text(
        json.dumps(json_safe(manifest), indent=2, allow_nan=False), encoding="utf-8"
    )

    print("\n========== FINAL RESULTS ==========")
    print(f"Rows evaluated: {holdout_metrics['n']:,}")
    print(f"ROC-AUC: {holdout_metrics['roc_auc']:.4f}")
    print(f"Average precision: {holdout_metrics['average_precision']:.4f}")
    print(f"Balanced accuracy at 0.5: {holdout_metrics['balanced_accuracy_at_0_5']:.4f}")
    print(f"Grouped-CV mean AP: {cv_summary[0]['mean_grouped_cv_average_precision']:.4f} "
          f"(+/- {cv_summary[0]['sd_grouped_cv_average_precision']:.4f} SD)")
    print(f"Final epochs: {final_epochs}; trainable parameters: {parameter_count:,}")
    print(f"Alleles evaluated: {len(allele_metrics_rows)}; unseen holdout alleles: {len(unseen_alleles)}")
    print(f"NetMHCpan-common predictions: {len(common_rows):,}")
    print("\nOUTPUTS")
    for output in [
        MODEL_PATH,
        RESULTS_DIR / "neural_binding_cnn_cv_results.csv",
        RESULTS_DIR / "neural_binding_cnn_cv_summary.csv",
        RESULTS_DIR / "neural_binding_cnn_per_allele.csv",
        RESULTS_DIR / "neural_binding_cnn_per_locus.csv",
        RESULTS_DIR / "neural_binding_cnn_overall.csv",
        RESULTS_DIR / "neural_binding_cnn_allele_support.csv",
        RESULTS_DIR / "neural_binding_cnn_training_history.csv",
        RESULTS_DIR / "neural_binding_cnn_architecture.csv",
        RESULTS_DIR / "neural_binding_cnn_model_manifest.json",
        PREDICTIONS_DIR / "neural_binding_cnn_cv_oof_predictions.csv",
        PREDICTIONS_DIR / "neural_binding_cnn_holdout_predictions.csv",
        PREDICTIONS_DIR / "neural_binding_cnn_holdout_predictions_netmhcpan_common.csv",
    ]:
        print(f"  {output.relative_to(ROOT)}")
    print("\nPASS: CNN selected by grouped validation; final holdout evaluated after final training.")
    print("Review allele-level results together with training and holdout support counts.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        sys.exit(1)
