#!/usr/bin/env python3
"""Train and evaluate a neural-network baseline for measured HLA-I binding.

Run from the repository root:
    python scripts/train_neural_binding.py

Inputs are exactly the LR baseline's training and reference-disjoint holdout:
    data/processed/binding/iedb_2chain_train.csv
    data/processed/binding/iedb_2chain_holdout_netmhcpan_disjoint.csv

The model is a modest peptide/allele embedding MLP. It uses N- and C-terminal
residue tokens, whole-peptide amino-acid composition, peptide length, and a
learned HLA-allele embedding. The final holdout is never used for CV, early
stopping, hyperparameter selection, or epoch selection.

Biological target: binary outcomes from experimentally measured peptide-HLA
binding assays only. This is not an eluted-ligand, natural presentation,
T-cell immunogenicity, or clinical immunotherapy-response model.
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
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

try:
    import numpy as np
    import scipy
    import sklearn
    import torch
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
except ImportError as exc:  # give a direct, actionable dependency message
    missing = getattr(exc, "name", "a required package")
    if missing == "torch":
        raise SystemExit(
            "PyTorch is not installed in this environment. For a CPU installation, "
            "run: python -m pip install torch --index-url https://download.pytorch.org/whl/cpu\n"
            "Then rerun: python .\\scripts\\train_neural_binding.py"
        ) from exc
    raise SystemExit(
        f"Missing required package '{missing}'. Install project dependencies and rerun."
    ) from exc

ROOT = Path(__file__).resolve().parents[1]
TRAIN_PATH = ROOT / "data/processed/binding/iedb_2chain_train.csv"
HOLDOUT_PATH = ROOT / "data/processed/binding/iedb_2chain_holdout_netmhcpan_disjoint.csv"

MODEL_DIR = ROOT / "models/binding"
RESULTS_DIR = ROOT / "results/tables"
PREDICTIONS_DIR = ROOT / "results/predictions"
MODEL_PATH = MODEL_DIR / "classical_binding_mlp.pt"

SEED = 42
N_SPLITS = 5
MAX_TERMINAL_POSITIONS = 12
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWYX"
AA_TO_INDEX = {aa: index + 1 for index, aa in enumerate(AMINO_ACIDS)}
VALID_AMINO_ACIDS = set(AMINO_ACIDS)
EMBEDDING_DIM = 16
DROPOUT = 0.25
HIDDEN_DIM_GRID = [64, 128]
LEARNING_RATE = 1e-3
WEIGHT_DECAY = 1e-4
BATCH_SIZE = 512
MAX_EPOCHS = 40
EARLY_STOPPING_PATIENCE = 6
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
            raise RuntimeError(
                f"Duplicate peptide-allele pair in {dataset_name}: {pair}"
            )
        seen_pairs.add(pair)
        row["hla_allele"] = allele
        row["peptide"] = peptide
        row["binary_label"] = int(label)
        cleaned.append(row)

    return cleaned


def encode_rows(
    rows: list[dict[str, Any]], allele_to_index: dict[str, int]
) -> dict[str, np.ndarray]:
    """Encode sequences and alleles without fitting on holdout labels."""
    n_tokens = np.zeros((len(rows), MAX_TERMINAL_POSITIONS), dtype=np.int64)
    c_tokens = np.zeros((len(rows), MAX_TERMINAL_POSITIONS), dtype=np.int64)
    allele_indices = np.zeros(len(rows), dtype=np.int64)
    composition = np.zeros((len(rows), len(AMINO_ACIDS)), dtype=np.float32)
    lengths = np.zeros((len(rows), 1), dtype=np.float32)

    for i, row in enumerate(rows):
        peptide = row["peptide"]
        length = len(peptide)
        n_part = peptide[:MAX_TERMINAL_POSITIONS]
        c_part = peptide[::-1][:MAX_TERMINAL_POSITIONS]

        for pos, aa in enumerate(n_part):
            n_tokens[i, pos] = AA_TO_INDEX[aa]
        for pos, aa in enumerate(c_part):
            c_tokens[i, pos] = AA_TO_INDEX[aa]

        # Unknown allele index 0 is reserved for holdout alleles absent in training.
        allele_indices[i] = allele_to_index.get(row["hla_allele"], 0)

        counts = Counter(peptide)
        for aa, count in counts.items():
            composition[i, AMINO_ACIDS.index(aa)] = count / length

        lengths[i, 0] = np.log1p(length) / np.log1p(30.0)

    return {
        "n_tokens": n_tokens,
        "c_tokens": c_tokens,
        "allele_index": allele_indices,
        "composition": composition,
        "length": lengths,
    }


class PeptideAlleleMLP(nn.Module):
    """Embedding-based MLP with position-aware peptide and HLA inputs."""

    def __init__(
        self,
        n_amino_acids: int,
        n_alleles: int,
        hidden_dim: int,
        embedding_dim: int = EMBEDDING_DIM,
        dropout: float = DROPOUT,
    ) -> None:
        super().__init__()
        self.amino_acid_embedding = nn.Embedding(
            n_amino_acids + 1, embedding_dim, padding_idx=0
        )
        self.allele_embedding = nn.Embedding(
            n_alleles + 1, embedding_dim, padding_idx=0
        )
        input_dim = (
            2 * MAX_TERMINAL_POSITIONS * embedding_dim
            + embedding_dim
            + len(AMINO_ACIDS)
            + 1
        )
        self.network = nn.Sequential(
            nn.Linear(input_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, hidden_dim // 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim // 2, 1),
        )

    def forward(
        self,
        n_tokens: torch.Tensor,
        c_tokens: torch.Tensor,
        allele_index: torch.Tensor,
        composition: torch.Tensor,
        length: torch.Tensor,
    ) -> torch.Tensor:
        n_embedding = self.amino_acid_embedding(n_tokens).flatten(start_dim=1)
        c_embedding = self.amino_acid_embedding(c_tokens).flatten(start_dim=1)
        allele_embedding = self.allele_embedding(allele_index)
        features = torch.cat(
            [n_embedding, c_embedding, allele_embedding, composition, length], dim=1
        )
        return self.network(features).squeeze(1)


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
    batch_size: int = BATCH_SIZE,
) -> DataLoader:
    tensors = [
        torch.from_numpy(encoded["n_tokens"][indices]),
        torch.from_numpy(encoded["c_tokens"][indices]),
        torch.from_numpy(encoded["allele_index"][indices]),
        torch.from_numpy(encoded["composition"][indices]),
        torch.from_numpy(encoded["length"][indices]),
        torch.from_numpy(labels[indices].astype(np.float32)),
    ]
    generator = torch.Generator()
    generator.manual_seed(seed)
    return DataLoader(
        TensorDataset(*tensors),
        batch_size=batch_size,
        shuffle=shuffle,
        num_workers=0,
        generator=generator if shuffle else None,
        pin_memory=torch.cuda.is_available(),
    )


def predict_probabilities(
    model: PeptideAlleleMLP,
    loader: DataLoader,
    device: torch.device,
) -> np.ndarray:
    model.eval()
    output: list[np.ndarray] = []
    with torch.no_grad():
        for batch in loader:
            n_tokens, c_tokens, allele_index, composition, length, _ = [
                tensor.to(device) for tensor in batch
            ]
            logits = model(
                n_tokens, c_tokens, allele_index, composition, length
            )
            output.append(torch.sigmoid(logits).cpu().numpy())
    return np.concatenate(output) if output else np.asarray([], dtype=float)


def fit_with_early_stopping(
    train_loader: DataLoader,
    validation_loader: DataLoader,
    validation_y: np.ndarray,
    n_alleles: int,
    hidden_dim: int,
    seed: int,
    device: torch.device,
) -> tuple[PeptideAlleleMLP, int, float, list[dict[str, float]]]:
    set_seed(seed)
    model = PeptideAlleleMLP(
        n_amino_acids=len(AMINO_ACIDS),
        n_alleles=n_alleles,
        hidden_dim=hidden_dim,
    ).to(device)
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
        total_loss = 0.0
        total_n = 0
        for batch in train_loader:
            n_tokens, c_tokens, allele_index, composition, length, y = [
                tensor.to(device) for tensor in batch
            ]
            optimizer.zero_grad(set_to_none=True)
            logits = model(
                n_tokens, c_tokens, allele_index, composition, length
            )
            loss = criterion(logits, y)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=5.0)
            optimizer.step()
            total_loss += float(loss.item()) * len(y)
            total_n += len(y)

        validation_probabilities = predict_probabilities(
            model, validation_loader, device
        )
        if len(np.unique(validation_y)) == 2:
            validation_ap = float(
                average_precision_score(validation_y, validation_probabilities)
            )
        else:
            validation_ap = float("nan")

        mean_train_loss = total_loss / max(total_n, 1)
        history.append(
            {
                "epoch": float(epoch),
                "training_loss": mean_train_loss,
                "validation_average_precision": validation_ap,
            }
        )

        improved = np.isfinite(validation_ap) and validation_ap > best_ap + 1e-5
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
    hidden_dim: int,
    n_epochs: int,
    seed: int,
    device: torch.device,
) -> tuple[PeptideAlleleMLP, list[dict[str, float]]]:
    """Refit selected architecture on all training rows for CV-selected epochs."""
    set_seed(seed)
    model = PeptideAlleleMLP(
        n_amino_acids=len(AMINO_ACIDS),
        n_alleles=n_alleles,
        hidden_dim=hidden_dim,
    ).to(device)
    optimizer = torch.optim.AdamW(
        model.parameters(), lr=LEARNING_RATE, weight_decay=WEIGHT_DECAY
    )
    criterion = nn.BCEWithLogitsLoss()
    history: list[dict[str, float]] = []

    for epoch in range(1, n_epochs + 1):
        model.train()
        total_loss = 0.0
        total_n = 0
        for batch in loader:
            n_tokens, c_tokens, allele_index, composition, length, y = [
                tensor.to(device) for tensor in batch
            ]
            optimizer.zero_grad(set_to_none=True)
            logits = model(
                n_tokens, c_tokens, allele_index, composition, length
            )
            loss = criterion(logits, y)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=5.0)
            optimizer.step()
            total_loss += float(loss.item()) * len(y)
            total_n += len(y)
        history.append(
            {
                "epoch": float(epoch),
                "training_loss": total_loss / max(total_n, 1),
                "validation_average_precision": float("nan"),
            }
        )
    return model, history


def safe_auc(y_true: np.ndarray, scores: np.ndarray) -> float:
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(roc_auc_score(y_true, scores))


def safe_average_precision(y_true: np.ndarray, scores: np.ndarray) -> float:
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(average_precision_score(y_true, scores))


def calculate_metrics(y_true, probabilities) -> dict[str, Any]:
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


def choose_inner_split(
    y: np.ndarray, groups: np.ndarray, seed: int
) -> tuple[np.ndarray, np.ndarray]:
    splitter = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
    fallback = None
    for train_indices, validation_indices in splitter.split(
        np.zeros(len(y)), y, groups
    ):
        fallback = (train_indices, validation_indices)
        if (
            len(np.unique(y[train_indices])) == 2
            and len(np.unique(y[validation_indices])) == 2
        ):
            return train_indices, validation_indices
    if fallback is None:
        raise RuntimeError("Could not construct an inner grouped validation split.")
    train_indices, validation_indices = fallback
    if len(np.unique(y[validation_indices])) < 2:
        raise RuntimeError(
            "Inner validation split contains one class; cannot select epochs reliably."
        )
    return train_indices, validation_indices


def main() -> int:
    start_time = time.time()
    print("========== NEURAL HLA-I BINDING MODEL ==========")
    print("Target: experimentally measured peptide-HLA binding only.")
    print("This model does not predict natural presentation or T-cell immunogenicity.")
    print(f"PyTorch: {torch.__version__}; scikit-learn: {sklearn.__version__}")

    set_seed(SEED)
    if torch.cuda.is_available():
        device = torch.device("cuda")
    else:
        device = torch.device("cpu")
        # Avoid excessive CPU thread oversubscription on typical Windows systems.
        torch.set_num_threads(max(1, min(4, os.cpu_count() or 1)))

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

    train_y = np.asarray([row["binary_label"] for row in train_rows], dtype=np.int64)
    holdout_y = np.asarray([row["binary_label"] for row in holdout_rows], dtype=np.int64)
    groups = np.asarray([row["peptide"] for row in train_rows], dtype=object)

    train_alleles = sorted({row["hla_allele"] for row in train_rows})
    allele_to_index = {allele: index + 1 for index, allele in enumerate(train_alleles)}
    X_train = encode_rows(train_rows, allele_to_index)
    X_holdout = encode_rows(holdout_rows, allele_to_index)

    print(
        f"Training: {len(train_rows):,} rows; {len(train_sequences):,} unique peptides; "
        f"{len(train_alleles)} alleles; {int(np.sum(train_y == 1)):,} positive / "
        f"{int(np.sum(train_y == 0)):,} negative"
    )
    print(
        f"Holdout:  {len(holdout_rows):,} rows; {len(holdout_sequences):,} unique peptides; "
        f"{len({row['hla_allele'] for row in holdout_rows})} alleles; "
        f"{int(np.sum(holdout_y == 1)):,} positive / "
        f"{int(np.sum(holdout_y == 0)):,} negative"
    )
    print(f"Shared peptide sequences: {len(overlap)}")
    print(f"Unseen holdout alleles (not in training): "
          f"{sorted({r['hla_allele'] for r in holdout_rows} - set(train_alleles))}")
    print(f"Compute device: {device}")
    print(
        "Architecture: amino-acid embeddings (N/C terminal), HLA allele embedding, "
        "global amino-acid composition and peptide length -> MLP"
    )

    # Outer grouped CV estimates generalisation; a second grouped split inside each
    # outer training fold is used only for early stopping. The final holdout is untouched.
    outer_cv = StratifiedGroupKFold(
        n_splits=N_SPLITS, shuffle=True, random_state=SEED
    )
    outer_splits = list(outer_cv.split(np.zeros(len(train_y)), train_y, groups))
    cv_rows: list[dict[str, Any]] = []
    fold_best_epochs: dict[int, list[int]] = defaultdict(list)

    print("\n========== GROUPED CROSS-VALIDATION ==========")
    print(
        f"Outer CV: {N_SPLITS}-fold StratifiedGroupKFold grouped by peptide; "
        "inner grouped validation for early stopping; selection metric=average precision"
    )
    print(f"Hidden-dimension candidates: {HIDDEN_DIM_GRID}")
    print(
        f"Max epochs={MAX_EPOCHS}; patience={EARLY_STOPPING_PATIENCE}; "
        f"batch size={BATCH_SIZE}; dropout={DROPOUT}"
    )

    for hidden_dim in HIDDEN_DIM_GRID:
        fold_scores: list[float] = []
        for fold_number, (outer_train_idx, outer_valid_idx) in enumerate(
            outer_splits, start=1
        ):
            y_outer_train = train_y[outer_train_idx]
            groups_outer_train = groups[outer_train_idx]
            inner_train_local, inner_valid_local = choose_inner_split(
                y_outer_train,
                groups_outer_train,
                seed=SEED + 100 * fold_number,
            )
            inner_train_idx = outer_train_idx[inner_train_local]
            inner_valid_idx = outer_train_idx[inner_valid_local]

            train_loader = make_loader(
                X_train,
                train_y,
                inner_train_idx,
                shuffle=True,
                seed=SEED + fold_number * 1000 + hidden_dim,
            )
            validation_loader = make_loader(
                X_train,
                train_y,
                inner_valid_idx,
                shuffle=False,
                seed=SEED,
            )
            model, best_epoch, inner_best_ap, _ = fit_with_early_stopping(
                train_loader=train_loader,
                validation_loader=validation_loader,
                validation_y=train_y[inner_valid_idx],
                n_alleles=len(train_alleles),
                hidden_dim=hidden_dim,
                seed=SEED + fold_number * 10000 + hidden_dim,
                device=device,
            )

            outer_valid_loader = make_loader(
                X_train,
                train_y,
                outer_valid_idx,
                shuffle=False,
                seed=SEED,
            )
            outer_probabilities = predict_probabilities(
                model, outer_valid_loader, device
            )
            outer_ap = safe_average_precision(
                train_y[outer_valid_idx], outer_probabilities
            )
            outer_auc = safe_auc(train_y[outer_valid_idx], outer_probabilities)
            fold_scores.append(outer_ap)
            fold_best_epochs[hidden_dim].append(best_epoch)
            cv_rows.append(
                {
                    "hidden_dim": hidden_dim,
                    "dropout": DROPOUT,
                    "fold": fold_number,
                    "outer_validation_rows": len(outer_valid_idx),
                    "outer_validation_unique_peptides": len(
                        {groups[index] for index in outer_valid_idx}
                    ),
                    "outer_validation_average_precision": outer_ap,
                    "outer_validation_roc_auc": outer_auc,
                    "inner_best_epoch": best_epoch,
                    "inner_best_average_precision": inner_best_ap,
                }
            )
            print(
                f"  hidden={hidden_dim:>3} | fold {fold_number}/{N_SPLITS} | "
                f"outer AP={outer_ap:.4f} | outer AUC={outer_auc:.4f} | "
                f"early-stop epoch={best_epoch}"
            )

        mean_ap = float(np.nanmean(fold_scores))
        std_ap = float(np.nanstd(fold_scores, ddof=1))
        print(
            f"  hidden={hidden_dim:>3} | mean grouped-CV AP={mean_ap:.4f} "
            f"(+/- {std_ap:.4f} SD)"
        )

    summary_by_hidden = {}
    for hidden_dim in HIDDEN_DIM_GRID:
        scores = [
            row["outer_validation_average_precision"]
            for row in cv_rows
            if row["hidden_dim"] == hidden_dim
        ]
        summary_by_hidden[hidden_dim] = {
            "mean_average_precision": float(np.nanmean(scores)),
            "sd_average_precision": float(np.nanstd(scores, ddof=1)),
            "median_best_epoch": int(
                max(1, round(float(np.median(fold_best_epochs[hidden_dim]))))
            ),
        }

    best_hidden_dim = max(
        HIDDEN_DIM_GRID,
        key=lambda value: summary_by_hidden[value]["mean_average_precision"],
    )
    selected_epochs = summary_by_hidden[best_hidden_dim]["median_best_epoch"]

    # Refit on all training rows for the median CV-selected epoch count.
    print("\n========== FINAL TRAINING ==========")
    print(f"Selected hidden dimension: {best_hidden_dim}")
    print(f"CV-derived final epoch count: {selected_epochs}")
    all_train_indices = np.arange(len(train_rows), dtype=np.int64)
    full_train_loader = make_loader(
        X_train,
        train_y,
        all_train_indices,
        shuffle=True,
        seed=SEED + 999,
    )
    final_model, final_history = fit_fixed_epochs(
        loader=full_train_loader,
        n_alleles=len(train_alleles),
        hidden_dim=best_hidden_dim,
        n_epochs=selected_epochs,
        seed=SEED + 2026,
        device=device,
    )

    # Final holdout is accessed once, after all model/epoch selection is complete.
    holdout_indices = np.arange(len(holdout_rows), dtype=np.int64)
    holdout_loader = make_loader(
        X_holdout,
        holdout_y,
        holdout_indices,
        shuffle=False,
        seed=SEED,
        batch_size=1024,
    )
    holdout_probabilities = predict_probabilities(final_model, holdout_loader, device)
    holdout_predicted = (holdout_probabilities >= PROBABILITY_THRESHOLD).astype(int)

    prediction_rows: list[dict[str, Any]] = []
    for row, probability, predicted in zip(
        holdout_rows, holdout_probabilities, holdout_predicted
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

    train_by_allele: dict[str, list[dict]] = defaultdict(list)
    holdout_by_allele: dict[str, list[dict]] = defaultdict(list)
    for row in train_rows:
        train_by_allele[row["hla_allele"]].append(row)
    for row in prediction_rows:
        holdout_by_allele[row["hla_allele"]].append(row)

    allele_metrics_rows: list[dict[str, Any]] = []
    allele_support_rows: list[dict[str, Any]] = []
    for allele in sorted(holdout_by_allele):
        training = train_by_allele.get(allele, [])
        testing = holdout_by_allele[allele]
        y = np.asarray([row["binary_label"] for row in testing], dtype=int)
        p = np.asarray([row["predicted_probability"] for row in testing], dtype=float)
        result = calculate_metrics(y, p)
        train_labels = [row["binary_label"] for row in training]
        train_positive = sum(label == 1 for label in train_labels)
        train_negative = sum(label == 0 for label in train_labels)
        holdout_unique = len({row["peptide"] for row in testing})

        allele_support_rows.append(
            {
                "hla_allele": allele,
                "locus": allele.split("-")[1][0],
                "train_rows": len(training),
                "train_unique_peptides": len({row["peptide"] for row in training}),
                "train_positives": train_positive,
                "train_negatives": train_negative,
                "holdout_rows": len(testing),
                "holdout_unique_peptides": holdout_unique,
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
                "holdout_unique_peptides": holdout_unique,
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

    locus_metrics_rows: list[dict[str, Any]] = []
    for locus in ("A", "B", "C"):
        locus_rows = [row for row in prediction_rows if row["hla_allele"].startswith(f"HLA-{locus}*")]
        if not locus_rows:
            continue
        y = [row["binary_label"] for row in locus_rows]
        p = [row["predicted_probability"] for row in locus_rows]
        locus_metrics_rows.append(
            {
                "locus": f"HLA-{locus}",
                "alleles": len({row["hla_allele"] for row in locus_rows}),
                "unique_peptides": len({row["peptide"] for row in locus_rows}),
                **calculate_metrics(y, p),
                "interpretation": "Pooled within locus; descriptive. Per-allele results are primary.",
            }
        )

    overall_metrics = calculate_metrics(holdout_y, holdout_probabilities)
    overall_row = {
        "evaluation": "reference_disjoint_binding_holdout_all_rows",
        **overall_metrics,
        "alleles": len({row["hla_allele"] for row in holdout_rows}),
        "unique_peptides": len(holdout_sequences),
        "threshold": PROBABILITY_THRESHOLD,
        "best_grouped_cv_average_precision": summary_by_hidden[best_hidden_dim]["mean_average_precision"],
        "selected_hidden_dim": best_hidden_dim,
        "selected_epochs": selected_epochs,
        "interpretation": "Pooled across alleles; descriptive, not a replacement for stratified results.",
    }

    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    PREDICTIONS_DIR.mkdir(parents=True, exist_ok=True)

    checkpoint = {
        "model_state_dict": {key: value.detach().cpu() for key, value in final_model.state_dict().items()},
        "model_config": {
            "n_amino_acids": len(AMINO_ACIDS),
            "n_alleles": len(train_alleles),
            "hidden_dim": best_hidden_dim,
            "embedding_dim": EMBEDDING_DIM,
            "dropout": DROPOUT,
            "max_terminal_positions": MAX_TERMINAL_POSITIONS,
            "amino_acids": AMINO_ACIDS,
            "aa_to_index": AA_TO_INDEX,
            "allele_to_index": allele_to_index,
            "probability_threshold": PROBABILITY_THRESHOLD,
        },
    }
    torch.save(checkpoint, MODEL_PATH)

    cv_summary_rows = []
    for hidden_dim in HIDDEN_DIM_GRID:
        fold_rows = [row for row in cv_rows if row["hidden_dim"] == hidden_dim]
        cv_summary_rows.append(
            {
                "hidden_dim": hidden_dim,
                "dropout": DROPOUT,
                "folds": len(fold_rows),
                "mean_outer_cv_average_precision": summary_by_hidden[hidden_dim]["mean_average_precision"],
                "sd_outer_cv_average_precision": summary_by_hidden[hidden_dim]["sd_average_precision"],
                "mean_outer_cv_roc_auc": float(np.nanmean([row["outer_validation_roc_auc"] for row in fold_rows])),
                "median_early_stopping_epoch": summary_by_hidden[hidden_dim]["median_best_epoch"],
                "selected": hidden_dim == best_hidden_dim,
            }
        )
    write_csv(RESULTS_DIR / "neural_binding_cv_results.csv", cv_rows)
    write_csv(RESULTS_DIR / "neural_binding_cv_summary.csv", cv_summary_rows)
    write_csv(RESULTS_DIR / "neural_binding_per_allele.csv", allele_metrics_rows)
    write_csv(RESULTS_DIR / "neural_binding_per_locus.csv", locus_metrics_rows)
    write_csv(RESULTS_DIR / "neural_binding_overall.csv", [overall_row])
    write_csv(RESULTS_DIR / "neural_binding_allele_support.csv", allele_support_rows)
    write_csv(RESULTS_DIR / "neural_binding_training_history.csv", final_history)
    write_csv(
        RESULTS_DIR / "neural_binding_architecture.csv",
        [
            {"component": "amino_acid_embedding", "configuration": f"{len(AMINO_ACIDS) + 1} x {EMBEDDING_DIM}"},
            {"component": "allele_embedding", "configuration": f"{len(train_alleles) + 1} x {EMBEDDING_DIM}; index 0 is unknown allele"},
            {"component": "sequence_features", "configuration": f"N/C terminal {MAX_TERMINAL_POSITIONS} positions each; full-sequence AA composition; log-normalised length"},
            {"component": "hidden_layers", "configuration": f"{best_hidden_dim}, {best_hidden_dim // 2}; GELU; dropout={DROPOUT}"},
            {"component": "output", "configuration": "single binding logit; sigmoid probability; threshold=0.5"},
        ],
    )
    write_csv(PREDICTIONS_DIR / "neural_binding_holdout_predictions.csv", prediction_rows)

    common_rows = [row for row in prediction_rows if row["peptide_length"] >= 8]
    write_csv(
        PREDICTIONS_DIR / "neural_binding_holdout_predictions_netmhcpan_common.csv",
        common_rows,
    )

    manifest = {
        "project": "SparQ-HLA-Prediction",
        "model_name": "classical HLA class I binding neural-network baseline (embedding MLP)",
        "prediction_target": "Binary outcomes from experimentally measured peptide-HLA binding assays",
        "not_prediction_targets": [
            "natural peptide presentation / HLA-eluted ligand detection",
            "T-cell immunogenicity",
            "clinical immunotherapy response",
        ],
        "architecture": "Amino-acid embedding for N/C terminal residue tokens + HLA allele embedding + global amino-acid composition + log-normalised length -> two-hidden-layer MLP",
        "training_file": str(TRAIN_PATH.relative_to(ROOT)),
        "training_sha256": sha256_file(TRAIN_PATH),
        "training_rows": len(train_rows),
        "training_unique_peptides": len(train_sequences),
        "training_alleles": len(train_alleles),
        "training_positive": int(np.sum(train_y == 1)),
        "training_negative": int(np.sum(train_y == 0)),
        "holdout_file": str(HOLDOUT_PATH.relative_to(ROOT)),
        "holdout_sha256": sha256_file(HOLDOUT_PATH),
        "holdout_rows": len(holdout_rows),
        "holdout_unique_peptides": len(holdout_sequences),
        "holdout_alleles": len({row["hla_allele"] for row in holdout_rows}),
        "holdout_positive": int(np.sum(holdout_y == 1)),
        "holdout_negative": int(np.sum(holdout_y == 0)),
        "shared_train_holdout_peptide_sequences": len(overlap),
        "unseen_holdout_alleles": sorted({row["hla_allele"] for row in holdout_rows} - set(train_alleles)),
        "cross_validation": {
            "outer_method": "5-fold StratifiedGroupKFold",
            "grouping": "peptide sequence",
            "inner_method": "5-fold StratifiedGroupKFold; first valid grouped split for early stopping",
            "selection_metric": "mean outer-fold average precision",
            "hidden_dim_candidates": HIDDEN_DIM_GRID,
            "dropout": DROPOUT,
            "best_hidden_dim": best_hidden_dim,
            "fold_mean_average_precision_by_hidden_dim": {
                str(key): value["mean_average_precision"] for key, value in summary_by_hidden.items()
            },
            "fold_sd_average_precision_by_hidden_dim": {
                str(key): value["sd_average_precision"] for key, value in summary_by_hidden.items()
            },
            "selected_final_epoch_count": selected_epochs,
            "final_epoch_rule": "median of fold-specific inner-validation early-stopping epochs for selected hidden dimension",
        },
        "hyperparameters": {
            "embedding_dim": EMBEDDING_DIM,
            "hidden_dim": best_hidden_dim,
            "dropout": DROPOUT,
            "learning_rate": LEARNING_RATE,
            "weight_decay": WEIGHT_DECAY,
            "batch_size": BATCH_SIZE,
            "max_epochs_cv": MAX_EPOCHS,
            "early_stopping_patience": EARLY_STOPPING_PATIENCE,
            "loss": "BCEWithLogitsLoss",
            "optimizer": "AdamW",
            "probability_threshold": PROBABILITY_THRESHOLD,
        },
        "device": str(device),
        "software_versions": {
            "python": platform.python_version(),
            "pytorch": torch.__version__,
            "scikit_learn": sklearn.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "model_file": str(MODEL_PATH.relative_to(ROOT)),
        "full_holdout_predictions": "results/predictions/neural_binding_holdout_predictions.csv",
        "netmhcpan_common_predictions": "results/predictions/neural_binding_holdout_predictions_netmhcpan_common.csv",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "runtime_seconds": round(time.time() - start_time, 2),
        "scientific_note": "This model predicts measured HLA binding outcomes only. It does not predict natural presentation, T-cell immunogenicity or clinical response. Peptide sequence groups, not individual rows, are held together in CV; holdout is evaluated only after all selection is complete.",
    }
    (RESULTS_DIR / "neural_binding_model_manifest.json").write_text(
        json.dumps(json_safe(manifest), indent=2, allow_nan=False), encoding="utf-8"
    )

    print("\n========== MODEL SELECTION ==========")
    for row in cv_summary_rows:
        print(
            f"hidden={row['hidden_dim']}: mean grouped-CV AP="
            f"{row['mean_outer_cv_average_precision']:.4f} "
            f"(SD {row['sd_outer_cv_average_precision']:.4f})"
        )
    print(f"Selected hidden dimension: {best_hidden_dim}")
    print(f"Selected final epochs: {selected_epochs}")

    print("\n========== FINAL HOLDOUT RESULTS ==========")
    print(f"Rows evaluated: {overall_metrics['n']:,}")
    print(f"ROC-AUC: {overall_metrics['roc_auc']:.4f}")
    print(f"Average precision: {overall_metrics['average_precision']:.4f}")
    print(f"Balanced accuracy at 0.5: {overall_metrics['balanced_accuracy_at_0_5']:.4f}")
    print(f"Alleles evaluated: {len(allele_metrics_rows)}")
    print(f"Alleles with estimable AUC: {sum(np.isfinite(r['roc_auc']) for r in allele_metrics_rows)}")
    print(f"NetMHCpan-common rows (peptide length >=8): {len(common_rows):,}")
    print(f"Unseen holdout alleles: {len(set(r['hla_allele'] for r in holdout_rows) - set(train_alleles))}")

    print("\nOUTPUTS")
    output_paths = [
        MODEL_PATH,
        RESULTS_DIR / "neural_binding_cv_results.csv",
        RESULTS_DIR / "neural_binding_cv_summary.csv",
        RESULTS_DIR / "neural_binding_per_allele.csv",
        RESULTS_DIR / "neural_binding_per_locus.csv",
        RESULTS_DIR / "neural_binding_overall.csv",
        RESULTS_DIR / "neural_binding_allele_support.csv",
        RESULTS_DIR / "neural_binding_training_history.csv",
        RESULTS_DIR / "neural_binding_architecture.csv",
        RESULTS_DIR / "neural_binding_model_manifest.json",
        PREDICTIONS_DIR / "neural_binding_holdout_predictions.csv",
        PREDICTIONS_DIR / "neural_binding_holdout_predictions_netmhcpan_common.csv",
    ]
    for output_path in output_paths:
        print(f"  {output_path.relative_to(ROOT)}")

    print("\nPASS: Neural model selected using grouped CV; final holdout evaluated after selection.")
    print("Use allele-level results and sample support counts as primary evidence.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        sys.exit(1)
