# Binding QNN feature preparation: run guide

## Purpose

`prepare\_binding\_qnn\_features.py` is the explicit, runnable data-loading and numerical-encoding entry point for the HLA class I binding workstream. It reuses the Week 3 data loader and biological feature generator rather than implementing a second, potentially inconsistent version.

It prepares arrays for downstream quantum and classical experiments. It does **not** train a classifier or quantum circuit.

## Existing repository code being reused

* `scripts/train\_classical\_binding.py::load\_dataset()` loads and validates the processed training/holdout CSVs, including allele, peptide and binary-label checks.
* `scripts/train\_classical\_binding.py::make\_features()` builds the allele, peptide-length, amino-acid-composition, terminal-position and allele-interaction feature dictionary.
* `DictVectorizer` turns the dictionaries into a sparse numerical matrix.

The Week 3 training script already contains loading and encoding, but these steps are embedded in the model-training workflow. This separate script exposes the feature-preparation step as a standalone deliverable for the quantum team.

## Encoding procedure

1. Load `data/processed/binding/iedb\_2chain\_train.csv` and `data/processed/binding/iedb\_2chain\_holdout\_netmhcpan\_disjoint.csv`.
2. Reuse the exact Week 3 `make\_features()` function.
3. Fit `DictVectorizer` on training feature dictionaries only.
4. Fit `SelectKBest(chi2, k=320)` on the training feature matrix and training labels only. The value 320 is the selected candidate from the prior grouped-CV screen; it is not asserted to be globally optimal.
5. Fit `MaxAbsScaler` on selected training features only and transform the holdout with the frozen transformations.
6. Apply a fixed `\[0, 1]` clipping step to create the shared model input. The raw MaxAbs-scaled values are also preserved so any holdout clipping is auditable.
7. Export float32 feature matrices, int8 labels, row identifiers and feature names as compressed NumPy NPZ files.
8. Include a provisional angle array `theta = pi \* X`. The quantum team can replace this adapter if the agreed circuit uses another encoding.

The output matrix contains 320 selected columns in \[0, 1]. With a 40-qubit planning floor, a possible data-reupload layout is eight blocks of 40 values. This layout remains provisional until the quantum circuit is specified.

## Run

From the repository root, with the project's virtual environment active:

```powershell
python .\\scripts\\prepare\_binding\_qnn\_features.py
```

Optional feature-count override (for additional representation tests):

```powershell
python .\\scripts\\prepare\_binding\_qnn\_features.py --k 160
```

The default and planned handoff is `--k 320`.

## Outputs

* `data/processed/binding/qnn\_features/binding\_qnn\_320\_train.npz`
* `data/processed/binding/qnn\_features/binding\_qnn\_320\_holdout.npz`
* `data/processed/binding/qnn\_features/binding\_qnn\_320\_holdout\_netmhcpan\_common.npz`
* `models/binding/binding\_qnn\_320\_preprocessor.joblib`
* `results/tables/binding\_qnn\_320\_feature\_names.csv`
* `results/tables/binding\_qnn\_320\_feature\_manifest.json`

Each NPZ contains:

* `X`: shared numerical model input clipped to `\[0, 1]` (float32)
* `X\_maxabs`: raw MaxAbs-scaled values before fixed-range clipping (float32)
* `theta`: provisional `pi \* X` angle adapter (float32)
* `y`: binary experimental binding labels (int8; 0 = non-binder, 1 = binder)
* `peptide`, `hla\_allele`, `locus`, `peptide\_length`: row identity and metadata
* `feature\_names`: ordered feature names corresponding to columns of `X`

## Load the exported data in Python

```python
import numpy as np

train = np.load(
    "data/processed/binding/qnn\_features/binding\_qnn\_320\_train.npz",
    allow\_pickle=False,
)
X\_train = train\["X"]
y\_train = train\["y"]
train\_peptides = train\["peptide"]
train\_alleles = train\["hla\_allele"]
feature\_names = train\["feature\_names"]

holdout = np.load(
    "data/processed/binding/qnn\_features/binding\_qnn\_320\_holdout.npz",
    allow\_pickle=False,
)
X\_holdout = holdout\["X"]
y\_holdout = holdout\["y"]

print(X\_train.shape, y\_train.shape)
print(X\_holdout.shape, y\_holdout.shape)
```

Expected shapes with the default setting:

* `X\_train`: `(25942, 320)`
* `X\_holdout`: `(3299, 320)`
* `X\_holdout\_netmhcpan\_common`: `(3285, 320)`

## Leakage and scientific safeguards

* Feature vocabulary, chi-square feature selection and scaling are fitted on the training split only.
* This export is the final training-fitted transform for final model training and untouched-holdout evaluation. **Do not randomly split the exported `X\_train` and run cross-validation on it:** the 320-feature selector was fit using all training labels. For cross-validation, refit the vectorizer, chi-square selector and scaler inside each CV training fold, as done in the supervised feature-screen experiment.
* The holdout labels are not used for feature selection or scaling.
* The script checks that training and holdout peptide sequences do not overlap.
* The MaxAbs scaler is fitted on training data. A holdout feature value can exceed the training maximum; raw `X\_maxabs` is retained, while shared model input `X` is clipped to `\[0, 1]` before the provisional angle map. Use the same clipped `X` for the classical control and quantum model.
* The 3,285 common subset is the length-eligible portion of the holdout used for direct NetMHCpan BA comparison; it is not the full holdout.
* The targets are experimentally measured peptide–HLA binding labels. Eluted-ligand detection, natural presentation, T-cell immunogenicity and clinical outcomes are different targets.
* Re-run the grouped-CV screen if the feature-generation logic or candidate feature count is changed. Do not use final holdout performance to choose the feature representation.

