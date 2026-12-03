# SparQ-HLA-Prediction — Changelog

## Week 1 — Data acquisition and preparation

- Acquired and validated IEDB HLA class I binding observations.
- Prepared allele-stratified binding labels and measured-binder summaries.
- Acquired and validated 1,486,479 HLA class I elution observations across HLA-A, HLA-B and HLA-C, using 151 download chunks.
- Prepared CALIS 2015 cleavage data, including source provenance and annotation reconciliation.
- Constructed peptide-sequence-grouped training and holdout datasets.
- Audited holdout sequences against archived NetMHCpan training data and generated reference-disjoint evaluation sets.

## Week 2 — NetMHCpan 4.1b BA reference benchmark

- Prepared eight NetMHCpan 4.1b BA server submissions.
- Parsed and validated returned PDF predictions.
- Evaluated 3,285 eligible peptide–allele target pairs across 78 alleles.
- Preserved allele mapping, eligibility, extraction QC and failed-prediction records.
- Generated pooled, locus-level and allele-level benchmark results.
- Documented the distinction between BA and EL outputs.

## Week 3 — Classical HLA-I binding models

- Trained an L2-regularised logistic regression model using 25,942 training observations.
- Trained a feed-forward MLP and a 1D-CNN using the same training and reference-disjoint holdout partitions.
- Used five-fold peptide-grouped cross-validation for model selection.
- Evaluated all three models on the 3,299-row holdout.
- Completed exact one-to-one comparison against NetMHCpan 4.1b BA on 3,285 common peptide–allele pairs.
- Verified zero pair, label or locus mismatches for LR, MLP and CNN.
- Preserved model artefacts, prediction files, training histories, manifests, allele-level support and locus-level results.

### Week 3 matched benchmark results

| Model | ROC-AUC | Average precision |
|---|---:|---:|
| NetMHCpan 4.1b BA | 0.8456 | 0.8727 |
| Logistic regression | 0.8729 | 0.8902 |
| MLP | 0.8456 | 0.8736 |
| 1D-CNN | 0.8193 | 0.8326 |

Logistic regression is the strongest in-house model on the current matched benchmark. These are point estimates; statistical uncertainty and broader generalisation remain subjects for further evaluation.

### Scientific boundary

The binding models target experimentally measured peptide–HLA binding. Eluted-ligand identification, natural antigen presentation, T-cell immunogenicity and clinical immunotherapy response are separate outcomes and must not be treated as equivalent labels.

### Project status

The Week 3 binding-arm model training and NetMHCpan comparisons are complete. Project-wide Week 3 sign-off remains dependent on publication of the repository updates and confirmation of the independent antigen-processing workstream.