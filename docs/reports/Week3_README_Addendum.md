## Week 3 — in-house classical binding models

**Reporting date:** 3 December 2026  
**Current phase:** Week 3 — in-house classical model development

## HLA-I binding classical models

Three in-house binding classifiers have been trained on the 25,942-row IEDB training split and evaluated on the same 3,299-row NetMHCpan-reference-disjoint holdout. The train and holdout peptide sequences have zero overlap.

| Model | Holdout ROC-AUC | Holdout average precision | Grouped-CV average precision |
|---|---:|---:|---:|
| Logistic regression (L2) | **0.8720** | **0.8897** | **0.8511** |
| Feed-forward MLP | 0.8439 | 0.8725 | 0.7747 ± 0.0070 |
| 1D-CNN | 0.8186 | 0.8315 | 0.7090 ± 0.0135 |

Logistic regression is the strongest current in-house classical baseline. The MLP and CNN remain documented neural experiments; neither improved on LR in this evaluation.

### Exact matched NetMHCpan 4.1b BA comparison

Each in-house model has now passed exact one-to-one validation against the NetMHCpan BA target-pair table: 3,285/3,285 pairs, zero label mismatches and zero locus mismatches per model. Common evaluation composition: 78 alleles, 2,184 unique peptides, 1,837 positive and 1,448 negative labels.

| Model | ROC-AUC | Average precision | Balanced accuracy |
|---|---:|---:|---:|
| NetMHCpan 4.1b BA | 0.8456 | 0.8727 | 0.7590 |
| **Logistic regression** | **0.8729** | **0.8902** | **0.7965** |
| MLP | 0.8456 | 0.8736 | 0.7721 |
| 1D-CNN | 0.8193 | 0.8326 | 0.7422 |

Logistic regression has the highest pooled ROC-AUC and AP. MLP is close to NetMHCpan on pooled ranking metrics; CNN is lower on both. These are point estimates on this benchmark, not proof of statistical significance or universal superiority. Threshold-based metrics are descriptive because model operating thresholds differ.

| Locus | n | NetMHCpan AUC/AP | LR AUC/AP | MLP AUC/AP | CNN AUC/AP |
|---|---:|---:|---:|---:|---:|
| HLA-A | 2,233 | 0.8564 / 0.8873 | **0.8768 / 0.8985** | 0.8686 / 0.8964 | 0.8276 / 0.8472 |
| HLA-B | 745 | 0.8402 / 0.8492 | **0.8602 / 0.8693** | 0.7831 / 0.7928 | 0.7906 / 0.7832 |
| HLA-C | 307 | 0.8097 / 0.8456 | **0.8876 / 0.8997** | 0.8444 / 0.8675 | 0.8179 / 0.8385 |

Per-allele results must always be presented with positive/negative support counts; 58/78 holdout alleles have fewer than 20 observations.

### Key outputs

- `models/binding/classical_binding_logistic_regression.joblib`
- `models/binding/classical_binding_mlp.pt`
- `models/binding/classical_binding_cnn.pt`
- `results/tables/classical_binding_*`
- `results/tables/neural_binding_*`
- `results/tables/neural_binding_cnn_*`
- `results/tables/classical_vs_netmhcpan_ba_*`
- `results/tables/neural_vs_netmhcpan_ba_*`
- `results/predictions/lr_mlp_cnn_vs_netmhcpan_ba_matched_predictions.csv`
- `docs/reports/Week3_Classical_Binding_Models_Report.docx`

See `docs/reports/Week3_Classical_Binding_Models_Report.docx` for the full results, evaluation caveats and output inventory. See `docs/methodology/NetMHCpan_4.1_Architecture_Notes.md` for the published reference architecture.

## Scientific boundary

The binding arm predicts outcomes from experimentally measured peptide–HLA binding assays only. Eluted-ligand identification, natural antigen presentation, T-cell immunogenicity and clinical immunotherapy response are distinct outcomes and are not targets of these binding models.

## Week 3 project-level close-out

Wasiu's binding-arm model runs and all three exact NetMHCpan common-subset validations are complete. Documentation is prepared for repository publication. GitHub publication and confirmation of the independent antigen-processing workstream's Week 3 classical model/reference/label deliverable remain before project-wide sign-off.
