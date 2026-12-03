# Preliminary matched-subset comparison: SparQ classical binding model vs NetMHCpan 4.1b BA

## Dataset

The classical model's `classical_binding_holdout_predictions_netmhcpan_common.csv` contains 3,285 unique allele–peptide pairs, 78 alleles, 1,837 positive labels and 1,448 negative labels. Its per-locus row and label counts match the NetMHCpan BA benchmark summary: HLA-A 2,233 (1,301/932), HLA-B 745 (378/367), HLA-C 307 (158/149).

The NetMHCpan benchmark uses `-rank_ba_percent` as its continuous score (higher values mean stronger predicted binding). The classical model uses its predicted probability. ROC-AUC and average precision are the main threshold-free comparison metrics.

## Results

| Scope | n | NetMHCpan ROC-AUC | Classical ROC-AUC | Δ ROC-AUC | NetMHCpan AP | Classical AP | Δ AP |
|---|---:|---:|---:|---:|---:|---:|---:|
| Overall | 3,285 | 0.8456 | 0.8729 | +0.0273 | 0.8727 | 0.8902 | +0.0175 |
| HLA-A | 2,233 | 0.8564 | 0.8768 | +0.0204 | 0.8873 | 0.8985 | +0.0112 |
| HLA-B | 745 | 0.8402 | 0.8602 | +0.0200 | 0.8492 | 0.8693 | +0.0201 |
| HLA-C | 307 | 0.8097 | 0.8876 | +0.0779 | 0.8456 | 0.8997 | +0.0541 |

Positive deltas favour the classical model on these point estimates.

## Interpretation and limitations

1. The count and label distributions, including per-locus strata, agree with the NetMHCpan benchmark. Before this becomes the formal reproducible result, run `compare_classical_vs_netmhcpan_ba.py` from the repository to verify one-to-one equality of every `(hla_allele, peptide)` key and equality of every experimental label.
2. The NetMHCpan metrics above are taken from the repository's Week 2 benchmark report; the classical metrics were recalculated from the uploaded 3,285-row common-subset prediction file. The script re-calculates both methods directly from the two CSVs once run locally.
3. The primary AUC/AP comparison is threshold-free. Threshold-based metrics are not directly equivalent: the classical model uses probability >= 0.5, while the NetMHCpan BA benchmark defines weak-or-strong binding as `%Rank_BA <= 2.0`.
4. HLA-C's apparent gain is the largest, but its subset has only 307 observations. Allele-level results also require caution because many alleles have small sample sizes.
5. The split is peptide-sequence-disjoint, not allele-disjoint. It assesses generalisation to unseen peptides for largely known alleles, not broad prediction for unseen HLA alleles.
6. The biological target is experimentally measured peptide–HLA binding, not natural peptide presentation, T-cell immunogenicity, or immunotherapy response.

## Bottom line

The classical model has higher pooled ROC-AUC and average precision than NetMHCpan 4.1b BA on the reported 3,285-row evaluation subset. Treat this as a promising preliminary point-estimate advantage until the local script confirms exact pair-level matching and further uncertainty analysis (for example, paired bootstrap confidence intervals) is completed.
