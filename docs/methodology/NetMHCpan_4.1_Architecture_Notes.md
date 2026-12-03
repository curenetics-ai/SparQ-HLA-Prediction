# NetMHCpan 4.1 — Architecture and Training Notes

**Purpose:** document the architecture of the external HLA class I binding reference used in the SparQ-HLA-Prediction benchmark.  
**Important:** these are descriptions from the published method and DTU documentation. The eight server-result PDFs used in our benchmark do not contain the deployed model weights or executable model package.

## At a glance

NetMHCpan 4.1 is not a CNN or Transformer. It is based on **NNAlign_MA** and shallow feed-forward artificial neural networks. The model's strength comes from pan-specific encoding of peptide and MHC sequence information, an ensemble of networks, and training on a very large mixture of binding-affinity and eluted-ligand data, including multi-allelic EL samples that are deconvoluted by pseudo-labelling.

## Input representation

### Peptide

- Variable-length class I peptides are represented through a 9-residue binding core.
- Insertions and deletions are considered to align the peptide to the 9-mer core.
- The peptide sequence is represented using BLOSUM-style amino-acid encoding.
- Additional input features describe peptide length, insertion/deletion length and terminal flanking-region lengths when the core extends outside the peptide termini.

### MHC molecule

- Instead of encoding the complete HLA protein, the method uses a fixed-length **34-residue MHC pseudo-sequence**.
- The selected polymorphic residues represent positions associated with the peptide-binding region.
- This supports pan-specific transfer across MHC molecules with known sequences.

## Neural-network architecture

Technical descriptions characterize NetMHCpan 4.1 as an ensemble of shallow feed-forward MLPs, each with a single hidden layer. Hidden sizes are commonly reported around **55/56 and 66 units**. However, secondary and reproduction sources differ on the ensemble count (some report 50 networks; another reports 100). The 2020 paper's main text points readers to its Supplementary Material for the precise hyperparameters. Because our server-result PDFs contain neither the executable nor its model weights, this report does **not** assert an exact deployed ensemble count.

The predecessor NNAlign architecture used a shared input-to-hidden representation with task-specific outputs for BA and EL. NetMHCpan 4.1 continues to provide BA and EL predictions while updating the training framework to NNAlign_MA. This is a description of the published model family, not confirmation of every implementation detail in the hosted server binary.

## NNAlign_MA: why version 4.1 matters

The 2020 paper describes two key changes relative to the prior framework:

1. Expanded training data, including mass-spectrometry EL observations from both single-allelic (SA) and multi-allelic (MA) sources.
2. NNAlign_MA handles ambiguous multi-allelic EL records by iteratively assigning (pseudo-labelling) each positive peptide to its most likely restricting MHC specificity during training, thereby deconvoluting mixed motifs.

The paper reports **13,245,212 training data points across 250 MHC class I molecules** for NetMHCpan 4.1. That scale is materially different from our 25,942 binary-label in-house training records.

## What our benchmark actually used

Our reference benchmark submitted peptide sequences in PEPTIDE format and evaluated **BA outputs**. The continuous score used for ranking was negative `%Rank_BA` (lower BA rank indicates stronger predicted binding, so its negative is used to orient higher scores toward stronger binding). The PDF `BindLevel` field was not used for BA classification because it tracked EL rank categories in our parsed results. BA rank cut-offs were derived from `%Rank_BA` when binary categories were needed.

This means our comparison is specifically against the **NetMHCpan 4.1 BA output**, not the EL likelihood output and not a generic natural-presentation label.

## Why this matters for SparQ

- NetMHCpan's neural networks are relatively shallow; their sophistication is not simply depth or parameter count.
- The pseudo-sequence representation explicitly encodes HLA binding-groove polymorphisms, whereas our in-house LR/MLP/CNN experiments currently use categorical allele identity or an allele embedding.
- NNAlign_MA leverages BA and EL data jointly and performs pseudo-labelling of multi-allelic EL data. Our in-house binding models are trained on the agreed measured-binding labels only.
- NetMHCpan is an ensemble; our current MLP and CNN are single-model architectures. This is an important difference when interpreting capacity and performance.
- The reference-disjoint sequence filter reduces direct peptide-sequence overlap with the archived NetMHCpan training files, but does not make the two training regimes identical or eliminate all possible distributional differences.

## References

1. Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M. 2020. *NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data.* Nucleic Acids Research 48(W1):W449–W454. https://doi.org/10.1093/nar/gkaa379
2. Jurtz V, Paul S, Andreatta M, Marcatili P, Peters B, Nielsen M. 2017. *NetMHCpan 4.0: Improved peptide-MHC class I interaction predictions integrating eluted ligand and peptide binding affinity data.* The Journal of Immunology. https://doi.org/10.4049/jimmunol.1700893
3. DTU Health Tech. NetMHCpan 4.1 official service page and version history. https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/
4. DTU Health Tech. NetMHCpan 4.1 supplementary training data and MHC pseudo-sequence file. https://services.healthtech.dtu.dk/suppl/immunology/NAR_NetMHCpan_NetMHCIIpan/
5. BenchMHC model documentation, NetMHCpan 4.1 reproduction notes (reports a 50-network ensemble and flags some implementation details as uncertain). https://instadeepai.github.io/BenchMHC-public/models/netmhcpan41_v_0_0_0.html
6. Independent comparative description reporting a 100-network ensemble: https://pmc.ncbi.nlm.nih.gov/articles/PMC10569228/
7. Independent methods description reporting a 50-network ensemble: https://pmc.ncbi.nlm.nih.gov/articles/PMC9677119/
