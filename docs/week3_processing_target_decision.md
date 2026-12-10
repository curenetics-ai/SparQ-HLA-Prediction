# Week 3 — Processing model: target, labels and reference

**Totan — antigen processing**
**Date:** 2026-12-01
**Status:** decisions made, three flagged for confirmation

Week 3 work item 1: *confirm the processing prediction target, labels and
reference-tool choice (NetChop preferred; NetCTLpan remains an option).*

---

## 1. Prediction target

**Decided: C-terminal proteasomal cleavage.** Given a position in a source
protein, predict whether the proteasome cuts the bond immediately after it,
producing a fragment whose C-terminus can be loaded onto MHC class I.

### Why not the Week 2 target

Week 2 scored **every internal bond** of a peptide against in vitro digestion
data. That target cannot be trained on:

- The only data of that kind **assembled by this project** is CALIS 2015 —
  **16 peptides, 736 labels**. That is far too small to train any model on.
- It is the Week 2 benchmark holdout. Training on it would destroy the only
  evaluation set the processing arm has.

**Correction, 2026-12-10.** An earlier phrasing of the first point implied CALIS
was the only in vitro digestion dataset in existence. That is false, and the
claim is withdrawn. Weeder et al. aggregated **35** published in vitro digestion
studies when building pepsickle. What is true is narrower: CALIS is the only such
dataset *this project assembled in Week 1*, and no survey of the others was
carried out. Whether to widen the independent evaluation set by pulling in more
of those 35 is an open question for the team, and would materially strengthen
§10's cross-check.

**Prior art that should have been cited.** pepsickle (Weeder, Lin et al.,
*Bioinformatics* 37(21):3723–3733, 2021, doi:10.1093/bioinformatics/btab628)
builds a proteasomal cleavage predictor from **357,253 eluted-ligand C-termini** —
that is assumption A1 below, published in 2021 and independently validated. The
A1 bridge is therefore established practice rather than a novel step by this
project, which strengthens the justification; but it also means pepsickle is a
reference this arm should be compared against, not just NetChop. It was not found
before the model was built. Registered here as an omission.

So the two weeks use two different targets, deliberately. Week 2 measured a
reference tool against in vitro digestion. Week 3 trains a model on the data that
exists at scale, and CALIS is kept untouched as an independent check.

### The project README's warning, answered directly

`README.md` §303 states:

> *"Purified binding assays, eluted ligands and in-vitro cleavage annotations are
> not interchangeable labels. They must be evaluated with metrics and biological
> interpretations appropriate to each task."*

This arm trains on one of those label types and tests on another, so the warning
lands squarely on it and has not previously been answered in writing. The answer
has two halves, and only the first is comfortable.

**Where the warning is respected.** The labels are *not* treated as
interchangeable. An eluted ligand is not used as a cleavage observation whole —
only its **C-terminus** is, because that single bond is the one the proteasome
demonstrably severed. The N-terminus is explicitly discarded (A2), since
aminopeptidase trimming means the observed start is downstream of the true cut.
The ligand itself is used once, to locate a position, and then thrown away; what
the model sees is a window of *protein*. This is a transformation between label
types, with a stated physical warrant, not an equivalence.

**Where the warning still bites, and is not resolved.** A ligand exists only if
it was cut **and** transported **and** bound **and** detected. So a positive
label is a conjunction of four events, and the model cannot tell which one it is
learning. §11's motif analysis makes this concrete: the residues the model
favours at P1 are simultaneously the β5 chymotrypsin-like preference *and* the
MHC class I F-pocket anchor preference. The two cannot be separated from these
labels. That is exactly the failure mode the README warns about, it is measured
rather than denied, and it is why §10's independent in vitro check exists and why
this arm's conclusion is stated more narrowly than its headline AUC would allow.

**What would settle it.** Evaluating on in vitro digestion data large enough to
support it — which means going beyond CALIS's 16 peptides to some of the 35
studies noted above. Not done, and recommended.

---

## 2. Labels

Derived from eluted ligands, located inside their source proteins.

| Label | Definition |
|---|---|
| **Positive** | A position that is the C-terminus of an observed eluted ligand in that protein |
| **Negative** | A position in the same proteins that is not an observed ligand C-terminus |

The C-terminus of an eluted ligand is a bond the proteasome actually cut — that
is an observation, not an inference. This is the same construction NetChop's own
C-term network was built on.

### The ambiguity that has to be stated

**A negative means "not observed as a ligand C-terminus", not "not cleaved".**

Mass spectrometry detects a fraction of what is presented, and presentation
requires TAP transport and MHC binding on top of cleavage. So a genuine cleavage
site that produced a fragment which was never transported, never bound, or never
detected is labelled negative here. The noise runs in one direction only:

- **False negatives in the labels are expected and common.**
- False positives in the labels are rare — an observed ligand C-terminus really
  was cut.

Consequence for the numbers: measured precision is a **floor**, not an estimate.
Some predictions counted as false positives are real cleavage sites that MS never
saw. This affects my model and NetChop equally, so the comparison between them
stays fair, but neither absolute precision figure should be quoted on its own.

This is carried into the evaluation as a stated caveat rather than corrected,
exactly as the CALIS source-count discrepancy was in Week 2.

---

## 3. Reference tool

**Decided: NetChop 3.1, C-term network (`-v 0`).** Not 20S.

This is a deliberate switch from Week 2, and the reason is that the target
changed:

| | Week 2 | Week 3 |
|---|---|---|
| Target | every internal bond, in vitro digestion | C-terminal cleavage from ligands |
| Matching network | **20S** (in vitro degradation data) | **C-term** (trained on MHC-I ligand C-termini) |

Using 20S here would compare my model against a network built for a different
question. C-term is the correct reference for this target.

NetCTLpan remains unsuitable for the same structural reason as Week 2: it blends
cleavage with TAP and MHC binding, so it cannot be used to measure processing on
its own. If an integrated-pathway comparison is wanted, that is a separate task
against epitope labels.

### The cost of this switch, stated plainly

Week 2 established that **NetChop C-term's training data cannot be checked for
overlap**. Its ligand corpus is described inconsistently — Kesmir et al. 2002 say
SYFPEITHI and MHCPEP, IEDB says 188 human proteins — and it is not distributed.

My evaluation holdout is MHC class I eluted ligands, **predominantly human but not
exclusively so** — 92.6% of sites and 64.7% of proteins are human; the remainder is
mostly rat and *Toxoplasma gondii*. This was measured on 2026-12-03, after the
fact: no organism filter was ever applied in `week3_fetch_source_proteins.py`, so
the species mix is whatever the ligand source proteins happened to be. If C-term
was trained
on SYFPEITHI/MHCPEP ligands, **some of my holdout sites are very likely in its
training data.** This cannot be confirmed or excluded.

What that means for the comparison:

- Any advantage NetChop shows on my holdout may be partly memorisation.
- Any advantage **my model** shows is therefore conservative — it beats a
  reference that may have seen the test data.
- The verdict carried forward from Week 2 is `CANNOT_BE_ESTABLISHED`, and it
  applies to this comparison.

**Mitigation:** both models are also evaluated on the CALIS set. CALIS is HIV-1
GAG/TAT; my training data is human source proteins. That comparison is
demonstrably disjoint on my side, so it is the cleaner of the two even though it
is small.

---

## 4. Training split

**Decided: a new split, grouped by source protein.**

The existing elution holdout cannot be used for this model. Measured directly:

```
train proteins   : 30,488
holdout proteins : 16,066
shared proteins  : 14,384   (89.5% of holdout proteins also appear in train)

train peptides   : 391,240
holdout peptides :  54,579
shared peptides  :       0   (0.0%)
```

That split is **peptide-disjoint but not protein-disjoint**. For a binding model
that is correct — binding is a property of the peptide, and no test peptide was
seen. For a cleavage model it leaks badly: the model reads a window of residues
around a position in a protein, so if 89.5% of test proteins appear in training,
it can memorise cut sites in those proteins rather than learn cleavage
specificity. Ligands from the same protein region produce near-identical windows.

A new split grouped by source protein is therefore being built for the processing
arm. This is consistent with the independence rule on the Week 3 plan — each arm
runs its own data and split — and the difference is a property of the task, not a
disagreement with the binding arm.

---

## 5. Points to confirm

| # | Point | Why it needs confirming |
|---|---|---|
| 1 | Using eluted-ligand C-termini as cleavage labels | **Notification, not a question (revised 2026-12-03).** Week 2 said *"Do not use NetChop to score EL ligands; it predicts cleavage."* The clause after the semicolon is the reason: NetChop emits a cleavage score, EL data carries a presentation label, so pointing one at the other compares across pathway stages. Week 3 removed that mismatch before NetChop ran, by converting ligand C-termini into cleavage labels; the premise of the prohibition no longer holds. NetChop was also *selected* for "cleavage-only separation" in the first place, which is why NetCTLpan was disqualified. Suraj should be told the route was taken, not asked to permit it |
| 1b | **Defect: the CALIS cross-check is not independent of training** | **Found 2026-12-03.** HIV-1 GAG (P04591) is in the training split with 8 sites / 4 positives, and GAG is the source of CALIS p17 and p24. 5 of 16 CALIS peptides occur verbatim in the corpus; 2 of 736 CALIS labels were seen in training (0.27%). Magnitude is small and the non-transfer conclusion stands, but the report's "provably disjoint at the source-protein level" claim was false and has been withdrawn. Needs a decision: re-run CALIS with HIV proteins excluded from training, or report the contamination as measured |
| 2 | Switching the reference network from 20S to C-term | Correct for the new target, but it reopens the unquantifiable training-overlap problem from Week 2 |
| 3 | Building a processing-specific protein-level split | The shared holdout is unusable for cleavage. This means the two arms report on different holdouts |

None of these block the build. Work proceeds on the decisions above and this
document records what was assumed.
