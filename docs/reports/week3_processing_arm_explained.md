# Week 3 — Antigen Processing Arm

## A detailed account of what was built, what it shows, and what it does not

**Workstream:** antigen processing — Totan
**Period:** 1–4 December 2026
**Pathway stage:** 1 of 3 — proteasomal cleavage
**Companion to:** `Week3_Processing_Arm_Slides.pdf`

---

## How this document relates to the others

Four documents now exist for this workstream. They are not redundant; they are
addressed to different readers.

| Document | Reader | Organising principle |
|---|---|---|
| `Week3_Processing_Arm_Slides.pdf` | the Friday checkpoint | eight claims, one per slide |
| **This document** | someone who saw the deck and wants the reasoning | the deck's narrative, in depth |
| `Week3_Processing_Model_Report.pdf` | a technical reviewer | formal report: method, results, assumption register |
| `Week3_Deliverables_Explained.pdf` | whoever inherits the files | one section per artefact, D1–D16 |

If you read only one, read this one. If you need to know what a specific file on
disk contains, read the deliverables document instead.

---

## 1. What this arm is actually predicting

MHC class I antigen presentation is a pipeline with three stages that happen in
order inside a cell:

1. **The proteasome cuts a protein into fragments.** ← *this workstream*
2. **TAP transports some fragments into the endoplasmic reticulum.**
3. **An MHC class I molecule binds some of those fragments** and carries them to
   the cell surface, where a T cell can see them. ← *the binding workstream*

The two SparQ arms sit at opposite ends of this pipeline, and the difference
explains almost every methodological divergence between them.

| | Binding arm | Processing arm |
|---|---|---|
| Question | does this peptide bind this allele? | does the proteasome cut at this position? |
| Prediction unit | a peptide–**allele pair** | a **position** in a protein |
| Allele dimension | yes — 93 alleles | none; a cut is a cut |
| Label provenance | direct measurement of binding | **inferred** from presentation |
| Field maturity | crowded — NetMHCpan trains on 13.1M rows | neglected — 736 published labels exist |

The last two rows matter most. The binding arm measures the thing it predicts.
This arm does not, and cannot, because the assay does not exist at scale.

---

## 2. The task as written could not be executed

The Week 3 plan supplied three inputs. Each was individually unusable for
training a cleavage model, and the reasons are different in each case.

### 2.1 The cleavage data — right label, impossible scale

The only directly measured proteasomal cleavage dataset in existence is Calis et
al., *Immunogenetics* 2015, Supplementary Table S1 (doi:10.1007/s00251-014-0815-0):

- 16 synthetic peptides, 17–30 residues, from HIV-1 GAG (p17, p24) and TAT
- each digested *in vitro* with purified proteasome, products read by mass
  spectrometry at four hours
- run twice per peptide — once constitutive, once immunoproteasome
- **368 internal bonds per condition × 2 = 736 labels**

The arithmetic for 368: a peptide of length *L* has *L−1* internal bonds. The 16
peptide lengths sum to 384, so the bonds sum to 384 − 16 = 368.

Two independent reasons disqualify it as training data, and either alone is
fatal:

**Sample size.** 420 model parameters against 736 labels is marginal before you
notice that the labels are not independent — positions within one peptide share a
sequence, one digestion and overlapping input windows. The effective sample size
is nearer 16 than 736. This is why every Week 2 interval uses a cluster bootstrap
over whole peptides; a naive per-position bootstrap produced intervals about one
third as wide, which is the measured size of the illusion.

**It is the holdout.** CALIS is the only independent cleavage evaluation this arm
has. Training on it would not merely overfit; it would destroy the one honest
number available, and the Week 3 non-transfer finding — the most informative
result produced — would have been invisible.

### 2.2 The elution data — right scale, wrong label

1,281,254 rows of eluted-ligand records. Correct order of magnitude, but
elution labels **presentation**, not cleavage. A peptide appears in this dataset
because it was found sitting in an MHC groove, which is the *end* of the pipeline,
not stage 1.

### 2.3 The shared split — correct for the other arm, leaky for this one

The project's shared train/holdout split is **peptide-disjoint**: no peptide
sequence appears on both sides. That is the correct control when the peptide is
the prediction unit, which it is for binding.

It is not the prediction unit here. This model reads a 20-residue window of
*protein*. Two windows from the same protein overlap heavily and are near
duplicates regardless of which peptides they came from. Measured against the
shared split: **14,384 of 16,066 holdout proteins (89.5%) also appear in
training.** For a window model that is not a split at all.

### 2.4 What "the task as written could not be executed" means

It does not mean the plan was wrong. It means the plan's three inputs could not
be combined in the obvious way, and the two available shortcuts both produce
numbers that look clean and mean nothing:

- *Train on CALIS* → a model fitted to 736 correlated labels, evaluated on
  nothing, with no independent check left anywhere in the arm.
- *Use the shared split* → a holdout AUC inflated by 89.5% protein overlap, which
  would have looked **better** than the number actually reported.

Both were available. Both were rejected. That choice is the main reason Work
item 1 is marked DOCUMENTED rather than COMPLETE.

---

## 3. The bridge — assumption A1

One physical fact connects the elution data to the cleavage target:

> **An eluted ligand exists only because the proteasome cut at its C-terminus.**

A peptide cannot be presented unless it was first liberated from its parent
protein, and the cut that liberated its C-terminus is a proteasomal cut. The
N-terminus is *not* usable the same way, because N-termini are trimmed after the
proteasome by aminopeptidases — that is assumption **A2**, and it is the safe
direction: excluding N-termini removes noise rather than signal.

This is standard practice. NetChop's own C-term network is built exactly this
way. But it is still an assumption, it is the largest one in this workstream, and
it was adopted by one person without confirmation. It is item 1 on the confirm
list.

**What A1 licenses:** converting 1.14 million eluted ligands into 342,872
distinct cleavage observations at elution scale, without touching the 16-peptide
holdout.

**What A1 does not license:** claiming the resulting labels are pure cleavage
observations. See §9.2.

---

## 4. Building the dataset

### 4.1 Row accounting — all 1,281,254 rows

Every row read is accounted for. Nothing is silently dropped.

| Outcome | Rows |
|---|---|
| **Ligands mapped into a source protein** | **1,135,657** (88.6%) |
| Dropped — peptide length outside 8–14 | 53,861 |
| Dropped — no source accession | 49,560 |
| Dropped — not a positive record | 22,999 |
| Dropped — ligand sits at the protein's own C-terminus | 12,509 |
| Dropped — peptide sequence not found in the stated protein | 4,571 |
| Dropped — peptide occurs more than once (ambiguous position) | 2,077 |
| Dropped — source protein could not be retrieved | 20 |

Three of these deserve explanation.

**Length 8–14 (A5).** The canonical MHC class I range. Longer entries in IEDB are
frequently class II contamination or incompletely trimmed material. This filter
is also the *only* thing making the corpus "class I" — there is no allele
metadata in the pipeline, so class I is inferred from length, not verified.

**At the protein's own C-terminus (12,509).** If a ligand ends where its parent
protein ends, no proteasomal cut was required to produce that terminus. Including
these would label a non-event as a cleavage.

**Ambiguous location (2,077).** If a peptide sequence occurs more than once in
its stated protein, its position — and therefore its cleavage site — is
undetermined. Guessing would inject noise.

### 4.2 From 1.14M ligands to 343k sites

The 1,135,657 mapped ligands collapse into **342,872 distinct cleavage sites** —
roughly **3.3 ligands per site**.

That ratio is not waste. It is the signature of N-terminal trimming: the
proteasome makes one cut at the C-terminus, then aminopeptidases nibble the
N-terminus, producing a ragged family of length variants that all share a single
C-terminal position. They are repeated *observations* of one cleavage *event*.

### 4.3 Negatives

A negative is a position in the same proteins **not observed as a ligand
C-terminus**, sampled 1:1 against positives (**A6**).

Two consequences, both recorded:

- **Negatives are not "not cleaved."** Mass-spec detection is partial, so the
  negative class carries unknown false negatives. Every precision figure in this
  workstream is therefore a **floor**, not an estimate.
- **Prevalence is artificial.** A 1:1 ratio is a design choice; real cleavage
  sites are far rarer than 50% of positions. PPV is not a natural-prevalence
  estimate and must not be quoted as one.

Negatives are drawn from *within the same proteins* as the positives, deliberately.
Drawing them from different proteins would let the model separate the classes on
protein composition alone without learning anything about cleavage.

### 4.4 The source protein corpus — and a correction

Proteins were fetched from UniProt **by accession**. There is no organism filter
anywhere in `scripts/week3_fetch_source_proteins.py`, so the species composition
is simply whatever the ligands' source proteins happened to be.

This was measured on 3 December 2026, after a direct challenge. It had previously
been asserted, not checked.

| | Human | Rat | *T. gondii* | non-human total |
|---|---|---|---|---|
| Train, by site | 91.7% | 6.8% | 1.0% | 8.3% |
| Holdout, by site | 92.6% | 5.9% | 1.0% | 7.4% |
| Holdout, **by protein** | 64.7% | 27.8% | 5.9% | **35.3%** |

The non-human proteins are ligand-poor, which is why their share falls from 35%
of proteins to 7% of sites. "Human" is a fair approximation of the sites and a
poor description of the corpus. Because **the split is by protein**, the 35%
figure is the relevant one for any grouping argument. Registered as **A12**.

---

## 5. The split

### 5.1 Method

| Parameter | Value |
|---|---|
| Method | stable SHA-256 hash of the UniProt accession |
| Test fraction | 0.20 |
| Seed | 20261201 |

A hash rather than a shuffle, so the split is reproducible from the accession
alone and does not depend on row order or library version.

| | Positives | Negatives | Proteins |
|---|---|---|---|
| Train | 273,730 | 273,693 | 24,503 |
| Test | 69,142 | 69,142 | 6,066 |
| **Shared** | | | **0** |

**The zero was verified after the build, not assumed.** This matters: a split
method that *should* produce disjointness and a split that *was checked* for it
are different epistemic objects, and only the second is evidence.

### 5.2 The residual leak protein-level splitting cannot catch

**4,591 of 138,284 test windows (3.32%)** appear verbatim in the training set —
identical 20-residue spans occurring in *different* proteins, via homologues,
paralogues and shared domains.

Protein-level splitting cannot prevent this; only sequence-level deduplication
could, and that would discard real biology. The response is to report every
result twice: all sites, and sites whose exact window never appears in training.
The gap is 0.0004 AUC, so the margin is not an artefact of repetition.

A concrete, named instance surfaced on 3 December: **HIV-1 GAG (P04591, 500 aa)
is in train and Gag-Pol (P04585, 1,435 aa) is in test, and they share their first
434 residues.** Distinct accessions, so the hash separated them cleanly while the
sequence crossed the split.

---

## 6. Features and model

### 6.1 The window — and what is unverified about it

| Parameter | Value |
|---|---|
| Upstream | 10 residues (P10 … P1) |
| Downstream | 10 residues (P1′ … P10′) |
| Total | 20 residues |
| Alphabet | 20 amino acids + `X` for padding = 21 symbols |
| Encoding | one-hot → 20 × 21 = **420 binary features** |

No evolutionary profiles, no structural features, no hand-built interaction
terms. The 420 is not a hard-coded constant: the training script writes
`X.shape[1] // N_SYM` into the config, so the recorded number is a measurement of
the matrix actually encoded.

**Why 20 residues.** Primarily to match NetChop's own input window, so the
holdout comparison is method-against-method rather than information-against-
information. Secondarily because published proteasome specificity is spent by
P4–P5, so 10 each side brackets the known signal with margin.

**What is unverified (A11).** The window was never tuned or ablated. There is no
experiment comparing 12, 20 or 30 residues, or an asymmetric split. The learned
weights (§9.1) suggest the symmetric choice is the wrong *shape*: downstream of
P3′ the spreads are 0.10–0.26, meaning **168 of the 420 features are near-dead**,
while upstream the signal has not decayed by P10 (1.15). The likely correct shape
is wide upstream and narrow downstream. Testing this is an afternoon's work and
is not in Week 3.

Padding uses `X` as an explicit 21st symbol rather than all-zeros, so a tree model
can split directly on "is this position padding" in one split rather than twenty.
16,023 training rows (2.93%) contain at least one `X`.

### 6.2 Model selection

Two candidates were trained on identical features and an identical
protein-disjoint validation fold (15%, seed 20261201):

| | AUC | MCC | Sensitivity | Specificity |
|---|---|---|---|---|
| Logistic regression | 0.8716 | 0.5987 | 0.8402 | 0.7564 |
| **Gradient boosting (LightGBM)** | **0.8935** | **0.6372** | 0.8430 | 0.7933 |

GBM selected: `learning_rate` 0.08, `num_leaves` 63, `min_child_samples` 40,
`subsample` 0.9, `colsample_bytree` 0.8, early stopping at **2,519** of a 4,000
ceiling. The ceiling matters — had it stopped at exactly 4,000, the number would
have been a limit rather than a convergence point.

The logistic regression was retained deliberately, not discarded. Its weights are
directly readable as a position × residue matrix, and that is the only reason the
motif analysis in §9 exists.

---

## 7. Holdout results

The holdout was scored **once**, after model selection was complete.

| Evaluation | In-house GBM | NetChop 3.1 C-term |
|---|---|---|
| All 138,284 sites | **0.8949** [0.8922–0.8974] | 0.8167 [0.8136–0.8196] |
| Windows unseen in training | 0.8945 | 0.8174 |

**The intervals do not overlap**, and they are not close to overlapping. Both are
cluster bootstraps over source proteins, 2,000 replicates — resampling whole
proteins rather than individual sites, because positions within a protein share
sequence and overlapping windows (**A8**).

Threshold 0.5 is left untuned on both sides (**A9**). Tuning on the holdout would
convert an evaluation set into a fitting set and make the two numbers
non-comparable.

**One caveat points the other way, and it favours NetChop.** NetChop C-term's
training corpus is undisclosed and may contain sites in this holdout (§10.3). If
so, 0.8167 is partly memorisation and the true margin is *wider*. The comparison
is conservative in our favour, which is the safe direction for a claim — but it
also means **0.8167 cannot be described as NetChop's generalisation performance**,
only as what NetChop returns on this set.

---

## 8. Independent validation — and the finding that matters

### 8.1 Results

| Condition & metric | In-house | NetChop C-term | NetChop 20S |
|---|---|---|---|
| Immunoproteasome — AUC | 0.6850 [0.635–0.732] | 0.7201 [0.657–0.777] | 0.7259 |
| Constitutive — AUC | 0.6194 [0.548–0.688] | 0.6362 [0.580–0.695] | 0.6814 |
| Immunoproteasome — MCC | **0.3605** | 0.3142 | 0.3585 |
| Constitutive — MCC | **0.2688** | 0.1536 | 0.2294 |

### 8.2 What this shows

**The AUC advantage did not transfer.** On the holdout the gap was 0.078 with
non-overlapping intervals. On CALIS the intervals overlap heavily in both
conditions and **no AUC claim survives**. This must be stated plainly rather than
buried; it is the single most important caveat on the arm's headline number.

**Decision quality did transfer.** The in-house model leads on MCC in both
conditions — by 0.046 on immunoproteasome and **0.115 on constitutive**, where
NetChop C-term collapses to 0.1536.

AUC and MCC are not two views of the same thing. AUC measures *ranking* across
all thresholds; MCC measures *decision quality* at one fixed threshold. A model
can rank slightly worse while making substantially better calls at the operating
point. That is what happened, and reporting only one of the two would misdescribe
the result in either direction.

**CALIS is the stronger test for one specific reason.** The digestion used
purified proteasome with **no MHC molecule present**. Whatever performance
survives there is cleavage specificity and cannot be the anchor confound of §9.2.

### 8.3 Why performance drops on CALIS at all

Three mechanisms, in descending order of likely contribution:

1. **Domain shift.** CALIS peptides are 17–30 residues, so a 20-residue window
   runs off the ends: **19.8% of CALIS window content is padding**, against whole
   proteins in training.
2. **The anchor confound** (§9.2) — the model may have learned presentability,
   which has nothing to predict when no MHC is present.
3. **Target mismatch.** The model predicts C-terminal cleavage; CALIS labels
   every internal bond.

### 8.4 A caveat tested and rejected

If the model is simply bad at padded windows, explanation 1 absorbs everything.
Tested directly: training windows containing `X` have a positive rate of 0.3561
against 0.5000 overall, so the model does see padding as a negative signal. But
on CALIS immunoproteasome the call rate was **0.216 on padded windows against
0.224 on unpadded** — essentially identical. Padding does not explain the
conservatism.

This is a weak test and is labelled as one: only 76 CALIS windows are unpadded.

### 8.5 Contamination, measured 3 December

A claim that model and CALIS were "provably disjoint at the source-protein level"
appeared in the earlier report. **It was false and has been withdrawn.**

| Finding | Measured |
|---|---|
| HIV-1 proteins in the corpus | 6 |
| In the **training** split | GAG (8 sites, 4 pos), ENV (14, 7), NEF (8, 4) |
| In the **test** split | Gag-Pol (10 sites, 5 pos) |
| CALIS peptides occurring verbatim in the corpus | **5 of 16** |
| CALIS bonds with a training label inside the span | **2 of 736 (0.27%)** |

The 4 GAG positives are 0.0015% of 273,730 training positives. The CALIS figures
are not materially inflated and the non-transfer conclusion stands. What fails is
the disjointness claim — asserted in its strongest possible form, in the same
paragraph that criticised NetChop for unverifiable overlap.

---

## 9. What the model learned

### 9.1 A chymotrypsin-like motif, recovered rather than supplied

Taking the spread (max − min weight) at each position as a measure of how much
that position matters:

| Position | Spread | | Position | Spread |
|---|---|---|---|---|
| P10 | 1.15 | | P1′ | 0.84 |
| P8 | 2.30 | | P2′ | 0.60 |
| P4 | 1.89 | | P3′ | 0.22 |
| P2 | 1.78 | | P5′ | 0.26 |
| **P1** | **4.65** | | P10′ | 0.26 |

P1 dominates at twice the spread of any other position, and information falls
away sharply after the bond.

At P1 the model favours **Y (+2.51), W (+2.16), F (+2.02), L (+1.87), M (+1.34),
V (+1.12)** and disfavours **D (−2.14), C (−1.79), S (−1.75), E (−1.67),
G (−1.66)**. Proline is disfavoured immediately after the bond — P1′ (−0.43) and
P2′ (−0.30).

Bulky hydrophobic and aromatic residues preferred at P1, acidic and small
residues disfavoured, proline blocking downstream: this is the published β5
chymotrypsin-like specificity of the proteasome. **It was learned from residue
identity alone.** No chemistry, hydrophobicity scale or substitution matrix was
encoded in the features. Recovering a known enzymology from one-hot identity
features is the strongest internal evidence that the labels carry real signal.

### 9.2 The confound this arm cannot resolve

Y, W, F, L, M and V at P1 are **also the canonical MHC class I C-terminal anchor
residues** — the residues the F pocket of the MHC groove prefers.

Every positive label in this dataset required **both** a proteasomal cut **and**
successful presentation. The labels therefore cannot separate *learned cleavage*
from *learned presentability*. The motif is consistent with both explanations and
distinguishes neither.

Two observations support the confound being real rather than hypothetical:

- **The downstream weights are nearly silent.** A pure anchor model should care
  almost exclusively about P1, which is close to what is observed (P3′ onward:
  0.10–0.26).
- **It predicted the CALIS non-transfer in advance.** With no MHC present in the
  digestion, an anchor-preference model has nothing to predict — which is what
  the AUC drop looks like.

This is why "the model learned proteasome specificity" is on the must-not-claim
list. The defensible phrasing is: *it learned a specificity profile consistent
with proteasome enzymology and inseparably confounded with the MHC class I anchor
preference.*

The confound is a property of **eluted-ligand labels**, not of this model. It
applies identically to any model trained on the same labels — including the
quantum arm, if it uses them.

---

## 10. NetChop as the reference

### 10.1 Network choice

**C-term 3.0** (`-v 0`), not 20S. C-term was trained on eluted-ligand C-termini,
which is exactly the Week 3 target. Week 2 used 20S because its target was
all-bond *in vitro* digestion. Both runs record the runtime banner so the network
actually used is verifiable after the fact (**A3**).

### 10.2 Why not NetCTLpan

Disqualified structurally, not on performance. Its cleavage component **is** the
NetChop C-term network, combined by weighted average with TAP transport
efficiency and MHC binding affinity. Scoring with NetCTLpan returns a number in
which cleavage and binding are already mixed, and no parameter setting separates
them again. For a benchmark whose purpose is measuring processing *separately
from* binding, that is disqualifying by construction.

### 10.3 Overlap — cannot be established

C-term's training corpus is not distributed and is described two incompatible
ways: Kesmir et al. 2002 say SYFPEITHI and MHCPEP (both of which contain MHC
class I ligands); IEDB says ligands from 188 human proteins. Our holdout is
predominantly human class I ligands, so overlap is plausible and unverifiable.

Verdict carried forward from Week 2: **`CANNOT_BE_ESTABLISHED`.** The bias
favours NetChop, so the in-house result is the conservative direction.

### 10.4 Defects found

Six were documented. Three are load-bearing:

**FASTA line-wrap corruption.** NetChop's FASTA reader inserts a spurious `X`
residue at every line break in a wrapped sequence, shifting all later positions by
one and altering scores around each break — P49720 position 60 scores 0.470
wrapped against 0.864 unwrapped. Sequences are now written one per line. This was
caught by the residue-identity assertion in the join, **which failed on 113,571 of
138,284 sites before the fix**. Without that assertion the entire evaluation would
have been quietly wrong.

**Header truncation.** Identifiers containing spaces are silently cut; a header of
`>CALIS01 nat10` returns as `CALIS01 na`.

**The `-v` flag conflict.** The binary's man page and IEDB's wrapper disagree on
which value selects which network. Unresolvable from documentation; mitigated by
recording the runtime banner on every run and asserting the flag is not a no-op.

The sixth defect is worth naming at the review: **it would have inflated our own
margin.** Finding it cost a flattering number rather than earning one.

---

## 11. Assumption register

| # | Assumption | Status | If wrong |
|---|---|---|---|
| A1 | An eluted ligand's C-terminus is a genuine proteasomal cleavage site | Standard; NetChop's C-term network is built this way | The entire label set is invalid |
| A2 | Only C-termini are usable; N-termini excluded | Safe — N-termini are trimmed post-proteasome | Would add noise, not remove signal |
| A3 | The man page is authoritative over IEDB's wrapper for `-v` | Contested, documented conflict | Wrong network throughout; mitigated by per-run banner |
| A4 | A protein-level split is required | **Verified** — 89.5% protein overlap measured | Could have reused the shared holdout |
| A5 | Peptides of 8–14 residues are the valid range | Convention | 4.2% of rows reinstated, with less reliable C-termini |
| A6 | Negatives sampled 1:1 within the same proteins | Design choice | Different prevalence; PPV not comparable |
| A7 | NetChop position *i* = the bond after residue *i* | **Verified by assertion at 138,284 points** | Off-by-one throughout; this check caught the FASTA defect |
| A8 | Positions within a protein are correlated | Methodological | Intervals far too narrow |
| A9 | Threshold 0.5, untuned, for both methods | Deliberate | Tuning converts the test set into a fitting set |
| A10 | CALIS labels are the literal Table S1 transcription | Deliberate | Sensitivity understated by ~6–8% |
| **A11** | A 20-residue window and 420 one-hot features are correct | **Unregistered until 3 Dec; never tuned or ablated** | Unknown; weights suggest the shape should be asymmetric |
| **A12** | The corpus is human | **FALSE — measured and withdrawn 3 Dec** | The "provably disjoint" claim is void; HIV-1 GAG is in training |

---

## 12. Corrections made on 3–4 December

Three claims in the earlier reports were challenged, checked, and found wrong.
All are corrected in place with the original wording quoted, not silently edited.

1. **"The Week 3 holdout is human MHC class I ligands."** Asserted, never
   measured. Corrected to the figures in §4.4. No organism filter was ever
   applied.
2. **"Trained exclusively on human source proteins… provably disjoint at the
   source-protein level."** Both halves false. Withdrawn and replaced with the
   measured contamination in §8.5.
3. **The window width and feature count were an unregistered assumption.** Now
   A11.

A fourth item was re-examined and found **not** to be a defect. Week 2's
instruction — *"Do not use NetChop to score EL ligands; it predicts cleavage"* —
prohibits scoring EL ligands against *presentation* labels, because that compares
across pathway stages. Week 3 converted ligand C-termini into *cleavage* labels
before NetChop ran, and fed NetChop whole **proteins** (6,066 of them), never
ligands. The premise of the prohibition does not hold, and NetChop was selected
for "cleavage-only separation" in the first place. This is a notification for
Suraj, not a request for permission.

---

## 13. What may and may not be claimed

| Do not say | Say instead |
|---|---|
| "The in-house model outperforms NetChop" | "It outperforms NetChop on the elution holdout; on independent *in vitro* data the two are not statistically distinguishable on AUC, while the in-house model leads on MCC" |
| "The model learned proteasome specificity" | "It learned a specificity profile consistent with proteasome enzymology and inseparably confounded with the MHC class I anchor preference" |
| "Model and CALIS are provably disjoint" | "Contamination is measured at 0.27% of CALIS labels and does not change the conclusion" |
| "Trained on human proteins" | "Predominantly human — 92.6% of sites but only 64.7% of holdout proteins; no organism filter was applied" |
| "MHC class I ligands", as a verified property | Class I is inferred from the 8–14 length filter alone; no allele metadata exists in the pipeline |
| "AUC 0.68 on CALIS is the model's real performance" | CALIS is 16 peptides from one experiment: a reference point, not a performance estimate |
| Any precision figure, alone | Precision figures are floors — the negative class carries unknown false negatives |
| "NetChop is worse than useless" | NetChop C-term and 20S fall below the never-cut baseline **on constitutive CALIS at threshold 0.5** |

---

## 14. Open items

**For Suraj — three interpretations, plus one new decision**

1. **A1** — are eluted-ligand C-termini acceptable as cleavage labels? Standard
   practice, but it is this arm's largest assumption and one person decided it.
2. **The 20S → C-term reference switch** — correct for the new target, but it
   reopens the unquantifiable overlap problem.
3. **Two arms, two holdouts** — a property of the task rather than a
   disagreement, but the two decks will appear to contradict each other on what a
   clean split is.
4. **CALIS contamination (new, 3 Dec)** — re-run the evaluation with HIV proteins
   excluded from training, or report the measured 0.27% as-is? A retrain on
   547,415 rows instead of 547,423; roughly an hour.

**Carried from Week 2, unresolved**

- NetChop licensing for a commercial entity — Non-Profit OSL is scoped by entity,
  not by research intent.
- NetMHCpan training data is committed to this **public** repository, same licence
  family. This belongs to the binding arm but affects the whole repo.
- CALIS Table S1 totals contradict the article's own totals; up to ~8% of positive
  labels may be missing, making reported sensitivity a floor.

**Technical, not blocking**

- Ablate the window width (A11). Four runs, one afternoon.
- Nothing from Week 3 is committed to Git. The branch is 4 commits behind
  `origin/main`; Week 2 PR #1 remains unmerged.

---

## 15. Reproducing this

```
scripts/week3_fetch_source_proteins.py     # UniProt mirror, by accession
scripts/week3_build_cleavage_dataset.py    # ligands -> labelled sites, split
scripts/week3_train_cleavage_model.py      # LR + GBM, selection on validation
scripts/week3_evaluate_cleavage_model.py   # holdout vs NetChop C-term
scripts/week3_evaluate_on_calis.py         # independent in vitro check
```

Key artefacts:

```
data/processed/week3/cleavage_dataset_build_report.json   # every drop accounted
data/processed/week3/week3_netchop_run_config.json        # banner, defects, verdict
models/week3/cleavage_model_config.json                   # 420 features, best_iteration
models/week3/logreg_position_weights.csv                  # the motif in s.9
```

NetChop runs are containerised against a pinned Debian image
(`sparq/netchop:3.1`) because the binary is 32-bit i386 Linux. **NetChop binaries
are licensed and must never be committed to this public repository.**
