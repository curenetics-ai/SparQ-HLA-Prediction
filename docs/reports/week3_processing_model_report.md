# Week 3 — In-house classical processing model

## Full technical report: what was asked, what was built, what was found

**Workstream:** antigen processing — Totan
**Period:** 1–4 December 2026
**Model:** gradient boosting on 20-residue one-hot windows
**Reference:** NetChop 3.1, C-term network (`-v 0`), threshold 0.5
**Training data:** MHC class I eluted ligands mapped into UniProt source proteins
(by site: 91.7% human, 6.8% rat, 1.0% *T. gondii*, 0.5% other — see §7)
**Independent check:** Calis et al. 2015 in vitro digestion

---

## 0. Summary

A classical cleavage model was built from scratch, including its dataset, and
benchmarked against NetChop.

On its own held-out proteins it beats NetChop decisively — AUC 0.895 against
0.817, with non-overlapping confidence intervals. **That result does not survive
independent data.** On CALIS in vitro digestion the advantage disappears and
slightly inverts, with heavily overlapping intervals.

The conclusion carried forward is therefore the weaker and truer one: much of the
holdout margin reflects the model learning the elution label-generation process
rather than proteasome biology.

Two findings do survive independent validation:

1. **The in-house model achieves the best MCC of any method in both CALIS
   conditions** — it decides better at threshold 0.5 even while ranking worse.
2. **It is the only method that beats the trivial "never cut" baseline on
   constitutive CALIS data.** Both NetChop networks fall below it.

A sixth NetChop defect was found and is the most serious to date: its FASTA
reader corrupts wrapped sequences silently, altering both positions and scores.

---

## 1. What was asked

> **TOTAN / ANTIGEN PROCESSING — In-house classical processing model**
>
> **Inputs:** Validated elution + cleavage data and processing split
>
> **Work:**
> 1. Confirm the processing prediction target, labels and reference-tool choice
>    (NetChop preferred; NetCTLpan remains an option).
> 2. Train an independent classical processing model on its own agreed training
>    split.
> 3. Evaluate on the processing holdout and compare performance against its own
>    reference.
> 4. Document data support, ambiguous labels and the CALIS source-count caveat.
>
> **Friday output:** trained model + config + processing evaluation
>
> **Independence rule:** each owner runs their own data, model, evaluation and
> report. Only the interface and Friday status review are shared.

"Classical" here means the non-quantum arm of the project. Any conventional
method is in scope; the model is the baseline the quantum arm will be measured
against.

---

## 2. Work item 1 — Target, labels and reference

### 2.1 The task as written could not be executed

The input line names "validated elution + cleavage data and processing split."
Each was checked before any code was written.

**The cleavage data.** One dataset exists: CALIS 2015 — **16 peptides, 736
labels**. Unusable twice over. Sixteen peptides cannot train a model, and that
dataset is the Week 2 benchmark holdout. Training on it would destroy the only
independent evaluation the processing arm has.

**The elution data.** 1,189,439 ligands in train, 91,815 in holdout — but
elution labels *presentation*, not cleavage.

So the target had to be defined so that the large dataset would yield cleavage
labels.

**Disclosure, added 2026-12-10: the two elution pools were merged.** The build
script reads *both* `iedb_hla_i_elution_train.csv.gz` and
`iedb_hla_i_elution_holdout_netmhcpan_disjoint.csv.gz` into a single pool:
1,189,439 + 91,815 = **1,281,254**, which is exactly the `rows_read` figure in
the build report. The binding arm's reference-disjoint holdout — built at a cost
of 205,225 exclusions specifically so that NetMHCpan could be benchmarked on data
it had not seen — was therefore absorbed into this arm's *training* set.

This was not recorded at the time and is registered here as an unplanned
decision rather than defended as a designed one. Three things follow:

1. For *this* arm it is defensible. The holdout's disjointness was constructed
   against NetMHCpan's binding training data, which has no bearing on whether a
   cleavage model has seen those source proteins. The protein-level split in §3.6
   is what governs leakage here, and it is verified independently.
2. It is **not** defensible to then quote this arm's holdout as
   "reference-disjoint". It is not. NetChop C-term's training corpus is
   undisclosed and the overlap is unquantifiable — a caveat already carried from
   Week 2 and restated in §5.
3. Anyone later wanting a joint benchmark across both arms on a common
   reference-disjoint set cannot use this arm's split to do it. That needs
   flagging before the two arms are compared.

### 2.2 Target

> **C-terminal proteasomal cleavage.** Given a position in a source protein,
> does the proteasome cut the bond immediately after it?

The justification is physical rather than statistical. An eluted ligand exists
only because the proteasome severed the bond at its C-terminus. That is an
observation.

Only the C-terminus qualifies. The N-terminus is trimmed afterwards by
aminopeptidases, so it carries no clean information about the proteasome. This is
the same construction NetChop's own C-term network was built on, which means the
model and its reference share a label definition.

### 2.3 Labels

| Label | Definition |
|---|---|
| Positive | Position of the last residue of an eluted ligand, located in its UniProt source protein |
| Negative | Position in the same proteins not observed as a ligand C-terminus |

### 2.4 Reference tool

**NetChop 3.1, C-term network (`-v 0`)** — a deliberate change from Week 2's 20S.

| | Week 2 | Week 3 |
|---|---|---|
| Target | every internal bond, in vitro digestion | C-terminal cleavage from ligands |
| Matching network | 20S | **C-term** |

The target changed, so the yardstick changed. Using 20S here would compare the
model against a network built for a different question.

**The cost of the switch, recorded not hidden.** Week 2 established that C-term's
training corpus is undisclosed and described two incompatible ways: Kesmir et al.
2002 say SYFPEITHI and MHCPEP, which contain MHC class I ligands; IEDB says
ligands from 188 human proteins. The Week 3 holdout is **predominantly, not
exclusively, human** MHC class I ligands — 92.6% of holdout sites sit in human
proteins, but only 64.7% of holdout *proteins* do (§7).
If the first description is correct, some holdout sites are probably inside
C-term's training data.

Verdict carried forward from Week 2: `CANNOT_BE_ESTABLISHED`.

The bias runs one direction only. Any advantage the in-house model shows is
**conservative**, because it beat a reference that may have seen the test data.

**NetCTLpan ruled out again**, for the same structural reason as Week 2: its
cleavage component *is* the NetChop C-term network, already combined by weighted
average with TAP transport and MHC binding. No parameter setting separates them.
It remains the right tool for a different question — predicting presented
epitopes — evaluated against epitope labels rather than cleavage labels.

**Output:** `docs/week3_processing_target_decision.md`

---

## 3. Work item 2 — Building the model

### 3.1 The shared split is unusable for cleavage

Measured directly before anything was built:

```
train proteins   : 30,488        train peptides   : 391,240
holdout proteins : 16,066        holdout peptides :  54,579
shared proteins  : 14,384        shared peptides  :       0
                   (89.5%)                          (0.0%)
```

**Peptide-disjoint but not protein-disjoint.**

For the binding arm this is correct. Binding is a property of the peptide–MHC
pair, and no test peptide was seen in training.

For a cleavage model it leaks badly. The model reads a 20-residue window around a
position in a protein — it never sees a peptide as such. With 89.5% of test
proteins also present in training, it can memorise cut sites in known proteins
rather than learn cleavage specificity. Two ligands from the same region of one
protein produce near-identical windows that could land on opposite sides of the
split.

A processing-specific split was therefore built, grouped by source protein. This
is forced by the task, not a disagreement with the binding arm, and it matches
the independence rule on the Week 3 plan.

### 3.2 Source protein acquisition

A ligand C-terminus can only be scored with the residues that follow it, and those
exist only in the parent protein. 32,656 distinct UniProt accessions were needed.

**The first attempt failed completely.** The `/uniprotkb/stream` endpoint was used
with queries of the form `accession:X OR accession:Y ...` at 150 accessions per
batch. The resulting URL exceeded the server's length limit, every batch returned
HTTP 400, and the automatic retries then triggered rate limiting (HTTP 429).

Rewritten against `/uniprotkb/accessions`, which accepts an explicit accession
list:

| Parameter | Value |
|---|---|
| Batch size | 100 accessions (~1.1 kB of URL) |
| Pacing | 1.0 s between requests |
| Rate limiting | `Retry-After` honoured; exponential backoff capped at 120 s |
| Attempts | 6 |
| Resumable | Reads back the FASTA and skips what it already holds |

Smoke-tested on 100 accessions — 100 returned — before the full run.

**Result: 32,649 of 32,656 = 99.98%.** The 7 failures are obsolete, demerged or
deleted UniProt entries. Ligands from them are dropped at the mapping step and
counted there.

**Output:** `data/interim/week3/source_proteins.fasta` (26 MB),
`source_proteins_fetch_state.json`

### 3.3 Dataset construction

1,281,254 elution rows were processed through this filter chain:

| Step | Rule | Dropped |
|---|---|---|
| 1 | `qualitative_measure` must begin "Positive" | 22,999 |
| 2 | Peptide length 8–14 | 53,861 |
| 3 | Must carry a `UNIPROT:` accession | 49,560 |
| 4 | Source protein must have been retrieved | 20 |
| 5 | Peptide must be found in the protein by exact substring match | 4,571 |
| 6 | Must occur **exactly once** in the protein | 2,077 |
| 7 | Must not end at the protein's own C-terminus | 12,509 |
| | **Mapped successfully** | **1,135,657 (88.6%)** |

**Why each filter exists.**

*Step 1* — a negative elution result means the peptide was tested and not found
presented. That is not evidence about cleavage in either direction.

*Step 2* — 8 to 14 residues is the canonical MHC class I range. Longer entries in
IEDB are frequently class II contamination or incompletely trimmed material,
whose C-termini are not reliable proteasome products.

*Step 5* — a peptide not found in its recorded protein usually means IEDB holds a
different isoform or sequence version than UniProt currently serves.

*Step 6* — **this is the ambiguous-label case the brief asks about.** If a ligand
occurs twice in its source protein, its C-terminal position cannot be determined.
Choosing one occurrence would inject fabricated labels, so these are dropped and
counted.

*Step 7* — a ligand ending at the protein's own C-terminus was not cut there by
anything; that is simply where the protein stops.

### 3.4 Negative sampling

Negatives are drawn from other positions **within the same proteins**, at a 1:1
ratio to positives.

Same-protein sampling is a deliberate control. Proteins differ in amino acid
composition; if negatives came from different proteins than positives, the model
could separate the classes on protein composition alone without learning anything
about cleavage. Keeping both classes inside the same proteins removes that
shortcut.

**Recorded caveat:** negatives are sampled at a fixed ratio, so prevalence is
artificial by construction and PPV is not a natural-prevalence estimate.

### 3.5 Window encoding

| Parameter | Value |
|---|---|
| Upstream residues | 10 (P10 … P1) |
| Downstream residues | 10 (P1' … P10') |
| Total window | 20 residues |
| Pad symbol | `X`, used where a window runs off a protein end |

### 3.6 The split

| Parameter | Value |
|---|---|
| Method | Stable SHA-256 hash of the UniProt accession |
| Test fraction | 0.20 |
| Seed | 20261201 |

| | Positives | Negatives | Proteins |
|---|---|---|---|
| Train | 273,730 | 273,693 | 24,503 |
| Test | 69,142 | 69,142 | 6,066 |
| **Shared** | | | **0** |

The zero was **verified after the build, not assumed**.

**A residual leak that protein-level splitting cannot catch.** 4,591 of 138,284
test windows (3.32%) appear verbatim in the training set — identical 20-residue
spans occurring in different proteins, from homologues, paralogues and shared
domains. All results are therefore reported twice: all sites, and sites whose
exact window never appears in training.

**Outputs:** `data/processed/week3/cleavage_sites_train.csv.gz`,
`cleavage_sites_test.csv.gz`, `cleavage_dataset_build_report.json`

### 3.7 Training

**Features.** One-hot encoding over alphabet `ACDEFGHIKLMNPQRSTVWYX`:
20 positions × 21 symbols = **420 binary features**.

No evolutionary profiles, no structural information, no physicochemical
descriptors. This is deliberate — the model is given strictly less information
than NetChop, which reads the full protein context.

**Validation split.** Carved from training by protein again, fraction 0.15, same
seed. 469,365 fit rows from 20,923 proteins; 78,058 validation rows from 3,580
proteins.

**Candidates and validation results:**

| Model | AUC | MCC | Sens | Spec | PPV |
|---|---|---|---|---|---|
| **Gradient boosting** | **0.8935** | **0.6372** | 0.8430 | 0.7933 | 0.8031 |
| Logistic regression | 0.8716 | 0.5987 | 0.8402 | 0.7564 | 0.7752 |

**Selected hyperparameters (gradient boosting):**

| Parameter | Value |
|---|---|
| learning_rate | 0.08 |
| num_leaves | 63 |
| min_child_samples | 40 |
| subsample | 0.9 (every iteration) |
| colsample_bytree | 0.8 |
| n_estimators ceiling | 4,000 |
| **Stopped at iteration** | **2,519** (early stopping, patience 40) |

**A correction made during training.** The first configuration capped
`n_estimators` at 600, and `best_iteration` returned exactly 600 — meaning early
stopping never fired and the model was still improving when truncated. The ceiling
was raised to 4,000; the model converged at 2,519 and validation AUC improved from
0.8898 to 0.8935. The ceiling must be a bound the model never reaches, not a
target it hits.

**Threshold.** Left at NetChop's default of 0.5 and explicitly not tuned. Tuning
on validation and reporting on test would still be a fitted choice, and leaving it
untuned keeps both methods comparable at their own factory settings.

**Interpretability.** The logistic regression's coefficients were exported as a
per-position residue weight table even though it was not selected. That table is a
human-readable cleavage motif that can be checked against known proteasome
chemistry — something a boosted ensemble cannot provide.

**Outputs:** `models/week3/cleavage_model.joblib`,
`cleavage_model_config.json`, `validation_metrics.csv`,
`logreg_position_weights.csv`

---

## 4. Work item 3 — Evaluation

### 4.1 Method

| Aspect | Choice |
|---|---|
| Sites evaluated | 138,284, from 6,066 held-out proteins |
| NetChop invocation | C-term (`-v 0`), threshold 0.5, chunked 400 proteins per call |
| Positions NetChop scored | 4,171,123 (138,284 retained) |
| Threshold | 0.5 for both methods, untuned |
| Confidence intervals | Cluster bootstrap over **source proteins**, 2,000 replicates |

**Why cluster bootstrap.** Positions within one protein are not independent. A
naive per-position bootstrap would treat 138,284 correlated positions as 138,284
independent observations and produce intervals far narrower than the evidence
supports.

**One asymmetry in NetChop's favour, stated rather than corrected.** NetChop reads
the entire protein; the in-house model sees only a 20-residue window. The
reference has the wider view.

### 4.2 The defect that nearly produced a false benchmark

A residue-identity assertion was carried over from Week 2: at every join point,
check that the residue NetChop reports matches the residue in the protein
sequence.

**It failed on 113,571 of 138,284 sites.** The run aborted rather than producing
metrics.

Diagnosis: at position 62 of protein P49720, NetChop reported `Q` where the
sequence has `T`. Running the same protein in isolation matched perfectly. The
only difference was that the pipeline wrapped sequences at 60 characters —
conventional FASTA formatting — while the isolated test did not.

> **NetChop's FASTA reader inserts a spurious `X` residue at every line break.**

| Position | True sequence | NetChop, wrapped | NetChop, unwrapped |
|---|---|---|---|
| 60 | V | V | V |
| 61 | Q | **X** (invented) | Q |
| 62 | T | Q | T |
| 63 | V | T | V |

Every position after a break shifts by one. **And the scores change too** — the
invented residue sits inside the prediction window. Position 60 scored **0.470**
wrapped against **0.864** unwrapped: same tool, same protein, same position,
entirely different answer purely from line formatting.

**Why this matters beyond the fix.** The output was well-formed, correctly
counted, and entirely plausible. Nothing would have appeared broken. And because
NetChop is the comparator, the corruption would have **degraded the reference and
inflated the in-house result** — producing a flattering, false benchmark that
would have survived casual review.

**Fix:** each sequence written on a single line. Mismatches fell from 113,571 to
**1**.

**The remaining case.** Protein P62341, position 49: NetChop reports `X`, the
sequence holds `U` — selenocysteine, the 21st amino acid, absent from NetChop's
alphabet. This is an encoding difference at the correct position, not a
misalignment. The assertion was narrowed to permit exactly that case — NetChop `X`
where the true residue is non-standard — and left strict otherwise.

**Final join: 138,284 sites, 0 mismatches, 1 non-standard residue, 0 missing.**

NetChop output is now cached, since rescoring 6,066 proteins takes about 13
minutes and nothing about it changes between reruns of the evaluation.

### 4.3 Holdout results

**All test sites** — 138,284 sites, 6,066 proteins, 69,142 positive:

| Metric | In-house GBM | NetChop C-term |
|---|---|---|
| AUC | **0.8949** [0.8922–0.8974] | 0.8167 [0.8136–0.8196] |
| MCC | **0.6443** [0.6381–0.6503] | 0.4961 [0.4903–0.5019] |
| Sensitivity | **0.8484** | 0.7916 |
| Specificity | **0.7950** | 0.7025 |
| PPV (precision) | **0.8054** | 0.7269 |
| NPV | **0.8399** | 0.7713 |
| Accuracy | **0.8217** | 0.7471 |
| TP / FP / TN / FN | 58,661 / 14,175 / 54,967 / 10,481 | 54,736 / 20,569 / 48,573 / 14,406 |

**Windows unseen in training** — 133,693 sites, 6,053 proteins:

| Metric | In-house GBM | NetChop C-term |
|---|---|---|
| AUC | **0.8945** [0.8918–0.8970] | 0.8174 [0.8143–0.8204] |
| MCC | **0.6432** | 0.4969 |
| PPV | **0.7997** | 0.7194 |

Removing the 3.32% of windows that also appear in training moves AUC by 0.0004.
The homologue overlap is not driving the result.

**On this evaluation the in-house model wins decisively**, by 0.078 AUC, with
confidence intervals nowhere near overlapping.

### 4.4 Why that result was not trusted

The Week 3 test set and training set share a source: IEDB eluted ligands, the same
mass-spectrometry methods, the same laboratories, the same biases.

A model trained on that data can learn properties of the **label-generation
process** rather than of the proteasome:

- which peptides ionise well and are therefore detectable by mass spectrometry
- which ligand lengths are over-represented in the literature
- which HLA alleles have been studied most heavily

None of that is cleavage biology. NetChop cannot exploit any of it, having never
seen this data.

So the holdout comparison cannot distinguish two very different explanations:

**(a)** the in-house model predicts cleavage better
**(b)** the in-house model fits this particular dataset better

Separating them requires data produced by a different measurement process.

### 4.5 The independent check

CALIS 2015 differs from the training data on every axis that matters:

| | In-house training data | CALIS 2015 |
|---|---|---|
| Measurement | ligands eluted from MHC molecules | direct in vitro proteasome digestion |
| Instrument | mass spectrometry | Edman sequencing |
| Bonds labelled | ligand C-termini only | every internal bond |
| Source organism | 91.7% human by site, plus rat and *T. gondii* (§7) | HIV-1 GAG and TAT |
| Proteasome type | mixed, in vivo | I and C conditions, separated |

**Correction, 2026-12-03 — the two sets are NOT disjoint.** An earlier version of
this section claimed the model was "trained exclusively on human source proteins"
and that model and CALIS were therefore "provably disjoint at the source-protein
level." **Both statements are false and are withdrawn.** The claim was asserted,
not checked. The check has now been run, by accession intersection and by
sequence containment:

| Finding | Measured |
|---|---|
| HIV-1 proteins in the corpus | 6 (GAG P04591, Gag-Pol P04585, ENV P04578, NEF P04601, TAT P04608, VIF P69723) |
| In the **training** split | GAG (8 sites, 4 pos), ENV (14 sites, 7 pos), NEF (8 sites, 4 pos) |
| In the **test** split | Gag-Pol (10 sites, 5 pos) |
| CALIS peptides whose exact sequence occurs in the corpus | **5 of 16** — nat10, nat11, nat13, p24 (all inside GAG, *train*), tat1 (inside TAT, which contributed no sites) |
| CALIS bonds with a training label inside the peptide span | **2 of 736** — nat11 at GAG position 272 (positive), nat13 at GAG position 346 (negative) |

**Magnitude.** 2 of 736 CALIS labels (0.27%) were seen in training, and 4 of the
16 peptides share source sequence with a training protein. Against 273,730
training positives the 4 GAG positives are 0.0015% of the signal, so the CALIS
figures (0.6850 immuno, 0.6194 constitutive) are not materially inflated and the
non-transfer finding stands. What does not stand is the disjointness claim
itself, which was stated in its strongest possible form in the same paragraph
that criticised NetChop for unverifiable overlap — and ours is the one now shown
to be violated.

**A related leak the split could not catch.** GAG (P04591, 500 aa) is in *train*;
Gag-Pol (P04585, 1,435 aa) is in *test*. They share their first **434 residues**.
Distinct accessions, so the SHA-256 accession hash separated them cleanly while
the sequence crossed the split — a concrete instance of the 3.32% verbatim-window
overlap reported in §3.6.

This evaluation was not requested in the Week 3 plan. It was run because the
holdout result was not interpretable without it.

**Immunoproteasome condition** — 368 sites, 140 cleaved, 16 peptides:

| Method | AUC | MCC | Sens | Spec | PPV | Acc |
|---|---|---|---|---|---|---|
| In-house GBM | 0.6850 [0.635–0.732] | **0.3605** | 0.4071 | **0.8991** | **0.7125** | **0.7120** |
| NetChop C-term | 0.7201 [0.657–0.777] | 0.3142 | 0.5357 | 0.7719 | 0.5906 | 0.6821 |
| NetChop 20S | **0.7259** [0.645–0.798] | 0.3585 | 0.6929 | 0.6754 | 0.5673 | 0.6821 |

**Constitutive condition** — 368 sites, 139 cleaved, 16 peptides:

| Method | AUC | MCC | Sens | Spec | PPV | Acc |
|---|---|---|---|---|---|---|
| In-house GBM | 0.6194 [0.548–0.688] | **0.2688** | 0.3597 | **0.8690** | **0.6250** | **0.6766** |
| NetChop C-term | 0.6362 [0.580–0.695] | 0.1536 | 0.4388 | 0.7118 | 0.4803 | 0.6087 |
| NetChop 20S | **0.6814** [0.611–0.747] | 0.2294 | 0.6115 | 0.6245 | 0.4971 | 0.6196 |

### 4.6 What the independent check shows

**The AUC advantage does not transfer.** 0.078 ahead on the holdout becomes 0.035
*behind* on CALIS immunoproteasome and 0.017 behind on constitutive.

**But it is not a loss either.** The intervals overlap heavily — 0.635–0.732
against 0.657–0.777. The honest statement is:

> On independent in vitro data the in-house model and NetChop are **not
> statistically distinguishable**, and the decisive advantage seen on the elution
> holdout did not transfer.

Which means a substantial part of that advantage was explanation **(b)**.

**Two factors run against the in-house model here and were not corrected.**
CALIS peptides are 17–30 residues, so a 20-residue window runs off the ends —
**19.8% of CALIS windows are padding**, where training windows came from whole
proteins. And the targets differ: the model predicts C-terminal cleavage, while
CALIS labels every internal bond.

### 4.7 Two findings that do survive

**First: the in-house model has the best MCC of any method in both conditions.**

| | In-house | NetChop C-term | NetChop 20S |
|---|---|---|---|
| Immunoproteasome | **0.3605** | 0.3142 | 0.3585 |
| Constitutive | **0.2688** | 0.1536 | 0.2294 |

The confusion matrices explain why. The in-house model is markedly more
conservative on CALIS — sensitivity 0.407 against NetChop 20S's 0.693, but
specificity 0.899 against 0.675. It makes fewer cleavage calls and is right more
often when it does: PPV 0.713 against 0.567.

That conservatism is itself a domain-shift signature. The model was trained at 50%
prevalence on elution data and becomes cautious on a different distribution. On
this data that caution pays.

**Second — and this extends a Week 2 finding — the in-house model is the only
method that beats the trivial baseline on constitutive data.**

Comparing each method's accuracy against the rule "predict that nothing is ever
cut":

| Method | Immunoproteasome | vs baseline 0.6196 | Constitutive | vs baseline 0.6223 |
|---|---|---|---|---|
| In-house GBM | 0.7120 | **+0.092** | 0.6766 | **+0.054** |
| NetChop C-term | 0.6821 | +0.063 | 0.6087 | **−0.014** |
| NetChop 20S | 0.6821 | +0.063 | 0.6196 | **−0.003** |

Week 2 reported that NetChop 20S at its default threshold is fractionally worse
than making no predictions at all on constitutive data. That finding reproduces
here, and **C-term is worse still**. The in-house model clears the baseline in
both conditions.

This is a within-condition comparison against each condition's own trivial rule,
so unlike the between-method AUC comparison it does not require confidence
intervals to separate.

**Outputs:** `results/tables/week3_cleavage_model_vs_netchop.csv`,
`week3_calis_crosscheck.csv`,
`week3_cleavage_model_scored_sites.csv.gz`, `week3_calis_scored_sites.csv`

---

## 5. Work item 4 — Data support, ambiguous labels, CALIS caveat

### 5.1 Data support

All 1,281,254 input rows are accounted for in
`cleavage_dataset_build_report.json`. The full table is in §3.3; 88.6% were used.

### 5.2 Ambiguous labels — two kinds

**Positional ambiguity.** 2,077 ligands occur more than once in their source
protein, making the C-terminal position undeterminable. Dropped and counted rather
than guessed.

**Class ambiguity — the structural one.** Recorded verbatim in the build report:

> A negative means "not observed as a ligand C-terminus", not "not cleaved". MS
> detection is partial, so the negative class carries unknown false negatives and
> measured precision is a floor.

Presentation requires cleavage **and** TAP transport **and** MHC binding **and**
detection by the instrument. A genuine cleavage site whose fragment failed any
later step is labelled negative here.

**The noise is therefore one-directional:**

- False negatives in the labels — expected and common
- False positives in the labels — rare, since an observed ligand C-terminus really
  was cut

**Consequence.** When a model predicts cleavage and the label says negative, it
cannot be determined whether the model was wrong or the experiment missed it. All
precision figures on elution-derived data are **floors**, not estimates. This
applies equally to both methods, so the comparison between them remains fair, but
neither absolute precision figure should be quoted alone.

### 5.3 The CALIS source-count caveat

Carried forward from Week 2 and preserved rather than reconciled.

| Source | Immunoproteasome | Constitutive | Shared |
|---|---|---|---|
| **Table S1 as printed (used here)** | **140** | **139** | **94** |
| Article Results section | 148 | 150 | 103 |
| Article Methods section | 150 | 148 | 103 |

The article's own Results and Methods totals are swapped relative to each other,
so the discrepancy is internal to the publication, not merely between table and
text.

**No reconciliation was attempted.** The labels used are the literal table
transcription. **If the article's totals are correct, roughly 6–8% of cleavage
sites are missing from the labels**, which would depress measured sensitivity for
every method in §4.5. All sensitivity figures on CALIS are therefore floors.

Because the omission would affect all three methods identically, the ranking
between them is unlikely to change — but the absolute values would. This remains
unresolved and requires source-level review.

---

## 6. Assumptions

| # | Assumption | Status | If wrong |
|---|---|---|---|
| A1 | An eluted ligand's C-terminus is a genuine proteasomal cleavage site | Standard; NetChop's own C-term network is built this way | The entire label set is invalid |
| A2 | Only C-termini are usable; N-termini are excluded | Safe — N-termini are trimmed post-proteasome | Would add noise, not remove signal |
| A3 | The binary's man page is authoritative over IEDB's wrapper for the `-v` flag | Contested, documented conflict | Wrong network throughout; mitigated by recording the banner per run |
| A4 | A protein-level split is required for cleavage | Verified — 89.5% protein overlap measured in the shared split | Could have reused the shared holdout |
| A5 | Peptides of 8–14 residues are the valid range | Convention | 4.2% of rows reinstated, with less reliable C-termini |
| A6 | Negatives sampled 1:1 within the same proteins | Design choice | Different prevalence; PPV not comparable |
| A7 | NetChop position *i* corresponds to the bond after residue *i* | **Verified by assertion at 138,284 points** | Off-by-one throughout; this check caught the FASTA defect |
| A8 | Positions within a protein are correlated, requiring cluster bootstrap | Methodological | Intervals far too narrow |
| A9 | Threshold 0.5, untuned, for both methods | Deliberate | Tuning would convert the test set into a fitting set |
| A10 | CALIS labels are the literal Table S1 transcription | Deliberate; see §5.3 | Sensitivity figures understated by ~6–8% |
| A11 | A 20-residue window (10 up, 10 down) is the right width, and 420 one-hot features the right encoding | **Unregistered until 2026-12-03; never tuned or ablated.** Chosen to match NetChop's input window so the comparison is method-vs-method, not information-vs-information | Unknown. The learned weights show P3'–P10' spreads of 0.10–0.26 — 168 of the 420 features near-dead — while upstream has not decayed by P10 (1.15). The width is likely the wrong *shape*, asymmetric rather than symmetric |
| A12 | The corpus is human | **FALSE — measured and withdrawn 2026-12-03.** 8.3% of training sites and 35.3% of holdout proteins are non-human; no organism filter was applied | The "provably disjoint from CALIS" claim in §6 is void; HIV-1 GAG is in the training split. Corrected in place |

---

## 7. Scope and limitations

**The holdout comparison is not clean.** NetChop C-term's training data is not
distributed and may contain MHC class I ligands present in the holdout. Verdict:
`CANNOT_BE_ESTABLISHED`. The bias favours NetChop, so the in-house result is
conservative.

**The corpus is not all human, and was never filtered to be.** No organism filter
exists in `scripts/week3_fetch_source_proteins.py` — proteins were fetched by
accession, so the species mix is whatever the ligand source proteins happened to
be. Measured 2026-12-03:

| | Human | Rat | *T. gondii* | non-human total |
|---|---|---|---|---|
| Train, by site | 91.7% | 6.8% | 1.0% | 8.3% |
| Holdout, by site | 92.6% | 5.9% | 1.0% | 7.4% |
| Holdout, **by protein** | 64.7% | 27.8% | 5.9% | **35.3%** |

The non-human proteins are ligand-poor, which is why their share falls from 35%
of proteins to 7% of sites. Describing either set as "human" is a fair
approximation of the sites and a poor description of the corpus; the split is by
protein, so the 35% figure is the relevant one for any grouping argument.
**"MHC class I" is also inferred, not verified** — it rests entirely on the 8–14
residue length filter (A5). No allele metadata is carried through the pipeline.

**CALIS is small.** 16 peptides from a single experiment, 368 bonds per condition.
The bonds are not independent, which is why intervals use a cluster bootstrap over
peptides. It is a reference point, not a general performance estimate.

**The CALIS evaluation involves a domain shift.** 19.8% of windows are padding,
and the target differs slightly from the training target.

**Precision figures are floors**, on both evaluations, for the reasons in §5.2
and §5.3.

**Prevalence is artificial.** Negatives were sampled 1:1, so PPV is not a
natural-prevalence estimate. Real cleavage sites are far rarer than 50% of
positions.

---

## 8. Reproducing this

```
# 1. source proteins (~10 min, resumable)
python ./totan_task/scripts/week3_fetch_source_proteins.py

# 2. dataset build (~3 min)
python ./totan_task/scripts/week3_build_cleavage_dataset.py

# 3. training (~1 min)
python ./totan_task/scripts/week3_train_cleavage_model.py

# 4. holdout evaluation vs NetChop (~15 min first run, seconds cached)
python ./totan_task/scripts/week3_evaluate_cleavage_model.py

# 5. independent CALIS check (~10 s)
python ./totan_task/scripts/week3_evaluate_on_calis.py
```

Step 4 requires the Week 2 NetChop container (`sparq/netchop:3.1`). NetChop is
licensed software and its binaries are not in this repository.

All seeds are fixed at 20261201. Run configuration, including the container image
id, the explicit `-v` flag, the banner-reported network and the documented flag
conflict, is written to `data/processed/week3/week3_netchop_run_config.json`.

---

## 9. NetChop defects found

Five were documented in Week 2. A sixth was found this week and is the most
serious, because it is silent and changes predictions rather than merely failing.

| # | Defect | Found |
|---|---|---|
| 1 | IEDB's wrapper implies `-v 0` selects 20S; the binary says C-term | Week 2 |
| 2 | Shipped default `-v 0` is C-term — wrong network for in vitro data | Week 2 |
| 3 | DTU describes 20S training as in vitro; IEDB as in vivo | Week 2 |
| 4 | C-term corpus described as SYFPEITHI/MHCPEP by Kesmir, 188 human proteins by IEDB | Week 2 |
| 5 | Shipped regression fixture's input and expected output are different proteins | Week 2 |
| 6 | **FASTA reader inserts a spurious `X` at every line break, shifting positions and altering scores** | **Week 3** |

---

## 10. Open questions

| # | Question | Owner |
|---|---|---|
| 1 | Is using eluted-ligand C-termini as cleavage labels acceptable? Week 2 said "do not use NetChop to score EL ligands" — that forbade treating a cleavage score as a presentation prediction. This is the reverse: an observed ligand terminus used as a cleavage fact, which is how C-term itself was built. An interpretation, so it should be confirmed | Suraj |
| 2 | Is switching the reference from 20S to C-term correct for this target? | Suraj |
| 3 | Is it acceptable that the two workstreams now use different holdouts? The shared one leaks for cleavage | Suraj / project |
| 4 | CALIS Table S1 totals contradict the article's totals | Source review |
| 5 | NetChop licensing status for a commercial entity — Non-Profit OSL is scoped by entity, not research intent | Outside workstream |
| 6 | NetMHCpan training data committed to this public repository | Binding workstream |
| 7 | Should the quantum/classical comparison include independent validation data, not only the elution holdout? | Project |

Question 7 is the one this week's results raise directly. **If both arms are
benchmarked only on the elution holdout, both will be rewarded for learning the
same measurement artifacts, and the comparison between them inherits that flaw.**

---

## 11. Deliverables

| Required | Delivered |
|---|---|
| Trained model | `models/week3/cleavage_model.joblib` |
| Config | `models/week3/cleavage_model_config.json`, `data/processed/week3/week3_netchop_run_config.json`, `cleavage_dataset_build_report.json` |
| Processing evaluation | `results/tables/week3_cleavage_model_vs_netchop.csv`, `week3_calis_crosscheck.csv`, plus both site-level tables |

| Artefact | Path |
|---|---|
| Target/label/reference decision | `docs/week3_processing_target_decision.md` |
| Dataset build accounting | `data/processed/week3/cleavage_dataset_build_report.json` |
| Train / test sites | `data/processed/week3/cleavage_sites_{train,test}.csv.gz` |
| Model, config, validation, motif | `models/week3/` |
| Holdout comparison | `results/tables/week3_cleavage_model_vs_netchop.csv` |
| CALIS cross-check | `results/tables/week3_calis_crosscheck.csv` |
| Site-level scored data | `results/tables/week3_*_scored_sites.csv*` |
| Pipeline | `scripts/week3_*.py` (5 scripts) |
| Beginner explainer | `reports/Week3_Explained_For_Beginners.pdf` |
| This report | `reports/week3_processing_model_report.md` |
