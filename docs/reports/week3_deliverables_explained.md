# Week 3 — Deliverables Explained

## A deliverable-by-deliverable account of the in-house classical processing model

**Workstream:** antigen processing — Totan
**Period:** 1–4 December 2026
**Document purpose:** to explain every Week 3 deliverable in full — what it is, why
it exists, how it was made, what is inside it, what it proves, what it does not
prove, and how a reviewer can check it independently.

---

## How to read this document

The Week 3 technical report answers *what was found*. This document answers *what
was built, and why each piece had to exist*.

It is organised around the **sixteen deliverables**, not around the four work
items. Each deliverable gets the same seven-part treatment:

| Part | Question it answers |
|---|---|
| **What it is** | The plain description |
| **Why it exists** | What question it answers, and what breaks without it |
| **How it was made** | Every decision taken, and the reasoning behind each |
| **What is inside it** | Field by field, column by column |
| **How to read it** | A worked example using real values from the file |
| **What it proves / does not prove** | The boundary of the claim |
| **How to check it** | What a reviewer should run or inspect to verify it |

Three pieces of analysis appear here for the first time and are not in the
technical report:

1. **§D8.5 — the learned cleavage motif**, read directly off the model's own
   coefficients and compared against known proteasome enzymology. The model
   independently rediscovered the correct chemistry.
2. **§D8.6 — a confound in that motif.** The same residue preference is also the
   MHC class I C-terminal anchor preference. This is mechanistic evidence for why
   the holdout advantage did not transfer, and it is the most important new
   finding in this document.
3. **§D12.6 — a stated caveat tested and rejected.** The technical report flags
   window padding as a factor running against the model on CALIS. Measured
   directly, padding does **not** explain the model's conservatism there. The
   caveat is real but it is not the cause.

---

## Part 0 — The chain: why there are sixteen deliverables and not three

The Friday output on the plan is three things: **trained model + config +
processing evaluation.** Sixteen artefacts exist because none of those three could
be produced directly from the inputs the plan named.

### 0.1 The inputs did not support the task as written

The plan's input line reads: *"Validated elution + cleavage data and processing
split."* All three were checked before any code was written. All three turned out
to be unusable in the form supplied.

| Input supplied | Status | Why |
|---|---|---|
| Cleavage data | **Unusable** | One dataset exists — CALIS 2015, 16 peptides, 736 labels. Too small to train on, and it is the Week 2 benchmark holdout. Training on it would destroy the only independent evaluation the processing arm has. |
| Elution data | **Usable only after transformation** | 1,189,439 train + 91,815 holdout ligands — but elution labels *presentation*, not cleavage. |
| Processing split | **Unusable** | Peptide-disjoint but not protein-disjoint. 14,384 of 16,066 holdout proteins (89.5%) also appear in training. Correct for the binding arm; leaks badly for cleavage. |

So the week's real work began one step earlier than the plan assumed: a cleavage
dataset had to be constructed before a cleavage model could be trained.

### 0.2 The dependency chain

Each deliverable is a prerequisite for the next. Removing any one of them makes
everything downstream unverifiable.

```
 D1  target / label / reference decision
         |  defines what "positive" means
         v
 D2  32,649 UniProt source proteins
         |  supplies the residues after each ligand C-terminus
         v
 D3  685,707 labelled cleavage sites, split by protein
 D4       + the row-accounting report (data support)
         |
         v
 D5  trained model  <--  D7 validation metrics (model selection)
 D6       + config  <--  D8 position weight motif (interpretability)
         |
         v
 D9  NetChop run config (the reference, and its defects)
         |
         v
 D10 holdout evaluation        D11 site-level scores
         |                           (audit trail)
         v
 D12 CALIS independent check   D13 CALIS site-level scores
         |
         v
 D14 the five pipeline scripts (reproduction)
 D15/D16 the written reports
```

### 0.3 Full deliverable register

| # | Deliverable | Path | Satisfies |
|---|---|---|---|
| D1 | Target, label and reference decision | `docs/week3_processing_target_decision.md` | Work 1 |
| D2 | Source protein corpus | `data/interim/week3/source_proteins.fasta` | Work 2 (prerequisite) |
| D3 | Labelled cleavage sites, train and test | `data/processed/week3/cleavage_sites_{train,test}.csv.gz` | Work 2 |
| D4 | Dataset build report | `data/processed/week3/cleavage_dataset_build_report.json` | Work 4 |
| D5 | **Trained model** | `models/week3/cleavage_model.joblib` | **Friday output 1** |
| D6 | **Model config** | `models/week3/cleavage_model_config.json` | **Friday output 2** |
| D7 | Validation metrics | `models/week3/validation_metrics.csv` | Work 2 |
| D8 | Position weight motif | `models/week3/logreg_position_weights.csv` | Work 2 |
| D9 | NetChop run config | `data/processed/week3/week3_netchop_run_config.json` | Work 1 / Work 3 |
| D10 | **Holdout evaluation** | `results/tables/week3_cleavage_model_vs_netchop.csv` | **Friday output 3** |
| D11 | Holdout site-level scores | `results/tables/week3_cleavage_model_scored_sites.csv.gz` | Work 3 |
| D12 | CALIS independent check | `results/tables/week3_calis_crosscheck.csv` | Work 3 (unrequested) |
| D13 | CALIS site-level scores | `results/tables/week3_calis_scored_sites.csv` | Work 3 |
| D14 | Pipeline | `scripts/week3_*.py` (5 files) | Reproduction |
| D15 | Technical report | `reports/Week3_Processing_Model_Report.pdf` | Work 1–4 |
| D16 | Beginner explainer | `reports/Week3_Explained_For_Beginners.pdf` | Communication |

---

# D1 — Target, label and reference decision

**Path:** `docs/week3_processing_target_decision.md`

## D1.1 What it is

A written decision record fixing three things before any code ran: what the model
predicts, what counts as a positive and a negative, and which tool it is measured
against.

## D1.2 Why it exists

Work item 1 says *"confirm the processing prediction target, labels and
reference-tool choice."* The word is **confirm**, which implies something already
decided. Nothing was. The plan named a cleavage dataset that cannot train a model
and a reference tool with two selectable networks that answer different questions.

Without this document, three later things become unauditable:

- Every number in D10 and D12 depends on what "positive" means. If that definition
  is not written down before the numbers are produced, it can be adjusted
  afterwards to suit them.
- The reference changed from Week 2's choice. An undocumented change of yardstick
  mid-project is indistinguishable from choosing the yardstick that flatters the
  result.
- The independence rule on the plan says each owner runs their own data and
  evaluation. That only works if each owner's definitions are legible to the
  others.

## D1.3 How it was made — the three decisions

### Decision 1: the target

> **C-terminal proteasomal cleavage.** Given a position in a source protein, does
> the proteasome cut the bond immediately after it?

The justification is physical, not statistical. An eluted ligand exists **only
because** the proteasome severed the bond at its C-terminus. The peptide could not
have been presented otherwise. That is an observation about a cut, not an
inference.

**Why only the C-terminus.** The journey of a presented peptide is:

```
protein --[proteasome]--> fragment --[aminopeptidases trim N-term]--> ligand
       --[TAP transport]--> --[MHC binding]--> --[cell surface]--> detected by MS
```

The proteasome makes the C-terminal cut, and that end is **not** trimmed
afterwards. The N-terminus is: aminopeptidases in the cytosol and ER shave
residues off the front. So the N-terminus of an observed ligand tells you where
the trimming stopped, not where the proteasome cut. Treating it as cleavage
evidence would inject systematic noise.

This is the same construction NetChop's own C-term network was built on, which
means the model and its reference share a label definition. That is deliberate —
it removes "they were measuring different things" as an explanation for any
difference between them.

### Decision 2: the labels

| Label | Definition | Epistemic status |
|---|---|---|
| **Positive** | Position of the last residue of an eluted ligand, located in its UniProt source protein | **Observation.** The bond was cut. |
| **Negative** | Position in the same proteins not observed as a ligand C-terminus | **Absence of evidence.** Not a measurement of "no cut." |

The asymmetry between those two rows is the single most important caveat in the
whole week, and it is dealt with at length in D4.3.

### Decision 3: the reference tool

**NetChop 3.1, C-term network (`-v 0`), threshold 0.5** — a deliberate change from
Week 2, which used 20S.

| | Week 2 | Week 3 |
|---|---|---|
| Target | every internal bond, in vitro digestion | C-terminal cleavage from eluted ligands |
| Label source | CALIS synthetic peptide digestion | IEDB ligands mapped to source proteins |
| Matching NetChop network | 20S | **C-term** |

The target changed, so the yardstick changed. Scoring a C-terminal-cleavage model
against the 20S network would compare it to a tool built for a different question
and would understate the reference unfairly.

**The cost of the switch, recorded rather than hidden.** Week 2 established that
C-term's training corpus is undisclosed and described in two incompatible ways:

- Kesmir et al. 2002 say SYFPEITHI and MHCPEP — both of which contain MHC class I
  ligands.
- IEDB says ligands from 188 human proteins.

The Week 3 holdout is **predominantly, not exclusively, human** MHC class I
ligands — 92.6% of holdout sites sit in human proteins, but only 64.7% of holdout
*proteins* do, the rest being mostly rat and *Toxoplasma gondii*. (Corrected
2026-12-03: an earlier version of this sentence said "human," which was asserted
rather than measured. No organism filter was ever applied.) **If the first
description is correct, some holdout sites are probably inside C-term's training
data.** Week 2's verdict is carried forward unchanged: `CANNOT_BE_ESTABLISHED`.

**This bias runs one direction only, which is what makes it tolerable.** If the
reference has seen some of the test data, the reference is advantaged. Any margin
the in-house model shows is therefore **conservative** — a floor, not a ceiling.
A bias in the other direction would have been disqualifying.

### Why NetCTLpan was ruled out again

The plan lists NetCTLpan as an option. It is structurally unable to answer this
question, for the same reason as in Week 2:

NetCTLpan's cleavage component **is** the NetChop C-term network, already combined
by weighted average with TAP transport efficiency and MHC binding affinity. No
parameter setting separates the three. Asking NetCTLpan about cleavage returns an
answer contaminated by two other biological steps.

It remains the correct tool for a different question — predicting presented
epitopes, evaluated against epitope labels. That question is not this workstream's.

## D1.4 What this deliverable proves

That the definitions were fixed **before** the results existed. The file's
modification timestamp (1 December, 10:04) precedes the dataset build (10:19),
the model (10:22) and both evaluations (10:55, 11:03).

## D1.5 What it does not prove

That the definitions are *right*. Three of them are interpretations and are logged
as open questions for Suraj:

1. Is using eluted-ligand C-termini as cleavage labels acceptable?
2. Is switching the reference from 20S to C-term correct for this target?
3. Is it acceptable that the two workstreams now use different holdouts?

A decision recorded by one person is a decision, not a confirmation. Work item 1
is **documented but not closed.**

## D1.6 How to check it

Read it against §2 of the technical report, and check the file timestamps against
the artefacts downstream of it.

---

# D2 — Source protein corpus

**Paths:** `data/interim/week3/source_proteins.fasta` (26.8 MB, 32,649 sequences),
`source_protein_accessions.txt`, `source_proteins_fetch_state.json`

## D2.1 What it is

The full amino-acid sequence of every human protein that an IEDB eluted ligand was
reported to come from, in FASTA format.

## D2.2 Why it exists

This is the deliverable most likely to be dismissed as plumbing, and it is
load-bearing.

A ligand C-terminus can only be scored using the residues **around** it — ten
before and ten after. IEDB supplies the ligand (say, 9 residues) and an accession
number. It does not supply the residues that follow the ligand in the parent
protein. Those exist only in the protein sequence.

Without this corpus:

- There is no window to encode, so no features, so no model.
- There is nowhere to draw negatives from, so no negative class.
- There is no way to tell whether a ligand ends at the protein's own C-terminus —
  a position nothing cut, which must be excluded.
- NetChop cannot be run, because NetChop scores proteins, not peptides.

## D2.3 How it was made

32,656 distinct UniProt accessions were required.

### The first attempt failed completely

The `/uniprotkb/stream` endpoint was used with queries of the form
`accession:X OR accession:Y OR ...` at 150 accessions per batch.

Failure cascade:

1. The constructed URL exceeded the server's length limit.
2. Every batch returned **HTTP 400**.
3. The automatic retry logic re-sent each failed batch.
4. The volume of retries triggered **HTTP 429** rate limiting.
5. Final yield: **0 of 32,656**.

Worth noting as a process matter: the failure was total and loud. A partial,
silent failure — some proteins fetched, some quietly missing — would have been far
more dangerous, because the dataset would have been built from whatever arrived.

### The rewrite

Switched to `/uniprotkb/accessions`, which accepts an explicit accession list
rather than a constructed boolean query.

| Parameter | Value | Reasoning |
|---|---|---|
| Endpoint | `/uniprotkb/accessions` | Takes a list; no query string to overflow |
| Batch size | 100 | ~1.1 kB of URL — comfortably inside the limit, with margin |
| Pacing | 1.0 s between requests | UniProt returns 429 under sustained fast polling |
| Rate limiting | `Retry-After` honoured, exponential backoff capped at 120 s | Co-operates with the server rather than fighting it |
| Attempts | 6 per batch | Tolerates transient failures without masking real ones |
| Resumability | Reads back the FASTA, skips what it already holds | A 10-minute job that cannot be resumed gets abandoned |
| User-Agent | `cleavage-benchmark-pipeline/1.0 (academic use)` | Identifies the client; no personal details sent |

**Smoke-tested on 100 accessions — 100 returned — before the full run.** This is
the step that was missing the first time.

### Result

| | |
|---|---|
| Accessions required | 32,656 |
| Retrieved | **32,649** |
| Coverage | **99.98%** |
| Failures | 7 |

The 7 failures are obsolete, demerged or deleted UniProt entries — accessions that
existed when the IEDB record was deposited and no longer resolve. Ligands from
them are dropped at the mapping step and counted there as
`dropped_protein_not_retrieved: 20`.

## D2.4 What is inside it

Standard FASTA. One header line per protein beginning `>`, followed by the
sequence. Sequences are stored unwrapped — one protein per line — which later
turned out to matter enormously (see D9.4).

`source_proteins_fetch_state.json` records the run: accessions requested,
retrieved, failed, and the failing identifiers.

## D2.5 What it proves

That 99.98% of the ligand corpus could be placed in its genomic context, so the
dataset in D3 is built on near-complete coverage rather than a convenience sample.

## D2.6 What it does not prove

That IEDB's accession assignments are correct. 4,571 ligands were later found not
to occur in the protein IEDB attributes them to — usually because IEDB holds a
different isoform or an older sequence version than UniProt currently serves.
Those are dropped, not repaired.

## D2.7 How to check it

```
grep -c '^>' data/interim/week3/source_proteins.fasta     # expect 32649
cat data/interim/week3/source_proteins_fetch_state.json   # the 7 failures
```

---

# D3 — Labelled cleavage sites, train and test

**Paths:** `data/processed/week3/cleavage_sites_train.csv.gz` (547,423 rows),
`cleavage_sites_test.csv.gz` (138,284 rows)

## D3.1 What it is

The dataset. 685,707 labelled positions across 30,569 proteins, each represented
by the 20 residues around it and a binary label, pre-split into train and test.

## D3.2 Why it exists

Because the plan's cleavage dataset — CALIS, 16 peptides — cannot train anything,
and the plan's elution dataset labels the wrong thing. This is the bridge between
them: elution data at elution scale, transformed into cleavage labels.

## D3.3 How it was made — part 1: why the shared split could not be used

Measured directly, before anything was built:

```
train proteins   : 30,488        train peptides   : 391,240
holdout proteins : 16,066        holdout peptides :  54,579
shared proteins  : 14,384        shared peptides  :       0
                   (89.5%)                          (0.0%)
```

**The shared split is peptide-disjoint but not protein-disjoint.**

**For the binding arm this is correct.** Binding is a property of the peptide–MHC
pair. No test peptide was seen in training, so the binding evaluation is clean.

**For a cleavage model it leaks badly.** The cleavage model never sees a peptide.
It reads a 20-residue window around a position in a protein. With 89.5% of test
proteins also present in training, the model can memorise cut sites in proteins it
already knows instead of learning cleavage specificity.

The concrete failure: two ligands from the same region of one protein produce
near-identical overlapping windows. Under a peptide-level split they can land on
opposite sides. The model then "predicts" a test window it has effectively already
been shown.

A processing-specific split was therefore built, grouped by **source protein**.
This is forced by the nature of the target, not a disagreement with the binding
arm — and it is explicitly permitted by the plan's own independence rule, which
says each owner runs their own data and split.

## D3.4 How it was made — part 2: the filter chain

1,281,254 elution rows were processed through seven filters. Every row is
accounted for.

| Step | Rule | Dropped | Why this filter exists |
|---|---|---|---|
| 1 | `qualitative_measure` must begin "Positive" | 22,999 | A negative elution result means the peptide was tested and **not** found presented. That is not evidence about cleavage in either direction — the peptide may have been cut correctly and failed a later step. |
| 2 | Peptide length 8–14 | 53,861 | 8–14 is the canonical MHC class I range. Longer IEDB entries are frequently class II contamination or incompletely trimmed material, whose C-termini are not reliable proteasome products. |
| 3 | Must carry a `UNIPROT:` accession | 49,560 | No accession means no parent protein, so no window can be built. |
| 4 | Source protein must have been retrieved | 20 | The seven dead accessions from D2. |
| 5 | Peptide must be found in the protein by exact substring match | 4,571 | Usually an isoform or sequence-version mismatch between IEDB and current UniProt. The position cannot be trusted. |
| 6 | Must occur **exactly once** in the protein | 2,077 | **This is the ambiguous-label case the brief asks about.** See below. |
| 7 | Must not end at the protein's own C-terminus | 12,509 | A ligand ending where the protein ends was not cut there by anything. That is simply where the protein stops. Including it would teach the model that protein ends are cleavage sites. |
| | **Mapped successfully** | **1,135,657 (88.6%)** | |

### Step 6 in detail — the ambiguous labels

If a ligand occurs twice in its source protein, its C-terminal position **cannot be
determined**. The peptide is real, the cleavage happened, but which of the two
positions it happened at is unknown.

Three options were available:

| Option | Consequence |
|---|---|
| Pick the first occurrence | Injects a fabricated label roughly half the time |
| Include both | Creates one guaranteed false positive per peptide |
| **Drop and count** | Loses 2,077 ligands (0.16% of input) |

The third was chosen. 2,077 ligands out of 1,281,254 is a negligible loss; a
fabricated label is not negligible, because it is indistinguishable from a real one
downstream and would be learned as truth.

## D3.5 How it was made — part 3: negative sampling

Negatives are drawn from other positions **inside the same proteins**, at a 1:1
ratio to positives.

**Same-protein sampling is a deliberate control, not a convenience.** Proteins
differ in amino-acid composition. If negatives came from different proteins than
positives, the model could separate the two classes on protein composition
alone — "this looks like a membrane protein, membrane proteins are over-represented
among positives" — and score well while learning nothing whatsoever about
cleavage. Keeping both classes inside the same proteins removes that shortcut
entirely.

**Recorded caveat, verbatim from the build report:**

> Negatives are sampled at a fixed ratio, so prevalence is artificial by
> construction and PPV is not a natural-prevalence estimate.

Real cleavage sites are far rarer than 50% of positions. Every precision figure in
this week's work is a figure at 50% prevalence, not a figure in nature.

## D3.6 How it was made — part 4: window encoding

| Parameter | Value |
|---|---|
| Upstream residues | 10 (positions P10 … P1) |
| Downstream residues | 10 (positions P1' … P10') |
| Total window | 20 residues |
| Pad symbol | `X`, where the window runs off a protein end |

The naming follows standard protease nomenclature: **P1 is the residue immediately
before the bond** (the one being cut after), **P1' is the residue immediately
after**. The bond sits between P1 and P1'. This convention matters when reading D8.

## D3.7 How it was made — part 5: the split

| Parameter | Value |
|---|---|
| Method | Stable SHA-256 hash of the UniProt accession |
| Test fraction | 0.20 |
| Seed | 20261201 |

A hash was used rather than a random shuffle so the split is **deterministic and
protein-addressable**: the same accession always lands in the same side, on any
machine, in any run order, without storing a manifest.

| | Positives | Negatives | Proteins |
|---|---|---|---|
| Train | 273,730 | 273,693 | 24,503 |
| Test | 69,142 | 69,142 | 6,066 |
| **Shared proteins** | | | **0** |

**The zero was verified after the build, not assumed.** A split rule can be
correct and the implementation still wrong.

### The residual leak that protein-level splitting cannot catch

**4,416 of 138,284 test windows (3.21%) appear verbatim in the training set.**

These are identical 20-residue spans occurring in *different* proteins —
homologues, paralogues and shared structural domains. Protein-level splitting
cannot prevent this, because the proteins genuinely are different; it is the
sequence that repeats.

Rather than remove them or ignore them, **all results are reported twice**: on all
test sites, and on the subset whose exact window never appears in training. If the
two agree, the overlap is not driving the result. They agree to within 0.0004 AUC.

## D3.8 What is inside it

| Column | Type | Meaning |
|---|---|---|
| `accession` | string | UniProt accession of the source protein |
| `position` | int | 1-based position of the residue **before** the bond (P1) |
| `window` | string | 20 residues, P10→P10', `X`-padded at protein ends |
| `label` | 0/1 | 1 = observed ligand C-terminus; 0 = not observed as one |
| `split` | string | `train` or `test` |
| `protein_length` | int | Length of the source protein |
| `n_positives_in_protein` | int | How many positives that protein contributes |

The last two columns exist for diagnosis, not for modelling. They are not features.
`n_positives_in_protein` lets a reviewer check whether results are dominated by a
handful of heavily-sampled proteins; `protein_length` lets padding effects be
isolated.

## D3.9 How to read it — a worked example

```
accession,position,window,label,split,protein_length,n_positives_in_protein
P40259,12,RLALSPVPSHWMVALLLLLS,1,train,229,30
```

Read as: in protein P40259 (229 residues long, contributing 30 positives), the
bond after position 12 **was cut**. The window spans positions 2–21. Splitting it
at the bond:

```
P10 .......... P1 | P1' .......... P10'
R L A L S P V P S H | W M V A L L L L L S
                   ^
                   bond after position 12 (residue H)
```

So P1 = H, P1' = W. The model sees exactly those 20 letters and nothing else — no
protein identity, no length, no position number.

## D3.10 What it proves

That a cleavage dataset of trainable scale can be derived from elution data with
every input row accounted for and no leakage at the protein level.

## D3.11 What it does not prove

That the negatives are negatives. This is the structural limitation of the whole
dataset and is treated fully in D4.3.

## D3.12 How to check it

```
# protein disjointness
python - <<'PY'
import gzip, csv
def accs(p):
    with gzip.open(p,'rt') as f: return {r['accession'] for r in csv.DictReader(f)}
tr = accs('data/processed/week3/cleavage_sites_train.csv.gz')
te = accs('data/processed/week3/cleavage_sites_test.csv.gz')
print(len(tr), len(te), 'shared:', len(tr & te))
PY
```

Expect `24503 6066 shared: 0`.

---

# D4 — Dataset build report

**Path:** `data/processed/week3/cleavage_dataset_build_report.json`

## D4.1 What it is

A machine-readable record of every parameter and every dropped row in the dataset
build.

## D4.2 Why it exists

This deliverable **is** work item 4 — *"document data support, ambiguous labels and
the CALIS source-count caveat."*

It also serves a second purpose. A dataset without a build report cannot be
audited, only trusted. The specific thing it makes checkable is **whether the
filters were chosen before or after seeing their effect on the results.** The
report is written by the build script at build time, so the parameters it records
are the parameters that produced the files.

## D4.3 What is inside it — the structural caveat in full

The report carries this sentence verbatim:

> A negative means "not observed as a ligand C-terminus", not "not cleaved". MS
> detection is partial, so the negative class carries unknown false negatives and
> measured precision is a floor.

This deserves unpacking, because it governs how every precision figure in the week
may be quoted.

**For a peptide to appear in the elution data, four things must all happen:**

```
1. the proteasome must cut at that position        <- what we are trying to predict
2. TAP must transport the fragment into the ER     <- selective
3. an MHC class I molecule must bind it            <- highly selective
4. the mass spectrometer must detect it            <- partial, biased by ionisability
```

A genuine cleavage site whose fragment failed step 2, 3 or 4 is labelled
**negative** in this dataset. The cut happened; nothing recorded it.

**So the label noise is one-directional:**

| Error type | Frequency | Why |
|---|---|---|
| False negatives | **Expected and common** | Three selective filters and one partial detector sit between the cut and the record |
| False positives | **Rare** | An observed ligand C-terminus really was cut — that is a physical requirement of its existence |

**The consequence for interpretation.** When a model predicts cleavage and the
label says negative, it is **not determinable** whether the model was wrong or the
experiment missed it. Therefore:

> All precision figures on elution-derived data are **floors, not estimates.**

**Why the comparison is still fair.** The noise is in the labels, and both methods
are scored against the same labels. NetChop is penalised identically for the same
unobserved cuts. So the *difference* between the methods remains interpretable even
though neither *absolute* precision figure should be quoted alone.

## D4.4 The full contents

| Key | Content |
|---|---|
| `generated_utc` | `2026-12-01T09:19:52+00:00` |
| `target` | C-terminal proteasomal cleavage |
| `positive_definition` | Position of the last residue of an eluted ligand, located in its UniProt source protein |
| `negative_definition` | Position in the same proteins not observed as a ligand C-terminus |
| `negative_caveat` | The paragraph quoted in D4.3 |
| `window` | upstream 10, downstream 10, total 20, pad `X` |
| `peptide_length_filter` | [8, 14] |
| `negatives_per_positive` | 1 |
| `class_balance_note` | Prevalence is artificial; PPV is not a natural-prevalence estimate |
| `split` | SHA-256 of accession, test fraction 0.20, seed 20261201, with rationale |
| `row_accounting` | All eight counts from D3.4 |
| `output_counts` | Train/test positives, negatives and protein counts |

## D4.5 What it proves

Complete data support. All 1,281,254 input rows are accounted for: 1,135,657 used
and 145,597 dropped with a reason attached to each.

## D4.6 What it does not prove

That the filters are optimal. Step 2's 8–14 range is a convention; widening it
would reinstate 53,861 rows with less reliable C-termini. That trade-off is
recorded as assumption A5, not resolved.

---

# D5 — The trained model

**Path:** `models/week3/cleavage_model.joblib` (18.1 MB)
**Status:** Friday output, item 1 of 3

## D5.1 What it is

A gradient-boosted decision-tree ensemble that takes a 20-residue window and
returns a probability that the bond at its centre is a proteasomal cleavage site.

## D5.2 Why it exists

It is the baseline the quantum arm will be measured against. That purpose shapes
every design decision below: the model's job is not to be as strong as possible,
it is to be a **fair and legible** classical reference.

## D5.3 How it was made — features

One-hot encoding over the 21-symbol alphabet `ACDEFGHIKLMNPQRSTVWYX`:

```
20 window positions  x  21 symbols  =  420 binary features
```

Each window becomes a 420-length vector with exactly 20 ones — one per position,
marking which residue sits there.

**What the model is deliberately denied:**

- No evolutionary profiles (no PSSMs, no conservation scores)
- No structural information (no secondary structure, no solvent accessibility)
- No physicochemical descriptors (no hydrophobicity scales, no volume, no charge)
- No protein identity, length or position index
- No wider protein context beyond the 20-residue window

**This is the point.** NetChop reads the entire protein; the in-house model sees
20 residues of it. The model is given strictly **less** information than its
reference. If it still wins, the win cannot be attributed to richer input.

A side effect worth stating: because the encoding is pure identity with no
chemistry supplied, any chemistry the model exhibits had to be **learned from the
data**. That is what makes D8 interpretable as evidence.

## D5.4 How it was made — the validation split

Carved out of the training set, by protein again, fraction 0.15, same seed:

| | Rows | Proteins |
|---|---|---|
| Fit | 469,365 | 20,923 |
| Validation | 78,058 | 3,580 |

Grouping by protein here matters as much as it did for the test split. A
window-level validation split would leak across overlapping windows and the early
stopping decision would be made against a contaminated signal — the model would be
told to keep training long after it had stopped generalising.

**The test set was not touched at this stage.** Every choice below — which model,
how many iterations — was made against validation data only.

## D5.5 How it was made — two candidates, one selected

Two models were trained and the better one on validation was kept.

| Model | AUC | MCC | Sens | Spec | PPV | NPV | Accuracy |
|---|---|---|---|---|---|---|---|
| **Gradient boosting** | **0.8935** | **0.6372** | 0.8430 | 0.7933 | 0.8031 | 0.8348 | 0.8182 |
| Logistic regression | 0.8716 | 0.5987 | 0.8402 | 0.7564 | 0.7752 | 0.8256 | 0.7983 |

**Why both were trained rather than just the stronger one.** They answer different
questions.

- Logistic regression is **linear and additive**: each residue at each position
  contributes a fixed weight, independent of the others. Its coefficients are
  directly readable as a motif (D8).
- Gradient boosting captures **interactions** — "Y at P1 matters more when P2 is
  small" — which a linear model structurally cannot express.

The 0.022 AUC gap between them is the measurable value of those interactions. It
is small, which is itself informative: cleavage specificity is largely additive
per-position, with a modest interaction component.

Logistic regression's weights are exported regardless of selection, because a
boosted ensemble of 2,519 trees cannot produce a readable motif and the motif is
worth more for scientific checking than for prediction.

## D5.6 How it was made — hyperparameters, and a correction

| Parameter | Value |
|---|---|
| `learning_rate` | 0.08 |
| `num_leaves` | 63 |
| `min_child_samples` | 40 |
| `subsample` | 0.9, every iteration |
| `colsample_bytree` | 0.8 |
| `n_estimators` ceiling | 4,000 |
| **Stopped at iteration** | **2,519** (early stopping, patience 40) |

### The correction made during training

The first configuration capped `n_estimators` at 600. The run completed and
reported `best_iteration = 600` — **exactly the ceiling.**

That is a tell, not a result. If early stopping had fired, `best_iteration` would
sit strictly below the ceiling. Landing exactly on it means the model was still
improving when training was cut off, and the reported performance was an artefact
of where the budget ran out.

The ceiling was raised to 4,000. The model converged naturally at 2,519, and
validation AUC improved from **0.8898 to 0.8935**.

**The general lesson, now written into the script as a comment:** `n_estimators`
is a bound the model should never reach, not a target it hits. A run that terminates
at its own ceiling has not finished; it has been interrupted.

This matters beyond the 0.0037 AUC. Had the 600-iteration model been shipped, the
comparison against NetChop would have been conducted with a deliberately weakened
baseline — and since the whole purpose of this model is to be the yardstick for the
quantum arm, a weak yardstick would have flattered the quantum result later.

## D5.7 How it was made — the threshold

**Left at 0.5. Explicitly not tuned.**

Tuning the threshold on validation and reporting on test would still be a fitted
choice, and it would make the comparison against NetChop meaningless: a tuned
in-house threshold against NetChop's factory default is not a comparison of
methods, it is a comparison of one tuned system against one untuned one.

Both methods are therefore evaluated **at their own factory settings.** AUC, which
is threshold-independent, is reported alongside MCC, which is not — so a reader
can separate ranking quality from decision quality.

## D5.8 What is inside the file

A joblib bundle containing four keys:

| Key | Content |
|---|---|
| `model` | The fitted LightGBM classifier |
| `alphabet` | `ACDEFGHIKLMNPQRSTVWYX` |
| `n_symbols` | 21 |
| `kind` | `gradient_boosting` |

The alphabet is stored **with** the model rather than hard-coded in the scoring
script. If the two ever disagreed, every feature index would shift silently and
the model would produce confident nonsense. Bundling them makes that impossible.

## D5.9 What it proves

A classical processing model exists, trained on its own protein-disjoint split,
with model selection and stopping decided on validation data that the test set
never touched.

## D5.10 What it does not prove

That it predicts cleavage better than NetChop in general. It predicts **this
dataset** better. The distinction is the whole substance of D12.

## D5.11 How to load and use it

```python
import joblib, numpy as np
from scipy import sparse

b = joblib.load("models/week3/cleavage_model.joblib")
model, alphabet, n_sym = b["model"], b["alphabet"], b["n_symbols"]
idx = {a: i for i, a in enumerate(alphabet)}

def encode(windows):
    n, w = len(windows), len(windows[0])
    indptr = np.arange(n + 1, dtype=np.int64) * w
    indices = np.array([p * n_sym + idx.get(c, idx["X"])
                        for win in windows for p, c in enumerate(win)],
                       dtype=np.int32)
    return sparse.csr_matrix((np.ones(n * w, dtype=np.float32), indices, indptr),
                             shape=(n, w * n_sym))

print(model.predict_proba(encode(["DRRFGIQAQMVTTDFQKIFP"]))[:, 1])
```

Expected output: approximately `0.954`.

---

# D6 — Model config

**Path:** `models/week3/cleavage_model_config.json`
**Status:** Friday output, item 2 of 3

## D6.1 What it is

Every parameter that produced D5, in one JSON file.

## D6.2 Why it exists

The Friday output names "config" as a separate deliverable from the model, which is
correct: a `.joblib` is an opaque binary. Without a config, the model is a black box
even to the person who trained it a month later.

More specifically, the config makes three claims checkable **without running
anything**:

1. That the threshold was 0.5 and untuned — the `note` field says so in words.
2. That model selection was made on validation, not test — both candidates' full
   metrics are recorded, so the selection is re-derivable.
3. That the gradient booster converged rather than hit its ceiling —
   `best_iteration: 2519` against `n_estimators_ceiling: 4000`.

That third field is the one a reviewer should check first, because of D5.6. It is
recorded precisely so the mistake cannot recur silently.

## D6.3 What is inside it

| Field | Value |
|---|---|
| `generated_utc` | `2026-12-01T09:22:24+00:00` |
| `target` | C-terminal proteasomal cleavage |
| `selected_model` | `gradient_boosting` |
| `candidates` | `[logistic_regression, gradient_boosting]` |
| `features` | one-hot, alphabet, 20 residues, 420 features |
| `logistic_regression` | C 1.0, lbfgs, max_iter 400 |
| `gradient_boosting` | All six hyperparameters plus `best_iteration: 2519` |
| `validation_split` | By protein, SHA-256 of accession, 0.15, seed 20261201 |
| `validation_metrics` | Full metrics for **both** candidates |
| `threshold` | 0.5 |
| `note` | The untuned-threshold statement, in full prose |

## D6.4 What it proves

Reproducibility of the model, and that the two claims most open to abuse —
threshold tuning and selection on test — are foreclosed in writing by a file
generated at training time.

## D6.5 What it does not prove

That the hyperparameters are optimal. No hyperparameter search was run. The values
are standard LightGBM defaults lightly adjusted for a wide sparse binary feature
matrix. A search would likely gain a little AUC and would need its own held-out
budget to stay honest.

---

# D7 — Validation metrics

**Path:** `models/week3/validation_metrics.csv`

## D7.1 What it is

The eight-metric comparison of logistic regression against gradient boosting on
the 78,058 validation rows, with raw confusion-matrix counts.

## D7.2 Why it exists

To make model selection auditable. A config that merely says
`selected_model: gradient_boosting` asserts a conclusion. This file shows the
evidence, including the losing candidate.

Keeping the loser is the point. A file that records only the winner cannot
distinguish "GBM was better" from "GBM was the only thing tried."

## D7.3 What is inside it

| model | auc | mcc | sens | spec | ppv | npv | acc | tp | fp | tn | fn |
|---|---|---|---|---|---|---|---|---|---|---|---|
| logistic_regression | 0.8716 | 0.5987 | 0.8402 | 0.7564 | 0.7752 | 0.8256 | 0.7983 | 32,793 | 9,508 | 29,521 | 6,236 |
| gradient_boosting | 0.8935 | 0.6372 | 0.8430 | 0.7933 | 0.8031 | 0.8348 | 0.8182 | 32,903 | 8,066 | 30,963 | 6,126 |

## D7.4 How to read it

The raw counts are more informative than the ratios here. Comparing the two rows:

- **True positives barely move**: 32,793 → 32,903 (+110). Both models find
  essentially the same cleavage sites.
- **False positives fall sharply**: 9,508 → 8,066 (**−1,442, a 15% reduction**).

So gradient boosting's entire advantage is **fewer false alarms at the same recall.**
It is not finding more cleavage sites; it is making fewer mistakes about
non-sites.

That is exactly the signature of a model exploiting position interactions. The
clear-cut positives — hydrophobic P1, strong context — are found by both. The
difference is in the ambiguous negatives, where the decision depends on
combinations of positions rather than any single residue.

## D7.5 What it proves

That the selection was made on evidence, that both candidates were genuinely
trained, and that the margin is real but modest (0.022 AUC).

## D7.6 What it does not prove

Anything about test performance. These are validation numbers, used for selection
only. Quoting them as results would be the error the whole split structure exists
to prevent.

---

# D8 — Position weight motif

**Path:** `models/week3/logreg_position_weights.csv` (420 rows)

## D8.1 What it is

The logistic regression's coefficients, laid out as one weight per
(position, residue) pair. 20 positions × 21 symbols = 420 rows.

## D8.2 Why it exists

The selected model is an ensemble of 2,519 trees. It predicts well and explains
nothing. This file is the scientific check that the ensemble cannot provide.

It answers a question that no accuracy metric can: **did the model learn proteasome
chemistry, or did it learn something else that happens to correlate with the
labels?**

A model can reach AUC 0.89 by learning a real biological rule or by learning a
dataset artefact. Both look identical in a metrics table. They look completely
different in a weight matrix, because the weight matrix can be compared against
forty years of published enzymology.

**This deliverable is the reason the most important caveat in Week 3 can be stated
mechanistically rather than as a worry.**

## D8.3 What is inside it

| Column | Meaning |
|---|---|
| `position_label` | `P10`…`P1` (before the bond), `P1'`…`P10'` (after) |
| `offset_from_bond` | −10 to −1, then +1 to +10 |
| `residue` | One of `ACDEFGHIKLMNPQRSTVWYX` |
| `weight` | Logistic regression coefficient. Positive pushes toward "cleaved". |

## D8.4 How to read it

A weight is a log-odds contribution. Positive means that residue at that position
makes cleavage more likely; the magnitude says how much. Because the encoding is
one-hot with no chemistry supplied, a weight reflects **only** what the data
taught.

## D8.5 What the model learned — the motif

### Which positions carry information

Taking the spread (max weight − min weight) at each position as a measure of how
much that position matters:

| Position | Spread | |
|---|---|---|
| P10 | 1.15 | `#########` |
| P9 | 1.97 | `###############` |
| P8 | 2.30 | `##################` |
| P7 | 1.77 | `##############` |
| P6 | 2.10 | `################` |
| P5 | 1.84 | `##############` |
| P4 | 1.89 | `###############` |
| P3 | 1.86 | `##############` |
| P2 | 1.78 | `##############` |
| **P1** | **4.65** | `#####################################` |
| P1' | 0.84 | `######` |
| P2' | 0.60 | `####` |
| P3' | 0.22 | `#` |
| P4' | 0.16 | `#` |
| P5' | 0.26 | `##` |
| P6' | 0.11 | |
| P7' | 0.18 | `#` |
| P8' | 0.13 | `#` |
| P9' | 0.10 | |
| P10' | 0.26 | `##` |

**P1 dominates — twice the spread of any other position.** Information falls away
sharply after the bond: P3' onward is essentially noise.

### What P1 prefers

| Favours cleavage | Weight | | Disfavours cleavage | Weight |
|---|---|---|---|---|
| **Y** tyrosine | +2.51 | | **D** aspartate | −2.14 |
| **W** tryptophan | +2.16 | | **C** cysteine | −1.79 |
| **F** phenylalanine | +2.02 | | **S** serine | −1.75 |
| **L** leucine | +1.87 | | **E** glutamate | −1.67 |
| **M** methionine | +1.34 | | **G** glycine | −1.66 |
| **V** valine | +1.12 | | | |

### This is textbook proteasome chemistry, rediscovered from nothing

The model was given 420 binary indicators and no chemical information whatsoever.
What it produced is the known specificity of the proteasome's catalytic subunits:

| Finding in the weights | Established enzymology |
|---|---|
| P1 dominates all other positions | Protease specificity is concentrated at P1, the residue occupying the S1 catalytic pocket |
| Y, W, F, L, M, V strongly favoured at P1 | **Chymotrypsin-like activity of the β5 subunit** — cleaves after large hydrophobic and aromatic residues |
| D and E strongly disfavoured at P1 | Acidic P1 residues are the **caspase-like β1** preference, which is the minority activity and under-represented among MHC ligands |
| G and S disfavoured at P1 | Small residues fill the S1 pocket poorly |
| P disfavoured at P1' (−0.43) and P2' (−0.30) | **Proline's rigid ring sterically blocks the catalytic site** — a long-established constraint across proteases |
| R and K mildly favoured at P1' (+0.38, +0.27) | Consistent with trypsin-like β2 contributions in the surrounding sequence |
| Downstream positions near-silent | For C-terminal cleavage from ligands, the fragment released downstream carries little constraint |

**This is the strongest independent evidence in the week that the model learned
biology.** It was not told that tyrosine is aromatic, that proline is rigid, or
that proteases have an S1 pocket. It inferred a specificity profile from 547,423
labelled positions that matches the published chemistry of the 20S proteasome.

## D8.6 The confound in that motif — and why it is the most important finding here

The preceding section is genuine, and it is also **not sufficient**, for a reason
that must be stated plainly.

**The residues the model favours at P1 — Y, W, F, L, M, V — are also the canonical
MHC class I C-terminal anchor residues.**

The HLA class I binding groove's F pocket accommodates the ligand's C-terminal
residue, and across most common HLA-A and HLA-B alleles it strongly prefers exactly
these large hydrophobic and aromatic residues. This is one of the best-established
facts in the field, and it is why HLA binding predictors weight the C-terminal
position so heavily.

**So the motif in D8.5 has two competing explanations:**

| | Explanation |
|---|---|
| **(a)** | The model learned **proteasome** specificity — cleavage after hydrophobic residues |
| **(b)** | The model learned **MHC anchor** specificity — which C-termini get *presented*, hence observed |

The labels cannot separate these, because a positive label requires **both** to
have happened. Every observed ligand C-terminus was cut by the proteasome **and**
accepted by an MHC molecule. The two preferences are confounded by construction in
any dataset built from eluted ligands.

### Two pieces of evidence that explanation (b) is doing real work

**First: the downstream positions are nearly silent.** P3' through P10' carry
spreads of 0.10–0.26, against P1's 4.65.

A model that had learned proteasome mechanics should care about the residues
immediately **after** the bond, because the substrate threads through the catalytic
channel and the downstream sequence constrains whether the bond is accessible. NetChop
does use that context. The in-house model has largely ignored it.

A model that had learned the **MHC anchor** rule, by contrast, should care almost
exclusively about P1 — because that is the anchor — and about nothing downstream,
because residues past the ligand's C-terminus are not part of the ligand at all and
play no role in binding.

**The weight profile matches the second pattern more closely than the first.**

**Second: this predicts the D12 result in advance.** If the model has substantially
learned the anchor rule, then on data where no MHC molecule was involved it should
lose its advantage. CALIS is in vitro digestion — no MHC, no presentation, no
anchor selection. And that is precisely where the model's AUC advantage
disappears.

The two observations are independent and point the same way.

### Why this is the right finding to carry to the review

The technical report states that much of the holdout margin reflects fitting the
elution label-generation process rather than proteasome biology. That is the
correct conclusion, and it was reached from the CALIS result.

**D8 supplies the mechanism.** The specific artefact is identifiable: the model has
partly learned which C-termini are *presentable* rather than which bonds are *cut*.
That is a sharper and more useful statement than "domain overfitting," because it
is testable and it suggests a fix — training on cleavage data where presentation
played no role, or explicitly decorrelating P1 identity from the label.

**It also generalises past this workstream.** Any model in this project trained on
eluted ligands and evaluated against eluted ligands is exposed to the same
confound, including the quantum arm. This is the concrete form of open question 7.

## D8.7 What it proves

- The model learned a per-position specificity profile consistent with published
  proteasome enzymology, from identity features alone.
- It also learned, inseparably, the MHC class I C-terminal anchor preference.
- Its weight profile is more consistent with the second than the first.

## D8.8 What it does not prove

How the two contributions divide. Separating them requires either cleavage data
collected without MHC involvement at a scale CALIS cannot provide, or an explicit
decorrelation experiment. Neither was in scope this week.

## D8.9 How to check it

```
python - <<'PY'
import csv, collections
rows = list(csv.DictReader(open('models/week3/logreg_position_weights.csv')))
by = collections.defaultdict(dict)
for r in rows: by[r['position_label']][r['residue']] = float(r['weight'])
s = sorted(by['P1'].items(), key=lambda kv: -kv[1])
print('P1 top:', s[:6])
print('P1 bottom:', s[-5:])
print('spread P1 :', max(by['P1'].values()) - min(by['P1'].values()))
print("spread P3':", max(by["P3'"].values()) - min(by["P3'"].values()))
PY
```

---

# D9 — NetChop run config

**Path:** `data/processed/week3/week3_netchop_run_config.json`

## D9.1 What it is

The exact configuration of the reference tool, plus a written record of the vendor
defect discovered while running it.

## D9.2 Why it exists

An evaluation against a reference is only meaningful if the reference's
configuration is pinned. NetChop has two selectable networks that answer different
questions, a documented conflict about which flag selects which, and — as of this
week — a silent input-parsing defect.

Any of those three, unrecorded, makes every number in D10 unverifiable.

## D9.3 What is inside it

| Field | Value |
|---|---|
| `tool` | NetChop 3.1 (IEDB_NetChop-3.0 distribution) |
| `container_image` | `sparq/netchop:3.1` |
| `network_flag` | `-v 0` |
| `network_intended` | `Cterm-3.0` |
| `banner_line` | `# -v  0  [0] Cterm3.0 [1] 20S-3.0` |
| `threshold` | 0.5 |
| `n_proteins_scored` | 6,066 |
| `n_positions_parsed` | 138,284 |
| `why_cterm_not_20S` | The target changed, so the network changed |
| `overlap_caveat` | `CANNOT_BE_ESTABLISHED`, carried from Week 2 |
| `fasta_must_be_unwrapped` | `true` |
| `vendor_defect` | The full FASTA defect description |

### The banner line is the important field

IEDB's wrapper documentation implies `-v 0` selects the 20S network. The binary's
own startup banner says `-v 0` is `Cterm3.0`. These contradict each other, and the
conflict is NetChop defect 1 from Week 2.

Rather than pick a side and hope, **the script captures the banner the binary
actually printed during this run** and writes it into the config. The network
selection is therefore evidenced by the tool's own output, not by either party's
documentation.

## D9.4 The defect that nearly produced a false benchmark

This is the most consequential finding of the week and the reason this deliverable
is not merely bookkeeping.

### How it was caught

A residue-identity assertion was carried over from Week 2: at every join point
between NetChop's output and the dataset, check that the residue NetChop reports
matches the residue in the protein sequence.

**It failed on 113,571 of 138,284 sites — 82%. The run aborted rather than
producing metrics.**

### Diagnosis

At position 62 of protein P49720, NetChop reported `Q` where the sequence holds
`T`. Running the same protein in isolation matched perfectly. The only difference:
the pipeline wrapped sequences at 60 characters — conventional FASTA formatting —
while the isolated test wrote one long line.

> **NetChop's FASTA reader inserts a spurious `X` residue at every line break in a
> wrapped sequence.**

| Position | True sequence | NetChop, wrapped | NetChop, unwrapped |
|---|---|---|---|
| 60 | V | V | V |
| 61 | Q | **X** (invented) | Q |
| 62 | T | Q | T |
| 63 | V | T | V |

Every position after a line break shifts by one. With 60-character wrapping, a
400-residue protein has six breaks, so positions late in the protein are displaced
by six.

### And the scores change, not just the positions

**Position 60 of P49720 scored 0.470 wrapped against 0.864 unwrapped.**

Same tool, same protein, same position — entirely different answer, purely from
line formatting in the input file. The invented `X` sits inside the prediction
window, so the network's input is genuinely different.

This is why the defect is more serious than a parsing bug. It is not that NetChop
fails on wrapped input; it is that NetChop **succeeds, differently.**

### Why this matters beyond the fix

The corrupted output was well-formed, correctly counted, and entirely plausible.
No error was raised, no row count was off, no score was out of range. **Nothing
would have appeared broken.**

And the direction of the damage is the dangerous part. NetChop is the comparator.
Corrupting it would have:

1. Degraded the reference's apparent performance
2. Inflated the in-house model's apparent margin
3. Produced a flattering benchmark that would have survived casual review

The in-house model would have appeared to beat NetChop by considerably more than
0.078 AUC, and the explanation would have been a line-wrapping convention.

**The assertion is what prevented it.** Not the metrics, not inspection of the
output, not plausibility — a cheap mechanical check at 138,284 points that aborts
rather than warns.

### The fix, and the one remaining case

**Fix:** each sequence written on a single line, with the reason recorded in a
comment at the point of writing so a future maintainer does not helpfully re-wrap
it.

Mismatches fell from **113,571 to 1**.

**The remaining case.** Protein P62341, position 49: NetChop reports `X`, the
sequence holds `U` — selenocysteine, the 21st amino acid, which is absent from
NetChop's alphabet. This is an encoding difference at the **correct** position, not
a misalignment.

The assertion was narrowed to permit exactly that case — NetChop `X` where the true
residue is non-standard — and left strict otherwise. It was not disabled, and it was
not loosened to "allow mismatches."

**Final join: 138,284 sites, 0 mismatches, 1 non-standard residue, 0 missing.**

### Performance note

NetChop output is cached (gzipped) after the first run. Rescoring 6,066 proteins
takes about 13 minutes and nothing about it changes between reruns of the
evaluation, so the cache is reused when the required protein set is a subset of
what is cached. Proteins are submitted in chunks of 400 per invocation.

## D9.5 What it proves

That the reference was run with a pinned, evidenced configuration, and that its
output was verified position-by-position against ground truth rather than trusted.

## D9.6 What it does not prove

That NetChop's C-term network never saw the holdout proteins. That remains
`CANNOT_BE_ESTABLISHED` and is the reason the in-house margin is described as
conservative.

---

# D10 — Holdout evaluation

**Path:** `results/tables/week3_cleavage_model_vs_netchop.csv`
**Status:** Friday output, item 3 of 3

## D10.1 What it is

The head-to-head comparison on 138,284 held-out sites from 6,066 proteins the model
has never seen, with bootstrap confidence intervals.

## D10.2 Why it exists

This is work item 3 as written: *"evaluate on the processing holdout and compare
performance against its own reference."*

## D10.3 How it was made

| Aspect | Choice | Reasoning |
|---|---|---|
| Sites | 138,284 from 6,066 held-out proteins | Zero protein overlap with training, verified |
| Reference | NetChop C-term (`-v 0`), threshold 0.5 | D1.3 |
| Positions NetChop scored | 4,171,123 (138,284 retained) | NetChop scores every residue; only labelled positions are joined |
| Threshold | 0.5 for both, untuned | D5.7 |
| Confidence intervals | Cluster bootstrap over **source proteins**, 2,000 replicates | Below |
| Reported subsets | All sites, and windows unseen in training | D3.7 |

### Why cluster bootstrap, and why it is not optional

Positions within one protein are **not independent observations.** Overlapping
windows share up to 19 of their 20 residues. A protein contributing 43 sites
contributes perhaps a handful of independent pieces of evidence, not 43.

A naive per-position bootstrap would resample 138,284 positions as though each were
an independent draw. The resulting intervals would be far narrower than the evidence
supports — possibly by a large factor — and two methods could appear statistically
separated on the strength of an arithmetic error.

The cluster bootstrap resamples **whole proteins with replacement**, carrying all of
each protein's positions together. This preserves the correlation structure and
yields intervals that reflect how much independent evidence actually exists.

### One asymmetry in NetChop's favour, stated rather than corrected

**NetChop reads the entire protein. The in-house model sees only a 20-residue
window.** The reference has the wider view, and no attempt was made to level this.
Narrowing NetChop's input would mean modifying the reference, which would make it
no longer the reference.

## D10.4 What is inside it

Four rows — two subsets × two methods — and 24 columns:

`subset`, `model`, `n_sites`, `n_proteins`, `n_positive`, `n_negative`, `auc`,
`auc_ci95_low`, `auc_ci95_high`, `mcc`, `mcc_ci95_low`, `mcc_ci95_high`,
`sensitivity`, `specificity`, `ppv`, `npv`, `accuracy`, `majority_class_accuracy`,
`tp`, `fp`, `tn`, `fn`, `bootstrap_replicates`, `threshold`.

## D10.5 The results

**All test sites** — 138,284 sites, 6,066 proteins, 69,142 positive (50.0%):

| Metric | In-house GBM | NetChop C-term | Margin |
|---|---|---|---|
| AUC | **0.8949** [0.8922–0.8974] | 0.8167 [0.8136–0.8196] | **+0.078** |
| MCC | **0.6443** [0.6381–0.6503] | 0.4961 [0.4903–0.5019] | **+0.148** |
| Sensitivity | **0.8484** | 0.7916 | +0.057 |
| Specificity | **0.7950** | 0.7025 | +0.093 |
| PPV | **0.8054** | 0.7269 | +0.079 |
| NPV | **0.8399** | 0.7713 | +0.069 |
| Accuracy | **0.8217** | 0.7471 | +0.075 |
| TP / FP / TN / FN | 58,661 / 14,175 / 54,967 / 10,481 | 54,736 / 20,569 / 48,573 / 14,406 | |

**Windows unseen in training** — 133,693 sites, 6,053 proteins:

| Metric | In-house GBM | NetChop C-term |
|---|---|---|
| AUC | **0.8945** [0.8918–0.8970] | 0.8174 [0.8143–0.8204] |
| MCC | **0.6432** | 0.4969 |
| PPV | **0.7997** | 0.7194 |

Removing the 3.21% of windows that also appear in training moves AUC by **0.0004**.
The homologue overlap is not driving the result.

## D10.6 How to read the confusion matrices

The counts explain the margin better than the ratios. Against NetChop, the in-house
model:

- Finds **3,925 more** true cleavage sites (58,661 vs 54,736)
- Raises **6,394 fewer** false alarms (14,175 vs 20,569)

It is better on both axes simultaneously, which is why MCC separates the two so much
more sharply than AUC. The methods are not trading sensitivity for specificity; one
dominates.

## D10.7 What it proves

On this evaluation the in-house model wins decisively, by 0.078 AUC, with
confidence intervals nowhere near overlapping. The result is robust to removing
every verbatim-repeated window.

**Work item 3's requested comparison is complete and passes.**

## D10.8 What it does not prove — and this is the substance of the week

The Week 3 test set and training set **share a source**: IEDB eluted ligands, the
same mass-spectrometry methods, the same laboratories, the same biases.

A model trained on that data can learn properties of the **label-generation
process** rather than of the proteasome:

- which peptides ionise well and are therefore detectable by mass spectrometry
- which ligand lengths are over-represented in the published literature
- which HLA alleles have been studied most heavily
- **which C-terminal residues the MHC groove accepts** (see D8.6)

None of that is cleavage biology. NetChop cannot exploit any of it, never having
seen this data.

**So this comparison cannot distinguish two very different explanations:**

> **(a)** the in-house model predicts cleavage better
> **(b)** the in-house model fits this particular dataset better

Separating them requires data produced by a different measurement process. That is
D12, and it was not requested.

## D10.9 How to check it

Re-run step 4 of the pipeline; NetChop output is cached so it completes in seconds.
The site-level scores in D11 allow every aggregate in this file to be recomputed
independently.

---

# D11 — Holdout site-level scores

**Path:** `results/tables/week3_cleavage_model_scored_sites.csv.gz` (3.9 MB,
138,284 rows)

## D11.1 What it is

Every test site with its label, both methods' scores, and a flag for whether its
window appears in training.

## D11.2 Why it exists

D10 is six numbers per method. This is the evidence behind them.

Three things become possible only with this file:

1. **Independent recomputation.** Every metric in D10 can be recalculated from
   scratch by a reviewer who does not trust the evaluation script.
2. **Error analysis.** Which sites does each method get wrong, and do they fail on
   the same ones? The confusion-matrix counts cannot answer this; the site table
   can.
3. **Re-analysis at other thresholds or on other subsets** without re-running
   NetChop, which takes 13 minutes.

An aggregate table without its site-level backing is a claim. With it, it is a
result.

## D11.3 What is inside it

| Column | Meaning |
|---|---|
| `accession`, `position`, `window`, `label`, `split`, `protein_length`, `n_positives_in_protein` | Carried through from D3 |
| `inhouse_score` | In-house model probability, 0–1 |
| `netchop_score` | NetChop C-term score, 0–1 |
| `window_seen_in_train` | 1 if this exact 20-mer appears in training |

## D11.4 How to read it — a worked example

Two real rows from the same protein, which together illustrate the P1 dependence
found in D8:

```
accession,position,window,label,inhouse_score,netchop_score,window_seen_in_train
P49720,32,AADRRFGIQAQMVTTDFQKI,1,0.4132,0.1528,0
P49720,34,DRRFGIQAQMVTTDFQKIFP,1,0.9536,0.9730,1
```

**Row 1 — position 32.** Splitting the window at the bond:

```
A A D R R F G I Q A | Q M V T T D F Q K I
                   ^ P1 = A (alanine)
```

Label is 1 — this bond was cut. Both methods miss it: in-house 0.413, NetChop 0.153,
both below the 0.5 threshold. **Alanine at P1 is weakly weighted** (it is neither in
the favoured nor the disfavoured set in D8.5), and both methods are uncertain.
Two false negatives.

**Row 2 — position 34.**

```
D R R F G I Q A Q M | V T T D F Q K I F P
                   ^ P1 = M (methionine)
```

Label is 1. Both methods are confident: in-house 0.954, NetChop 0.973. **Methionine
at P1 carries +1.34** in the learned motif — a large hydrophobic residue, exactly the
chymotrypsin-like β5 preference. Two true positives.

**The pair is instructive.** Both methods agree on the hydrophobic-P1 site and both
fail on the alanine site, which suggests they share a basic dependence on P1
chemistry. The in-house model's margin comes from the harder cases in between, not
from the clear ones.

Note also `window_seen_in_train = 1` on row 2 — that 20-mer appears in training in a
different protein. This is one of the 4,416 cases, and it is why D10 reports the
unseen-window subset separately.

## D11.5 What it proves

That D10 is auditable site by site.

## D11.6 What it does not prove

Nothing additional; it is evidence, not a claim.

---

# D12 — CALIS independent check

**Path:** `results/tables/week3_calis_crosscheck.csv`
**Status:** Not requested in the Week 3 plan

## D12.1 What it is

The same three methods — in-house model, NetChop C-term, NetChop 20S — scored
against the CALIS 2015 in vitro digestion dataset, stratified by proteasome type.

## D12.2 Why it exists

**Because D10 was not interpretable without it.**

D10 established a decisive win and simultaneously established that the win had two
possible explanations, (a) and (b), which that evaluation could not separate. A
Friday output presenting only D10 would present a number whose meaning was unknown.

This evaluation was not on the plan. It was run because shipping D10 alone would
have been misleading by omission.

## D12.3 Why CALIS is the right independent set

CALIS 2015 differs from the training data on **every axis that matters**:

| | In-house training data | CALIS 2015 |
|---|---|---|
| Measurement | ligands eluted from MHC molecules | direct in vitro proteasome digestion |
| Instrument | mass spectrometry | Edman sequencing |
| Bonds labelled | ligand C-termini only | every internal bond |
| Source organism | human proteins | HIV-1 GAG and TAT |
| Proteasome type | mixed, in vivo | I and C conditions, separated |
| MHC involvement | **required for a peptide to be observed** | **none** |

The last row is the critical one, given D8.6. In CALIS no MHC molecule was present,
so the anchor-preference confound cannot contribute. Whatever performance survives
here is cleavage specificity.

**Correction, 2026-12-03 — this claim is withdrawn.** An earlier version of this
section stated that the model was "trained exclusively on human source proteins"
and that model and CALIS were therefore "provably disjoint at the source-protein
level." Both statements are false. The claim was asserted, never checked; the
check has now been run.

The corpus contains six HIV-1 proteins. **GAG (P04591) is in the training
split** — 8 sites, 4 of them positive — and GAG is the source of CALIS's p17 and
p24. By sequence containment, **5 of the 16 CALIS peptides occur verbatim in the
corpus** (nat10, nat11, nat13, p24 inside GAG; tat1 inside TAT, which contributed
no sites), and **2 of the 736 CALIS labels have a training label inside the
peptide span**: nat11 at GAG position 272 (positive) and nat13 at position 346
(negative).

**Magnitude.** 0.27% of CALIS labels were seen in training, and the 4 GAG
positives are 0.0015% of 273,730 training positives. The CALIS figures are not
materially inflated and the non-transfer conclusion stands. What fails is the
disjointness claim, asserted in its strongest form in the same breath as the
criticism of NetChop for unverifiable overlap. Ours is the one now shown to be
violated. See §15.3.

## D12.4 The results

**Immunoproteasome condition** — 368 sites, 140 cleaved, 16 peptides:

| Method | AUC | MCC | Sens | Spec | PPV | Accuracy |
|---|---|---|---|---|---|---|
| In-house GBM | 0.6850 [0.635–0.732] | **0.3605** | 0.4071 | **0.8991** | **0.7125** | **0.7120** |
| NetChop C-term | 0.7201 [0.657–0.777] | 0.3142 | 0.5357 | 0.7719 | 0.5906 | 0.6821 |
| NetChop 20S | **0.7259** [0.645–0.798] | 0.3585 | 0.6929 | 0.6754 | 0.5673 | 0.6821 |

**Constitutive condition** — 368 sites, 139 cleaved, 16 peptides:

| Method | AUC | MCC | Sens | Spec | PPV | Accuracy |
|---|---|---|---|---|---|---|
| In-house GBM | 0.6194 [0.548–0.688] | **0.2688** | 0.3597 | **0.8690** | **0.6250** | **0.6766** |
| NetChop C-term | 0.6362 [0.580–0.695] | 0.1536 | 0.4388 | 0.7118 | 0.4803 | 0.6087 |
| NetChop 20S | **0.6814** [0.611–0.747] | 0.2294 | 0.6115 | 0.6245 | 0.4971 | 0.6196 |

## D12.5 What it shows — the AUC advantage does not transfer

**+0.078 ahead on the holdout becomes 0.035 *behind* on CALIS immunoproteasome and
0.017 behind on constitutive.**

**But it is not a loss either.** The intervals overlap heavily — 0.635–0.732 against
0.657–0.777. The honest statement, and the one that must be used:

> On independent in vitro data the in-house model and NetChop are **not
> statistically distinguishable**, and the decisive advantage seen on the elution
> holdout did not transfer.

Which means a substantial part of that advantage was explanation **(b)**: the model
fits the elution dataset better, and D8.6 identifies the most likely specific
mechanism.

## D12.6 A stated caveat, tested and rejected

The technical report lists two factors running against the model here. One of them
turns out not to hold, and correcting it strengthens the conclusion.

**The stated caveat.** CALIS peptides are 17–30 residues, so a 20-residue window
around a bond runs off the ends. **79.3% of CALIS windows contain at least one `X`
pad, and 19.8% of all window residues are padding.** Training windows came from
whole proteins, where padding is rare.

**And there is a real mechanism by which this could bias the model.** Measured in the
training data:

| Training windows | Rows | Positive rate |
|---|---|---|
| All | 547,423 | 0.5000 |
| Containing at least one `X` | 16,023 (2.93%) | **0.3561** |

Padded windows are rare in training *and* carry a positive rate well below the
overall 50%. One reason is structural: filter 7 removed every ligand ending at a
protein's own C-terminus, which systematically stripped positives from exactly the
region where right-padding occurs. So the model had every opportunity to learn
"`X` present → less likely a cleavage site," which on CALIS would depress its
sensitivity across the board.

**Tested directly on the CALIS immunoproteasome sites:**

| CALIS windows | n | In-house cleave-call rate | True cleaved rate |
|---|---|---|---|
| All | 368 | 0.217 | 0.380 |
| Containing `X` | 292 | 0.216 | 0.377 |
| **No `X` at all** | **76** | **0.224** | 0.395 |

**The call rate is flat.** The model under-calls cleavage by essentially the same
margin on fully-resolved windows (0.224) as on padded ones (0.216), against a true
rate of 0.38–0.40 in both.

**Conclusion: padding is not what drives the conservatism.** The caveat is real in
principle and the training-side bias is measurable, but it does not explain the
behaviour on CALIS.

**Which means the conservatism is domain shift proper** — the model was trained at
50% prevalence on presentation-filtered C-termini and is evaluated at 38% prevalence
on all-bond in vitro digestion. That is a difference in the question being asked,
not an artefact of input formatting.

**Caveat on the test itself:** only 76 unpadded windows exist, so this is a weak
test and the point estimates carry wide uncertainty. It is sufficient to say padding
is not the dominant explanation; it is not sufficient to say padding has no effect.

## D12.7 Two findings that do survive independent validation

### Finding 1 — best MCC of any method, in both conditions

| | In-house | NetChop C-term | NetChop 20S |
|---|---|---|---|
| Immunoproteasome | **0.3605** | 0.3142 | 0.3585 |
| Constitutive | **0.2688** | 0.1536 | 0.2294 |

**It ranks worse and decides better.** The confusion matrices explain why. On CALIS
the in-house model is markedly conservative: sensitivity 0.407 against NetChop 20S's
0.693, but specificity 0.899 against 0.675. It makes fewer cleavage calls and is
right more often when it does — PPV 0.713 against 0.567.

AUC measures ranking across all thresholds. MCC measures the quality of the actual
decision at the threshold in use. For anyone who will act on a prediction, the second
is the operationally relevant one.

### Finding 2 — the only method that beats the trivial baseline on constitutive data

The baseline is the rule **"predict that nothing is ever cut."** On a dataset that is
62% not-cleaved, that rule scores 62% accuracy while containing no information
whatsoever. Any method that does not clear it is, at its operating threshold, worse
than useless.

| Method | Immuno. accuracy | vs baseline 0.6196 | Constitutive accuracy | vs baseline 0.6223 |
|---|---|---|---|---|
| **In-house GBM** | 0.7120 | **+0.092** | 0.6766 | **+0.054** |
| NetChop C-term | 0.6821 | +0.063 | 0.6087 | **−0.014** |
| NetChop 20S | 0.6821 | +0.063 | 0.6196 | **−0.003** |

Week 2 reported that NetChop 20S at its default threshold is fractionally worse than
making no predictions at all on constitutive data. **That finding reproduces here,
and C-term is worse still.** The in-house model clears the baseline in both
conditions, and is the only method that does so in the constitutive condition.

**Why this claim needs no confidence intervals.** It is a comparison of each method
against **its own condition's trivial rule**, on the same sites — not a comparison
between methods. The between-method AUC differences do require interval separation,
and do not have it. This one does not, because there is no sampling comparison being
made: a method either exceeds the fixed baseline accuracy on these sites or it does
not.

## D12.8 What it proves

- The holdout advantage is substantially domain-specific and does not transfer.
- On independent data the methods are statistically indistinguishable on AUC.
- The in-house model nevertheless has the best decision quality (MCC) of any method
  in both conditions.
- It is the only method clearing the trivial baseline on constitutive data.

## D12.9 What it does not prove

**CALIS is small.** 16 peptides from a single experiment, 368 bonds per condition.
The bonds are not independent, which is why intervals use a cluster bootstrap over
peptides. **It is a reference point, not a general performance estimate.** No claim
in this document should be read as a population-level statement about either method.

---

# D13 — CALIS site-level scores

**Path:** `results/tables/week3_calis_scored_sites.csv` (736 rows)

## D13.1 What it is

Every CALIS bond with its observed label, its window, and all three methods' scores.

## D13.2 Why it exists

The same audit function as D11, and it is the file that made the padding test in
D12.6 possible. Without site-level windows, the padding hypothesis could only have
been asserted or dropped — it could not have been tested.

## D13.3 What is inside it

| Column | Meaning |
|---|---|
| `peptide_name` | CALIS peptide identifier, e.g. `tat2` |
| `proteasome_type` | `immunoproteasome` or `constitutive_proteasome` |
| `position_1based` | Position within the peptide of the residue before the bond |
| `left_residue` | The P1 residue — checked against the sequence on every run |
| `observed_cleaved` | 0/1, from CALIS Table S1 |
| `window` | 20 residues, `X`-padded |
| `netchop_Cterm_score`, `netchop_20S_score` | Reused from the Week 2 run |
| `inhouse_score` | In-house model probability |

## D13.4 How to read it — a worked example

```
peptide_name,proteasome_type,position_1based,left_residue,observed_cleaved,window,netchop_Cterm_score,netchop_20S_score,inhouse_score
tat2,immunoproteasome,1,C,0,XXXXXXXXXCFHCQVCFITK,0.03015,0.466136,8.55e-05
```

Position 1 of peptide `tat2`. Nine residues of padding precede it, because there is
nothing before position 1. P1 = C (cysteine), which carries **−1.79** in the learned
motif — one of the most strongly disfavoured residues at P1.

The in-house score is `8.55e-05` — essentially zero, an extremely confident "not
cleaved." The label agrees: `observed_cleaved = 0`. NetChop 20S, by contrast, returns
0.466, close to its threshold.

This single row illustrates both the model's strength and its risk on this data: the
P1 chemistry it learned is correct here and it is rewarded, but the confidence is far
higher than 368 noisy bonds from one experiment can justify.

## D13.5 A guard that runs on every execution

Before any scoring, the script checks that the residue at `position_1based` in the
peptide sequence matches `left_residue` from the label file, and exits if any
disagree. This is the same class of check that caught the NetChop FASTA defect
(D9.4), applied to the label file rather than the tool's output.

## D13.6 The caveat printed on every run

The script prints the CALIS source-count caveat every time, by design, so it cannot
be read out of a terminal without it. See D14.5.

---

# D14 — The pipeline

**Path:** `scripts/week3_*.py` — five scripts

## D14.1 What it is

The complete executable path from "IEDB elution file" to "evaluated model," in five
ordered steps.

| # | Script | Runtime |
|---|---|---|
| 1 | `week3_fetch_source_proteins.py` | ~10 min, resumable |
| 2 | `week3_build_cleavage_dataset.py` | ~3 min |
| 3 | `week3_train_cleavage_model.py` | ~1 min |
| 4 | `week3_evaluate_cleavage_model.py` | ~15 min first run, seconds cached |
| 5 | `week3_evaluate_on_calis.py` | ~10 s |

## D14.2 Why it exists

The plan's independence rule says each owner runs their own data, model, evaluation
and report, and that only the interface and the Friday review are shared. That rule
only means anything if another person can run the workstream end to end and get the
same numbers.

## D14.3 Design properties worth noting

**Every script is independently re-runnable.** No script depends on another's
in-memory state; each reads files and writes files. A failure at step 4 does not
invalidate steps 1–3.

**Step 1 is resumable.** It reads back the FASTA it has already written and skips
those accessions. A ten-minute network job that must restart from zero on
interruption gets abandoned in practice.

**Step 4 caches NetChop output.** Gzipped, and reused when the required protein set
is a subset of what is cached. This turns a 13-minute dependency into a seconds-long
one for every subsequent analysis, which is what made the subset analyses in D10 and
the padding test in D12.6 practical rather than expensive.

**Assertions abort rather than warn.** The residue-identity check in step 4 exits
non-zero on mismatch. This is the design decision that caught the NetChop FASTA
defect. A warning would have been printed, scrolled past, and the false benchmark
published.

**All seeds are fixed at 20261201**, and splits use stable hashes rather than
shuffles, so the partition is identical on any machine regardless of row order.

**The reasoning is in the code, not only in the reports.** Each script's docstring
states what it does and why; non-obvious decisions carry inline comments at the point
where they are made. The FASTA-unwrapping requirement, for instance, is explained
immediately above the line that writes the file — so a future maintainer tidying the
output into conventional 60-character wrapping meets the explanation before they
make the change.

## D14.4 What each script contributes

| Script | Produces | Key safeguards |
|---|---|---|
| 1 | D2 | Batch size within URL limits, `Retry-After` honoured, resumable, smoke-tested |
| 2 | D3, D4 | Seven-filter chain with every drop counted; ambiguous peptides dropped not guessed; protein-level split verified disjoint after build |
| 3 | D5, D6, D7, D8 | Protein-level validation split; `n_estimators` ceiling above convergence; threshold untuned; both candidates' metrics retained |
| 4 | D9, D10, D11 | Unwrapped FASTA; residue-identity assertion at 138,284 points; cluster bootstrap over proteins; unseen-window subset reported |
| 5 | D12, D13 | Label-file residue check; cluster bootstrap over peptides; source-count caveat printed every run |

## D14.5 The caveat that is impossible to omit

Step 5 ends with this, printed on every execution:

> CALIS totals are the literal Table S1 transcription (I=140, C=139). The article
> reports 148/150 and 150/148; that discrepancy is preserved from Week 2, not
> reconciled. If the article is correct, roughly 6–8% of positive labels are missing
> here and every sensitivity figure above is a floor.

Putting it in the program's output rather than only in a report means it travels with
the numbers. Nobody can paste the CALIS results out of a terminal without the caveat
attached.

### The caveat in full — work item 4's third requirement

| Source | Immunoproteasome | Constitutive | Shared |
|---|---|---|---|
| **Table S1 as printed (used here)** | **140** | **139** | **94** |
| Article Results section | 148 | 150 | 103 |
| Article Methods section | 150 | 148 | 103 |

**The article's own Results and Methods totals are swapped relative to each other.**
The discrepancy is therefore internal to the publication, not merely a table-versus-
text disagreement — which means it cannot be resolved by deciding to trust the text.

**No reconciliation was attempted.** The labels used are the literal table
transcription. If the article's totals are correct, roughly **6–8% of cleavage sites
are missing** from the labels, which would depress measured sensitivity for every
method in D12.

All sensitivity figures on CALIS are therefore **floors.**

Because the omission would affect all three methods identically, the ranking between
them is unlikely to change — but the absolute values would. **This remains unresolved
and requires source-level review.**

## D14.6 How to run it

```
python ./totan_task/scripts/week3_fetch_source_proteins.py
python ./totan_task/scripts/week3_build_cleavage_dataset.py
python ./totan_task/scripts/week3_train_cleavage_model.py
python ./totan_task/scripts/week3_evaluate_cleavage_model.py
python ./totan_task/scripts/week3_evaluate_on_calis.py
```

Step 4 requires the Week 2 NetChop container (`sparq/netchop:3.1`). NetChop is
licensed software and its binaries are not in this repository.

---

# D15 / D16 — The written reports

**Paths:** `reports/Week3_Processing_Model_Report.pdf` (technical, 11 sections),
`reports/Week3_Explained_For_Beginners.pdf` (7 parts), plus this document

## D15.1 Why there are three

They have different readers and different jobs.

| Document | Reader | Job |
|---|---|---|
| Technical report | Suraj, project review | What was asked, what was found, what is claimed, what is open |
| Beginner explainer | Anyone new to the field | Every term and concept from first principles |
| **This document** | Reviewer, auditor, successor | Each deliverable: why it exists, how it was made, what it does and does not support |

## D15.2 What the technical report contains

Eleven sections, 35 headings, 24 tables: the task as written; each work item in
turn; a ten-row assumption register (A1–A10) with status and if-wrong consequence
for each; scope and limitations; reproduction instructions; the six NetChop defects;
seven open questions with owners; and the deliverable register.

## D15.3 The assumption register

Reproduced here because it is the fastest way for a reviewer to find the soft spots.

| # | Assumption | Status | If wrong |
|---|---|---|---|
| A1 | An eluted ligand's C-terminus is a genuine proteasomal cleavage site | Standard; NetChop's own C-term network is built this way | The entire label set is invalid |
| A2 | Only C-termini are usable; N-termini excluded | Safe — N-termini are trimmed post-proteasome | Would add noise, not remove signal |
| A3 | The binary's man page is authoritative over IEDB's wrapper for `-v` | Contested, documented conflict | Wrong network throughout; mitigated by recording the banner per run |
| A4 | A protein-level split is required for cleavage | **Verified** — 89.5% protein overlap measured | Could have reused the shared holdout |
| A5 | Peptides of 8–14 residues are the valid range | Convention | 4.2% of rows reinstated, with less reliable C-termini |
| A6 | Negatives sampled 1:1 within the same proteins | Design choice | Different prevalence; PPV not comparable |
| A7 | NetChop position *i* is the bond after residue *i* | **Verified by assertion at 138,284 points** | Off-by-one throughout; this check caught the FASTA defect |
| A8 | Positions within a protein are correlated, requiring cluster bootstrap | Methodological | Intervals far too narrow |
| A9 | Threshold 0.5, untuned, both methods | Deliberate | Tuning would convert the test set into a fitting set |
| A10 | CALIS labels are the literal Table S1 transcription | Deliberate | Sensitivity figures understated by ~6–8% |

Two of these are **verified rather than assumed** (A4, A7). A3 is the one a reviewer
should press on, and it is mitigated rather than resolved.

---

# Part 15 — What the deliverables jointly establish

## 15.1 The four claims that hold

**1. A cleavage dataset of trainable scale can be derived from elution data.**
685,707 labelled sites across 30,569 proteins, every input row accounted for, zero
protein overlap between train and test. — D3, D4

**2. A classical model trained on it beats NetChop decisively on its own holdout.**
AUC 0.8949 against 0.8167, non-overlapping intervals, robust to removing every
verbatim-repeated window. — D10

**3. That advantage does not survive independent data.** On CALIS the two are not
statistically distinguishable, and the ranking slightly inverts. — D12

**4. Two things do survive.** The in-house model has the best MCC of any method in
both CALIS conditions, and is the only method clearing the trivial baseline on
constitutive data. — D12.7

## 15.2 The three things this week found that were not asked for

**1. The NetChop FASTA line-break defect.** Silent, changes both positions and
scores, and would have inflated the in-house result. Caught by an assertion, not by
inspection. — D9.4

**2. The mechanism behind the non-transferring advantage.** The model's learned motif
is as consistent with the MHC class I anchor preference as with proteasome
specificity, and its near-silent downstream weights favour the former reading. This
is a specific, testable account of explanation (b). — D8.6

**3. A stated caveat that does not hold.** Window padding does not explain the
model's conservatism on CALIS; the under-calling is equally present on fully
resolved windows. — D12.6

## 15.3 What must not be claimed

| Do not say | Say instead |
|---|---|
| "The in-house model outperforms NetChop" | "It outperforms NetChop on the elution holdout; on independent in vitro data the two are not statistically distinguishable" |
| "The model learned proteasome specificity" | "It learned a specificity profile consistent with proteasome enzymology and inseparably confounded with the MHC class I anchor preference" |
| Any absolute precision figure, alone | Precision figures are floors — the negative class carries unknown false negatives |
| Any absolute CALIS sensitivity figure, alone | Sensitivity figures are floors — 6–8% of positive labels may be missing |
| "AUC 0.68 on CALIS is the model's real performance" | CALIS is 16 peptides from one experiment: a reference point, not a performance estimate |
| "NetChop is worse than useless" | NetChop C-term and 20S fall below the never-cut baseline **on constitutive CALIS at threshold 0.5** |
| "The model and CALIS are provably disjoint" | **Withdrawn 2026-12-03.** HIV-1 GAG is in the training split; 2 of 736 CALIS labels were seen in training. Say "contamination is measured at 0.27% of CALIS labels and does not change the conclusion" |
| "Trained on human proteins" / "the holdout is human" | "Predominantly human — 92.6% of sites, but only 64.7% of holdout proteins; the rest is mostly rat and *T. gondii*, and no organism filter was applied" |
| "MHC class I ligands" as a verified property | Class I is inferred from the 8–14 residue length filter alone; no allele metadata is carried through the pipeline |
| "The 20-residue window is the right width" | It was chosen to match NetChop's input window and never ablated (A11); the learned weights suggest the correct shape is asymmetric |

## 15.4 Status against the plan

| Work item | Status |
|---|---|
| 1. Confirm target, labels, reference | **Documented, not confirmed.** Decided and recorded (D1); three interpretations await Suraj |
| 2. Train on its own agreed split | **Complete.** Split built because the shared one leaks (D3); model trained and selected on validation (D5–D8) |
| 3. Evaluate on holdout vs own reference | **Complete and exceeded.** Holdout comparison (D10) plus unrequested independent validation (D12) |
| 4. Document data support, ambiguous labels, CALIS caveat | **Complete.** All three (D4, D4.3, D14.5) |
| Friday output: model + config + evaluation | **All three exist** (D5, D6, D10) |

## 15.5 What is outstanding

**1. None of it is in version control.** Twenty-one Week 3 files are untracked. The
Friday output exists but cannot currently reach the team. This is a handover
decision, not a technical one.

**2. Work item 1 needs Suraj.** Three questions: are ligand C-termini acceptable as
cleavage labels; is the 20S→C-term switch right; is it acceptable that the two
workstreams now use different holdouts.

**3. The branch has not seen `origin/main`'s four newer commits.**

**4. Open question 7 is the one this week's results raise directly.** If both the
quantum and classical arms are benchmarked only on the elution holdout, both will be
rewarded for learning the same measurement artifacts, and the comparison between them
inherits the flaw. D8.6 names the specific artifact — the MHC anchor preference — and
D12 measures what happens when it is removed. **This is the finding most worth the
Friday review's time.**

---

# Appendix A — Metrics, and what each one is for

| Metric | Definition | What it answers | Watch out for |
|---|---|---|---|
| **AUC** | Probability a random positive outranks a random negative | How well does it *rank*? | Threshold-independent, so it says nothing about the decision actually made |
| **MCC** | Correlation between prediction and truth, all four cells | How good is the *decision* at this threshold? | Depends on the threshold; 0 = no better than chance |
| **Sensitivity** | TP / (TP + FN) | Of real cleavage sites, how many were found? | Here a **floor** — missing labels depress it |
| **Specificity** | TN / (TN + FP) | Of non-sites, how many were correctly rejected? | Inflated where negatives are really unobserved positives |
| **PPV / precision** | TP / (TP + FP) | When it says "cleaved," how often is it right? | Here a **floor**, and at artificial 50% prevalence |
| **NPV** | TN / (TN + FN) | When it says "not cleaved," how often is it right? | Same prevalence caveat |
| **Accuracy** | (TP + TN) / all | Fraction correct | Meaningless without the baseline alongside it |
| **Never-cut baseline** | Accuracy of "predict nothing is ever cut" | The floor any method must clear | A method below it is worse than making no prediction |
| **Cluster bootstrap CI** | Resample whole proteins (or peptides) with replacement, 2,000 times | How much would this number move on a different sample? | A per-position bootstrap would give intervals far too narrow |

**AUC and MCC disagreeing is informative, not a contradiction.** On CALIS the
in-house model ranks worse than NetChop (AUC) and decides better (MCC). It is
conservative: fewer cleavage calls, higher precision when it makes them. Which of
the two matters depends on the use — ranking for shortlisting, MCC for acting.

---

# Appendix B — Reproduction checklist

| Check | Command | Expected |
|---|---|---|
| Protein corpus complete | `grep -c '^>' data/interim/week3/source_proteins.fasta` | 32,649 |
| All input rows accounted for | Sum `row_accounting` in D4 | 1,281,254 |
| Train/test protein-disjoint | Set intersection of `accession` columns | 0 shared |
| Booster converged | `best_iteration` vs `n_estimators_ceiling` in D6 | 2,519 < 4,000 |
| Threshold untuned | `threshold` and `note` fields in D6 | 0.5, with prose statement |
| Correct NetChop network | `banner_line` in D9 | `[0] Cterm3.0` |
| NetChop join verified | Step 4 stdout | 0 mismatches, 1 non-standard |
| Holdout metrics reproduce | Recompute from D11 | Matches D10 |
| CALIS metrics reproduce | Recompute from D13 | Matches D12 |
| Motif reproduces | Script in D8.9 | Y +2.51, W +2.16, F +2.02 at P1 |

All seeds fixed at **20261201**. Splits use stable SHA-256 hashes, not shuffles, so
the partition is machine- and order-independent.

---

*End of document.*
