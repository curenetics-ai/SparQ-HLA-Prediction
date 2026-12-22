# Antigen-processing arm — data preparation and feature encoding

**Scope.** This note answers two questions put to the processing arm: *what classical
encoding was used*, and *where is the script that preprocessed the data*. It covers the
classical C-terminal cleavage model only. The binding arm (Wasiu) is a separate pipeline
with a separate encoding, and nothing here applies to it.

**Short answer.** Positional one-hot over a fixed 20-residue window — 420 binary
features, no vectorizer. The preprocessing script is
[`scripts/processing_build_cleavage_dataset.py`](../scripts/processing_build_cleavage_dataset.py);
its output is in `data/processed/processing/`.

---

## 1. Where everything is

| What | Path |
|---|---|
| Fetch source proteins (upstream step) | `scripts/processing_fetch_source_proteins.py` |
| **Preprocessing / dataset build** | **`scripts/processing_build_cleavage_dataset.py`** |
| Encoding + training | `scripts/processing_train_cleavage_model.py` (encoder at line 78) |
| Evaluation on the holdout | `scripts/processing_evaluate_cleavage_model.py` |
| Independent CALIS cross-check | `scripts/processing_evaluate_on_calis.py` |
| Narrated walkthrough, runnable | `notebooks/Week3_Processing_Walkthrough.ipynb` (encoding: section 7) |

Training data, test data and the build report:

| File in `data/processed/processing/` | Contents |
|---|---|
| `cleavage_sites_train.csv.gz` | 273,730 positive / 273,693 negative · 24,503 proteins |
| `cleavage_sites_test.csv.gz` | 69,142 positive / 69,142 negative · 6,066 proteins |
| `cleavage_dataset_build_report.json` | Full row accounting and every parameter used |

Both CSVs carry seven columns:

```
accession, position, window, label, split, protein_length, n_positives_in_protein
```

`window` is the model input and `label` the target. The rest is provenance and
bookkeeping — `protein_length` and `n_positives_in_protein` are carried so that any
result can be re-checked for a protein-size or ligand-density effect without going back
to the source sequences.

The build report is the authoritative record. Every count quoted in this note is read
from it rather than retyped, and it also stores the parameters, so a disputed number can
be checked without rerunning anything.

---

## 2. The encoding

### What it is

**Positional one-hot.**

| Property | Value |
|---|---|
| Alphabet | 20 standard amino acids + `X` (padding / unknown) = **21 symbols** |
| Window | 20 residues: 10 upstream + 10 downstream of the cleavage position |
| Protease nomenclature | P10…P1 \| P1'…P10' — the cut falls between P1 and P1' |
| Features | 20 positions × 21 symbols = **420 binary columns** |
| Column index | `position × 21 + alphabet_index` |
| Storage | Sparse CSR — exactly 20 non-zeros per row, so ~95% zeros |
| Scaling | None. Every value is already 0 or 1. |

### Why positional, and why no vectorizer

Each of the 20 positions gets its **own** block of 21 columns. The consequence is that
*"Y at P1"* and *"Y at P5"* are **different features**, not the same feature counted
twice.

This is the substantive difference from a vectorizer-based encoding. `CountVectorizer`,
`DictVectorizer` and `TfidfVectorizer` all produce a bag of tokens: they record *which*
residues are present and *how often*, and discard *where*. For cleavage prediction that
discards the signal being modelled — proteasome specificity is defined by which residue
sits immediately before the scissile bond, principally the chymotrypsin-like preference
of the β5 subunit at P1. A model that cannot tell P1 from P7 cannot represent that.

So no vectorizer is used anywhere in this arm.

### What was deliberately not used

- **Ordinal / integer coding** (A=0 … Y=19) — it imposes a false ordering, and the model
  would read Y as "greater than" A, which is meaningless for amino acids.
- **BLOSUM or other substitution-matrix embeddings** — defensible, but they inject an
  evolutionary-similarity prior that is not obviously the right prior for protease
  recognition, and they would make the feature contributions harder to read off.
- **Physicochemical property vectors** (hydrophobicity, volume, charge) — same concern,
  plus they presuppose which properties matter.
- **k-mer / n-gram features** — positionless by construction, same objection as the
  vectorizers.

One-hot was chosen because it is the assumption-free option: it encodes exactly what was
observed, position by position, and lets the model find the structure. The logistic
regression's per-position weights are then directly interpretable, which is what makes
the P1 preference visible in the results rather than merely assumed.

### Padding

`X` is a real 21st symbol with its own column, not a zero vector. Two reasons: a window
near a protein terminus is genuinely different from one in the interior and the model
should be able to say so, and any out-of-alphabet character in UniProt (`B`, `Z`, `U`,
`O` — selenocysteine and friends do occur) maps onto `X` rather than crashing or
silently shifting every later column.

### Where to read it

- Production encoder: [`scripts/processing_train_cleavage_model.py:78`](../scripts/processing_train_cleavage_model.py#L78)
- Narrated version with a worked example: section 7 of
  [`notebooks/Week3_Processing_Walkthrough.ipynb`](../notebooks/Week3_Processing_Walkthrough.ipynb)

The notebook cell is a readable reimplementation rather than an import of the production
function — it builds the matrix via `lil_matrix` for line-by-line clarity, where the
script builds the CSR arrays directly because it encodes ~547k rows. The two were
verified to produce **identical output** on 5,000 real windows, including the
out-of-alphabet fallback. The notebook prints an actual window with the column each
position lands in, and asserts `Xw.shape[1] == 420 and int(Xw.sum()) == 20`, so 420 is
established by the code rather than asserted from memory. The second half of that
assertion matters as much as the first: exactly 20 ones means each position set precisely
one column, where a duplicate or a dropped residue would leave the shape right and the
contents wrong.

---

## 3. The preprocessing

`scripts/processing_build_cleavage_dataset.py` turns eluted-ligand records into labelled
cleavage sites. The steps, in order:

1. **Locate each ligand in its source protein.** The peptide is matched against the
   UniProt sequence for its accession. A peptide that does not occur in the stated
   protein is dropped; one that occurs more than once is dropped as positionally
   ambiguous.
2. **Label the C-terminus as a positive.** The position of the ligand's last residue is
   a cleavage site. Only the C-terminus is used — see §5.
3. **Sample negatives 1:1 within the same protein** (`NEG_PER_POS = 1`). Sampling inside
   the same protein controls for amino-acid composition, which differs between proteins.
4. **Cut the window** — 10 residues either side, padded with `X` at protein termini.
5. **Split by source protein** — see §4.

Filters applied:

| Filter | Rule | Why |
|---|---|---|
| Peptide length | 8–14 residues | Canonical class I ligand lengths. Longer IEDB entries are frequently class II contamination or incompletely trimmed, and their C-termini are not reliable proteasome products. |
| Protein C-terminus | Excluded | The last residue of a protein is a terminus, not a cleavage event. |
| Peptide not found in protein | Excluded | Cannot be positioned. |
| Multiple occurrences | Excluded | Positionally ambiguous. |
| No accession | Excluded | No source sequence to window against. |

Row accounting from the build report. Every exclusion is applied before a ligand counts
as mapped, so the drops sum exactly to the difference:

```
rows_read                                1,281,254
  dropped_length_out_of_range               53,861
  dropped_no_accession                      49,560
  dropped_not_positive                      22,999
  dropped_at_protein_cterminus              12,509
  dropped_peptide_not_in_protein             4,571
  dropped_ambiguous_multiple_occurrence      2,077
  dropped_protein_not_retrieved                 20
                                         ---------
  total dropped                            145,597
ligands_mapped                           1,135,657   (= 1,281,254 - 145,597)
```

**Those 1,135,657 are ligand observations, not sites.** Positives are deduplicated by
`(accession, position)` — a C-terminal site seen in many overlapping or repeatedly
reported ligands is one site, not many. The 1,135,657 observations collapse to **342,872
distinct positive sites** (273,730 train + 69,142 test), about 3.31 observations per
site. This matters when reading the counts: the dataset is not 1.1M examples, and
quoting it as such would overstate the evidence more than threefold.

To reproduce:

```
python scripts/processing_fetch_source_proteins.py     # ~35 min, network
python scripts/processing_build_cleavage_dataset.py    # ~6 min
python scripts/processing_train_cleavage_model.py      # ~25 min
```

The fetch step is slow and hits UniProt; the other two are local. The notebook has these
behind `RUN_FETCH` / `RUN_BUILD` / `RUN_TRAIN` flags, defaulting to off, so the
walkthrough can be read without rebuilding anything.

---

## 4. The split, and why it is by protein

Proteins are assigned to train or test by a **stable SHA-256 hash of the accession**,
20% to test, seed `20261201`:

```python
h = hashlib.sha256(f"{SEED}:{acc}".encode()).hexdigest()
return "test" if (int(h[:8], 16) / 0xFFFFFFFF) < TEST_FRACTION else "train"
```

This is deliberately **not** a peptide-level split. Windows drawn from the same protein
overlap one another, so splitting on peptides would put near-identical windows on both
sides of the boundary and inflate the test score. Splitting on the protein keeps every
window from a given protein on one side.

Being hash-based rather than random, the assignment is reproducible without storing a
split file, and adding new proteins later does not reshuffle the existing ones.

**Residual leakage that this cannot prevent.** 4,591 of the 138,284 test windows (3.32%)
appear verbatim in training — identical 20-residue spans occurring in *different*
proteins, via homologues, paralogues and shared domains. Protein-level splitting cannot
catch that; only sequence-level deduplication could, and that would discard real biology.
The response is to report every result twice, on all sites and on sites whose exact
window never appears in training. The gap is 0.0004 AUC, so the headline margin is not an
artefact of repetition.

---

## 5. Three things to know before using these numbers

**Negatives are "not observed", not "not cleaved".** A negative is a position in a source
protein never seen as a ligand C-terminus. Mass-spectrometry detection is partial, so an
unknown fraction of negatives are real cleavage sites that were simply not detected. The
negative class therefore carries unknown false negatives, and measured precision is a
**floor**, not an estimate.

**Prevalence is artificial.** Negatives are sampled at a fixed 1:1 ratio, so the class
balance is a construction choice, not a natural rate. PPV from this dataset is not a
natural-prevalence estimate and should not be quoted as one.

**Only the C-terminus is used.** The N-terminus of an eluted ligand is *not* treated as a
cleavage site. Class I peptides are trimmed at the N-terminus after the proteasome step,
by ERAP1/ERAP2 and other aminopeptidases, so an observed N-terminus is evidence of
trimming rather than of proteasomal cleavage. Including it would mix two different
enzymatic events under one label.

A fourth caveat, recorded because it bears on interpretation rather than on the data: an
eluted ligand's C-terminus is also an **MHC anchor**, bound in the F pocket. Presentation
therefore selects jointly on cleavage and on binding, and this dataset cannot fully
separate the two. The model predicts "C-terminus of a presented ligand", which is a
conjunction of four events (cleavage, TAP transport, MHC binding, MS detection), not
proteasomal cleavage in isolation.

---

## See also

- [`docs/week3_processing_target_decision.md`](week3_processing_target_decision.md) —
  why the C-terminus was chosen as the target, and which references were ruled out
- [`docs/reports/week3_processing_model_report.md`](reports/week3_processing_model_report.md) —
  results, metrics and intervals
- [`docs/processing_arm_README.md`](processing_arm_README.md) — Week 2 reference benchmark
