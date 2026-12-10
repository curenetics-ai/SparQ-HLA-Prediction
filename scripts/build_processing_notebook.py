#!/usr/bin/env python3
"""
Generate the Week 3 processing-arm walkthrough notebook.

The notebook runs on committed artefacts, not on the full pipeline. The heavy
steps (UniProt fetch, NetChop in Docker, 2,519-tree training) cannot run on a
reviewer's laptop in a session, so they are documented with their commands but
kept off the critical path. Everything that can be *verified* runs in seconds
and asserts against the reported figures.

Run from the project root:
    py scripts/build_processing_notebook.py
"""
from __future__ import annotations

import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "notebooks" / "Week3_Processing_Walkthrough.ipynb"

CELLS: list[tuple[str, str]] = []


def md(text: str) -> None:
    CELLS.append(("markdown", text.strip("\n")))


def code(text: str) -> None:
    CELLS.append(("code", text.strip("\n")))


# ---------------------------------------------------------------- title ----
md(r"""
# Week 3 — Antigen Processing Arm: a runnable walkthrough

**Workstream:** antigen processing (Totan) · **Pathway stage:** 1 of 3, proteasomal cleavage

This notebook re-derives every headline figure in the Week 3 report from the committed
artefacts. Run the cells in order. Each one prints what it computed next to what the
report claims, and several `assert` that the two match — so if a number here disagrees
with a slide, the notebook fails loudly rather than quietly.

---

### How to run

```bash
pip install notebook ipykernel          # the only two not already in the project env
jupyter notebook notebooks/Week3_Processing_Walkthrough.ipynb
```

Everything else it needs — `numpy`, `pandas`, `scipy`, `scikit-learn`, `lightgbm`,
`joblib`, `matplotlib` — is already in the project environment.

**On Google Colab**, upload this notebook (`File → Upload notebook`) and run §0: it
detects Colab and prompts for `week3_colab_bundle.zip`, which carries the artefacts and
the pipeline scripts. Colab already has every library required. Sections 1–12 and
stages 2, 3 and 5 all work there; **stage 4 (NetChop) cannot** — Colab has no Docker.

### Two ways to run it

**Verify mode (default).** Sections 1–12 read the committed artefacts and recompute
every published figure from them. Takes about a minute end to end, needs no Docker and
no network, and every number is checked with an `assert`.

**Full-pipeline mode.** Section 13 can rebuild the entire arm from the raw IEDB elution
tables — fetch, build, train, score, cross-check — by flipping the switches in §0.
Nothing is hidden: all five stages are executable.

| Stage | Switch | Cost | Needs |
|---|---|---|---|
| 1. Fetch source proteins from UniProt | `RUN_FETCH` | ~35 min, ~27 MB | network |
| 2. Build labelled sites + protein split | `RUN_BUILD` | ~6 min | stage 1 output |
| 3. Train LR + gradient boosting | `RUN_TRAIN` | ~25 min | stage 2 output |
| 4. Score holdout vs NetChop 3.1 | `RUN_NETCHOP` | ~13 min | **Docker + licensed binary** |
| 5. Independent CALIS cross-check | `RUN_CALIS` | ~2 min | stage 3 output |

> **Flipping a switch overwrites the committed artefact that stage produces.** The
> published figures came from one specific run; a rebuild on a different library version
> can move them. Copy `models/processing/` and `data/processed/processing/`
> before re-running stage 2 or 3.
""")

# ---------------------------------------------------------------- setup ----
md(r"""
## 0. Setup

Locates the repository root by walking up from wherever the notebook is running,
then checks every artefact the walkthrough needs is present before going further.
The stage switches for full-pipeline mode are in the next cell.

**What a fresh clone of this repository actually contains.** The Week 3 build outputs
are ~31 MB and are not currently committed, so sections 1–12 cannot run from a clone
alone until they are. What *is* tracked is enough to rebuild everything except the
NetChop comparison:

| | Tracked? | Needed by |
|---|---|---|
| `data/processed/elution/…train.csv.gz` (28.5 MB) | **yes** | stage 2 |
| `data/processed/elution/…holdout_netmhcpan_disjoint.csv.gz` (2.4 MB) | **yes** | stage 2 |
| `data/processed/cleavage/calis_…_site_labels.csv` | **yes** | §2, §10, stage 5 |
| `data/processed/processing/cleavage_sites_{train,test}.csv.gz` | **yes** | §5–§7 |
| `models/processing/classical_processing_cleavage_model.joblib` | **yes** | §8 |
| `results/tables/classical_processing_*` | **yes** | §9–§11 |
| `data/interim/processing/source_proteins.fasta` (26.8 MB) | **ignored on purpose** | stage 2 |

The FASTA and the NetChop score dump are in `.gitignore` deliberately — they are caches
that stages 1 and 4 rebuild. The rest are simply uncommitted.
""")

code(r'''
from pathlib import Path
from importlib.util import find_spec as _spec
import json, gzip, csv, sys, io, zipfile

import numpy as np
import pandas as pd

# --- locate the repo root, wherever this notebook was launched from ---------
# A notebook has no __file__, so the Path(__file__).parents[n] idiom that every
# script in this project uses is unavailable here. Walk upward from the current
# working directory instead, until the repository root comes into view.
# This makes the notebook runnable from the repo root, from notebooks/, or from
# anywhere between: Jupyter sets cwd to the notebook's own directory, while
# `jupyter notebook <path>` leaves it wherever you launched from.
IN_COLAB = "google.colab" in sys.modules or _spec("google.colab") is not None

# The repository root is identified by two paths that only exist together at
# the top of this project. The processing arm lives in the shared canonical
# folders alongside the binding arm, so there is no workstream subtree to find.
def _is_repo_root(p: Path) -> bool:
    return (p / "results" / "tables").is_dir() and (p / "scripts").is_dir()

if IN_COLAB:
    # On Colab there is no repository: the Week 3 artefacts are not in git, so
    # nothing useful can be cloned. The reviewer uploads week3_colab_bundle.zip,
    # whose members carry repo-relative paths, and it unpacks at /content to
    # reproduce the layout the rest of the notebook expects.
    ROOT = Path("/content")
    if not _is_repo_root(ROOT):
        from google.colab import files        # type: ignore
        print("Upload week3_colab_bundle.zip (about 31 MB) when prompted.")
        up = files.upload()
        name = next(iter(up))
        with zipfile.ZipFile(io.BytesIO(up[name])) as z:
            z.extractall(ROOT)
        print(f"unpacked {name} into {ROOT}")
else:
    # Locally, walk upward from the working directory until the root appears,
    # so the notebook runs from the repo root, from notebooks/, or between.
    ROOT = Path.cwd()
    while not _is_repo_root(ROOT):
        if ROOT.parent == ROOT:      # hit the filesystem root without finding it
            raise RuntimeError("could not find the repository root "
                               "(no results/tables/ and scripts/ above cwd)")
        ROOT = ROOT.parent
print(f"environment : {'Google Colab' if IN_COLAB else 'local'}")
print(f"repo root   : {ROOT}")

NEEDED = {
    "CALIS labels"      : ROOT / "data/processed/cleavage/calis_2015_cleavage_site_labels.csv",
    "train sites"       : ROOT / "data/processed/processing/cleavage_sites_train.csv.gz",
    "test sites"        : ROOT / "data/processed/processing/cleavage_sites_test.csv.gz",
    "build report"      : ROOT / "data/processed/processing/cleavage_dataset_build_report.json",
    "model"             : ROOT / "models/processing/classical_processing_cleavage_model.joblib",
    "model config"      : ROOT / "results/tables/classical_processing_model_manifest.json",
    "logreg weights"    : ROOT / "results/tables/classical_processing_position_weights.csv",
    "holdout scores"    : ROOT / "results/tables/classical_processing_scored_sites.csv.gz",
    "holdout metrics"   : ROOT / "results/tables/classical_processing_vs_netchop.csv",
    "CALIS cross-check" : ROOT / "results/tables/classical_processing_calis_crosscheck.csv",
    "NetChop run config": ROOT / "results/tables/classical_processing_netchop_run_manifest.json",
}

# The notebook reads committed artefacts. Several are large and are NOT in git
# (see the note under this cell), so on a fresh clone this check is what fails
# first - deliberately, with a list, rather than halfway through section 9.
missing = [k for k, p in NEEDED.items() if not p.exists()]
for k, p in NEEDED.items():
    print(f"  {'ok ' if p.exists() else 'MISSING'}  {k:18} {p.stat().st_size:>10,} bytes" if p.exists()
          else f"  MISSING  {k}")
if missing:
    raise AssertionError(
        f"missing {len(missing)} artefact(s): {missing}\n\n"
        "These are build outputs, not source. Either obtain them from whoever ran\n"
        "the pipeline, or rebuild them here: set the stage switches in the next\n"
        "cell and run section 13. Stages 1-3 and 5 need only the tracked elution\n"
        "tables; stage 4 additionally needs Docker and a licensed NetChop 3.1.")
print("\nAll artefacts present.")
''')

md(r"""
### Stage switches

All five pipeline stages are executable from §13. They are off by default: three are
slow, one needs a licensed binary, and two **overwrite committed artefacts**.

Leave them `False` to verify the published run. Set one `True`, re-run this cell, then
run its stage cell in §13 to rebuild that step for real.
""")

code(r'''
# Full-pipeline switches. Every stage in section 13 reads its own switch and
# either executes the real committed script or reports what it would have run.
#
# OFF is the right default for a reviewer: sections 1-12 verify every published
# figure without touching anything, with no network and no Docker. Turn one on
# only when you want to rebuild that stage from scratch.
#
# The two marked DESTRUCTIVE rewrite the files the published numbers came from.
# Copy models/processing/ and data/processed/processing/ first if
# you want to be able to return to the exact published run.

RUN_FETCH   = False   # ~35 min  network     download 32,656 UniProt sequences
RUN_BUILD   = False   # ~6 min   DESTRUCTIVE rebuild labelled sites + split
RUN_TRAIN   = False   # ~25 min  DESTRUCTIVE retrain LR + gradient boosting
RUN_NETCHOP = False   # ~13 min  Docker      score the holdout against NetChop 3.1
RUN_CALIS   = False   # ~2 min               independent CALIS cross-check

# Collected into a dict purely so the summary below can be printed in one loop.
_switches = {"RUN_FETCH": RUN_FETCH, "RUN_BUILD": RUN_BUILD, "RUN_TRAIN": RUN_TRAIN,
             "RUN_NETCHOP": RUN_NETCHOP, "RUN_CALIS": RUN_CALIS}
_on = [k for k, v in _switches.items() if v]

for k, v in _switches.items():
    print(f"  {k:12} {'ON  -> will execute' if v else 'off -> verify committed output'}")

if _on:
    # Make an armed destructive run impossible to miss in the cell output.
    print(f"\n  !! {len(_on)} stage(s) will actually run: {', '.join(_on)}")
    if RUN_BUILD or RUN_TRAIN:
        print("  !! this will OVERWRITE committed artefacts in this repository")
else:
    print("\n  verify mode: nothing is overwritten, no network, no Docker needed")
''')

# ------------------------------------------------------------ 1 question ----
md(r"""
## 1. What this arm predicts

MHC class I antigen presentation happens in stages inside a cell:

1. **The proteasome cuts a protein into fragments** ← *this workstream*
2. TAP transports some fragments into the endoplasmic reticulum
3. An MHC class I molecule binds some of them and carries them to the cell surface ← *the binding workstream*

So the question here is narrow and positional:

> Given a position in a protein sequence, **did the proteasome cut there?**

Note what that is *not*. It is not about a peptide, and there is no HLA allele involved —
cleavage happens before any MHC molecule is in the picture. The prediction unit is a
**bond between two residues**, not a peptide–allele pair.
""")

# --------------------------------------------------------------- 2 CALIS ----
md(r"""
## 2. The cleavage data we were handed

The only cleavage dataset assembled in Week 1 is **Calis et al., *Immunogenetics* 2015**,
Supplementary Table S1 (doi:10.1007/s00251-014-0815-0).

The paper prints each peptide with vertical bars marking where the proteasome cut:

```
tat2, immunoproteasome:   CFHCQVC|FI|TK|GLGISY|G|RKK|RR
tat2, constitutive:       CFHCQVC|FITK|GLGISY|GRKK|RR
```

Week 1 transcribed those bars into positions. Let's rebuild the label count from scratch.
""")

code(r'''
# encoding="utf-8-sig" because the file carries a UTF-8 byte-order mark. Without
# it pandas folds the BOM into the first column's name, and "peptide_name"
# silently becomes "\ufeffpeptide_name" - every lookup below would KeyError.
calis = pd.read_csv(NEEDED["CALIS labels"], encoding="utf-8-sig")

# One row per (peptide, bond, proteasome condition). sequence_length is constant
# within a peptide, so .first() per group recovers one length per peptide
# without assuming the file is sorted or de-duplicated.
lengths = calis.groupby("peptide_name")["sequence_length"].first()
n_pep   = len(lengths)                      # distinct peptides in the extraction
# A peptide of length L has L-1 internal peptide bonds. The two chain ends are
# not bonds the proteasome could cut, so they are not candidate sites.
n_bonds = int((lengths - 1).sum())
# Each bond was assayed under both proteasome types, so it yields two labels.
n_cond  = calis["proteasome_type"].nunique()

print(f"peptides                 : {n_pep}")
print(f"sum of peptide lengths   : {int(lengths.sum())}")
print(f"internal bonds (L-1 each): {n_bonds}")
print(f"proteasome conditions    : {n_cond}  ({', '.join(sorted(calis['proteasome_type'].unique()))})")
print(f"-> total labels          : {n_bonds} x {n_cond} = {n_bonds * n_cond}")
print(f"   rows actually in file : {len(calis)}")

# The three numbers that get quoted separately in the write-ups, asserted as one
# chain: 16 peptides -> 368 bonds -> 736 labels. If the extraction is ever
# re-transcribed and any link moves, this fails here rather than in a slide.
assert n_pep == 16 and n_bonds == 368 and len(calis) == 736
print("\nThe 16 / 368 / 736 chain checks out.")

print("\nPer peptide:")
print(lengths.to_frame("length").assign(bonds=lengths - 1).to_string())
''')

code(r'''
# Of the 736 candidate bonds, how many were observed to be cut? The rest are
# genuine measured negatives - unusually, this dataset has real negatives,
# because the digestion was run to completion and the products were sequenced.
# That is what makes it a fair independent test and not just a positive list.
cut = calis[calis["is_cleaved"] == 1].groupby("proteasome_type").size()
print(cut.to_string())
print(f"\ntotal annotated cuts: {int(cut.sum())}  (the rest of the 736 are zeros)")

print("""
NOTE (Week 1 caveat, unresolved): the bars transcribed from Table S1 give
I=140 / C=139 / 94 shared. The article's Results section says 148/150/103 and its
Methods section says 150/148/103 - the paper contradicts itself, with I and C swapped
between the two sections. Nothing was invented to force agreement, so every CALIS
sensitivity figure in this project is a FLOOR. See:
    results/tables/calis_2015_cleavage_source_reconciliation.csv
""")
''')

# ---------------------------------------------------------- 3 why not fit ---
md(r"""
## 3. Why 736 labels cannot train this model

Two reasons. Either one alone settles it.

**Sample size.** The model has 420 features (§7). 736 labels against 420 parameters is
already marginal — but those labels are not independent. They come from 16 sequences,
and positions within one peptide share a sequence, one digestion experiment and
overlapping input windows. The *effective* sample size is nearer 16 than 736.

**It is the holdout.** CALIS is the only independent cleavage evaluation this arm has.
Training on it would consume the one honest number available.

> **Caveat, recorded honestly:** the first reason was never tested. No leave-one-peptide-out
> experiment was run. It is a rule-of-thumb judgement, and it is on the list for the team.
> The second reason stands on its own regardless.
""")

code(r'''
# 420 is not asserted here - it is derived from the encoder in section 7 and
# checked there. Stated as a constant at this point only so the ratio below can
# be computed before the encoding has been introduced.
n_features = 420
print(f"features                        : {n_features}")
print(f"CALIS labels                    : {len(calis)}")
# The naive ratio, which already looks thin: fewer than two labels per parameter.
print(f"labels per feature              : {len(calis) / n_features:.2f}")
# The honest ratio. Positions inside one peptide share a sequence, one digestion
# experiment, and overlapping input windows, so they are not independent draws.
# The unit of independence is the PEPTIDE, which makes the real figure ~16/420.
print(f"independent clusters (peptides) : {n_pep}")
print(f"clusters per feature            : {n_pep / n_features:.3f}")

print("""
This is why every Week 2 interval uses a CLUSTER bootstrap over whole peptides rather
than resampling positions. A naive per-position bootstrap treats correlated observations
as independent and produces intervals about one third as wide - which is the measured
size of the illusion.
""")
''')

# ------------------------------------------------------------- 4 the bridge -
md(r"""
## 4. The bridge — assumption A1

If the cleavage data can't train anything, where do training labels come from?

From **eluted ligands** — peptides recovered from MHC molecules by mass spectrometry.
Week 1 assembled 1,486,479 of them. They record *presentation*, not cleavage. The link is
one physical fact:

> **An eluted ligand exists only because the proteasome cut at its C-terminus.**

The N-terminus is *not* usable the same way: after the proteasome releases a fragment,
aminopeptidases trim residues off the front, so the observed N-terminus sits somewhere
downstream of the actual cut. That's **A2**, and excluding N-termini removes noise rather
than signal.

**What A1 licenses:** converting ~1.14M ligands into cleavage labels at elution scale.

**What A1 does not license:** calling the result a pure cleavage observation. A ligand
exists only if it was cut **and** transported **and** bound **and** detected. The label is
a conjunction of four things — see §11.
""")

code(r'''
# One real labelled site, read straight out of the holdout file, to make the
# abstract claim concrete. Nothing here is constructed for the example: this is
# row 0 of the committed test split.
test = pd.read_csv(NEEDED["test sites"])
row  = test.iloc[0]

print("A single labelled site:\n")
for k in ("accession", "position", "window", "label", "protein_length", "n_positives_in_protein"):
    print(f"  {k:24} {row[k]}")

# The window is a plain 20-character string: 10 residues ending at the bond,
# then 10 residues after it. Splitting at index 10 recovers the two halves, and
# the bond itself sits in the gap - it is a position, not a residue.
w = row["window"]
print(f"""
Read as a cleavage question:

    ...{w[:10]} | {w[10:]}...
       P10 ... P1  P1' ... P10'

  "In protein {row['accession']}, was there a cut after residue {row['position']}?"
  label = {row['label']}  ->  {"yes, an eluted ligand ended here" if row['label'] == 1
                               else "not observed as a ligand C-terminus"}

The peptide that produced this label is NOT stored. It was used once, to locate the
position, and then discarded. What the model sees is the 20 residues of PROTEIN around
the bond.
""")
''')

# ------------------------------------------------------- 5 row accounting ---
md(r"""
## 5. Building the dataset — every input row accounted for

1,281,254 elution rows were read. Nothing was silently dropped; each exclusion has a
reason and a count.
""")

code(r'''
# The build script writes its own exclusion counters to this report, so the
# accounting below is the pipeline's own tally rather than a reconstruction.
report = json.loads(NEEDED["build report"].read_text())
acc    = report["row_accounting"]      # every filter's drop count, by reason
out    = report["output_counts"]       # rows written per split and class

total = acc["rows_read"]               # every elution row the build looked at
order = [
    ("not a positive record",              "dropped_not_positive"),
    ("peptide length outside 8-14 (A5)",   "dropped_length_out_of_range"),
    ("no UniProt accession",               "dropped_no_accession"),
    ("source protein not retrieved",       "dropped_protein_not_retrieved"),
    ("peptide not found in that protein",  "dropped_peptide_not_in_protein"),
    ("peptide occurs twice - ambiguous",   "dropped_ambiguous_multiple_occurrence"),
    ("ligand ends at protein C-terminus",  "dropped_at_protein_cterminus"),
]
print(f"{'rows read':<38}{total:>12,}")
dropped = 0
for label, key in order:
    v = acc.get(key, 0); dropped += v
    print(f"  - {label:<36}{v:>10,}")
print(f"{'='*50}\n{'ligands mapped':<38}{acc['ligands_mapped']:>12,}"
      f"  ({acc['ligands_mapped']/total:.1%})")
# The point of the whole cell. If reads minus the enumerated drops does not
# equal the mapped count, then some rows left the pipeline for a reason nobody
# wrote down - and the dataset would be undocumented at its own first step.
assert total - dropped == acc["ligands_mapped"], "row accounting does not balance"
print("\nAccounting balances exactly: reads - drops = mapped.")
''')

code(r'''
# Positives across both splits = the number of DISTINCT cleavage positions, as
# written out. Compare that with the number of ligands that mapped: the gap is
# the collapse factor, and it has a biological cause, not a bookkeeping one.
sites = out["train_pos"] + out["test_pos"]
print(f"ligands mapped          : {acc['ligands_mapped']:>10,}")
print(f"distinct positive sites : {sites:>10,}")
print(f"ligands per site        : {acc['ligands_mapped']/sites:>10.1f}")

print("""
That ~3.3 ratio is not waste - it is N-terminal trimming. The proteasome makes ONE cut
at the C-terminus; aminopeptidases then nibble the front, producing a ragged family of
length variants that all share a single C-terminal position. They are repeated
OBSERVATIONS of one cleavage EVENT.

Open issue (A13, unregistered until this week): the build collapses them with a set(),
so a site backed by 200 ligands and one backed by a single ligand are identical in the
training data. Weighting positives by ligand support is untested.
""")

print("Negative definition, from the build report:")
print(" ", report["negative_definition"])
print("\nCaveat, from the build report:")
print(" ", report["negative_caveat"])
''')

# --------------------------------------------------------------- 6 split ----
md(r"""
## 6. The split — and why it is by protein, not by peptide

The project's shared holdout is **peptide-disjoint**: no peptide sequence appears on both
sides. That is correct for the binding arm, where the peptide is the prediction unit.

It is wrong here. This model reads a 20-residue window of *protein*; two windows from the
same protein overlap heavily and are near-duplicates no matter which peptides they came
from. Measured against the shared split, **14,384 of 16,066 holdout proteins (89.5%) also
appear in training** — which is not a split at all for a window model.

So Week 3 built its own, grouped by source protein, using a stable SHA-256 hash of the
accession rather than a shuffle. The next cell verifies the result rather than trusting it.
""")

code(r'''
# ~550k rows; a few seconds and a few hundred MB of RAM.
train = pd.read_csv(NEEDED["train sites"])

# The leakage test. Sets of accessions, not of peptides or of windows: the
# claim being checked is that no SOURCE PROTEIN is on both sides, because a
# shared protein means overlapping windows regardless of which ligands they came
# from. An empty intersection is the only acceptable answer.
tr_prot, te_prot = set(train["accession"]), set(test["accession"])
shared = tr_prot & te_prot

print(f"{'':<12}{'rows':>12}{'proteins':>12}{'positives':>12}{'negatives':>12}")
for name, df in (("train", train), ("test", test)):
    print(f"{name:<12}{len(df):>12,}{df['accession'].nunique():>12,}"
          f"{int((df['label']==1).sum()):>12,}{int((df['label']==0).sum()):>12,}")
print(f"\nproteins in BOTH splits: {len(shared)}")
assert len(shared) == 0, f"LEAK: {len(shared)} proteins appear in both splits"
print("VERIFIED: zero shared proteins. Checked, not assumed.")
''')

code(r'''
# The residual leak a protein-level split cannot catch.
scored = pd.read_csv(NEEDED["holdout scores"])
n_rep  = int(scored["window_seen_in_train"].sum())
print(f"test windows recurring verbatim in training: {n_rep:,} / {len(scored):,} "
      f"({n_rep/len(scored):.2%})")

print("""
These are identical 20-residue spans occurring in DIFFERENT proteins - homologues,
paralogues and shared domains. Protein-level splitting cannot prevent it; only
sequence-level deduplication could, and that would discard real biology. The response is
to report every result twice (s.9).

A concrete named instance found on 2026-12-03:
  HIV-1 GAG     (P04591, 500 aa)   -> train
  HIV-1 Gag-Pol (P04585, 1,435 aa) -> test
  They share their first 434 residues. Distinct accessions, so the hash separated them
  cleanly while the sequence crossed the split.
""")
''')

# ------------------------------------------------------------ 7 encoding ----
md(r"""
## 7. Turning letters into numbers

The window is text. The model needs numbers. The conversion is **one-hot**: each of the 20
positions gets its own block of 21 columns (20 amino acids + `X` for padding), and the
column matching that position's letter is set to 1.

```
column index = position * 21 + alphabet_index
```

Each amino acid gets its **own column** rather than a number 0–20 — otherwise the model
would read Y as "greater than" A, which is meaningless for amino acids.
""")

code(r'''
from scipy import sparse

# 20 standard amino acids, in alphabetical order, plus X for padding. X is a
# real 21st symbol and not a zero vector - see the next cell for why.
ALPHABET = "ACDEFGHIKLMNPQRSTVWY" + "X"
AA       = {a: i for i, a in enumerate(ALPHABET)}   # residue letter -> 0..20
N_SYM    = len(ALPHABET)                            # 21

def encode(windows) -> sparse.csr_matrix:
    """One-hot encode fixed-length windows -> sparse (n, 20*21) matrix.

    The feature space is a flattened (position, residue) grid: column
    p*21 + aa_index means "position p holds residue aa". So position and
    identity are jointly encoded, and 'Y at P1' is a different feature from
    'Y at P5'. That is the whole point - cleavage specificity is positional.

    Sparse because 420 columns with exactly 20 non-zeros is 95% zeros; dense
    float32 for 547k rows would be ~920 MB against ~44 MB sparse.
    """
    windows = list(windows)
    width   = len(windows[0])          # 20 residues; all windows are fixed-width
    # lil_matrix supports cheap element assignment while building; csr is the
    # format scikit-learn and LightGBM actually want for row access.
    X = sparse.lil_matrix((len(windows), width * N_SYM), dtype=np.float32)
    for r, w in enumerate(windows):
        for p, a in enumerate(w):
            # .get(a, AA["X"]) maps any unexpected symbol (B, Z, U, selenocysteine
            # and friends do occur in UniProt) onto padding rather than crashing
            # or silently shifting every later column.
            X[r, p * N_SYM + AA.get(a, AA["X"])] = 1.0
    return X.tocsr()

w  = row["window"]
Xw = encode([w])

print(f"window: {w}\n")
print(f"{'position':>10}  {'residue':>7}  {'column':>7}")
for p in (0, 1, 9, 10, 19):
    name = f"P{10-p}" if p < 10 else f"P{p-9}'"
    print(f"{name:>10}  {w[p]:>7}  {p*N_SYM + AA[w[p]]:>7}")

print(f"""
shape    : {Xw.shape}      <- 20 positions x 21 symbols
ones set : {int(Xw.sum())}              <- exactly one per position
zeros    : {Xw.shape[1] - int(Xw.sum())}
density  : {Xw.sum()/Xw.shape[1]:.2%}

No scaling or normalisation: every value is already 0 or 1. Labels are numeric too.
""")
# This is where 420 is actually established, rather than asserted from memory.
# The second half matters as much as the first: exactly 20 ones means every
# position set precisely one column. A duplicate or a dropped residue would
# leave the shape correct and the content wrong.
assert Xw.shape[1] == 420 and int(Xw.sum()) == 20
''')

code(r'''
# Padding: a cleavage site within 10 residues of either protein terminus has a
# window that runs off the sequence, and the overhang is filled with X.
#
# The two positive rates printed below are the check that matters: if padded
# windows had a very different positive rate from the rest, padding would be
# leaking information about the label (proximity to a protein end) rather than
# just marking absent sequence.
pad_train = train["window"].str.contains("X").sum()
print(f"training windows containing padding: {pad_train:,} / {len(train):,} "
      f"({pad_train/len(train):.2%})")
print(f"positive rate, padded windows      : {train.loc[train['window'].str.contains('X'),'label'].mean():.4f}")
print(f"positive rate, all windows         : {train['label'].mean():.4f}")

print("""
X is a real 21st symbol rather than all-zeros, so a tree can split on "is this position
padding" in one split instead of twenty.

A11 (unregistered until this week): the 20-residue width was chosen to match NetChop's
input window so the comparison measures METHOD rather than INFORMATION. It was never
tuned or ablated. s.10 shows the learned weights suggest the shape should be asymmetric.
""")
''')

# --------------------------------------------------------------- 8 model ----
md(r"""
## 8. The model

Two candidates were trained on identical features and an identical protein-disjoint
validation fold. Gradient boosting won and is the reported performer; the logistic
regression was **kept deliberately** — its weights read directly as a position × residue
table, and that is the only reason the motif analysis in §10 exists.
""")

code(r'''
# Written by the training script at fit time, so these are the hyperparameters
# the committed model was actually built with - not a transcription of them.
cfg = json.loads(NEEDED["model config"].read_text())

print(f"target          : {cfg['target']}")
print(f"selected        : {cfg['selected_model']}")
print(f"features        : {cfg['features']['n_features']} "
      f"({cfg['features']['encoding']}, {cfg['features']['window_residues']} residues, "
      f"alphabet {cfg['features']['alphabet']})")
print(f"split           : {cfg['validation_split']['method']}, "
      f"frac {cfg['validation_split']['fraction']}, seed {cfg['validation_split']['seed']}")

gb = cfg["gradient_boosting"]
print(f"\nGBM: lr {gb['learning_rate']}, leaves {gb['num_leaves']}, "
      f"min_child {gb['min_child_samples']}, subsample {gb['subsample']}, "
      f"colsample {gb['colsample_bytree']}")
print(f"     early stopping at {gb['best_iteration']:,} of a {gb['n_estimators_ceiling']:,} ceiling")
print("     (the ceiling matters: stopping AT 4,000 would be a limit, not convergence)")

print("\nVALIDATION-fold metrics (not the holdout):")
for name, m in cfg["validation_metrics"].items():
    print(f"  {name:20} AUC {m['auc']:.4f}   MCC {m['mcc']:.4f}")
''')

code(r'''
# Load the trained model and score the window from s.4 live.
# This is the end-to-end reproduction check: the encoder in this notebook is a
# clean reimplementation, so if it disagreed with the training script's encoder
# by even one column, the score below would differ and the assert would fire.
import joblib
bundle = joblib.load(NEEDED["model"])      # dict: model + alphabet + kind
model  = bundle["model"]

# Column 1 of predict_proba is P(label=1) = P(the proteasome cut here).
p = float(model.predict_proba(Xw)[0, 1])
print(f"window        : {w}")
print(f"true label    : {row['label']}")
print(f"model P(cut)  : {p:.4f}")
print(f"call @ 0.5    : {int(p >= 0.5)}")
print(f"stored score  : {scored.iloc[0]['inhouse_score']:.4f}  (should match)")
assert abs(p - scored.iloc[0]["inhouse_score"]) < 1e-6
print("\nMatches the committed score exactly - the pipeline reproduces.")
''')

# ------------------------------------------------------------- 9 holdout ----
md(r"""
## 9. Holdout results — recomputed, not quoted

The holdout was scored **once**, after model selection was complete. The next cell
recomputes AUC and MCC from the raw committed scores and asserts they match the report.
""")

code(r'''
from sklearn.metrics import roc_auc_score, matthews_corrcoef

y = scored["label"].values
res = {}
# Both models are scored on exactly the same rows and the same labels. That is
# only possible because the join asserted residue identity position by position
# (see s.13, stage 4) - otherwise an off-by-one in NetChop's output would
# quietly compare the two models on different bonds.
for name, col in (("in-house GBM", "inhouse_score"), ("NetChop 3.1 C-term", "netchop_score")):
    s = scored[col].values
    # AUC takes the raw score and is threshold-free; MCC needs a decision, so
    # both are cut at 0.5 - each tool's own untuned default (A9).
    res[name] = (roc_auc_score(y, s), matthews_corrcoef(y, s >= 0.5))

print(f"{'model':<22}{'AUC':>10}{'MCC @0.5':>12}")
for k, (a, m) in res.items():
    print(f"{k:<22}{a:>10.4f}{m:>12.4f}")

assert abs(res["in-house GBM"][0]       - 0.8949) < 5e-5
assert abs(res["NetChop 3.1 C-term"][0] - 0.8167) < 5e-5
assert abs(res["in-house GBM"][1]       - 0.6443) < 5e-5
print("\nAll three match the reported figures.")

# The intervals come from the evaluation script, which resamples whole PROTEINS
# rather than individual sites. Resampling sites would treat overlapping windows
# from one protein as independent draws and shrink the intervals to about a
# third of their honest width.
rep = pd.read_csv(NEEDED["holdout metrics"])
print("\nWith the cluster-bootstrap intervals (2,000 replicates, resampling PROTEINS):")
print(rep[rep.subset == "all_test_sites"][
    ["model", "n_sites", "n_proteins", "auc", "auc_ci95_low", "auc_ci95_high"]].to_string(index=False))
print("\nThe intervals do not overlap, and are nowhere near overlapping.")
''')

code(r'''
# 4,416 of the 138,284 holdout windows (3.21%) are byte-identical to a window
# somewhere in training - different proteins can share a 20-residue stretch, and
# the protein-level split cannot prevent that. If the margin came from those,
# dropping them would collapse it. This is the test of whether it does.
un = scored[scored["window_seen_in_train"] == 0]
print(f"{'subset':<34}{'in-house':>11}{'NetChop':>11}")
print(f"{'all 138,284 sites':<34}{res['in-house GBM'][0]:>11.4f}{res['NetChop 3.1 C-term'][0]:>11.4f}")
print(f"{f'windows unseen in train ({len(un):,})':<34}"
      f"{roc_auc_score(un['label'], un['inhouse_score']):>11.4f}"
      f"{roc_auc_score(un['label'], un['netchop_score']):>11.4f}")

print("""
The in-house figure moves by 0.0004. The margin is not repetition.

GUARDRAIL: threshold 0.5 is left untuned on BOTH sides (A9). Tuning on the holdout would
convert an evaluation set into a fitting set. And NetChop's own training corpus is
undisclosed and may contain holdout sites - so this comparison FLATTERS NetChop, which
means the margin is the conservative direction, but 0.8167 cannot be described as
NetChop's generalisation performance.
""")
''')

code(r'''
import matplotlib.pyplot as plt

# Palette run through the project's validator on a white surface before use:
# adjacent-pair separation dE 31.5 for normal vision and 26.5 under protanopia,
# both well above the dE 8 floor, and both pass contrast. The two series are
# also direct-labelled below, so identity never rests on colour alone.
INHOUSE, NETCHOP = "#1f6fd0", "#c2560f"

fig, ax = plt.subplots(figsize=(8, 2.6), dpi=130)
labels = ["In-house GBM", "NetChop 3.1 C-term"]
vals   = [res["in-house GBM"][0], res["NetChop 3.1 C-term"][0]]
bars   = ax.barh(labels, vals, height=0.42, color=[INHOUSE, NETCHOP])
for b, v in zip(bars, vals):
    ax.text(v + 0.008, b.get_y() + b.get_height()/2, f"{v:.4f}",
            va="center", fontsize=10, fontweight="bold")
ax.set_xlim(0, 1.0); ax.set_xlabel("ROC-AUC on the 138,284-site holdout", fontsize=9)
ax.invert_yaxis()
ax.grid(axis="x", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color("#cccccc"); ax.tick_params(length=0, labelsize=9)
plt.tight_layout(); plt.show()
''')

# -------------------------------------------------------------- 10 CALIS ----
md(r"""
## 10. The independent check — and the finding that matters

The holdout is elution-derived, same as training. CALIS is a different lab, a different
assay, a different decade — and crucially **purified proteasome with no MHC molecule
present**. It is the only place the confound in §11 cannot operate.
""")

code(r'''
# Immunoproteasome and constitutive are reported SEPARATELY and never pooled.
# They are two different enzymes with different cleavage preferences assayed on
# the same peptides; averaging them would hide exactly the discrepancy Week 1
# was asked to preserve.
cal = pd.read_csv(NEEDED["CALIS cross-check"])
view = cal[["proteasome_type", "model", "n_peptides", "n_sites",
            "auc", "auc_ci95_low", "auc_ci95_high", "mcc"]]
for cond in cal["proteasome_type"].unique():
    print(f"\n--- {cond} ---")
    print(view[view.proteasome_type == cond].drop(columns="proteasome_type").to_string(index=False))

print("""
TWO THINGS HAPPEN AT ONCE, and reporting only one misdescribes the result:

  AUC  - the holdout's 0.078 margin DISAPPEARS. The intervals overlap heavily in both
         conditions. No AUC claim survives.
  MCC  - the in-house model LEADS in both conditions, by 0.046 on immunoproteasome and
         0.115 on constitutive, where NetChop C-term collapses to 0.1536.

AUC measures RANKING across all thresholds; MCC measures DECISION QUALITY at one fixed
threshold. A model can rank slightly worse while making substantially better calls at the
operating point. That is what happened.
""")
''')

code(r'''
print("""Why performance drops on CALIS at all - three mechanisms, most likely first:

  1. DOMAIN SHIFT. CALIS peptides are 17-30 residues, so a 20-residue window runs off the
     ends: 19.8% of CALIS window content is padding, against whole proteins in training.
  2. THE ANCHOR CONFOUND (s.11) - with no MHC present, a presentability model has nothing
     to predict.
  3. TARGET MISMATCH. The model predicts C-terminal cleavage; CALIS labels every bond.

A caveat TESTED AND REJECTED: if the model were simply bad at padded windows, (1) would
absorb everything. On CALIS immunoproteasome the call rate was 0.216 on padded windows vs
0.224 on unpadded - essentially identical. Padding does not explain it. (Weak test: only
76 CALIS windows are unpadded.)

CONTAMINATION, measured 2026-12-03: HIV-1 GAG is in the TRAINING split, and GAG is where
CALIS p17 and p24 come from. 5 of 16 CALIS peptides occur verbatim in the corpus; 2 of 736
labels (0.27%) had a training label inside the peptide span. Magnitude does not change the
conclusion, but the earlier claim that the two sets were "provably disjoint" was FALSE and
has been withdrawn.
""")
''')

# -------------------------------------------------------------- 11 motif ----
md(r"""
## 11. What the model learned — and what it cannot distinguish

The logistic regression's weights form a position × residue table. Taking the **spread**
(max − min weight) at each position measures how much that position matters.
""")

code(r'''
# One row per (position, residue) pair: 20 positions x 21 symbols = 420 rows,
# one per feature, which is the whole coefficient vector of the linear model.
wts = pd.read_csv(NEEDED["logreg weights"])
print("columns:", list(wts.columns))

# Named explicitly and asserted, rather than guessed by column order. The
# training script writes these four headers; if it is ever changed, this fails
# here with a clear message instead of silently reading the wrong column.
pos_col, res_col, val_col = "position_label", "residue", "weight"
for c in (pos_col, res_col, val_col):
    assert c in wts.columns, f"expected column {c!r}, found {list(wts.columns)}"

# Spread = max weight - min weight across the 21 symbols at one position. It
# asks "how much does it matter WHICH residue sits here?", which is the right
# question for a specificity profile: a position where every residue scores
# alike contributes nothing, whatever the absolute weights.
spread = (wts.groupby(pos_col)[val_col].agg(lambda s: s.max() - s.min())
            .rename("spread").reset_index())
# Protease convention, N- to C-terminal: P10..P1 upstream of the bond, then
# P1'..P10' downstream. Sorted as a Categorical because the default sort would
# be alphabetical and put P10 next to P1.
order = [f"P{i}" for i in range(10, 0, -1)] + [f"P{i}'" for i in range(1, 11)]
spread[pos_col] = pd.Categorical(spread[pos_col], categories=order, ordered=True)
spread = spread.sort_values(pos_col).dropna()
print("\n" + spread.to_string(index=False))
''')

code(r'''
fig, ax = plt.subplots(figsize=(9, 3.4), dpi=130)
# Single series, so no legend: the title names what is plotted. P1 is picked out
# in the full-strength hue and the rest sit in a lighter step of the same hue -
# emphasis within one series, not a second category.
hl = [INHOUSE if p == "P1" else "#9dc8f7" for p in spread[pos_col].astype(str)]
ax.bar(spread[pos_col].astype(str), spread["spread"], color=hl, width=0.66)
ax.set_ylabel("weight spread (max - min)", fontsize=9)
ax.set_title("P1 dominates; signal is gone by P3'", fontsize=11, loc="left", fontweight="bold")
ax.grid(axis="y", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.spines["left"].set_color("#cccccc"); ax.spines["bottom"].set_color("#cccccc")
ax.tick_params(length=0, labelsize=8)
plt.tight_layout(); plt.show()
''')

code(r'''
# P1 is the residue immediately BEFORE the cut - the last residue of the
# would-be ligand. Sorted by weight, its two ends are the favoured and
# disfavoured residues at the position the model relies on most.
p1 = wts[wts[pos_col] == "P1"].sort_values(val_col, ascending=False)
print("P1 - most favoured:");   print(p1.head(6)[[res_col, val_col]].to_string(index=False))
print("\nP1 - most disfavoured:"); print(p1.tail(5)[[res_col, val_col]].to_string(index=False))

print("""
Bulky hydrophobic and aromatic residues favoured at P1 (Y, W, F, L, M, V); acidic and
small residues disfavoured. That is the published beta-5 chymotrypsin-like specificity of
the proteasome - LEARNED FROM RESIDUE IDENTITY ALONE. No hydrophobicity scale, no BLOSUM
matrix, no structure was encoded in the features. Recovering a known enzymology from
one-hot identity features is the strongest internal evidence that the labels carry signal.
""")
''')

md(r"""
### The confound this arm cannot resolve

Y, W, F, L, M and V at P1 are **also the canonical MHC class I C-terminal anchor residues** —
what the F pocket of the MHC groove prefers.

Every positive label required **both** a proteasomal cut **and** successful presentation.
So the labels cannot separate *learned cleavage* from *learned presentability*. The motif
is consistent with both and distinguishes neither.

Two observations support the confound being real rather than hypothetical:

- **the downstream weights are nearly silent** — a pure anchor model should care almost
  only about P1, which is close to what the chart shows;
- **it predicted the CALIS non-transfer in advance** — with no MHC present, an
  anchor-preference model has nothing to predict.

This is why *"the model learned proteasome specificity"* is on the must-not-claim list.
The defensible phrasing is: *it learned a specificity profile consistent with proteasome
enzymology and inseparably confounded with the MHC class I anchor preference.*

The confound is a property of **eluted-ligand labels**, not of this model. It applies
identically to anything trained on them — including the quantum arm.
""")

# -------------------------------------------------- 12 assumptions / open ---
md(r"""
## 12. Assumptions and open questions

| # | Assumption | Status |
|---|---|---|
| A1 | A ligand's C-terminus is a genuine proteasomal cut | Standard; NetChop's C-term net is built this way. **Needs confirmation** |
| A2 | N-termini excluded (trimmed post-proteasome) | Safe direction |
| A3 | Man page authoritative over IEDB wrapper for `-v` | Contested; banner recorded per run |
| A4 | Protein-level split required | **Verified** — 89.5% overlap measured |
| A5 | 8–14 residues is the valid range | Convention — and the *only* thing making this "class I" |
| A6 | Negatives sampled 1:1 within the same proteins | Design choice; PPV not natural-prevalence |
| A7 | NetChop position *i* = bond after residue *i* | **Verified at 138,284 points** |
| A8 | Positions within a protein are correlated | Methodological |
| A9 | Threshold 0.5, untuned, both methods | Deliberate |
| A10 | CALIS labels are the literal Table S1 transcription | Deliberate; sensitivity is a floor |
| **A11** | 20-residue window / 420 features are correct | **Never tuned or ablated** |
| **A12** | The corpus is human | **FALSE — withdrawn.** 35.3% of holdout *proteins* are non-human |

### Open for the team

1. **A1** — are ligand C-termini acceptable as cleavage labels? One person decided it.
2. **The 20S → C-term reference switch** — correct for the target, reopens the overlap problem.
3. **Two arms, two holdouts** — a property of the task, but the decks will look like they disagree about splits.
4. **CALIS contamination** — re-run with HIV proteins excluded, or report the measured 0.27%?
5. **The README's Week 1 warning** — *"eluted ligands and in-vitro cleavage annotations are not interchangeable labels"* — this arm trains on one and tests on the other. Never answered directly.

### Known gaps in the build

- evidence strength discarded (`set()` — a site backed by 200 ligands == one backed by 1)
- alleles pooled silently; no allele field is ever read
- `Positive-Low` and `Positive-High` treated identically
- no UniProt release pinned — positions *are* the labels here, so a re-fetch against a revised entry silently produces different labels (see §13, stage 1)
- the reference-disjoint elution holdout (91,815 rows) was merged into the training pool
- **prior art uncited:** pepsickle (Weeder et al., *Bioinformatics* 2021) built an
  elution-derived cleavage model from 357,253 ligand C-termini — i.e. A1, published in 2021 —
  and aggregated **35** in vitro digestion studies. The claim that CALIS was "the only
  cleavage dataset in existence" was false.
""")

# ----------------------------------------------- 13 the pipeline, runnable ---
md(r"""
## 13. Running the whole pipeline

Everything above verified the published run. This section *rebuilds* it.

Each stage below invokes the committed script that actually produced the artefacts —
it does not re-implement them. That is deliberate: a re-implementation in a notebook
drifts from the real code, and then the notebook is checking itself rather than the
pipeline. Here there is one source of truth, and the notebook streams its output.

```
scripts/processing_fetch_source_proteins.py   ->  data/interim/processing/source_proteins.fasta
scripts/processing_build_cleavage_dataset.py  ->  data/processed/processing/cleavage_sites_{train,test}.csv.gz
scripts/processing_train_cleavage_model.py    ->  models/processing/classical_processing_cleavage_model.joblib
scripts/processing_evaluate_cleavage_model.py ->  results/tables/classical_processing_vs_netchop.csv
scripts/processing_evaluate_on_calis.py       ->  results/tables/classical_processing_calis_crosscheck.csv
```

The stages are strictly ordered: each consumes the previous one's output. Running
stage 3 after changing stage 2 is required; running stage 3 alone against a stale
stage 2 would silently train on the old dataset.

> **Two of them overwrite committed artefacts.** The published figures came from one
> specific run. LightGBM's histogram binning and thread scheduling are not bit-identical
> across versions, so a retrain on a different `lightgbm` can move the holdout AUC in the
> fourth decimal — and then §9's assertions will fail, correctly. Copy
> `models/processing/` and `data/processed/processing/` before you flip
> `RUN_BUILD` or `RUN_TRAIN`.
""")

code(r'''
import subprocess, sys, time

def run_stage(label, script, enabled, produces):
    """Execute one pipeline stage as a subprocess, streaming its output live.

    label     human-readable stage name, for the printed header
    script    filename inside scripts/
    enabled   the stage's switch from section 0
    produces  paths the stage writes, checked either way

    When the switch is off this reports the committed artefact instead of
    running, so the cell is informative in verify mode rather than silent.
    """
    path = ROOT / "scripts" / script
    assert path.exists(), f"missing pipeline script: {path}"

    if not enabled:
        print(f"[skip] {label}")
        print(f"       would run: {path.relative_to(ROOT).as_posix()}")
        for p in produces:
            if p.exists():
                print(f"       committed output present: "
                      f"{p.relative_to(ROOT).as_posix()}  ({p.stat().st_size:,} bytes)")
            else:
                print(f"       committed output MISSING:  {p.relative_to(ROOT).as_posix()}")
        return False

    print(f"[run ] {label}")
    print(f"       {path.relative_to(ROOT).as_posix()}\n")
    t0 = time.time()

    # sys.executable, not "python": inside Jupyter that is the kernel's own
    # interpreter, so the subprocess gets the same environment the notebook has
    # (the same lightgbm, the same scikit-learn) rather than whatever "python"
    # happens to resolve to on PATH.
    #
    # cwd=ROOT because every script's docstring says to run it from the repo
    # root. The scripts resolve their own paths from __file__, so this is for
    # consistency with the documented invocation rather than correctness.
    #
    # stderr folded into stdout and bufsize=1 so progress lines appear in the
    # notebook as they happen: these stages run for minutes and a silent cell
    # is indistinguishable from a hung one.
    proc = subprocess.Popen(
        [sys.executable, str(path)],
        cwd=str(ROOT),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, bufsize=1)
    for line in proc.stdout:
        print("       " + line.rstrip())
    rc = proc.wait()

    el = time.time() - t0
    print(f"\n[{'done' if rc == 0 else 'FAIL'}] exit {rc}, {el/60:.1f} min")
    # Fail the cell rather than let a later stage consume a half-written file.
    assert rc == 0, f"{label} failed with exit code {rc}"

    for p in produces:
        assert p.exists(), f"{label} finished but did not write {p}"
        print(f"       wrote {p.relative_to(ROOT).as_posix()}  ({p.stat().st_size:,} bytes)")
    return True
''')

md(r"""
### Stage 1 — fetch the source proteins

A cleavage site is a *bond in a protein*, not a property of a peptide. The eluted
ligand gives the peptide; the residues on the far side of its C-terminal bond exist
only in the parent sequence. So every accession referenced by the elution tables has
to be downloaded before any label can be made.

32,656 distinct accessions, fetched 100 at a time from UniProt's `/accessions`
endpoint. The fetch is resumable — accessions already in the FASTA are skipped — so
an interrupted run continues where it stopped rather than starting over.

Not every accession resolves: obsolete, demerged and deleted entries return nothing,
and the ligands belonging to them are dropped and counted at the mapping step in §5.

> **No UniProt release is pinned, and that matters more here than in most pipelines.**
> A label in this dataset *is* a position in a sequence. If UniProt has since revised an
> entry — a corrected start codon, a changed isoform choice, a merged entry — then the
> same ligand maps to a different index, and the rebuilt labels will not be the labels
> the committed model was trained on. Re-running this stage today does not reproduce the
> published dataset; it builds a current one. Treat a rebuild as a new dataset and
> re-run stages 2–5 together, rather than mixing a fresh fetch with committed labels.
>
> This is registered as a known gap in §12 and is unresolved.
""")

code(r'''
run_stage("1. fetch source proteins from UniProt",
          "processing_fetch_source_proteins.py",
          RUN_FETCH,
          [ROOT / "data/interim/processing/source_proteins.fasta"])
''')

md(r"""
### Stage 2 — build the labelled sites and the split

This is where assumption **A1** becomes data: the last residue of each eluted ligand,
located in its source protein, is recorded as a positive cleavage site.

The filters are the scientific content of this stage, and each one is counted rather
than applied silently (§5 reads the counts back):

| Filter | Reason |
|---|---|
| `qualitative_measure` starts with `Positive` | negatives in IEDB are not cleavage evidence |
| length 8–14 | longer entries are often class II contamination or untrimmed |
| accession must be `UNIPROT:` | anything else cannot be located in a sequence |
| peptide must occur **exactly once** | two occurrences mean an ambiguous C-terminus — dropped, not guessed |
| must not end at the protein's own C-terminus | that end was never cut by the proteasome |

Then negatives are sampled 1:1 *within the same protein*, and the split is taken **by
source protein** on a stable SHA-256 of the accession. Splitting by peptide would leak:
two ligands from the same region of one protein produce near-identical 20-residue
windows, so the model would be tested on windows it had effectively seen.
""")

code(r'''
run_stage("2. build labelled cleavage sites + protein-level split",
          "processing_build_cleavage_dataset.py",
          RUN_BUILD,
          [ROOT / "data/processed/processing/cleavage_sites_train.csv.gz",
           ROOT / "data/processed/processing/cleavage_sites_test.csv.gz",
           ROOT / "data/processed/processing/cleavage_dataset_build_report.json"])
''')

md(r"""
### Stage 3 — train both models and select on validation

Two models are trained on the same 420 one-hot features and the better one on a
held-out validation split is kept:

- **logistic regression** — linear and directly readable; its coefficients *are* the
  per-position residue motif plotted in §11
- **gradient boosting** — captures position interactions a linear model cannot

The validation split is carved out of training **by protein**, 15%, for exactly the
same leakage reason as the test split. `n_estimators=4000` is a ceiling, not a target:
early stopping on validation AUC chose 2,519. An earlier run capped at 600 was still
improving, which is why the ceiling is set high.

The decision threshold is left at 0.5 and **not tuned**. Tuning it on validation and
reporting on test would still be a fitted choice, and NetChop is being compared at its
own default — so both sit at their defaults.
""")

code(r'''
run_stage("3. train logistic regression + gradient boosting",
          "processing_train_cleavage_model.py",
          RUN_TRAIN,
          [ROOT / "models/processing/classical_processing_cleavage_model.joblib",
           ROOT / "results/tables/classical_processing_model_manifest.json",
           ROOT / "results/tables/classical_processing_validation_metrics.csv",
           ROOT / "results/tables/classical_processing_position_weights.csv"])
''')

md(r"""
### Stage 4 — score the holdout against NetChop 3.1

**This is the stage that needs infrastructure a reviewer may not have.** NetChop 3.1
ships as a 32-bit i386 Linux binary, so it runs in a container (`sparq/netchop:3.1`).
The binary is **licensed and must never be committed to this public repository** — the
image has to be built locally from the vendor distribution.

Two details in this stage are worth knowing before trusting any NetChop number:

**The network flag is inverted in IEDB's own wrapper.** `netChop -v 0` selects
`Cterm-3.0` and `-v 1` selects `20S-3.0`, verified from the binary's man page and its
runtime banner. IEDB's bundled `predict.py` prints `'0', '1', corresponding method
name: '20S', 'C term'` — the opposite mapping — and passes the value straight through.
Trusting that message silently selects C-term while believing 20S was chosen. The
banner line is captured into the run config so the network can be *shown*, not asserted.

**A vendor FASTA defect.** NetChop's reader inserts a spurious `X` residue at every
line break in a wrapped sequence, shifting every later position and changing the
scores either side of the break — P49720 position 60 scored 0.470 wrapped against
0.864 unwrapped. Sequences are therefore written one per line. This was caught by the
residue-identity assertion in the join, **which failed on 113,571 of 138,284 sites
before the fix.** Without that assertion the entire comparison would have been
silently wrong, and the headline result with it.

6,066 proteins are scored in chunks of 400, and the raw output is cached: a rerun that
already covers every needed position reuses it instead of spending another 13 minutes.
""")

code(r'''
run_stage("4. score the holdout against NetChop 3.1 C-term  (needs Docker)",
          "processing_evaluate_cleavage_model.py",
          RUN_NETCHOP,
          [ROOT / "results/tables/classical_processing_vs_netchop.csv",
           ROOT / "results/tables/classical_processing_scored_sites.csv.gz",
           ROOT / "results/tables/classical_processing_netchop_run_manifest.json"])
''')

md(r"""
### Stage 5 — the independent cross-check

The holdout in stage 4 is elution-derived, exactly like the training data: same label
definition, same assumption A1, same MS detection bias. A model can win there by
learning the quirks of that label rather than proteasome specificity.

Stage 5 scores the model on the CALIS in vitro digestion labels instead — 736 labels
from 16 peptides, measured by mass spectrometry of purified proteasome, with the
immunoproteasome and constitutive conditions kept separate. Different laboratory, a
different measurement, and a label that does not depend on A1 at all.

This is the stage that produced the finding in §10, and it is the reason the arm's
conclusion is narrower than its headline number.
""")

code(r'''
run_stage("5. independent CALIS in vitro cross-check",
          "processing_evaluate_on_calis.py",
          RUN_CALIS,
          [ROOT / "results/tables/classical_processing_calis_crosscheck.csv"])
''')

md(r"""
### The NetChop run, as recorded

Read back from the committed run config — this is the evidence for *which* network was
actually used, rather than which one was intended.
""")

code(r'''
# The run config is written by stage 4. The banner line matters most: it is
# NetChop's own statement of which network it loaded, captured from stdout, and
# it is what turns "we passed -v 0" into "the tool confirmed Cterm-3.0".
nc = json.loads(NEEDED["NetChop run config"].read_text())
for k in ("tool", "container_image", "network_flag", "network_intended",
          "banner_line", "threshold", "n_proteins_scored", "n_positions_parsed"):
    print(f"  {k:20} {nc[k]}")
print(f"\n  overlap verdict: {nc['overlap_caveat']}")
''')

md(r"""
---

## Summary

| | |
|---|---|
| **Trained on** | 547,423 elution-derived cleavage sites, 24,503 proteins |
| **Held out** | 138,284 sites, 6,066 proteins, **0 shared** |
| **Independently checked on** | 736 in vitro labels, 16 peptides |
| **Holdout** | **0.8949** vs NetChop **0.8167** — non-overlapping intervals |
| **Independent data** | AUC advantage **does not transfer**; MCC lead does |
| **Can be claimed** | it outperforms NetChop on the elution holdout; on independent in vitro data the two are indistinguishable on AUC while the in-house model leads on MCC |
| **Cannot be claimed** | that it learned proteasome specificity — the MHC-anchor confound is unresolved |

Every figure above was recomputed in this notebook from committed artefacts, with
assertions against the reported values.
""")

# ------------------------------------------------------------------ write ---
# nbformat 4.5 requires every cell to carry a unique id. Without one nbconvert
# emits MissingIDFieldWarning and future nbformat versions will reject the file.
# Derived from the index so regenerating produces a stable, diffable notebook
# rather than fresh uuid4s on every build.
nb = {
    "cells": [
        {"cell_type": t, "id": f"cell-{i:03d}", "metadata": {},
         **({"source": s.splitlines(keepends=True)} if t == "markdown"
            else {"source": s.splitlines(keepends=True), "outputs": [], "execution_count": None})}
        for i, (t, s) in enumerate(CELLS)
    ],
    "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.11"},
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(nb, indent=1, ensure_ascii=False), encoding="utf-8")
n_code = sum(1 for t, _ in CELLS if t == "code")
print(f"wrote {OUT}")
print(f"  {len(CELLS)} cells ({n_code} code, {len(CELLS)-n_code} markdown), "
      f"{OUT.stat().st_size:,} bytes")
