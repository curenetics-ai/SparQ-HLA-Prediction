# Week 3, explained from scratch

## Everything I was asked to do, everything I did, and what it means — assuming you know nothing about this field

**Totan — antigen processing workstream, SparQ HLA Prediction**
**Week 3: 1–4 December 2026**
**Written for someone completely new to the field. Every term is explained.**

---

# Part 1 — The big picture

## 1.1 Your cells are constantly showing their homework

Every cell in your body is doing something slightly strange all the time. It takes
the proteins inside itself, chops them into tiny pieces, and holds those pieces up
on its outer surface — like a shop putting samples in the window.

Why? So your immune system can check them.

Your immune system has patrol cells called **T cells** whose job is to walk past
and inspect those samples. The logic is simple:

- If the samples all look like normal human protein pieces, the T cell moves on.
- If a sample looks **foreign** — a piece of virus protein, or a mutated protein
  from a cancer cell — the T cell concludes something is wrong inside that cell
  and kills it.

This is one of the main ways your body finds virus-infected cells and cancer
cells. The cell is essentially saying "here is a sample of what I'm making
inside", and the T cell is the inspector.

## 1.2 The three machines involved

Three pieces of machinery make this happen, in order:

**1. The proteasome — the shredder.**
A barrel-shaped machine inside the cell that chops up proteins. Think of it as a
paper shredder. It takes a long protein and cuts it into short fragments.

**2. TAP — the delivery van.**
A transporter that carries selected fragments from the inside of the cell into a
compartment where they can be loaded onto the display shelf.

**3. MHC class I — the display shelf.**
A protein that grips one fragment and carries it to the cell surface, holding it
out for inspection. In humans this is also called **HLA**, which is why the
project is named "SparQ HLA Prediction".

So the pipeline is:

```
long protein  ->  SHREDDER  ->  fragments  ->  VAN  ->  SHELF  ->  inspected by T cell
              (proteasome)              (TAP)      (MHC/HLA)
```

A fragment only gets inspected if it survives **all three** steps.

## 1.3 Why anyone would want to predict this

If you want to make a cancer vaccine or an immunotherapy, you need to know which
fragments of a tumour protein will actually end up on the display shelf. Those are
the ones a T cell can see, and therefore the ones worth putting in a vaccine.

Testing this in a laboratory is slow and expensive. So the field builds **computer
models** that predict it instead. You feed in a protein sequence and the model
tells you which fragments are likely to be displayed.

That is what this whole project is about.

## 1.4 Where my part fits

The project has two parallel workstreams:

| Who | Workstream | Which machine |
|---|---|---|
| Wasiu | HLA class I **binding** | the display shelf — which fragments does MHC grip? |
| **Me (Totan)** | **Antigen processing** | **the shredder — where does the proteasome cut?** |

I work on step one. My question is narrow and specific:

> **Given a protein, where will the proteasome cut it?**

Nothing about display shelves. Nothing about T cells. Just: where does the
shredder cut.

---

# Part 2 — The vocabulary

Before going further, here is every term you need. Come back to this if something
later is unclear.

## 2.1 Biology words

| Term | What it means |
|---|---|
| **Protein** | A long chain of building blocks called amino acids. Like a sentence made of letters. |
| **Amino acid** | One building block. There are 20 common ones, each written as a single letter: A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y. So a protein is literally written as a long string of letters: `MTLSPLLLFLPPLLLLLDV...` |
| **Peptide** | A short protein — a fragment. Usually 8–14 letters long for our purposes. |
| **Residue** | One amino acid at one place in a chain. "Residue 47" means the 47th letter. |
| **Bond** | The link between two neighbouring residues. A protein of 200 residues has 199 bonds. |
| **Cleavage** | Cutting a bond. When the proteasome cleaves, it breaks one bond and the chain becomes two pieces. |
| **C-terminus** | The tail end of a peptide. (The head end is the N-terminus.) |
| **Proteasome** | The shredder. |
| **Immunoproteasome** | A second version of the shredder that cells build when there is inflammation or infection. It cuts in slightly different places. |
| **Constitutive proteasome** | The everyday version of the shredder, present in normal cells. |
| **MHC class I / HLA** | The display shelf. |
| **Eluted ligand** | A fragment that was actually found sitting on a display shelf in a real experiment. "Eluted" means washed off the shelf so it could be measured. This is real-world evidence, not a prediction. |
| **UniProt** | A free public database holding the sequences of essentially all known proteins. Each protein has an ID like `P13284`. |

## 2.2 Computer and statistics words

| Term | What it means |
|---|---|
| **Model** | A computer program that has learned a pattern from examples and can make predictions on new cases. |
| **Training** | Showing the model many examples with the right answers attached, so it can learn the pattern. |
| **Training set** | The examples used for learning. Like practice questions with the answers in the back. |
| **Holdout / test set** | Examples the model has **never seen**, kept aside to test it honestly. Like the real exam. |
| **Leakage** | When exam questions accidentally appear in the practice set. The model looks brilliant but has really just memorised. This is the single most common way to fool yourself in machine learning. |
| **Label** | The right answer for one example. Here: "was this bond cut, yes or no?" |
| **Feature** | A piece of information the model is allowed to look at when predicting. |
| **Threshold** | Models output a number between 0 and 1 (a confidence). The threshold is where you draw the line between "yes" and "no". 0.5 is the usual default. |
| **Baseline** | Something simple to compare against, so you can tell whether your clever thing is actually clever. |
| **Benchmark / reference** | An existing, established tool you measure yourself against. |

## 2.3 The scoring words

These three come up constantly, so here they are properly.

**AUC** (Area Under the Curve) — a ranking score.

> Pick one bond that really was cut and one that really wasn't, at random. Does
> the model give the cut one a higher score? AUC is how often it gets that right.

- 0.5 = coin flip, no skill at all
- 1.0 = perfect
- 0.8 = picks the right one 80% of the time

AUC ignores the threshold entirely. It only cares about the ordering.

**MCC** (Matthews Correlation Coefficient) — a decision score.

Measures how good the actual yes/no answers are, and it stays honest even when one
answer is far more common than the other. Runs from −1 (always wrong) through 0
(no better than guessing) to +1 (perfect).

**Precision** (also called PPV) — when the model says "this bond was cut", how
often is it right?

**Why both AUC and MCC?** Because a model can rank well but decide badly. If it
orders every bond correctly but the yes/no line is drawn in the wrong place, AUC
is high and MCC is low. We saw exactly that this week, in both directions.

**Confidence interval** — a range showing how sure we are. "AUC 0.72
(0.64–0.78)" means the best estimate is 0.72, but with this much data the true
value could reasonably be anywhere from 0.64 to 0.78.

**Why this matters enormously:** if two models' intervals **overlap a lot**, you
cannot claim one is better. The difference might just be luck. This single rule
decided the honest conclusion of my week.

---

# Part 3 — What I was asked to do

The Week 3 plan gave me four jobs and one deliverable.

> **Inputs:** validated elution + cleavage data and processing split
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

### In plain English

**Job 1 — Decide exactly what you are predicting, and what you will compare
against.**
Before building anything, write down precisely what question the model answers,
where the right answers come from, and which existing tool is the fair yardstick.

**Job 2 — Build the model.**
Train a computer model that predicts proteasome cutting. "Classical" here means
the ordinary-computer version. (The project is also building a **quantum**
computing version — my model is the conventional comparison it will be measured
against. "Classical" means "not quantum", not "not modern".)

**Job 3 — Test it and compare.**
Measure it on data it has never seen, and put the established tool through exactly
the same test.

**Job 4 — Write down everything that is uncertain or imperfect.**
How much data survived processing, which labels are ambiguous, and a known
counting discrepancy from an earlier week.

---

# Part 4 — What I actually did

## 4.1 First problem: there was almost no data to train on

The obvious thing is to train on cleavage data. So I looked at what cleavage data
the project has.

There is exactly one dataset: **CALIS 2015** — a published experiment with
**16 peptides** and 736 labels.

Sixteen. You cannot train a model on sixteen examples; it would memorise them and
learn nothing general. And worse, that dataset was already being used as the exam
for Week 2's work. Training on it would destroy the only honest test the
workstream had.

**So the task as literally written was not possible.** I had to find another way.

## 4.2 The insight that unlocked the week

The project also holds a large pile of **eluted ligands** — 1.19 million fragments
that were genuinely found sitting on display shelves in real experiments.

Here is the key realisation:

> **If a fragment was found on a shelf, the proteasome must have cut the protein
> at the fragment's tail end. That cut physically happened. It is an observation,
> not a guess.**

So every one of those 1.19 million fragments silently contains a cleavage fact:
*this particular bond was cut*.

A detail that matters: I only use the **tail end** (C-terminus), never the head
end. That is because the proteasome creates the tail, but the head gets trimmed
afterwards by different machinery. Only the tail is clean evidence about the
shredder.

This is not a trick I invented. It is exactly how NetChop — the established tool I
am compared against — was built. So I am using the same construction as my
yardstick.

## 4.3 The catch, and what fixed it

A fragment on its own is useless for this.

To ask "was this bond cut?" you need to see the sequence **on both sides** of the
bond. A fragment only shows you the letters up to its tail. Everything after the
cut belongs to the parent protein, and is missing.

```
parent protein:  ... L A T D V Q T V A Q R L K F R ...
fragment found:  ... L A T D V |
                               ^ cut here
                                 ? ? ? ? ?  <- we need these, and the fragment doesn't have them
```

So I checked whether the elution data records which protein each fragment came
from.

**It does.** A column called `parent_source_antigen_iri` holds a UniProt ID on
**95.7%** of rows. That one column made the entire week possible. Without it there
would have been no model.

## 4.4 Discovery: the existing exam paper was unusable

The project already had a train/test split, made for the binding workstream. I
checked whether I could reuse it. Two measurements:

```
shared peptides : 0 of 54,579      (0.0%)
shared proteins : 14,384 of 16,066 (89.5%)
```

**What this says:** no test *fragment* appears in training — good. But 89.5% of
test *proteins* do appear in training.

**Why that's fine for Wasiu and fatal for me.**

Wasiu's model looks at a fragment and an HLA type. His test fragments are genuinely
new, so his exam is fair.

My model doesn't look at fragments. It looks at **a window of letters around a
position in a protein**. If it already studied 89.5% of the exam's proteins, it
can memorise "in protein P, position 412 gets cut" instead of learning what a
cutting site looks like in general. Two fragments from the same region of one
protein produce almost identical windows — which could land on opposite sides of
the split.

That is textbook **leakage**. So I built my own split, grouped by **protein**:
every protein goes entirely to training or entirely to testing, never both.

This also happens to match the "independence rule" written on the Week 3 plan —
each workstream runs its own data and evaluation.

## 4.5 Downloading 32,649 proteins

To place each fragment inside its parent protein, I needed the parent protein
sequences. 32,656 of them.

I wrote a script to download these from UniProt. **The first attempt failed
completely.** I used the wrong endpoint and built requests like
`accession:P12345 OR accession:P67890 OR ...` with 150 IDs — making a web address
far too long. The server rejected every request, and my automatic retries then got
me temporarily rate-limited for making too many requests.

I rewrote it to use UniProt's bulk-lookup endpoint, 100 IDs per request, one
second apart, and respecting the server's instructions when it asks you to slow
down. Then I tested on 100 IDs before launching the whole thing.

**Result: 32,649 of 32,656 — 99.98%.** The 7 failures are proteins UniProt has
since deleted. Fragments from them get dropped later and counted.

## 4.6 Building the dataset

Now the real construction. For each of 1.28 million fragment records:

1. **Keep only positives.** Some records say a peptide was tested and *not* found
   on a shelf. That tells us nothing about cutting, so it's excluded.
2. **Keep lengths 8–14.** The normal size range for this type of display shelf.
   Longer entries are often a different system entirely, and their tail ends are
   not reliable evidence about the proteasome.
3. **Look up the parent protein.**
4. **Find the fragment inside the protein** by exact text search.
5. **If it appears more than once — drop it.** If `PEVIPMF` appears twice in the
   protein, we cannot tell which copy was on the shelf, so we don't know which
   bond was cut. Guessing would inject wrong answers. Dropped and counted: 2,077.
6. **If the fragment ends exactly at the protein's own end — drop it.** That end
   wasn't cut by anything; it's just where the protein stops. Dropped and counted:
   12,509.
7. **Otherwise: mark that position as a cut site.** A positive example.

Every single row accounted for:

| What happened | Rows | Share |
|---|---|---|
| Used successfully | 1,135,657 | 88.6% |
| Wrong length | 53,861 | 4.2% |
| No protein ID | 49,560 | 3.9% |
| Not a positive result | 22,999 | 1.8% |
| Ends at the protein's own end | 12,509 | 1.0% |
| Not found in the protein | 4,571 | 0.4% |
| Ambiguous — appears twice | 2,077 | 0.2% |

(That last 0.4%: usually the database recorded a slightly different version of the
protein than the one on file.)

**Then the negatives.** A model needs "not cut" examples too, or it would learn to
answer "yes" to everything. I sampled other positions **from the same proteins**.

Why the same proteins? Because different proteins have different letter mixes. If
negatives came from different proteins, the model could cheat by learning
"protein-type A versus protein-type B" instead of learning about cutting. Keeping
both classes inside the same proteins removes that shortcut.

**The windows.** For every position, I extract 10 letters before the bond and 10
after — a 20-letter window. Where a window runs off the end of a protein, the
missing slots are filled with `X` for "nothing here".

**Final dataset:**

| | Cut sites | Not-cut sites | Proteins |
|---|---|---|---|
| Training | 273,730 | 273,693 | 24,503 |
| Test (exam) | 69,142 | 69,142 | 6,066 |
| **Shared proteins** | | | **0** |

From 16 usable examples to 685,707. That zero is the number that makes the exam
honest, and I verified it rather than assuming it.

## 4.7 The honesty problem buried in the negatives

This is the most important caveat in the whole week, and it needs saying clearly.

**A "not cut" label does not actually mean "not cut".** It means *"we never
observed a fragment ending here."*

Those are very different. A bond could have genuinely been cut, but the resulting
fragment was never transported by the van, or never gripped by the shelf, or was
simply too faint for the measuring instrument to detect. It would still be
labelled "not cut" in my data.

**So the errors run in one direction only:**

- "Not cut" labels that are secretly cut sites — **common**
- "Cut" labels that weren't really cut — **rare** (a fragment on a shelf really
  was cut)

**The consequence:** when my model says "cut" and the data says "not cut", we
cannot tell whether the model was wrong or the experiment just missed it. So the
measured precision is a **floor** — the true value can only be better, never
worse.

This applies equally to my model and to NetChop, so the comparison between them
stays fair. But neither one's precision number should be quoted on its own as if
it were exact.

## 4.8 Training the model

**Features.** Each 20-letter window becomes 420 yes/no switches: 20 positions ×
21 possible symbols. "Is position 1 the letter A? Is position 1 the letter C?..."
That is all the model gets. No extra biology, no 3D structure, no chemistry —
deliberately, so it sees **less** information than NetChop does, not more.

**Two candidates:**

- **Logistic regression** — a simple method that learns one weight per
  (position, letter). Readable: you can print out the exact pattern it learned.
- **Gradient boosting** — builds thousands of small decision rules that combine.
  More powerful, harder to read.

| Model | AUC | MCC |
|---|---|---|
| Gradient boosting | **0.894** | 0.637 |
| Logistic regression | 0.872 | 0.599 |

Gradient boosting won, so that's the one kept.

**A detail worth telling you, because it shows how these things go wrong
quietly.** My first run allowed up to 600 rounds of learning, and it finished at
exactly 600. That's suspicious — hitting the ceiling exactly usually means it was
still improving when I stopped it. I raised the limit to 4,000; it stopped on its
own at 2,519, and the score improved from 0.890 to 0.894. The limit should be a
ceiling the model never reaches, not a target it hits.

I exported the logistic regression's learned pattern anyway, even though it lost.
It is a human-readable table of which letters favour cutting at which positions,
and you can check it against known proteasome chemistry. The winning model cannot
give you that.

## 4.9 Comparing against NetChop — and the bug that nearly ruined it

**NetChop** is the established tool, from a Danish technical university. It has
been the standard for about 20 years. My job was to put it through exactly the
same exam.

So I ran NetChop on all 6,066 exam proteins and lined its answers up against mine,
position by position — 138,284 positions.

**Here is the part worth reading twice.**

I had carried over a safety check from Week 2. At every position where I line up
my data against NetChop's, the check asks: *does the letter NetChop reports at
this position match the letter actually in the protein at this position?*

It should always match. It is a trivial check. It should never fire.

**It failed on 113,571 of 138,284 positions** and the program stopped itself.

Investigating: at position 62 of protein P49720, NetChop said `Q`. The protein has
`T`. But when I ran that same protein on its own, everything matched perfectly.
The only difference was formatting — protein sequences are conventionally written
wrapped across lines of 60 letters, and my single-protein test had written it all
on one line.

**NetChop inserts a fake `X` residue at every line break.**

| Position | The real protein | NetChop, wrapped | NetChop, one line |
|---|---|---|---|
| 60 | V | V | V |
| 61 | Q | **X** (invented) | Q |
| 62 | T | Q | T |
| 63 | V | T | V |

Every position after the break is shifted by one. And it is worse than
mis-numbering: **the predictions themselves change**, because the invented letter
sits inside the window NetChop looks at. Position 60 scored **0.470** wrapped and
**0.864** unwrapped. Same protein, same position, same tool — a completely
different answer purely because of line formatting.

**Why this is the most important thing I did all week.** Without that check, the
program would have finished, produced a full set of confident-looking numbers, and
been completely wrong. Nothing would have looked broken. And because NetChop is my
*competitor* in this comparison, the bug would have **damaged my opponent's score
and made my model look better than it is.** I would have published a flattering,
false result.

Fix: write each sequence on one line. Mismatches went from 113,571 to **1**.

I chased that last one down too, rather than ignoring it. Protein P62341,
position 49: NetChop says `X`, the protein says `U`. `U` is **selenocysteine**, a
rare 21st amino acid that NetChop's alphabet doesn't include, so it substitutes
`X`. That is a harmless naming difference at the correct position, not a
misalignment — so I allowed that specific case and left the check strict for
everything else.

**The result:**

| On my exam | My model | NetChop |
|---|---|---|
| AUC | **0.895** (0.892–0.897) | 0.817 (0.814–0.820) |
| MCC | **0.644** | 0.496 |
| Precision | **0.805** | 0.727 |

A clear, decisive win. The confidence intervals don't even come close to
overlapping.

**And I did not believe it.**

## 4.10 The test nobody asked for

Here is why I didn't believe it.

My exam and my practice questions **came from the same place** — the same
database, the same laboratories, the same measuring instruments, the same biases.

A model trained on that can learn things that have nothing to do with the
proteasome:

- which fragments are easy for a mass spectrometer to detect
- which fragment lengths are over-represented
- which HLA types were studied most

None of that is cleavage biology. It's knowledge about **how the data was
collected**. And NetChop cannot use any of it, because NetChop has never seen this
data.

So the comparison cannot tell apart two very different explanations:

- **(a)** my model is better at predicting cleavage
- **(b)** my model is better at *this particular dataset*

To separate them, you need data collected a completely different way. And that is
what CALIS is:

| | My training data | CALIS |
|---|---|---|
| What was measured | fragments found on display shelves | direct digestion in a test tube |
| How it was measured | mass spectrometry | Edman sequencing |
| Which bonds labelled | only fragment tail ends | every internal bond |
| Source organism | human proteins | HIV proteins |

Different experiment, different instrument, different organism. And because I
trained only on human proteins while CALIS is HIV, it is provably disjoint from my
training data.

So I ran both models on CALIS, even though it wasn't on the plan.

**The result:**

| | My model | NetChop C-term | NetChop 20S |
|---|---|---|---|
| CALIS, immunoproteasome | 0.685 (0.635–0.732) | **0.720** (0.657–0.777) | 0.726 |
| CALIS, constitutive | 0.619 (0.548–0.688) | **0.636** (0.580–0.695) | 0.681 |

**My 0.078 advantage vanished — and slightly reversed.**

Look at the intervals, though: 0.635–0.732 against 0.657–0.777. They overlap
heavily. So the honest statement is **not** "NetChop is better". It is:

> On independent data the two are not statistically distinguishable, and the
> decisive advantage my model showed on its own exam did not transfer.

Which means a large part of that margin was explanation **(b)**, not **(a)**.

**Two things count against my model here and I did not correct them.** CALIS
peptides are only 17–30 letters long, so a 20-letter window runs off the ends —
**19.8% of my windows are padding**, whereas training windows came from full
proteins. And the targets differ slightly: mine predicts tail-end cutting, CALIS
labels every internal bond.

## 4.11 One real win

AUC isn't the only measure, and MCC tells the opposite story:

| | My model | NetChop C-term | NetChop 20S |
|---|---|---|---|
| CALIS, immunoproteasome | **0.361** | 0.314 | 0.359 |
| CALIS, constitutive | **0.269** | 0.154 | 0.229 |

**Best in both conditions.**

So my model **ranks** worse than NetChop but **decides** better. Remember AUC is
about ordering and MCC is about the actual yes/no answers: my model draws the
yes/no line in a better place.

This fits a finding from Week 2 — NetChop's factory-default cutoff of 0.5 is badly
placed. On everyday-proteasome data it was no better than a rule that says "never
cut" about anything.

---

# Part 5 — The honest conclusion

I could have written: **"the in-house model beats NetChop by 0.078 AUC."** It is
defensible from the exam results alone. Nobody would have challenged it.

It is also probably not true.

What the evidence actually supports:

1. On data resembling its training data, the model is **very good** — AUC 0.895.
2. On independent data measured a different way, it is **no better than NetChop**,
   and possibly slightly worse on ranking.
3. It **does decide better** at the default threshold, consistently.
4. Therefore a large part of (1) was learning the dataset, not learning the
   biology.

And the warning that matters most to the project:

> **If the quantum model and the classical model are both tested only on the
> elution holdout, both will be rewarded for learning the same measurement
> artifacts — and the comparison between them inherits that flaw.** Independent
> validation data belongs in the evaluation design.

That is worth considerably more to SparQ than a flattering number would have been.

---

# Part 6 — Jobs against outcomes

| # | Asked | Status | What exists |
|---|---|---|---|
| 1 | Confirm target, labels, reference | Done | Decision document |
| 2 | Train a classical processing model | Done | Trained model + configuration |
| 3 | Evaluate on holdout, compare to reference | Done | Comparison tables, both evaluations |
| 4 | Document support, ambiguous labels, CALIS caveat | Data done, write-up pending | Full row-by-row accounting |
| — | **Friday: model + config + evaluation** | All three exist | 24 files |

## Still outstanding

1. Write the formal Week 3 report.
2. Put the CALIS counting discrepancy into a Week 3 document — it is currently
   recorded in Week 2's documents and printed by the script on every run, but not
   yet written into a Week 3 write-up.

**What that discrepancy is:** the CALIS paper's own table and its own text
disagree about how many cut sites there were. The table says 140 and 139; the text
says 148/150 in one place and 150/148 in another — the paper even contradicts
itself between its own two sections. I used the table exactly as printed and
changed nothing. If the text is right, roughly 6–8% of the real cut sites are
missing from my answer key, which would make every sensitivity number a floor.

## Three questions for Suraj

1. **Am I allowed to use fragment tail-ends as cutting evidence?** Week 2's
   instruction said "do not use NetChop to score EL ligands". That meant: don't
   take a cutting prediction and pretend it's a display prediction. What I did is
   the reverse — take a *real observed* fragment end and use it as a cutting
   *fact*. Different operation, and it is how NetChop itself was built. But it is
   an interpretation, so it should be confirmed rather than assumed.
2. **Was switching the reference from NetChop's 20S network to its C-term network
   right?** Week 2's target was test-tube digestion, which matches 20S. Week 3's
   target is fragment tail-ends, which is exactly what C-term was trained on. The
   target changed, so the yardstick changed.
3. **Is it acceptable that the two workstreams now use different exam papers?**
   The shared one leaks for cleavage, as measured above.

---

# Part 7 — Quick glossary

| Term | Short version |
|---|---|
| **Amino acid** | One building block of a protein; 20 common ones, each a letter |
| **AUC** | Ranking score. 0.5 = useless, 1.0 = perfect |
| **Baseline** | Something simple to compare against |
| **C-terminus** | The tail end of a protein fragment |
| **CALIS 2015** | A published test-tube digestion experiment; 16 peptides, 736 labels |
| **Classical** | Here: ordinary computing, as opposed to quantum |
| **Cleavage** | Cutting a bond in a protein |
| **Constitutive proteasome** | The everyday shredder |
| **Confidence interval** | The range the true value probably sits in |
| **Eluted ligand** | A fragment genuinely observed on a display shelf |
| **Feature** | A piece of information the model may look at |
| **Gradient boosting** | A method building many small rules that vote |
| **Holdout** | Data kept aside as an honest exam |
| **HLA / MHC class I** | The display shelf |
| **Immunoproteasome** | The inflammation version of the shredder |
| **Label** | The right answer for one example |
| **Leakage** | Exam answers accidentally present in practice material |
| **Logistic regression** | A simple, readable prediction method |
| **MCC** | Decision score, honest under imbalance. −1 to +1 |
| **NetChop** | The established cleavage-prediction tool; my reference |
| **NetCTLpan** | A tool that blends cleavage, transport and binding into one score |
| **Peptide** | A short protein fragment |
| **Precision / PPV** | When it says yes, how often is it right |
| **Proteasome** | The shredder |
| **Residue** | One amino acid at one position |
| **T cell** | The immune inspector |
| **TAP** | The delivery van |
| **Threshold** | Where you draw the yes/no line |
| **Training set** | Examples used for learning |
| **UniProt** | Public protein sequence database |
| **Window** | The stretch of letters around a position that the model looks at |
