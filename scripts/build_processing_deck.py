#!/usr/bin/env python3
"""
Week 3 antigen-processing deck -> 1920x1080 landscape PDF.

Follows the same narrative format as the binding arm's deck (numbered sections,
metric cards, design-control checklists, interpretation guardrails, close-out)
but uses its own visual identity: ink surface, gold eyebrow, blue/orange data.

Palette validated with the dataviz validator against surface #11191f:
  #4a9eea (in-house) / #d2792a (NetChop) -- PASS on all five checks.

Run from the project root:
    py scripts/build_processing_deck.py
"""
from __future__ import annotations
import shutil, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_PDF = ROOT / "docs" / "presentations" / "SparQ_Week3_Processing_Arm_Update.pdf"

BG, CARD, CARD2 = "#11191f", "#1b2731", "#1e2a34"
GOLD, INK, DIM, RULE = "#e8b35a", "#f2f6f9", "#a7b6c2", "#2b3844"
BLUE, ORANGE, GREEN = "#4a9eea", "#d2792a", "#3fb37f"

CSS = f"""
@page {{ size: 1920px 1080px; margin: 0; }}
* {{ box-sizing: border-box; margin: 0; padding: 0; }}
body {{ background: {BG}; font-family: "Segoe UI", system-ui, sans-serif;
        -webkit-print-color-adjust: exact; print-color-adjust: exact; }}
.slide {{ width: 1920px; height: 1080px; background: {BG}; color: {INK};
          padding: 66px 78px 54px; position: relative; overflow: hidden;
          page-break-after: always; break-after: page; }}
.slide:last-child {{ page-break-after: auto; break-after: auto; }}
.eyebrow {{ color: {GOLD}; font-size: 19px; font-weight: 700; letter-spacing: .14em;
            text-transform: uppercase; margin-bottom: 16px; }}
h1 {{ font-size: 54px; font-weight: 650; letter-spacing: -.015em; line-height: 1.1;
      white-space: nowrap; }}
.rule {{ height: 1px; background: {RULE}; margin: 30px 0 36px; }}
.foot {{ position: absolute; left: 78px; right: 78px; bottom: 36px;
         display: flex; justify-content: space-between; align-items: flex-end;
         color: #67798a; font-size: 16px; line-height: 1.45; }}
.foot .pg {{ color: {GOLD}; letter-spacing: .1em; font-weight: 600; white-space: nowrap;
             padding-left: 40px; }}
.row {{ display: flex; gap: 22px; }}
.card {{ background: {CARD}; border-radius: 9px; padding: 29px 30px; flex: 1; }}
.card.k {{ border-left: 4px solid {BLUE}; }}
.card.o {{ border-left: 4px solid {ORANGE}; }}
.card.g {{ border-left: 4px solid {GREEN}; }}
.card.x {{ border-left: 4px solid #8c93a0; }}
.lbl {{ color: {GOLD}; font-size: 15px; font-weight: 700; letter-spacing: .1em;
        text-transform: uppercase; margin-bottom: 12px; }}
.big {{ font-size: 48px; font-weight: 680; letter-spacing: -.02em; line-height: 1; }}
.big.s {{ font-size: 38px; }}
.sub {{ color: {DIM}; font-size: 18.5px; margin-top: 11px; line-height: 1.55; }}
.sub b {{ color: {INK}; font-weight: 620; }}
.note {{ color: #7b8b99; font-size: 16px; margin-top: 9px; line-height: 1.5; }}
.ck {{ display: flex; gap: 14px; align-items: baseline; margin-bottom: 15px; }}
.ck i {{ width: 11px; height: 11px; border-radius: 2px; flex: none;
         position: relative; top: 1px; }}
.ck .t {{ font-size: 19.5px; font-weight: 620; width: 286px; flex: none; }}
.ck .d {{ color: {DIM}; font-size: 18.5px; line-height: 1.5; }}
.box {{ border-radius: 8px; padding: 23px 28px; margin-top: 28px; }}
.box.warn {{ background: #2a2113; border-left: 4px solid {GOLD}; }}
.box.ok {{ background: #14281f; border-left: 4px solid {GREEN}; }}
.box .h {{ color: {GOLD}; font-size: 15px; font-weight: 700; letter-spacing: .1em;
           text-transform: uppercase; margin-bottom: 9px; }}
.box.ok .h {{ color: {GREEN}; }}
.box p {{ color: #cbd6df; font-size: 18.5px; line-height: 1.6; }}
table {{ width: 100%; border-collapse: collapse; }}
th {{ color: {GOLD}; font-size: 14px; font-weight: 700; letter-spacing: .09em;
      text-transform: uppercase; text-align: left; padding: 0 14px 11px 0; }}
td {{ font-size: 19.5px; padding: 13px 14px 13px 0; border-top: 1px solid {RULE};
      color: {DIM}; }}
td.n {{ color: {INK}; font-weight: 650; font-variant-numeric: tabular-nums; }}
td.w {{ color: {INK}; font-weight: 600; }}
.bar {{ height: 17px; border-radius: 0 4px 4px 0; display: inline-block;
        vertical-align: middle; }}
.brow {{ display: flex; align-items: center; gap: 15px; margin-bottom: 13px; }}
.brow .nm {{ width: 250px; font-size: 18.5px; color: {DIM}; flex: none; text-align: right; }}
.brow .vl {{ font-size: 19.5px; font-weight: 650; font-variant-numeric: tabular-nums;
             width: 160px; }}
.lgd {{ display: flex; gap: 26px; margin-top: 16px; padding-left: 246px; }}
.lgd span {{ color: {DIM}; font-size: 16px; display: flex; align-items: center; gap: 9px; }}
.lgd i {{ width: 13px; height: 13px; border-radius: 3px; }}
.col2 {{ display: flex; gap: 26px; }}
.ttl {{ font-size: 64px; font-weight: 680; letter-spacing: -.02em; line-height: 1.08; }}
.lede {{ font-size: 25px; color: {DIM}; margin-top: 22px; }}
.claim {{ font-size: 23px; font-weight: 600; line-height: 1.5; max-width: 1180px; }}
.meta {{ color: #67798a; font-size: 18px; margin: 30px 0 26px; }}
.sidebar {{ position: absolute; right: 0; top: 0; bottom: 0; width: 470px;
            background: {CARD2}; border-left: 3px solid {GOLD}; }}
.sb {{ position: absolute; right: 78px; top: 150px; width: 330px; }}
.sb .q {{ color: {GOLD}; font-size: 15px; font-weight: 700; letter-spacing: .1em;
          text-transform: uppercase; margin-bottom: 20px; }}
.sb .n {{ font-size: 36px; font-weight: 680; letter-spacing: -.02em; }}
.sb .l {{ color: {DIM}; font-size: 16px; margin: 5px 0 24px; }}
ul {{ list-style: none; }}
li {{ color: {DIM}; font-size: 19.5px; line-height: 1.55; margin-bottom: 17px;
      padding-left: 22px; position: relative; }}
li:before {{ content: ""; position: absolute; left: 0; top: 9px; width: 8px;
             height: 8px; border-radius: 50%; background: {GOLD}; }}
li.g:before {{ background: {GREEN}; }}
li.o:before {{ background: {ORANGE}; }}
li b {{ color: {INK}; font-weight: 640; }}
"""


def bar(pct: float, color: str) -> str:
    return f'<span class="bar" style="width:{pct*820:.0f}px;background:{color}"></span>'


S = []

# ---- 1 title --------------------------------------------------------------
S.append(f"""
<div class="eyebrow">SPARQ-HLA-Prediction &nbsp;/&nbsp; Research update</div>
<div class="ttl">Week 3<br>Classical processing model</div>
<div class="lede">Antigen-processing workstream &mdash; proteasomal cleavage</div>
<div class="rule" style="max-width:900px"></div>
<div class="meta">1&ndash;4 December 2026 &nbsp;&middot;&nbsp; Totan &nbsp;&middot;&nbsp; stage 1 of the presentation pathway</div>
<div class="claim">In-house gradient boosting beats NetChop 3.1 decisively on the elution
holdout (<b style="color:{BLUE}">0.8949</b> vs <b style="color:{ORANGE}">0.8167</b> AUC,
non-overlapping intervals). The advantage does <b>not</b> transfer to independent
<i>in vitro</i> data, where the two are statistically indistinguishable on AUC and
the in-house model leads on decision quality.</div>
<div class="sidebar"></div>
<div class="sb">
  <div class="q">Scale of the arm</div>
  <div class="n">547,423</div><div class="l">training cleavage sites, 24,503 proteins</div>
  <div class="n">138,284</div><div class="l">holdout sites, 6,066 proteins &mdash; 0 shared</div>
  <div class="n">736</div><div class="l">independent <i>in vitro</i> labels (16 peptides)</div>
</div>
<div style="margin-top:54px;width:1010px">
  <div class="lbl" style="margin-bottom:18px">In this deck</div>
  <div style="display:flex;gap:26px;color:{DIM};font-size:17px;line-height:1.75">
    <div style="flex:1"><b style="color:{INK}">01</b> Task reconstruction<br>
      <b style="color:{INK}">02</b> Dataset &amp; controls</div>
    <div style="flex:1"><b style="color:{INK}">03</b> Holdout performance<br>
      <b style="color:{INK}">04</b> Independent validation</div>
    <div style="flex:1"><b style="color:{INK}">05</b> What was learned<br>
      <b style="color:{INK}">06</b> NetChop reference</div>
    <div style="flex:1.1"><b style="color:{INK}">07</b> Week 3 close-out<br>
      <span style="color:#67798a">Detail in the companion report</span></div>
  </div></div>
<div class="foot"><div>Prepared for the Week 3 team checkpoint. All figures reproduced from committed artefacts.</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 1</div></div>
""")

# ---- 2 task reconstruction ------------------------------------------------
S.append(f"""
<div class="eyebrow">01 / Task reconstruction</div>
<h1>The plan's three inputs were each unusable as supplied</h1>
<div class="rule"></div>
<div class="row">
  <div class="card x"><div class="lbl">Cleavage data</div>
    <div class="big s">16 peptides</div>
    <div class="sub"><b>Unusable for training.</b> 736 labels, one 2015 experiment
    &mdash; and already the Week&nbsp;2 benchmark holdout. Training on it destroys the
    only independent evaluation this arm has.</div></div>
  <div class="card x"><div class="lbl">Elution data</div>
    <div class="big s">1,281,254 rows</div>
    <div class="sub"><b>Right scale, wrong label.</b> Eluted ligands record
    <i>presentation</i>, not cleavage. Usable only after transformation.</div></div>
  <div class="card x"><div class="lbl">Shared split</div>
    <div class="big s">89.5% overlap</div>
    <div class="sub"><b>Leaks for this task.</b> Peptide-disjoint but not
    protein-disjoint &mdash; 14,384 of 16,066 holdout proteins also appear in training.
    Correct for binding; fatal for a window model.</div></div>
</div>
<div class="box ok"><div class="h">The bridge &mdash; one physical fact</div>
<p>An eluted ligand exists only because the proteasome cut at its C&#8209;terminus. That
single observation converts elution data at elution scale into cleavage labels, and is
how the arm obtained a trainable dataset without touching the 16&#8209;peptide holdout.
It is assumption <b>A1</b>, and it is the largest in this workstream.</p></div>
<div class="foot"><div>Recorded in <i>docs/week3_processing_target_decision.md</i>. The decision was made and documented by one person; it is on the confirm list.</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 2</div></div>
""")

# ---- 3 dataset ------------------------------------------------------------
S.append(f"""
<div class="eyebrow">02 / Dataset and design controls</div>
<h1>One corpus, split by protein, verified after the build</h1>
<div class="rule"></div>
<div class="row">
  <div class="card k"><div class="lbl">Training</div><div class="big">547,423</div>
    <div class="sub">cleavage sites &middot; 24,503 proteins<br>273,730 positive / 273,693 negative</div></div>
  <div class="card k"><div class="lbl">Holdout</div><div class="big">138,284</div>
    <div class="sub">cleavage sites &middot; 6,066 proteins<br>69,142 positive / 69,142 negative</div></div>
  <div class="card o"><div class="lbl">Independent check</div><div class="big">736</div>
    <div class="sub">in vitro labels &middot; 16 peptides<br>Calis et al. 2015, two proteasome types</div></div>
</div>
<div class="rule" style="margin:28px 0 22px"></div>
<div style="display:flex;gap:46px">
<div style="flex:1.25">
  <div class="lbl" style="margin-bottom:16px">Design controls</div>
  <div class="ck"><i style="background:{GREEN}"></i><div class="t">Protein-level split</div>
    <div class="d">Stable SHA-256 of the UniProt accession. <b style="color:{INK}">0 proteins shared</b> &mdash; verified after the build, not assumed.</div></div>
  <div class="ck"><i style="background:{GREEN}"></i><div class="t">Position alignment</div>
    <div class="d">Residue identity asserted at all <b style="color:{INK}">138,284</b> join points. This check caught the NetChop FASTA defect.</div></div>
  <div class="ck"><i style="background:{GOLD}"></i><div class="t">Residual window leak</div>
    <div class="d"><b style="color:{INK}">4,591 / 138,284 (3.32%)</b> test windows recur verbatim in training &mdash; homologues and shared domains. All results reported twice.</div></div>
  <div class="ck"><i style="background:{GOLD}"></i><div class="t">Artificial prevalence</div>
    <div class="d">Negatives sampled 1:1 within the same proteins. PPV is not a natural-prevalence estimate.</div></div>
</div>
<div style="flex:1">
  <div class="lbl" style="margin-bottom:16px">Row accounting &mdash; 1,281,254 read</div>
  <table>
    <tr><td class="w">Ligands mapped to source protein</td><td class="n" style="text-align:right">1,135,657</td></tr>
    <tr><td>Dropped &mdash; length outside 8&ndash;14</td><td class="n" style="text-align:right">53,861</td></tr>
    <tr><td>Dropped &mdash; no accession</td><td class="n" style="text-align:right">49,560</td></tr>
    <tr><td>Dropped &mdash; not a positive</td><td class="n" style="text-align:right">22,999</td></tr>
    <tr><td>Dropped &mdash; at protein C-terminus</td><td class="n" style="text-align:right">12,509</td></tr>
    <tr><td>Dropped &mdash; peptide not in protein</td><td class="n" style="text-align:right">4,571</td></tr>
    <tr><td>Dropped &mdash; ambiguous location</td><td class="n" style="text-align:right">2,077</td></tr>
  </table>
  <div class="note">1.14M ligands collapse to 342,872 distinct cleavage sites &mdash; about 3.3
  ligands per site, the signature of N-terminal trimming producing length variants that
  share one C-terminus.</div>
</div></div>
<div class="foot"><div>Corpus is 91.7% human by site, 64.7% human by protein (rat and <i>T. gondii</i> make up most of the rest). No organism filter was applied &mdash; measured 3 Dec, assumption A12.</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 3</div></div>
""")

# ---- 4 holdout ------------------------------------------------------------
S.append(f"""
<div class="eyebrow">03 / Holdout performance</div>
<h1>Gradient boosting leads NetChop by a non-overlapping margin</h1>
<div class="rule"></div>
<div style="display:flex;gap:50px">
<div style="flex:1.45">
  <div class="lbl" style="margin-bottom:18px">ROC-AUC on the 138,284-site holdout</div>
  <div class="brow"><div class="nm">In-house GBM</div>{bar(0.8949,BLUE)}<div class="vl" style="color:{BLUE}">0.8949</div></div>
  <div class="brow"><div class="nm">NetChop 3.1 C-term</div>{bar(0.8167,ORANGE)}<div class="vl" style="color:{ORANGE}">0.8167</div></div>
  <div class="lgd"><span><i style="background:{BLUE}"></i>In-house</span><span><i style="background:{ORANGE}"></i>NetChop 3.1</span></div>
  <div class="rule" style="margin:26px 0 20px"></div>
  <div class="lbl" style="margin-bottom:14px">Robustness &mdash; windows never seen in training</div>
  <table>
    <tr><th>Subset</th><th style="text-align:right">In-house</th><th style="text-align:right">NetChop</th></tr>
    <tr><td class="w">All 138,284 sites</td><td class="n" style="text-align:right">0.8949</td><td class="n" style="text-align:right">0.8167</td></tr>
    <tr><td class="w">Windows unseen in train (96.8%)</td><td class="n" style="text-align:right">0.8945</td><td class="n" style="text-align:right">0.8174</td></tr>
  </table>
  <div class="note">The margin is not an artefact of the 3.32% repeated windows &mdash; removing
  them moves the in-house figure by 0.0004.</div>
</div>
<div style="flex:1">
  <div class="card k" style="margin-bottom:18px"><div class="lbl">In-house GBM</div>
    <div class="big">0.8949</div><div class="sub">95% CI <b>0.8922 &ndash; 0.8974</b><br>MCC 0.6443 [0.6381&ndash;0.6503] &middot; LightGBM, 2,519 trees</div></div>
  <div class="card o" style="margin-bottom:18px"><div class="lbl">NetChop 3.1 C-term</div>
    <div class="big">0.8167</div><div class="sub">95% CI <b>0.8136 &ndash; 0.8196</b><br>MCC 0.4961 [0.4903&ndash;0.5019] &middot; threshold 0.5, untuned</div></div>
  <div class="box warn" style="margin-top:0"><div class="h">Interpretation guardrails</div>
  <p>Intervals are a cluster bootstrap over proteins, 2,000 replicates. Threshold 0.5 is
  left untuned on both sides &mdash; tuning would convert the holdout into a fitting set.
  NetChop's own training data is undisclosed and may contain holdout sites, so this
  comparison <b>flatters NetChop</b>: the margin is the conservative direction.</p></div>
</div></div>
<div class="foot"><div>Logistic regression scored 0.8716 AUC on the <i>validation</i> fold and was not carried to the holdout; it is retained only for its readable weights (slide 6). Features: 20-residue window, one-hot over 21 symbols = 420 columns (A11, never ablated). Holdout touched once.</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 4</div></div>
""")

# ---- 5 CALIS --------------------------------------------------------------
S.append(f"""
<div class="eyebrow">04 / Independent validation</div>
<h1>On independent <i>in vitro</i> data the AUC advantage disappears</h1>
<div class="rule"></div>
<div style="display:flex;gap:50px">
<div style="flex:1.3">
  <div class="lbl" style="margin-bottom:14px">Calis et al. 2015 &mdash; 16 peptides, 368 bonds per condition</div>
  <table>
    <tr><th>Condition &amp; metric</th><th style="text-align:right">In-house</th><th style="text-align:right">NetChop C-term</th><th style="text-align:right">NetChop 20S</th></tr>
    <tr><td class="w">Immunoproteasome &mdash; AUC</td><td class="n" style="text-align:right">0.6850</td><td class="n" style="text-align:right">0.7201</td><td class="n" style="text-align:right">0.7259</td></tr>
    <tr><td class="w">Constitutive &mdash; AUC</td><td class="n" style="text-align:right">0.6194</td><td class="n" style="text-align:right">0.6362</td><td class="n" style="text-align:right">0.6814</td></tr>
    <tr><td class="w" style="color:{GREEN}">Immunoproteasome &mdash; MCC</td><td class="n" style="text-align:right;color:{GREEN}">0.3605</td><td class="n" style="text-align:right">0.3142</td><td class="n" style="text-align:right">0.3585</td></tr>
    <tr><td class="w" style="color:{GREEN}">Constitutive &mdash; MCC</td><td class="n" style="text-align:right;color:{GREEN}">0.2688</td><td class="n" style="text-align:right">0.1536</td><td class="n" style="text-align:right">0.2294</td></tr>
  </table>
  <div class="note">In-house immuno AUC 95% CI 0.635&ndash;0.732 against NetChop C-term
  0.657&ndash;0.777 &mdash; heavily overlapping. Cluster bootstrap over whole peptides.</div>
  <div class="box warn"><div class="h">Interpretation guardrails</div>
  <p>These are <b>16 peptides from a single experiment</b>: a reference point, not a
  performance estimate. AUC and MCC measure different things &mdash; ranking versus decision
  quality at a fixed threshold &mdash; and they disagree here, which is the finding. 19.8% of
  CALIS windows are padding, so a domain shift is present.</p></div>
</div>
<div style="flex:1">
  <div class="card o" style="margin-bottom:16px"><div class="lbl">What did not transfer</div>
    <div class="sub">The 0.078 AUC margin from the holdout. On CALIS the intervals overlap
    heavily in both conditions; <b>no AUC claim survives</b>.</div></div>
  <div class="card g" style="margin-bottom:16px"><div class="lbl">What did transfer</div>
    <div class="sub">Decision quality. The in-house model leads on <b>MCC in both
    conditions</b> &mdash; by 0.046 on immunoproteasome and <b>0.115 on constitutive</b>, where
    NetChop C-term falls to 0.1536.</div></div>
  <div class="card g"><div class="lbl">Why this matters most</div>
    <div class="sub">CALIS used purified proteasome with <b>no MHC molecule present</b>.
    Whatever performance survives here is cleavage specificity and cannot be the anchor
    confound &mdash; see slide 6.</div></div>
</div></div>
<div class="foot"><div>Contamination measured 3 Dec: HIV-1 GAG is in the training split, so 2 of 736 CALIS labels (0.27%) were seen in training. Magnitude does not change the conclusion; the earlier "provably disjoint" claim has been withdrawn.</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 5</div></div>
""")

# ---- 6 what was learned ---------------------------------------------------
rows = [("P10",1.15),("P8",2.30),("P4",1.89),("P2",1.78),("P1",4.65),
        ("P1'",0.84),("P2'",0.60),("P5'",0.26),("P10'",0.26)]
brs = "".join(
    f'<div class="brow"><div class="nm" style="width:92px">{n}</div>'
    f'{bar(v/4.65*0.62, BLUE if n=="P1" else "#2f6ea8")}'
    f'<div class="vl" style="width:70px;color:{INK if n=="P1" else DIM}">{v:.2f}</div></div>'
    for n, v in rows)
S.append(f"""
<div class="eyebrow">05 / What the model learned</div>
<h1>A chymotrypsin-like P1 motif &mdash; recovered, not supplied</h1>
<div class="rule"></div>
<div style="display:flex;gap:46px">
<div style="flex:1">
  <div class="lbl" style="margin-bottom:16px">Positional weight spread (max &minus; min)</div>
  {brs}
  <div class="note" style="margin-top:14px">P1 dominates at <b style="color:{INK}">4.65</b>,
  twice any other position. Downstream of the bond the signal is gone by P3&prime;
  (0.10&ndash;0.26) &mdash; 168 of the 420 features are near-dead.</div>
</div>
<div style="flex:1.25">
  <div class="lbl" style="margin-bottom:16px">P1 residue preference</div>
  <table>
    <tr><th>Favours cleavage</th><th style="text-align:right">Weight</th><th>Disfavours</th><th style="text-align:right">Weight</th></tr>
    <tr><td class="w">Y tyrosine</td><td class="n" style="text-align:right;color:{GREEN}">+2.51</td><td class="w">D aspartate</td><td class="n" style="text-align:right;color:{ORANGE}">&minus;2.14</td></tr>
    <tr><td class="w">W tryptophan</td><td class="n" style="text-align:right;color:{GREEN}">+2.16</td><td class="w">C cysteine</td><td class="n" style="text-align:right;color:{ORANGE}">&minus;1.79</td></tr>
    <tr><td class="w">F phenylalanine</td><td class="n" style="text-align:right;color:{GREEN}">+2.02</td><td class="w">S serine</td><td class="n" style="text-align:right;color:{ORANGE}">&minus;1.75</td></tr>
    <tr><td class="w">L leucine</td><td class="n" style="text-align:right;color:{GREEN}">+1.87</td><td class="w">E glutamate</td><td class="n" style="text-align:right;color:{ORANGE}">&minus;1.67</td></tr>
    <tr><td class="w">M / V</td><td class="n" style="text-align:right;color:{GREEN}">+1.34 / +1.12</td><td class="w">G glycine</td><td class="n" style="text-align:right;color:{ORANGE}">&minus;1.66</td></tr>
  </table>
  <div class="note">Bulky hydrophobic and aromatic residues preferred at P1 &mdash; the published
  &beta;5 chymotrypsin-like specificity of the proteasome, learned from residue identity
  alone with no chemistry encoded in the features.</div>
  <div class="box warn"><div class="h">The confound this arm cannot resolve</div>
  <p>Y, W, F, L, M and V at P1 are <b>also the canonical MHC class I C-terminal anchor
  residues</b>. A positive label requires both a cut and successful presentation, so the
  labels cannot separate &ldquo;learned cleavage&rdquo; from &ldquo;learned presentability.&rdquo;
  This predicts the CALIS non-transfer in advance, and it applies equally to the
  quantum arm.</p></div>
</div></div>
<div class="foot"><div>Weights from the interpretable logistic-regression companion model (results/tables/classical_processing_position_weights.csv); the GBM is the reported performer.</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 6</div></div>
""")

# ---- 7 reference ----------------------------------------------------------
S.append(f"""
<div class="eyebrow">06 / External reference</div>
<h1>NetChop 3.1 &mdash; a 2002-era network with six documented defects</h1>
<div class="rule"></div>
<div style="display:flex;gap:46px">
<div style="flex:1.1">
  <div class="row" style="margin-bottom:18px">
    <div class="card x"><div class="lbl">Network used</div><div class="big s">C-term 3.0</div>
      <div class="sub">Trained on eluted-ligand C-termini &mdash; matches the Week 3 target.
      Week 2 used 20S, whose target was all-bond <i>in vitro</i> digestion.</div></div>
    <div class="card x"><div class="lbl">Why not NetCTLpan</div><div class="big s">Disqualified</div>
      <div class="sub">Its cleavage component <b>is</b> NetChop C-term, pre-blended with TAP
      transport and MHC binding. No setting separates them again.</div></div>
  </div>
  <div class="box warn" style="margin-top:0"><div class="h">Overlap verdict: cannot be established</div>
  <p>C-term's training corpus is not distributed and is described two incompatible ways
  &mdash; Kesmir et al. 2002 say SYFPEITHI/MHCPEP, IEDB says ligands from 188 human proteins.
  Our holdout is predominantly human class I ligands, so overlap is plausible and
  unverifiable. The bias favours NetChop.</p></div>
</div>
<div style="flex:1">
  <div class="lbl" style="margin-bottom:16px">Defects found and handled</div>
  <ul>
    <li class="o"><b>FASTA line-wrap corruption.</b> A spurious <code>X</code> is inserted at every
    line break, shifting all later positions. Caught by the residue-identity assertion,
    which failed on 113,571 of 138,284 sites before the fix.</li>
    <li class="o"><b>Header truncation.</b> Identifiers containing spaces are silently cut.</li>
    <li class="o"><b>The <code>-v</code> flag conflict.</b> Man page and IEDB wrapper disagree on
    which network each value selects. Resolved by recording the runtime banner per run.</li>
    <li class="g"><b>Found beyond scope:</b> the sixth defect would have <i>inflated our own
    margin</i>. Finding it cost us a flattering number rather than earning one.</li>
  </ul>
  <div class="note">Binary is 32-bit i386 Linux; runs are containerised against a pinned
  Debian image (<code>sparq/netchop:3.1</code>) and reproduce byte-identically.</div>
</div></div>
<div class="foot"><div>NetChop binaries are licensed and are never committed to this public repository. Run configuration: results/tables/classical_processing_netchop_run_manifest.json</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 7</div></div>
""")

# ---- 8 close-out ----------------------------------------------------------
S.append(f"""
<div class="eyebrow">07 / Week 3 close-out</div>
<h1>Model delivered; three interpretations need Suraj's confirmation</h1>
<div class="rule"></div>
<div class="col2">
  <div class="card g" style="flex:1"><div class="lbl" style="color:{GREEN}">Delivered</div>
  <ul style="margin-top:4px">
    <li class="g">Trained cleavage model, config and reproducible pipeline</li>
    <li class="g">Protein-level split built and <b>verified</b> at 0 shared proteins</li>
    <li class="g">Holdout evaluation against NetChop C-term, with cluster-bootstrap intervals</li>
    <li class="g">Independent CALIS validation &mdash; <b>beyond the asked scope</b></li>
    <li class="g">Interpretable motif analysis and the anchor confound identified</li>
    <li class="g">Six NetChop defects documented; full assumption register A1&ndash;A12</li>
  </ul></div>
  <div class="card o" style="flex:1"><div class="lbl" style="color:{ORANGE}">To confirm</div>
  <ul style="margin-top:4px">
    <li class="o"><b>A1 &mdash; ligand C-termini as cleavage labels.</b> Standard practice, but it
    is the arm's largest assumption and one person decided it</li>
    <li class="o"><b>The 20S &rarr; C-term reference switch.</b> Correct for the new target;
    reopens the unquantifiable overlap problem</li>
    <li class="o"><b>Two arms, two holdouts.</b> A property of the task, not a disagreement
    &mdash; but the decks will look like they contradict each other on splits</li>
    <li class="o"><b>CALIS contamination.</b> Re-run with HIV proteins excluded, or report
    the measured 0.27% as-is?</li>
  </ul></div>
</div>
<div class="box ok"><div class="h">Decision</div>
<p>The in-house gradient-boosting model is the processing arm's baseline and supersedes
NetChop on the elution holdout. <b>Defensible claim:</b> it outperforms NetChop on the
elution holdout, and on independent <i>in vitro</i> data the two are indistinguishable on
AUC while the in-house model leads on MCC. <b>Not claimable:</b> that it learned
proteasome specificity &mdash; the MHC-anchor confound is unresolved.</p></div>
<div class="foot"><div>Nothing from Week 3 is committed to Git yet. Branch is 4 commits behind origin/main; Week 2 PR #1 remains unmerged.</div>
<div class="pg">SPARQ &middot; WEEK 3 &middot; PROCESSING &nbsp;/&nbsp; 8</div></div>
""")

html = ("<!DOCTYPE html><html><head><meta charset='utf-8'>"
        f"<title>Week 3 - Processing Arm</title><style>{CSS}</style></head><body>"
        + "".join(f'<div class="slide">{s}</div>' for s in S)
        + "</body></html>")


def chrome() -> str:
    for c in ("chrome", "msedge"):
        p = shutil.which(c)
        if p:
            return p
    for p in (r"C:\Program Files\Google\Chrome\Application\chrome.exe",
              r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
              r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"):
        if Path(p).exists():
            return p
    sys.exit("no Chrome or Edge found")


def main() -> int:
    # Optional output override: the default target is often open in a PDF
    # viewer, which file-locks it on Windows and makes the unlink below fail.
    global OUT_PDF
    if len(sys.argv) > 1:
        OUT_PDF = Path(sys.argv[1]).resolve()
    tmp = Path(tempfile.mkdtemp())
    src = tmp / "deck.html"
    src.write_text(html, encoding="utf-8")
    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)

    # Render to a temp file and move it into place only on success, so a
    # Chrome failure cannot leave the repo with the committed deck deleted.
    staged = tmp / "deck.pdf"
    # "--headless=new" matters: the old "--headless" contends for the default
    # user profile and hangs until the timeout when Chrome is already running.
    subprocess.run([chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
                    f"--print-to-pdf={staged}", "--no-pdf-header-footer",
                    "--virtual-time-budget=6000", src.as_uri()],
                   check=True, capture_output=True, timeout=240)

    if not staged.exists() or staged.stat().st_size == 0:
        print("deck render produced no output; leaving the existing PDF alone")
        return 1
    # A truncated render is worse than a stale one: require the EOF marker.
    if not staged.read_bytes().rstrip().endswith(b"%%EOF"):
        print("deck render is truncated; leaving the existing PDF alone")
        return 1

    shutil.move(str(staged), str(OUT_PDF))
    print(f"wrote {OUT_PDF}  ({OUT_PDF.stat().st_size:,} bytes, {len(S)} slides)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
