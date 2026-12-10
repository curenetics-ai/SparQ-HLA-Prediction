#!/usr/bin/env python3
"""Export the executed Week 3 notebook to a single self-contained HTML file.

nbconvert is not installed in this environment, and installing it is slow here,
so this renders the notebook JSON directly: markdown headings, tables and code
fences, code cells, captured stdout, and the embedded base64 figures.

Output is one file with no external assets - openable by double-click.

Run from the repository root:
    python ./scripts/export_processing_notebook_html.py
"""

from __future__ import annotations

import html
import json
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
NB = REPO_ROOT / "notebooks/Week3_Processing_Walkthrough.ipynb"
OUT = REPO_ROOT / "docs/reports/Week3_Processing_Walkthrough.html"

CSS = """
:root { --ink:#1b1f24; --muted:#5b6671; --rule:#e3e7eb; --surface:#ffffff;
        --codebg:#f6f8fa; --outbg:#fcfcfd; --accent:#1f6fd0; }
* { box-sizing:border-box; }
body { margin:0; background:#eef1f4; color:var(--ink);
       font:15px/1.65 -apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }
.page { max-width:1020px; margin:0 auto; background:var(--surface);
        padding:56px 64px 80px; box-shadow:0 1px 3px rgba(0,0,0,.08); }
h1 { font-size:30px; line-height:1.25; margin:0 0 6px; letter-spacing:-.4px; }
h2 { font-size:22px; margin:44px 0 12px; padding-top:18px;
     border-top:1px solid var(--rule); letter-spacing:-.2px; }
h3 { font-size:17px; margin:30px 0 10px; }
p, li { color:var(--ink); }
blockquote { margin:18px 0; padding:12px 18px; background:#fff8e6;
             border-left:3px solid #e8b35a; color:#5c4a24; }
blockquote p { margin:0; }
table { border-collapse:collapse; margin:16px 0; font-size:13.5px; width:100%; }
th, td { border:1px solid var(--rule); padding:7px 11px; text-align:left;
         vertical-align:top; }
th { background:#f4f6f8; font-weight:600; }
code { font-family:"Cascadia Mono",Consolas,monospace; font-size:13px;
       background:var(--codebg); padding:1px 5px; border-radius:3px; }
pre { font-family:"Cascadia Mono",Consolas,monospace; font-size:12.5px;
      line-height:1.5; overflow-x:auto; margin:0; }
pre code { background:none; padding:0; }
.cell { margin:18px 0 22px; }
.src { background:var(--codebg); border:1px solid var(--rule);
       border-left:3px solid var(--accent); border-radius:4px; padding:13px 16px; }
.srclabel { font:11px/1 -apple-system,"Segoe UI",sans-serif; color:var(--muted);
            text-transform:uppercase; letter-spacing:.08em; margin-bottom:7px; }
.out { background:var(--outbg); border:1px solid var(--rule); border-radius:4px;
       padding:12px 16px; margin-top:8px; color:#2a3139; }
.outlabel { font:11px/1 -apple-system,"Segoe UI",sans-serif; color:var(--muted);
            text-transform:uppercase; letter-spacing:.08em; margin-bottom:7px; }
.err { background:#fdf0ef; border-color:#e7bdb8; }
img { max-width:100%; height:auto; display:block; margin:10px 0; }
.banner { background:#f0f5fb; border:1px solid #cfe0f3; border-radius:5px;
          padding:13px 17px; margin:22px 0 10px; font-size:13.5px; color:#1d3f66; }
hr { border:0; border-top:1px solid var(--rule); margin:34px 0; }
"""


def md_inline(t: str) -> str:
    t = html.escape(t)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<![*\w])\*([^*\n]+)\*(?!\*)", r"<em>\1</em>", t)
    t = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', t)
    return t


def md_to_html(src: str) -> str:
    out: list[str] = []
    lines = src.split("\n")
    i = 0
    while i < len(lines):
        ln = lines[i]

        if ln.startswith("```"):                       # fenced code
            i += 1
            buf = []
            while i < len(lines) and not lines[i].startswith("```"):
                buf.append(lines[i]); i += 1
            i += 1
            out.append('<pre class="src"><code>'
                       + html.escape("\n".join(buf)) + "</code></pre>")
            continue

        if ln.strip().startswith("|") and i + 1 < len(lines) \
           and set(lines[i + 1].replace("|", "").strip()) <= set("-: "):
            head = [c.strip() for c in ln.strip().strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            t = ["<table><thead><tr>"]
            t += [f"<th>{md_inline(h)}</th>" for h in head]
            t.append("</tr></thead><tbody>")
            for r in rows:
                t.append("<tr>" + "".join(f"<td>{md_inline(c)}</td>" for c in r) + "</tr>")
            t.append("</tbody></table>")
            out.append("".join(t))
            continue

        m = re.match(r"^(#{1,4})\s+(.*)$", ln)
        if m:
            lvl = len(m.group(1))
            out.append(f"<h{lvl}>{md_inline(m.group(2))}</h{lvl}>")
            i += 1
            continue

        if ln.startswith(">"):
            buf = []
            while i < len(lines) and lines[i].startswith(">"):
                buf.append(lines[i].lstrip("> ").rstrip()); i += 1
            out.append("<blockquote><p>" + md_inline(" ".join(buf)) + "</p></blockquote>")
            continue

        if re.match(r"^\s*[-*]\s+", ln) or re.match(r"^\s*\d+\.\s+", ln):
            ordered = bool(re.match(r"^\s*\d+\.\s+", ln))
            tag = "ol" if ordered else "ul"
            items = []
            while i < len(lines) and (re.match(r"^\s*[-*]\s+", lines[i])
                                      or re.match(r"^\s*\d+\.\s+", lines[i])):
                items.append(re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", lines[i])); i += 1
            out.append(f"<{tag}>" + "".join(f"<li>{md_inline(x)}</li>" for x in items)
                       + f"</{tag}>")
            continue

        if ln.strip() in ("---", "***"):
            out.append("<hr>"); i += 1; continue

        if not ln.strip():
            i += 1; continue

        buf = []
        while i < len(lines) and lines[i].strip() and not lines[i].startswith(("#", ">", "|", "```")) \
                and not re.match(r"^\s*(?:[-*]|\d+\.)\s+", lines[i]) \
                and lines[i].strip() not in ("---", "***"):
            buf.append(lines[i]); i += 1
        out.append("<p>" + md_inline(" ".join(buf)) + "</p>")

    return "\n".join(out)


def main() -> int:
    if not NB.exists():
        sys.exit(f"missing {NB}")
    nb = json.loads(NB.read_text(encoding="utf-8"))

    body: list[str] = []
    n_code = n_fig = n_out = 0
    executed = any(c.get("outputs") for c in nb["cells"] if c["cell_type"] == "code")

    body.append('<div class="banner">Static export of the executed notebook. '
                "Every number below was computed by running the cells, not transcribed. "
                "To run it yourself, open "
                "<code>notebooks/Week3_Processing_Walkthrough.ipynb</code>."
                "</div>")

    for cell in nb["cells"]:
        src = "".join(cell["source"])
        if cell["cell_type"] == "markdown":
            body.append(md_to_html(src))
            continue

        n_code += 1
        body.append('<div class="cell">')
        body.append(f'<div class="srclabel">In [{cell.get("execution_count") or n_code}]</div>')
        body.append('<pre class="src"><code>' + html.escape(src.strip()) + "</code></pre>")

        for o in cell.get("outputs", []):
            if o["output_type"] == "stream":
                n_out += 1
                body.append('<div class="outlabel">Output</div>')
                body.append('<div class="out"><pre>'
                            + html.escape("".join(o["text"]).rstrip()) + "</pre></div>")
            elif o["output_type"] == "display_data" and "image/png" in o.get("data", {}):
                n_fig += 1
                body.append('<div class="out"><img alt="chart output" src="data:image/png;base64,'
                            + o["data"]["image/png"].replace("\n", "") + '"></div>')
            elif o["output_type"] == "error":
                body.append('<div class="outlabel">Error</div>')
                body.append('<div class="out err"><pre>'
                            + html.escape("\n".join(o["traceback"])) + "</pre></div>")
        body.append("</div>")

    doc = ("<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
           "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">"
           "<title>Week 3 - Antigen Processing Arm: runnable walkthrough</title>"
           f"<style>{CSS}</style></head><body><div class=\"page\">"
           + "\n".join(body) + "</div></body></html>")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(doc, encoding="utf-8")

    print(f"wrote {OUT}")
    print(f"  {OUT.stat().st_size:,} bytes")
    print(f"  {n_code} code cells, {n_out} stdout blocks, {n_fig} figure(s)")
    if not executed:
        print("  WARNING: the notebook has no outputs - run run_week3_notebook.py first")
    return 0


if __name__ == "__main__":
    sys.exit(main())
