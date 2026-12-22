#!/usr/bin/env python3
"""
Render a report markdown file to a print-ready HTML, then to PDF.

Markdown -> styled A4 HTML -> headless Chrome -> PDF. Chrome is used because the
document is long and table-heavy, and its print engine paginates tables and
keeps headings with their content better than a hand-rolled layout would.

Supports the subset of Markdown the document uses: ATX headings, pipe tables,
fenced code blocks, blockquotes, bullet and ordered lists, horizontal rules, and
inline **bold**, *italic* and `code`.

Run from the repository root:
    python scripts/build_processing_report_pdf.py <source.md> <Output.pdf> ["Title"]

With no arguments it rebuilds every processing-arm report PDF from its
markdown source, which is what you want after editing the markdown.
"""

from __future__ import annotations

import html
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"

# The processing-arm reports, as (markdown source, PDF output, document title).
# Rebuilt in this order when the script is run with no arguments.
REPORTS = [
    (DOCS / "reports" / "week3_processing_model_report.md",
     DOCS / "reports" / "Week3_Processing_Model_Report.pdf",
     "Week 3 - In-house classical processing model"),
    (DOCS / "reports" / "week3_processing_arm_explained.md",
     DOCS / "reports" / "Week3_Processing_Arm_Explained.pdf",
     "Week 3 - Antigen Processing Arm"),
    (DOCS / "reports" / "week3_explained_for_beginners.md",
     DOCS / "reports" / "Week3_Explained_For_Beginners.pdf",
     "Week 3, explained from scratch"),
    (DOCS / "reports" / "week2_processing_report.md",
     DOCS / "reports" / "Week2_Antigen_Processing_Benchmark_Report.pdf",
     "Week 2 Antigen-Processing Benchmark Report"),
    (DOCS / "processing_data_preparation_and_encoding.md",
     DOCS / "reports" / "Processing_Data_Preparation_and_Encoding.pdf",
     "Antigen-Processing Arm - Data Preparation and Feature Encoding"),
]

CHROME_CANDIDATES = [
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
]

CSS = """
@page { size: A4; margin: 18mm 16mm 20mm 16mm; }
* { box-sizing: border-box; }
body {
  font-family: "Segoe UI", Calibri, Arial, sans-serif;
  font-size: 10.2pt; line-height: 1.52; color: #1B2430;
  margin: 0;
}
h1, h2, h3, h4 { font-family: "Segoe UI Semibold", Calibri, Arial, sans-serif; color: #0E1A26; }
h1 { font-size: 23pt; line-height: 1.2; margin: 0 0 6pt; }
h2 {
  font-size: 15pt; margin: 22pt 0 8pt;
  padding-bottom: 5pt; border-bottom: 1.5pt solid #1F6F6B;
  break-after: avoid; page-break-after: avoid;
}
h3 { font-size: 12pt; margin: 16pt 0 6pt; color: #1F6F6B; break-after: avoid; page-break-after: avoid; }
h4 { font-size: 10.6pt; margin: 12pt 0 4pt; break-after: avoid; page-break-after: avoid; }
p { margin: 0 0 8pt; }
ul, ol { margin: 0 0 9pt; padding-left: 20pt; }
li { margin-bottom: 4pt; }
hr { border: none; border-top: 0.8pt solid #C9D4DC; margin: 16pt 0; }
strong { color: #0E1A26; }
code {
  font-family: Consolas, "Courier New", monospace;
  font-size: 9pt; background: #F1F4F6; color: #8A2E2E;
  padding: 1pt 3pt; border-radius: 2pt;
}
pre {
  font-family: Consolas, "Courier New", monospace;
  font-size: 8.8pt; line-height: 1.42;
  background: #10181F; color: #E6EDF2;
  padding: 9pt 11pt; border-radius: 4pt;
  margin: 0 0 10pt; white-space: pre-wrap; word-break: break-word;
  break-inside: avoid; page-break-inside: avoid;
}
pre code { background: none; color: inherit; padding: 0; font-size: inherit; }
blockquote {
  margin: 0 0 10pt; padding: 7pt 12pt;
  border-left: 3pt solid #1F6F6B; background: #F3F7F7;
  color: #2A3844;
}
blockquote p:last-child { margin-bottom: 0; }
table {
  width: 100%; border-collapse: collapse;
  margin: 0 0 11pt; font-size: 9pt;
  break-inside: auto; page-break-inside: auto;
}
th {
  text-align: left; background: #16343F; color: #FFFFFF;
  font-weight: 600; padding: 5pt 6pt; border: 0.6pt solid #16343F;
}
td { padding: 4.5pt 6pt; border: 0.6pt solid #C9D4DC; vertical-align: top; }
tbody tr:nth-child(even) td { background: #F6F9FA; }
tr { break-inside: avoid; page-break-inside: avoid; }
thead { display: table-header-group; }
"""

INLINE = re.compile(r"(\*\*.+?\*\*|(?<!\*)\*[^*]+?\*(?!\*)|`[^`]+?`)")


def inline(text: str) -> str:
    out = []
    for part in INLINE.split(text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**") and len(part) > 4:
            out.append(f"<strong>{html.escape(part[2:-2])}</strong>")
        elif part.startswith("`") and part.endswith("`") and len(part) > 2:
            out.append(f"<code>{html.escape(part[1:-1])}</code>")
        elif part.startswith("*") and part.endswith("*") and len(part) > 2:
            out.append(f"<em>{html.escape(part[1:-1])}</em>")
        else:
            out.append(html.escape(part))
    return "".join(out)


def split_row(line: str) -> list[str]:
    return [c.strip() for c in line.strip().strip("|").split("|")]


def is_sep(line: str) -> bool:
    return bool(re.fullmatch(r"\|[\s:|-]+\|", line.strip()))


def convert(md: str) -> str:
    lines = md.splitlines()
    out: list[str] = []
    i = 0
    while i < len(lines):
        raw = lines[i]
        s = raw.strip()

        if not s:
            i += 1
            continue

        if s.startswith("```"):
            i += 1
            buf = []
            while i < len(lines) and not lines[i].strip().startswith("```"):
                buf.append(lines[i])
                i += 1
            i += 1
            out.append("<pre><code>" + html.escape("\n".join(buf)) + "</code></pre>")
            continue

        if s.startswith("|") and i + 1 < len(lines) and is_sep(lines[i + 1]):
            header = split_row(s)
            i += 2
            body = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                body.append(split_row(lines[i]))
                i += 1
            t = ["<table><thead><tr>"]
            t += [f"<th>{inline(c)}</th>" for c in header]
            t.append("</tr></thead><tbody>")
            for row in body:
                t.append("<tr>")
                t += [f"<td>{inline(c)}</td>" for c in row[:len(header)]]
                t.append("</tr>")
            t.append("</tbody></table>")
            out.append("".join(t))
            continue

        if re.fullmatch(r"-{3,}", s):
            out.append("<hr>")
            i += 1
            continue

        m = re.match(r"^(#{1,4})\s+(.*)$", s)
        if m:
            lvl = len(m.group(1))
            out.append(f"<h{lvl}>{inline(m.group(2))}</h{lvl}>")
            i += 1
            continue

        if s.startswith(">"):
            buf = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                buf.append(lines[i].strip().lstrip(">").strip())
                i += 1
            paras = "".join(f"<p>{inline(x)}</p>" for x in " ".join(buf).split("  ") if x)
            out.append(f"<blockquote>{paras or '<p></p>'}</blockquote>")
            continue

        if s.startswith("- "):
            buf = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                buf.append(lines[i].strip()[2:])
                i += 1
            out.append("<ul>" + "".join(f"<li>{inline(x)}</li>" for x in buf) + "</ul>")
            continue

        if re.match(r"^\d+\.\s+", s):
            buf = []
            while i < len(lines) and re.match(r"^\d+\.\s+", lines[i].strip()):
                buf.append(re.sub(r"^\d+\.\s+", "", lines[i].strip()))
                i += 1
            out.append("<ol>" + "".join(f"<li>{inline(x)}</li>" for x in buf) + "</ol>")
            continue

        # paragraph: join wrapped lines
        buf = [s]
        i += 1
        while i < len(lines):
            nxt = lines[i].strip()
            if (not nxt or nxt.startswith(("#", "|", "- ", ">", "```"))
                    or re.match(r"^\d+\.\s+", nxt) or re.fullmatch(r"-{3,}", nxt)):
                break
            buf.append(nxt)
            i += 1
        out.append(f"<p>{inline(' '.join(buf))}</p>")

    return "\n".join(out)


def show(path: Path) -> str:
    """Repo-relative path when the file is inside the repo, else absolute."""
    try:
        return path.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def find_chrome() -> str | None:
    return (next((c for c in CHROME_CANDIDATES if Path(c).exists()), None)
            or shutil.which("chrome") or shutil.which("msedge"))


def build(src: Path, pdf_out: Path, title: str, chrome: str | None) -> bool:
    """Render one markdown file to PDF. Returns True on success."""
    if not src.exists():
        print(f"  SKIP  missing source: {src}")
        return False

    # The intermediate HTML goes to a temp dir, not next to the markdown -
    # a stray .html in docs/reports/ gets committed by accident otherwise.
    tmp = Path(tempfile.mkdtemp(prefix="report-pdf-"))
    html_out = tmp / (src.stem + ".html")
    html_out.write_text(
        f"<!doctype html>\n<html lang=\"en\">"
        f"<head><meta charset=\"utf-8\">"
        f"<title>{html.escape(title)}</title><style>{CSS}</style></head>"
        f"<body>" + convert(src.read_text(encoding='utf-8')) + "</body></html>",
        encoding="utf-8")

    if not chrome:
        print(f"  no Chrome/Edge found - HTML left at {html_out}")
        return False

    pdf_out.parent.mkdir(parents=True, exist_ok=True)
    if pdf_out.exists():
        pdf_out.unlink()
    proc = subprocess.run(
        [chrome, "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
         "--virtual-time-budget=20000", f"--print-to-pdf={pdf_out}",
         "file:///" + str(html_out).replace("\\", "/")],
        capture_output=True, text=True)
    if not pdf_out.exists():
        print("  FAILED:")
        print((proc.stderr or "")[:600])
        return False

    shutil.rmtree(tmp, ignore_errors=True)
    print(f"  wrote {show(pdf_out)}  "
          f"({pdf_out.stat().st_size:,} bytes)")
    return True


def main() -> int:
    argv = sys.argv[1:]
    chrome = find_chrome()

    if argv:
        src = Path(argv[0]).resolve()
        pdf_out = (Path(argv[1]).resolve() if len(argv) > 1
                   else src.with_suffix(".pdf"))
        title = argv[2] if len(argv) > 2 else src.stem
        jobs = [(src, pdf_out, title)]
    else:
        jobs = REPORTS

    ok = 0
    for src, pdf_out, title in jobs:
        print(show(src))
        ok += build(src, pdf_out, title, chrome)

    print()
    print(f"{ok}/{len(jobs)} PDF(s) rebuilt")
    return 0 if ok == len(jobs) else 1


if __name__ == "__main__":
    sys.exit(main())
