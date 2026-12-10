#!/usr/bin/env python3
"""Execute Week3_Processing_Walkthrough.ipynb and write its outputs back in.

Runs every code cell in order into one shared namespace, captures stdout and any
matplotlib figures, and stores them as nbformat outputs so the notebook renders
complete in VSCode or Jupyter without needing a kernel to have been run.

This is not a substitute for a real kernel - it exists because the notebook
should be viewable with its results already in place.

Run from the repository root:
    python ./scripts/run_processing_notebook.py
"""

from __future__ import annotations

import base64
import contextlib
import io
import json
import sys
import time
import traceback
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                 # no display; figures are captured as PNG
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[1]
NB = REPO_ROOT / "notebooks/Week3_Processing_Walkthrough.ipynb"


def figures_as_outputs(before: set[int]) -> list[dict]:
    """Capture every figure created since `before` as a display_data output."""
    outs = []
    for num in sorted(set(plt.get_fignums()) - before):
        fig = plt.figure(num)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
        outs.append({
            "output_type": "display_data",
            "data": {
                "image/png": base64.b64encode(buf.getvalue()).decode("ascii"),
                "text/plain": [f"<Figure size {fig.get_size_inches()}>"],
            },
            "metadata": {},
        })
        plt.close(fig)
    return outs


def main() -> int:
    nb = json.loads(NB.read_text(encoding="utf-8"))
    ns: dict = {"__name__": "__main__"}
    n = 0
    failed = 0
    t_all = time.time()

    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        n += 1
        src = "".join(cell["source"])
        buf = io.StringIO()
        before = set(plt.get_fignums())
        outputs: list[dict] = []
        t0 = time.time()

        try:
            with contextlib.redirect_stdout(buf):
                exec(compile(src, f"<cell {n}>", "exec"), ns)
            ok = True
        except Exception:
            ok = False
            failed += 1

        text = buf.getvalue()
        if text:
            outputs.append({"output_type": "stream", "name": "stdout",
                            "text": text.splitlines(keepends=True)})
        outputs.extend(figures_as_outputs(before))

        if not ok:
            tb = traceback.format_exc()
            outputs.append({
                "output_type": "error",
                "ename": "ExecutionError",
                "evalue": tb.strip().splitlines()[-1],
                "traceback": tb.splitlines(),
            })

        cell["outputs"] = outputs
        cell["execution_count"] = n
        print(f"  [{'ok  ' if ok else 'FAIL'}] cell {n:2d}  {time.time()-t0:5.1f}s  "
              f"{len(text.splitlines()):3d} lines out, "
              f"{sum(1 for o in outputs if o['output_type']=='display_data')} figure(s)")

    NB.write_text(json.dumps(nb, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\n{n} code cells executed in {time.time()-t_all:.0f}s, {failed} failed")
    print(f"outputs written into {NB}")
    print(f"  {NB.stat().st_size:,} bytes")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
