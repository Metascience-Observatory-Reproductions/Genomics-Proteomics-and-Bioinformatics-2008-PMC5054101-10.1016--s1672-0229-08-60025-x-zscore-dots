"""Build screen/other_columns.csv: the dot columns of page 11 that replay.py does not claim, for `rngdetect screen`.

One column per series and axis, in the PDF's drawing order, in page points (a screen is invariant under a
linear change of units). Columns: the 115 unreproduced green dots of Figures 10 and 11 (x and y), their
Other-kinase and Training-kinase dots, and all green and blue dots of Figures 6 and 7 (the globin plots).
Run from the repository root:  python screen/make_screen_csv.py
"""
import csv
from pathlib import Path

import fitz

ROOT = Path(__file__).resolve().parent.parent
PDF = ROOT / "sources" / "10.1016--s1672-0229(08)60025-x.pdf"
PANELS = {"fig6": (70, 85, 290, 250), "fig7": (320, 85, 540, 250), "fig10": (60, 520, 285, 700), "fig11": (300, 520, 545, 700)}
FILL = {(0.0, 1.0, 0.0): "green", (1.0, 0.0, 0.0): "red", (0.0, 0.0, 1.0): "blue"}
NOT_REPRODUCED = {(r["figure"], r["pdf_object"]) for r in csv.DictReader(open(ROOT / "not_reproduced.csv"))}

page = fitz.open(PDF)[10]
cols = {}
for d in page.get_drawings():
    if d["type"] not in ("f", "fs") or len(d["items"]) != 4 or d["fill"] is None:
        continue
    c = FILL.get(tuple(round(v, 2) for v in d["fill"]))
    r = d["rect"]
    x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
    for name, (x0, y0, x1, y1) in PANELS.items():
        if c and x0 <= x <= x1 and y0 <= y <= y1:
            fig = {"fig10": "Figure 10", "fig11": "Figure 11"}.get(name)
            if fig and c == "green":
                if (fig, str(d["seqno"])) not in NOT_REPRODUCED:
                    continue                       # reproduced dots are claimed, not screened
                c = "unreproduced"
            if name in ("fig6", "fig7") and c == "red":
                continue
            cols.setdefault(f"{name}_{c}_x", []).append(x)
            cols.setdefault(f"{name}_{c}_y", []).append(y)
n = max(len(v) for v in cols.values())
with open(Path(__file__).with_name("other_columns.csv"), "w", newline="") as f:
    w = csv.writer(f)
    names = sorted(k for k, v in cols.items() if len(v) >= 8)
    w.writerow(names)
    for i in range(n):
        w.writerow([f"{cols[k][i]:.4f}" if i < len(cols[k]) else "" for k in names])
print({k: len(v) for k, v in sorted(cols.items())})
