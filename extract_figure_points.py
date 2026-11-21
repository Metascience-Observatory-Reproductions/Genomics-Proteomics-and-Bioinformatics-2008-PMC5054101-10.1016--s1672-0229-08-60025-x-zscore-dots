"""Read the plotted dots of Figures 10 and 11 (page 11 of the article PDF) and their axis ticks.

Input : sources/10.1016--s1672-0229(08)60025-x.pdf   (kept locally, not in the repository)
Output: Genomics-Proteomics-and-Bioinformatics-2008-PMC5054101-10.1016--s1672-0229(08)60025-x-zscore-dots.csv
        axes.csv  (the tick marks used for the conversion, and the data value at the top and bottom edge of each plot)

Each dot is one filled marker in the PDF's vector graphics (a green circle for "Non-kinase", a red
diamond for "Other-kinase", a blue circle for "Training-kinase"). Its centre is the middle of the
marker's bounding box. The two axes are converted to data units with the dashed grid lines that sit
on the tick marks (a least-squares line through all ticks of the axis), so:

    protein_length   = (x_pt - x0) / x_scale        # x axis "protein length"
    z_score_per_length = (y_pt - y0) / y_scale      # y axis "Z-score/length"

The legend markers of each panel are left out. Needs PyMuPDF and NumPy.
"""
import csv
from pathlib import Path

import fitz
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1016--s1672-0229(08)60025-x.pdf"
OUT = HERE / "Genomics-Proteomics-and-Bioinformatics-2008-PMC5054101-10.1016--s1672-0229(08)60025-x-zscore-dots.csv"
PAGE = 11                                   # 1-based; printed page 108
# page regions of the two bottom panels (axes, tick labels and legend lie inside)
PANELS = {"Figure 10": (60, 520, 285, 712), "Figure 11": (300, 520, 545, 712)}
SERIES = {(0.0, 1.0, 0.0): "Non-kinase", (1.0, 0.0, 0.0): "Other-kinase", (0.0, 0.0, 1.0): "Training-kinase"}


def number(text):
    try:
        return float(text.replace("−", "-"))
    except ValueError:
        return None


def ticks(page, region):
    """(x tick positions, x labels, y tick positions, y labels) of the panel in `region`."""
    x0, y0, x1, y1 = region
    gx, gy = [], []
    for d in page.get_drawings():
        if d["type"] != "s" or not (d["dashes"] or "").startswith("[ ") or len(d["items"]) != 1 or d["items"][0][0] != "l":
            continue
        r = d["rect"]
        if not (x0 <= r.x0 and r.x1 <= x1 and y0 <= r.y0 and r.y1 <= y1):
            continue
        if r.width < 1e-6:
            gx.append(r.x0)                  # vertical grid line = an x tick
        elif r.height < 1e-6:
            gy.append(r.y0)                  # horizontal grid line = a y tick
    gx, gy = sorted(set(round(v, 3) for v in gx)), sorted(set(round(v, 3) for v in gy))
    words = [(w[0], w[1], w[2], w[3], number(w[4])) for w in page.get_text("words")
             if x0 <= w[0] and w[2] <= x1 and y0 <= w[1] and w[3] <= y1 and number(w[4]) is not None]
    bottom, top, left = max(gy), min(gy), min(gx)
    xl = [((a + c) / 2, v) for a, b, c, dd, v in words if (b + dd) / 2 > bottom + 2.0]
    yl = [((b + dd) / 2, v) for a, b, c, dd, v in words
          if left - 12 < c < left + 1 and top - 3 < (b + dd) / 2 < bottom + 3]
    xl.sort()
    yl.sort(reverse=True)           # bottom label first
    return gx, [v for _, v in xl], gy, [v for _, v in yl]


def axes_frame(page, region):
    """(left, top, right, bottom) of the axes box: the extent of the long solid lines of the panel."""
    x0, y0, x1, y1 = region
    ls = [d["rect"] for d in page.get_drawings()
          if d["type"] == "s" and not (d["dashes"] or "").startswith("[ ") and len(d["items"]) == 1
          and d["items"][0][0] == "l" and x0 <= d["rect"].x0 and d["rect"].x1 <= x1
          and y0 <= d["rect"].y0 and d["rect"].y1 <= y1 and max(d["rect"].width, d["rect"].height) > 100]
    return (min(r.x0 for r in ls), min(r.y0 for r in ls), max(r.x1 for r in ls), max(r.y1 for r in ls))


def fit(positions, labels, descending):
    """Line label = a + b * position through the ticks; positions are matched to labels in order."""
    pos = sorted(positions, reverse=descending)
    assert len(pos) == len(labels), (len(pos), len(labels))
    b, a = np.polyfit(pos, labels, 1)
    return pos, a, b


def main():
    page = fitz.open(PDF)[PAGE - 1]
    marks = [d for d in page.get_drawings() if d["type"] in ("f", "fs") and d["fill"] is not None
             and tuple(round(v, 2) for v in d["fill"]) in SERIES and len(d["items"]) == 4]
    rows, axes = [], []
    for fig, region in PANELS.items():
        gx, xlab, gy, ylab = ticks(page, region)
        px, ax_, bx = fit(gx, xlab, False)
        py, ay, by = fit(gy, ylab, True)
        for p, lab in zip(px, xlab):
            axes.append((fig, "x", f"{p:.3f}", lab))
        for p, lab in zip(py, ylab):
            axes.append((fig, "y", f"{p:.3f}", lab))
        frame = axes_frame(page, region)
        axes.append((fig, "y_frame_bottom", f"{frame[3]:.3f}", f"{ay + by * frame[3]:.4f}"))
        axes.append((fig, "y_frame_top", f"{frame[1]:.3f}", f"{ay + by * frame[1]:.4f}"))
        for d in marks:
            r = d["rect"]
            cx, cy = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            if not (frame[0] - 1 <= cx <= frame[2] + 1 and frame[1] - 1 <= cy <= frame[3] + 1):
                continue
            rows.append({"figure": fig, "series": SERIES[tuple(round(v, 2) for v in d["fill"])],
                         "pdf_object": d["seqno"], "x_pt": cx, "y_pt": cy,
                         "protein_length": ax_ + bx * cx, "z_score_per_length": ay + by * cy,
                         "marker_width_pt": r.width})
        rows = [r for r in rows if not (r["figure"] == fig and in_legend(page, fig, r))]
    rows.sort(key=lambda r: (r["figure"], r["pdf_object"]))
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["figure", "series", "pdf_object", "x_pt", "y_pt", "protein_length", "z_score_per_length",
                    "marker_width_pt"])
        for r in rows:
            w.writerow([r["figure"], r["series"], r["pdf_object"], f"{r['x_pt']:.4f}", f"{r['y_pt']:.4f}",
                        f"{r['protein_length']:.4f}", f"{r['z_score_per_length']:.5f}", f"{r['marker_width_pt']:.3f}"])
    with open(HERE / "axes.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["figure", "axis", "tick_pt", "tick_label"])
        w.writerows(axes)
    n = {}
    for r in rows:
        n[(r["figure"], r["series"])] = n.get((r["figure"], r["series"]), 0) + 1
    for k, v in sorted(n.items()):
        print(k, v)
    print("wrote", OUT.name, len(rows), "dots")


_LEGEND = {}


def in_legend(page, fig, r):
    """True for the three marker symbols inside the legend box (a rectangle in the top-right corner)."""
    if fig not in _LEGEND:
        x0, y0, x1, y1 = PANELS[fig]
        boxes = [d["rect"] for d in page.get_drawings()
                 if len(d["items"]) == 1 and d["items"][0][0] == "re"
                 and x0 <= d["rect"].x0 and d["rect"].x1 <= x1 and y0 <= d["rect"].y0 and d["rect"].y1 <= y1
                 and 50 < d["rect"].width < 80 and 15 < d["rect"].height < 35]
        _LEGEND[fig] = boxes
    return any(b.x0 <= r["x_pt"] <= b.x1 and b.y0 <= r["y_pt"] <= b.y1 for b in _LEGEND[fig])


if __name__ == "__main__":
    main()
