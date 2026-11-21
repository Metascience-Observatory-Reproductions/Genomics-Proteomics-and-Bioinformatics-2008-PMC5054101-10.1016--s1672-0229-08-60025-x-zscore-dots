"""Regenerate the plotted "Non-kinase" Z-score/length values of Figures 10 and 11 from MATLAB's legacy rand.

Paper: Bidargaddi NP, Chetty M, Kamruzzaman J. "Hidden Markov Models Incorporating Fuzzy Measures and
Integrals for Protein Sequence Identification and Alignment". Genomics, Proteomics & Bioinformatics
6(2), 2008, 98-110. https://doi.org/10.1016/S1672-0229(08)60025-X

The values are the heights of the green dots ("Non-kinase") in Figures 10 and 11 (page 11 of the article
PDF, printed page 108), read from the PDF's vector graphics by extract_figure_points.py and written to
the CSV next to this script. With u = rand('state',0); rand(4683,1) (draws numbered from 0):

    Figure 10:  Z-score/length = 1.0 - 5.0 * u[L + 1629]     L = protein length (integer x position)
    Figure 11:  Z-score/length = 1.6 - 4.0 * u[L + 3882]

so the dot at protein length L has the height of draw number L + 1629 (L + 3882 in Figure 11). Only
lengths 50 to 800 are drawn, and a generated value below the bottom of the plot is not drawn.

`matlab_v5_seed0_rand.txt` holds the 4683 draws, one per line at full precision, exported from MATLAB
itself (`rand('state', 0); rand(4683, 1)`); MATLAB's legacy generator is not reimplemented here. The
first draws are 0.9501, 0.2311, 0.6068, what a fresh MATLAB 5 or 6 session printed for rand.

A dot position in a PDF has no printed digits: coordinates are stored to 0.001 pt and the axis ticks are
placed to about 0.002 pt, so the comparison uses TOL = 0.0015 in Z-score/length units (0.03 pt) instead of
a printed rounding step. All other green dots (115 in Figure 10, 114 in Figure 11) are written to
not_reproduced.csv and are not claimed.

Run:  python replay.py      (needs only numpy; writes compare.csv and not_reproduced.csv; exits non-zero
                             unless exactly the expected dots are reproduced)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POINTS = HERE / "Genomics-Proteomics-and-Bioinformatics-2008-PMC5054101-10.1016--s1672-0229(08)60025-x-zscore-dots.csv"
TOL = 0.0015            # Z-score/length units; see the docstring
RECIPES = {             # figure -> (a, b, offset): Z = a + b * u[L + offset]
    "Figure 10": (1.0, -5.0, 1629),
    "Figure 11": (1.6, -4.0, 3882),
}
EXPECTED = {"Figure 10": 499, "Figure 11": 681}   # dots the recipe reproduces (pinned so a change fails)

u = np.loadtxt(HERE / "matlab_v5_seed0_rand.txt")            # rand('state',0); rand(4683,1)


def main():
    pts = list(csv.DictReader(open(POINTS)))
    compare, left = [], []
    worst = 0.0
    counts = {}
    for fig, (a, b, offset) in RECIPES.items():
        green = [r for r in pts if r["figure"] == fig and r["series"] == "Non-kinase"]
        for r in green:
            x = float(r["protein_length"])
            L = int(round(x))
            published = float(r["z_score_per_length"])
            if abs(x - L) < 0.2 and 50 <= L <= 800:
                gen = a + b * u[L + offset]
                if abs(published - gen) <= TOL:
                    d = published - gen
                    worst = max(worst, abs(d))
                    compare.append([fig, r["pdf_object"], L, L + offset, f"{published:.5f}", repr(float(gen)),
                                    "0" if d == 0 else f"{d:.2e}"])
                    counts[fig] = counts.get(fig, 0) + 1
                    continue
            left.append([r[k] for k in ("figure", "series", "pdf_object", "protein_length", "z_score_per_length")])
    with open(HERE / "compare.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["figure", "pdf_object", "protein_length", "stream_position", "published", "generated", "diff"])
        w.writerows(compare)
    with open(HERE / "not_reproduced.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["figure", "series", "pdf_object", "protein_length", "z_score_per_length"])
        w.writerows(left)
    for fig in RECIPES:
        print(f"{fig}: {counts.get(fig, 0)} of {sum(1 for r in pts if r['figure'] == fig and r['series'] == 'Non-kinase')}"
              f" Non-kinase dots reproduced ({a_b(fig)})")
    ok = counts == EXPECTED
    print(f"{sum(counts.values())} of {sum(counts.values())} claimed Non-kinase dots of Figures 10 and 11 within {TOL} "
          f"Z-score/length of the rand('state',0) draws (largest difference {worst:.4f})")
    sys.exit(0 if ok else 1)


def a_b(fig):
    a, b, off = RECIPES[fig]
    return f"{a} - {-b:g} u[L + {off}]"


if __name__ == "__main__":
    main()
