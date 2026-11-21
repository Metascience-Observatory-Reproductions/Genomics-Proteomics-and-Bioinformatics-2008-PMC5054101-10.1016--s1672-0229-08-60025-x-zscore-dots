"""Consistency checks on the dots of Figures 10 and 11 that need no random-number generator code.

Reads the extracted dots, axes.csv, compare.csv and the draw file (all in this folder) and prints numbered
observations. Run replay.py first (it writes compare.csv). Needs only numpy.
"""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PTS = list(csv.DictReader(open(HERE / "Genomics-Proteomics-and-Bioinformatics-2008-PMC5054101-10.1016--s1672-0229(08)60025-x-zscore-dots.csv")))
AXES = list(csv.DictReader(open(HERE / "axes.csv")))
CMP = list(csv.DictReader(open(HERE / "compare.csv")))
u = np.loadtxt(HERE / "matlab_v5_seed0_rand.txt")
RECIPE = {"Figure 10": (1.0, -5.0, 1629), "Figure 11": (1.6, -4.0, 3882)}
TOL = 0.0015
FIGS = list(RECIPE)


def green(fig):
    return [r for r in PTS if r["figure"] == fig and r["series"] == "Non-kinase"]


def frame_bottom(fig):
    return float([r for r in AXES if r["figure"] == fig and r["axis"] == "y_frame_bottom"][0]["tick_label"])


print("1. Axis calibration (tick marks of the PDF)")
for fig in FIGS:
    for ax in ("x", "y"):
        t = [(float(r["tick_pt"]), float(r["tick_label"])) for r in AXES if r["figure"] == fig and r["axis"] == ax]
        p, v = np.array(t).T
        b, a = np.polyfit(p, v, 1)
        res = (a + b * p - v) / abs(b)           # residual of each tick, in pt
        print(f"   {fig} {ax} axis: {len(t)} ticks, {abs(1 / b):.4f} pt per unit, largest tick residual {abs(res).max():.4f} pt")
    print(f"   {fig}: plot spans Z-score/length {frame_bottom(fig):.2f} to "
          f"{float([r for r in AXES if r['figure'] == fig and r['axis'] == 'y_frame_top'][0]['tick_label']):.2f}")

print("2. Unconstrained fit of the reproduced dots: Z = a + b * u")
for fig in FIGS:
    rows = [r for r in CMP if r["figure"] == fig]
    pub = np.array([float(r["published"]) for r in rows])
    uu = np.array([u[int(r["stream_position"])] for r in rows])
    b, a = np.polyfit(uu, pub, 1)
    d = np.array([float(r["diff"]) for r in rows])
    print(f"   {fig}: {len(rows)} dots, a = {a:.4f}, b = {b:.4f} (recipe {RECIPE[fig][0]} {RECIPE[fig][1]:+g}); "
          f"mean diff {d.mean():+.5f}, largest {abs(d).max():.5f}")

print("3. Which lengths are drawn: the generated value must lie inside the plot")
for fig in FIGS:
    a, b, off = RECIPE[fig]
    bottom = frame_bottom(fig)
    L = np.arange(50, 801)
    z = a + b * u[L + off]
    inside = z >= bottom
    got = {int(r["protein_length"]) for r in CMP if r["figure"] == fig}
    present = np.array([int(x) in got for x in L])
    print(f"   {fig}: lengths 50-800 = {len(L)}; generated value inside the plot for {inside.sum()}; "
          f"a reproduced dot exists for {present.sum()}")
    print(f"      inside but no reproduced dot: {int((inside & ~present).sum())} (lengths {L[inside & ~present][:12].tolist()}); "
          f"outside but a dot exists: {int((~inside & present).sum())}")
    near = L[(~inside) & (z > bottom - 0.05)]
    print(f"      generated values within 0.05 below the plot edge (not drawn): lengths {near.tolist()}")

print("4. Other start positions (same recipe, other offsets)")
for fig in FIGS:
    a, b, off = RECIPE[fig]
    g = green(fig)
    L = np.array([int(round(float(r["protein_length"]))) for r in g])
    z = np.array([float(r["z_score_per_length"]) for r in g])
    ok = (L >= 50) & (L <= 800)
    hits = []
    for o in range(0, len(u) - 800):
        hits.append(int((abs(z[ok] - (a + b * u[L[ok] + o])) <= TOL).sum()))
    hits = np.array(hits)
    order = np.argsort(-hits)
    print(f"   {fig}: {len(hits)} offsets tried; offset {order[0]} reproduces {hits[order[0]]} dots, the next best "
          f"(offset {order[1]}) reproduces {hits[order[1]]}")

print("5. Green dots not reproduced")
nr = list(csv.DictReader(open(HERE / "not_reproduced.csv")))
seq = {}
for fig in FIGS:
    rows = [r for r in nr if r["figure"] == fig and r["series"] == "Non-kinase"]
    x = np.array([float(r["protein_length"]) for r in rows])
    seq[fig] = x
    print(f"   {fig}: {len(rows)} dots; protein length {x.min():.0f}-{x.max():.0f}; "
          f"{int(((x >= 85) & (x <= 155)).sum())} between 85 and 155; {len(rows) - len(set(np.round(x).astype(int)))} share a length with another")
for fig in FIGS:
    objs = sorted(int(r["pdf_object"]) for r in nr if r["figure"] == fig and r["series"] == "Non-kinase")
    allg = sorted(int(r["pdf_object"]) for r in green(fig))
    first = allg[:len(objs)]
    print(f"   {fig}: they are the first {len(objs)} green dots in the PDF's drawing order "
          f"({'yes' if objs == first else 'no'}: objects {objs[0]}-{objs[-1]}); every later green dot is reproduced")
a_, b_ = seq["Figure 10"], seq["Figure 11"]
n = min(len(a_), len(b_))
print(f"   same drawing order in both figures: first {n} protein lengths equal within 0.2: {int((abs(a_[:n] - b_[:n]) < 0.2).sum())}")

print("6. Other series (not tested against the stream here; the screen reported none)")
for fig in FIGS:
    for s in ("Other-kinase", "Training-kinase"):
        rows = [r for r in PTS if r["figure"] == fig and r["series"] == s]
        x = np.array([float(r["protein_length"]) for r in rows])
        print(f"   {fig} {s}: {len(rows)} dots, lengths {x.min():.0f}-{x.max():.0f}")
print(f"   Non-kinase dots drawn: Figure 10 {len(green('Figure 10'))}, Figure 11 {len(green('Figure 11'))}")
