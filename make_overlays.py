"""Overlay the generated values on Figures 10 and 11 of the article PDF (page 11).

For each figure: left, the figure as published; right, the same figure with
  - every Non-kinase dot that replay.py reproduces circled in red,
  - the generated value (1.0 - 5 u or 1.6 - 4 u of MATLAB rand('state',0)) drawn as a black cross at the
    dot's own protein length and at the height of the generated value,
  - every other extracted dot (the remaining Non-kinase dots, Other-kinase, Training-kinase) circled in grey,
  - the reproduced group labelled with its draw numbers and constants.
Also one close-up per figure (lengths 400-470, Z-score/length -1 to 0) to show that the crosses sit on the dots.

Writes overlays/figure_10_overlay.png, figure_11_overlay.png, figure_10_zoom_lengths_400-470.png and
figure_11_zoom_lengths_400-470.png. Needs PyMuPDF, NumPy and matplotlib. Run replay.py first: it writes compare.csv.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1016--s1672-0229(08)60025-x.pdf"
DOTS = HERE / "Genomics-Proteomics-and-Bioinformatics-2008-PMC5054101-10.1016--s1672-0229(08)60025-x-zscore-dots.csv"
OUT = HERE / "overlays"
ZOOM = 6                                 # render scale (pixels per pt)
PAGE = 11
CROP = {"Figure 10": (52, 536, 278, 714), "Figure 11": (302, 536, 548, 714)}      # x0, y0, x1, y1 in pt
LABEL = {"Figure 10": "draws 1680-2428 (L = 51-799)\n1.0 - 5.0 u", "Figure 11": "draws 3932-4682 (L = 50-800)\n1.6 - 4.0 u"}


def render(page, clip, zoom=ZOOM):
    pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def main():
    OUT.mkdir(exist_ok=True)
    cmp_ = {(r["figure"], r["pdf_object"]): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    pts = list(csv.DictReader(open(DOTS)))
    page = fitz.open(PDF)[PAGE - 1]
    for fig, (x0, y0, x1, y1) in CROP.items():
        f = [r for r in pts if r["figure"] == fig]
        for r in f:
            r["x"], r["y"], r["z"] = float(r["x_pt"]), float(r["y_pt"]), float(r["z_score_per_length"])
            c = cmp_.get((fig, r["pdf_object"]))
            r["gen"] = float(c["generated"]) if c else None
            r["diff"] = float(c["diff"]) if c else None
        # y position (pt) of a Z value on this figure: y_pt = p * z + q (exact for all dots of the panel)
        p, q = np.polyfit([r["z"] for r in f], [r["y"] for r in f], 1)
        for r in f:
            r["y_gen"] = p * r["gen"] + q if r["gen"] is not None else None
        rep = [r for r in f if r["gen"] is not None]
        other = [r for r in f if r["gen"] is None]
        n_green = sum(1 for r in f if r["series"] == "Non-kinase")
        xy = lambda rows, k="y": ([r["x"] for r in rows], [r[k] for r in rows])

        clip = fitz.Rect(x0, y0, x1, y1)
        img = render(page, clip)
        ext = [clip.x0, clip.x1, clip.y1, clip.y0]
        w_in = 7.5 * (clip.width / max(clip.width, clip.height)) + 0.4
        h_in = 7.5 * (clip.height / max(clip.width, clip.height)) + 0.9
        fig_, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=150)
        for ax in axes:
            ax.imshow(img, extent=ext, interpolation="lanczos")
            ax.set_xlim(clip.x0, clip.x1)
            ax.set_ylim(clip.y1, clip.y0)
            ax.axis("off")
        num = fig.split()[1]
        axes[0].set_title(f"{fig} as published", fontsize=11)
        axes[1].set_title(f"{fig}: {len(rep)} of {n_green} Non-kinase dots reproduced by MATLAB rand('state',0)", fontsize=10)
        ax = axes[1]
        ax.scatter(*xy(other), s=22, facecolors="none", edgecolors="0.55", linewidths=0.6)
        ax.scatter(*xy(rep), s=22, facecolors="none", edgecolors="#d62728", linewidths=0.6)
        ax.scatter(*xy(rep, "y_gen"), s=9, marker="+", color="black", linewidths=0.5)
        ax.annotate(LABEL[fig], (clip.x0 + 0.22 * clip.width, clip.y0 + 0.10 * clip.height), ha="center", va="top",
                    fontsize=8, color="#d62728",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#d62728", lw=0.5, alpha=0.95))
        handles = [
            Line2D([], [], ls="", marker="o", mfc="none", mec="#d62728", label="published dot, reproduced"),
            Line2D([], [], ls="", marker="+", color="black", label="generated value"),
            Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="published dot, not reproduced"),
        ]
        fig_.legend(handles=handles, loc="lower center", ncol=3, fontsize=9, frameon=False)
        fig_.text(0.5, 0.045, f"largest |published - generated| in this figure: {max(abs(r['diff']) for r in rep):.4f} Z-score/length",
                  ha="center", fontsize=8, color="0.3")
        fig_.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.1, wspace=0.03)
        fig_.savefig(OUT / f"figure_{num}_overlay.png")
        plt.close(fig_)

        # close-up: protein lengths 400-470, Z-score/length between -1 and 0
        sel = [r for r in rep if 400 <= float(r["protein_length"]) <= 470 and -1.0 <= r["z"] <= 0.0]
        cx, cy = xy(sel)
        zy = [r["y_gen"] for r in sel]
        zc = fitz.Rect(min(cx) - 3, min(min(cy), min(zy)) - 3, max(cx) + 3, max(max(cy), max(zy)) + 3)
        sel = [r for r in rep if zc.x0 <= r["x"] <= zc.x1 and zc.y0 <= r["y"] <= zc.y1]    # every reproduced dot in the window
        cx, cy = xy(sel)
        zy = [r["y_gen"] for r in sel]
        zimg = render(page, zc, 40)
        fz, axz = plt.subplots(figsize=(7, 7 * zc.height / zc.width + 0.7), dpi=120)
        axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
        axz.scatter(cx, cy, s=520, facecolors="none", edgecolors="#d62728", linewidths=1.6)
        axz.scatter(cx, zy, s=150, marker="+", color="black", linewidths=1.4)
        near = [r for r in other if zc.x0 <= r["x"] <= zc.x1 and zc.y0 <= r["y"] <= zc.y1]
        if near:
            axz.scatter(*xy(near), s=520, facecolors="none", edgecolors="0.55", linewidths=1.6)
        axz.set_xlim(zc.x0, zc.x1)
        axz.set_ylim(zc.y1, zc.y0)
        axz.axis("off")
        axz.set_title(f"{fig}, protein lengths 400-470, Z-score/length -1 to 0 ({len(sel)} dots; close-up)\n"
                      "red ring = published dot, black + = generated value", fontsize=9)
        fz.tight_layout()
        fz.savefig(OUT / f"figure_{num}_zoom_lengths_400-470.png")
        plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
