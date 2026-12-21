"""Compare Fig 1 (serum lipids) and Fig 4 (serum cytokines) of Bai et al. 2026 (PLOS One
e0359161) with lipid_data.xlsx and inflammatory_cytokines_data.xlsx of the S1 Dataset.

Both figures are raster images (2467 x 2072 px) embedded in the article PDF: four bar charts
each, "Bars are mean +/- SD; n = 10/group".  This script

1. reads each image from sources/pone.0359161.pdf (Fig 1 on page 5, Fig 4 on page 8);
2. calibrates each panel's y axis from two of its own labelled ticks (pixel rows measured on the
   image, below as named constants);
3. reads each bar's top and the two ends of its error bar off the image (the dark outline rows)
   and converts them to axis units;
4. recomputes mean and SD (n - 1) of each group from the sheet transcription;
5. writes figure_comparison.csv and overlays/figure_<N>_overlay.png (published figure | the
   same figure with the sheet's values and statistics drawn on top).

Run:  python make_overlays.py   (needs numpy, matplotlib, pymupdf; reads compare.csv)
"""

import csv
import os
from pathlib import Path

import fitz  # PyMuPDF
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "pone.0359161.pdf"
GROUPS = ["NC", "MC", "LD", "HD"]
TOL_PX = 2.0                 # reading accuracy on the image, in pixels (lines are 3 px thick)
BAR_SPACING = 238.0          # px between bar centres (panel A outlines: NC 249-442, MC 488-680)

# Per figure: PDF page (0-based), sheet, and per panel the column, the x centre of the NC bar
# (px) and two labelled y ticks (value, pixel row of the tick mark's centre on the image).
FIGURES = {
    "1": dict(page=4, sheet="lipid_data.xlsx", csv=HERE / "s1_dataset" / "lipid_data.csv", panels={
        "A": dict(col="TC(mmol/L)", x_nc=345.5, tick_lo=(0, 916.0), tick_hi=(12, 112.0)),     # ticks "0", "12"
        "B": dict(col="TG(mmol/L)", x_nc=1601.5, tick_lo=(0, 916.0), tick_hi=(5, 170.0)),     # ticks "0", "5"
        "C": dict(col="LDL(mmol/L)", x_nc=345.5, tick_lo=(0, 2003.0), tick_hi=(7, 1209.0)),   # ticks "0", "7"
        "D": dict(col="HDL(mmol/L)", x_nc=1601.5, tick_lo=(0, 2003.0), tick_hi=(1.6, 1217.0)),  # "0.0", "1.6"
    }, ticks={
        "A": [(0, 916), (2, 782), (4, 648), (6, 514), (8, 380), (10, 246), (12, 112)],
        "B": [(0, 916), (1, 767), (2, 617), (3, 468), (4, 319), (5, 170)],
        "C": [(0, 2003), (1, 1889), (2, 1776), (3, 1663), (4, 1549), (5, 1436), (6, 1322), (7, 1209)],
        "D": [(0, 2003), (0.2, 1905), (0.4, 1806), (0.6, 1708), (0.8, 1610), (1.0, 1512),
              (1.2, 1413), (1.4, 1315), (1.6, 1217)],
    }),
    "4": dict(page=7, sheet="inflammatory_cytokines_data.xlsx", csv=HERE / "inflammatory_cytokines_data.csv",
              panels={
        "A": dict(col="IL1β(pg/mL)", x_nc=345.5, tick_lo=(0, 916.0), tick_hi=(200, 165.0)),   # "0", "200"
        "B": dict(col="IL18(pg/mL)", x_nc=1601.5, tick_lo=(0, 916.0), tick_hi=(140, 129.0)),  # "0", "140"
        "C": dict(col="TNF-α(pg/mL)", x_nc=345.5, tick_lo=(0, 2003.0), tick_hi=(120, 1166.0)),  # "0", "120"
        "D": dict(col="CRP(mg/L)", x_nc=1601.5, tick_lo=(0, 2003.0), tick_hi=(7, 1234.0)),    # "0", "7"
    }, ticks={
        "A": [(0, 916), (50, 728), (100, 540), (150, 352), (200, 165)],
        "B": [(0, 916), (20, 803), (40, 691), (60, 579), (80, 466), (100, 354), (120, 242), (140, 129)],
        "C": [(0, 2003), (20, 1863), (40, 1724), (60, 1585), (80, 1445), (100, 1306), (120, 1166)],
        "D": [(0, 2003), (1, 1893), (2, 1783), (3, 1673), (4, 1563), (5, 1453), (6, 1344), (7, 1234)],
    }),
}


def to_value(p, row):
    (v0, r0), (v1, r1) = p["tick_lo"], p["tick_hi"]
    return v0 + (row - r0) * (v1 - v0) / (r1 - r0)


def to_row(p, value):
    (v0, r0), (v1, r1) = p["tick_lo"], p["tick_hi"]
    return r0 + (value - v0) * (r1 - r0) / (v1 - v0)


def units_per_px(p):
    (v0, r0), (v1, r1) = p["tick_lo"], p["tick_hi"]
    return abs((v1 - v0) / (r1 - r0))


def dark_runs(dark, col, y0, y1):
    ys = np.where(dark[y0:y1, col])[0] + y0
    if len(ys) == 0:
        return []
    parts = np.split(ys, np.where(np.diff(ys) > 1)[0] + 1)
    return [(int(r[0]), int(r[-1])) for r in parts]


def read_bar(dark, p, k):
    """Bar top and error-bar ends (pixel rows of the line centres) of group k."""
    x = int(round(p["x_nc"] + BAR_SPACING * k))
    axis = int(p["tick_lo"][1])
    # bar top: the last dark run above the axis, 60 px left of the bar centre (clear of the error bar)
    top_run = dark_runs(dark, x - 60, axis - 860, axis - 6)[-1]
    top = (top_run[0] + top_run[1]) / 2
    # error bar: the dark run on the bar's centre line that contains the bar top
    for a, b in dark_runs(dark, x, axis - 860, axis - 6):
        if a <= top <= b:
            return top, a + 1.0, b - 1.0     # cap lines are 3 px thick: centre = end -/+ 1
    raise RuntimeError(f"no error bar found at x={x}")


def stored(x, sheet):
    if sheet == "inflammatory_cytokines_data.xlsx":
        return round(x, min(6, 6 - int(np.floor(np.log10(abs(x))))))
    return round(x, 2)


def figure_image(doc, page):
    info = doc.extract_image(doc[page].get_images()[0][0])
    pix = fitz.Pixmap(info["image"])
    return np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3]


def main():
    doc = fitz.open(PDF)
    comp = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
    rows_out = []
    for fig_no, F in FIGURES.items():
        img = figure_image(doc, F["page"])
        dark = img.mean(axis=2) < 80
        sheet = list(csv.DictReader(open(F["csv"], encoding="utf-8")))
        reproduced = {(r["Sample-ID"], r["column"]) for r in comp
                      if r["file"] == F["sheet"] and stored(float(r["generated"]), F["sheet"]) == float(r["published"])}
        drawn, fig_rows = {}, []
        for name, p in F["panels"].items():
            tol = TOL_PX * units_per_px(p)
            for k, g in enumerate(GROUPS):
                grp_rows = sheet[10 * k:10 * k + 10]
                vals = np.array([float(r[p["col"]]) for r in grp_rows])
                rep = [(r["Sample-ID"], p["col"]) in reproduced for r in grp_rows]
                m, sd = vals.mean(), vals.std(ddof=1)
                top, cap_hi, cap_lo = read_bar(dark, p, k)
                bar_v, hi_v, lo_v = to_value(p, top), to_value(p, cap_hi), to_value(p, cap_lo)
                row = {
                    "figure": f"{fig_no}{name}", "column": p["col"], "group": g, "n_file": len(vals),
                    "reproduced_cells": sum(rep),
                    "file_mean": f"{m:.4f}", "file_sd": f"{sd:.4f}",
                    "figure_bar": f"{bar_v:.3f}", "bar_minus_mean": f"{bar_v - m:+.3f}",
                    "figure_err_top": f"{hi_v:.3f}", "err_top_minus_mean_plus_sd": f"{hi_v - (m + sd):+.3f}",
                    "figure_err_bottom": f"{lo_v:.3f}", "err_bottom_minus_mean_minus_sd": f"{lo_v - (m - sd):+.3f}",
                    "tolerance": f"{tol:.3f}",
                    "bar_agrees": int(abs(bar_v - m) <= tol),
                    "err_agrees": int(abs(hi_v - (m + sd)) <= tol and abs(lo_v - (m - sd)) <= tol),
                }
                fig_rows.append(row)
                drawn[(name, k)] = (vals, rep, m, sd)
        rows_out += fig_rows
        n_bar = sum(r["bar_agrees"] for r in fig_rows)
        n_err = sum(r["err_agrees"] for r in fig_rows)
        n_rep = sum(r["reproduced_cells"] for r in fig_rows)
        title = (f"Fig {fig_no}: {n_bar} of 16 bars and {n_err} of 16 error bars equal the "
                 f"{F['sheet']} mean ± SD (±{TOL_PX:g} px)")
        print(title)

        # -------------------------------------------------------------- overlay image -----
        scale = 0.6
        H, W = img.shape[:2]
        fig, axes = plt.subplots(1, 2, figsize=(2 * W * scale / 100, H * scale / 100 + 1.4), dpi=100)
        for ax in axes:
            ax.imshow(img, extent=(0, W, H, 0), interpolation="lanczos")
            ax.set_xlim(0, W)
            ax.set_ylim(H, 0)
            ax.axis("off")
        axes[0].set_title(f"Fig {fig_no} as published", fontsize=18)
        ax = axes[1]
        for name, p in F["panels"].items():
            for k in range(4):
                vals, rep, m, sd = drawn[(name, k)]
                x = p["x_nc"] + BAR_SPACING * k
                # each of the 10 sheet values: a short dash across the bar
                for v, r in zip(vals, rep):
                    ax.plot([x - 70, x - 30], [to_row(p, v)] * 2, color="red" if r else "blue", lw=1.2)
                # mean and mean +/- SD recomputed from the sheet
                ax.plot([x + 45], [to_row(p, m)], marker="o", mfc="none", mec="black", ms=9, mew=1.8)
                ax.plot([x + 45] * 2, [to_row(p, m - sd), to_row(p, m + sd)], color="black", lw=1.5)
                for e in (m - sd, m + sd):
                    ax.plot([x + 30, x + 60], [to_row(p, e)] * 2, color="black", lw=1.5)
        ax.plot([], [], color="red", lw=1.5,
                label=f"sheet value reproduced by set.seed(123); rnorm() ({n_rep} of {16 * 10})")
        if n_rep < 160:
            ax.plot([], [], color="blue", lw=1.5, label="other sheet value")
        ax.plot([], [], marker="o", mfc="none", mec="black", color="black", lw=1.5, ms=9,
                label="mean ± SD recomputed from the sheet")
        fig.legend(loc="lower right", ncol=3, fontsize=14, frameon=False)
        ax.set_title(title, fontsize=18)
        fig.tight_layout(rect=(0, 0.04, 1, 1))
        out = HERE / "overlays" / f"figure_{fig_no}_overlay.png"
        out.parent.mkdir(exist_ok=True)
        fig.savefig(out, dpi=100)
        plt.close(fig)
        print(f"wrote {out.relative_to(HERE)}")

        # calibration check (image not committed): a mark at every labelled tick
        worst = max(abs(to_row(F["panels"][n], v) - r) for n in F["panels"] for v, r in F["ticks"][n])
        print(f"  calibration: every labelled tick within {worst:.1f} px of its calibrated row")
        if os.environ.get("CHECK_TICKS"):
            fig2, ax2 = plt.subplots(figsize=(W / 100, H / 100), dpi=100)
            ax2.imshow(img)
            for n, p in F["panels"].items():
                for v, _ in F["ticks"][n]:
                    x0 = p["x_nc"] - 160
                    ax2.plot([x0 - 30, x0], [to_row(p, v)] * 2, color="magenta", lw=1)
            ax2.axis("off")
            fig2.savefig(HERE / "sources" / f"tick_check_fig{fig_no}.png", dpi=100)
            plt.close(fig2)

    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0]))
        w.writeheader()
        w.writerows(rows_out)


if __name__ == "__main__":
    main()
