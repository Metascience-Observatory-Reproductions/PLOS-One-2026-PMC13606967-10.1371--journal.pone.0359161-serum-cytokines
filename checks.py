"""Consistency checks on inflammatory_cytokines_data.xlsx (S1 Dataset) of Bai et al. 2026,
PLOS One e0359161, that need no random-number generator.

Run:  python checks.py   (needs numpy and scipy)
"""

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "inflammatory_cytokines_data.csv", encoding="utf-8")))
COLS = ["IL1β(pg/mL)", "IL18(pg/mL)", "TNF-α(pg/mL)", "CRP(mg/L)"]
NAMES = {"IL1β(pg/mL)": "IL-1β", "IL18(pg/mL)": "IL-18", "TNF-α(pg/mL)": "TNF-α", "CRP(mg/L)": "CRP"}
GROUPS = ["NC", "MC", "LD", "HD"]
DOSE = {"MC": 0.0, "LD": 3.0, "HD": 10.0}


def values(col, grp):
    return np.array([float(r[col]) for r in rows if r["Sample-ID"].startswith(grp + "-")])


n = 0


def obs(text):
    global n
    n += 1
    print(f"\n{n}. {text}")


# ------------------------------------------------------------------------------------------
obs("Group sizes. Each group in the sheet has 10 mice (Methods and Fig 4 legend: n = 10/group).")
for g in GROUPS:
    print(f"   {g}: {len(values(COLS[0], g))} rows")

# ------------------------------------------------------------------------------------------
obs("Mean ± SD (n - 1) of each group, rounded to 2 decimals, against the Results text "
    "('Resmetirom suppresses systemic inflammatory cytokines').")
TEXT = {   # (column, group): (mean, sd) as printed in the Results
    ("IL1β(pg/mL)", "NC"): (50.37, 4.77), ("IL1β(pg/mL)", "MC"): (152.09, 10.38),
    ("IL1β(pg/mL)", "LD"): (96.60, 7.45), ("IL1β(pg/mL)", "HD"): (61.93, 3.16),
    ("IL18(pg/mL)", "MC"): (101.77, 6.85), ("IL18(pg/mL)", "LD"): (70.62, 4.68),
    ("IL18(pg/mL)", "HD"): (38.55, 3.98),
    ("TNF-α(pg/mL)", "MC"): (82.19, 5.34), ("TNF-α(pg/mL)", "LD"): (58.42, 2.82),
    ("TNF-α(pg/mL)", "HD"): (34.03, 2.20),
    ("CRP(mg/L)", "MC"): (5.01, 0.54), ("CRP(mg/L)", "LD"): (2.86, 0.38),
    ("CRP(mg/L)", "HD"): (1.53, 0.13),
}
agree = 0
for col in COLS:
    for g in GROUPS:
        v = values(col, g)
        m, s = v.mean(), v.std(ddof=1)
        t = TEXT.get((col, g))
        tag = ""
        if t:
            ok = round(m, 2) == t[0] and round(s, 2) == t[1]
            agree += ok
            tag = f"text {t[0]:.2f} ± {t[1]:.2f}  {'equal' if ok else 'DIFFERENT'}"
        print(f"   {NAMES[col]:6s} {g}: {m:8.4f} ± {s:7.4f}   {tag}")
print(f"   {agree} of {len(TEXT)} mean ± SD pairs in the text equal the sheet's")

# ------------------------------------------------------------------------------------------
v_mc, v_hd = values(COLS[0], "MC"), values(COLS[0], "HD")
red = 100 * (1 - v_hd.mean() / v_mc.mean())
obs(f"Abstract: high-dose resmetirom 'suppressed interleukin-1β (IL-1β) by 59.28%'. From the sheet, "
    f"1 - mean(HD)/mean(MC) = {red:.2f}%.")

# ------------------------------------------------------------------------------------------
obs("One-way ANOVA (4 groups) and Tukey HSD against MC; Fig 4 marks NC, LD and HD vs MC with ***.")
for col in COLS:
    groups = [values(col, g) for g in GROUPS]
    f, p = stats.f_oneway(*groups)
    tk = stats.tukey_hsd(*groups)
    ps = {g: tk.pvalue[1, k] for k, g in enumerate(GROUPS) if g != "MC"}
    print(f"   {NAMES[col]:6s} F = {f:7.1f}, p = {p:.1e};  Tukey vs MC: " +
          ", ".join(f"{g} p = {q:.1e}" for g, q in ps.items()))

# ------------------------------------------------------------------------------------------
obs("Dose-response regression across MC, LD and HD (dose 0, 3, 10 mg/kg); the Results say "
    "'Dose-response slopes were significant for all four cytokines (all p < 0.001)'.")
for col in COLS:
    x = np.concatenate([[DOSE[g]] * 10 for g in DOSE])
    y = np.concatenate([values(col, g) for g in DOSE])
    lr = stats.linregress(x, y)
    print(f"   {NAMES[col]:6s} slope = {lr.slope:+.3f} per mg/kg, R² = {lr.rvalue ** 2:.2f}, p = {lr.pvalue:.1e}")

# ------------------------------------------------------------------------------------------
digits = [len(r[c].replace(".", "").lstrip("0")) for r in rows for c in COLS]
decs = [len(r[c].split(".")[1]) if "." in r[c] else 0 for r in rows for c in COLS]
obs(f"Stored precision. All 160 values have at most 7 significant digits (max {max(digits)}) and at "
    f"most 6 decimal places (max {max(decs)}); the values below 1 (CRP, NC group: "
    f"{sum(float(r['CRP(mg/L)']) < 1 for r in rows)}) are cut at 6 decimals.")

# ------------------------------------------------------------------------------------------
obs("Recipe means and SDs against the sheet: for each group, the rnorm() mean and sd in replay.py "
    "and the sheet's sample mean and SD.")
RECIPE = {"IL1β(pg/mL)": [(50, 5), (150, 10), (100, 8), (60, 6)],
          "IL18(pg/mL)": [(30, 3), (100, 8), (70, 5), (40, 4)],
          "TNF-α(pg/mL)": [(20, 2), (80, 5), (60, 4), (35, 3)],
          "CRP(mg/L)": [(1, 0.1), (5, 0.4), (3, 0.3), (1.5, 0.2)]}
for col in COLS:
    print(f"   {NAMES[col]:6s} " + ";  ".join(
        f"{g} {mu:g}/{sd:g} -> {values(col, g).mean():.2f}/{values(col, g).std(ddof=1):.2f}"
        for g, (mu, sd) in zip(GROUPS, RECIPE[col])))

# ------------------------------------------------------------------------------------------
lip = list(csv.DictReader(open(HERE / "s1_dataset" / "lipid_data.csv", encoding="utf-8")))
LCOLS = ["TC(mmol/L)", "TG(mmol/L)", "LDL(mmol/L)", "HDL(mmol/L)"]


def lvals(col, grp):
    return np.array([float(r[col]) for r in lip if r["Sample-ID"].startswith(grp + "-")])


obs("lipid_data.xlsx against the Results text ('Resmetirom improves atherogenic dyslipidemia'): "
    "mean ± SD (n - 1) at two decimals.")
LTEXT = {("TC(mmol/L)", "NC"): (4.52, 0.29), ("TC(mmol/L)", "MC"): (8.66, 0.45), ("TC(mmol/L)", "HD"): (6.05, 0.19),
         ("TG(mmol/L)", "NC"): (1.20, 0.21), ("TG(mmol/L)", "MC"): (3.81, 0.28), ("TG(mmol/L)", "HD"): (2.15, 0.32),
         ("LDL(mmol/L)", "NC"): (2.06, 0.11), ("LDL(mmol/L)", "MC"): (5.04, 0.34), ("LDL(mmol/L)", "HD"): (3.05, 0.20),
         ("HDL(mmol/L)", "NC"): (1.19, 0.08), ("HDL(mmol/L)", "MC"): (0.67, 0.37), ("HDL(mmol/L)", "HD"): (1.23, 0.13)}
agree = 0
for col in LCOLS:
    line = []
    for g in GROUPS:
        v = lvals(col, g)
        m, sd = v.mean(), v.std(ddof=1)
        t = LTEXT.get((col, g))
        tag = ""
        if t:
            ok = abs(m - t[0]) < 0.0051 and round(sd, 2) == t[1]
            agree += ok
            tag = " (text " + f"{t[0]:.2f} ± {t[1]:.2f}" + (")" if ok else ", DIFFERENT)")
        line.append(f"{g} {m:.3f} ± {sd:.3f}{tag}")
    print(f"   {col:12s} " + ";  ".join(line))
print(f"   {agree} of {len(LTEXT)} pairs in the text equal the sheet (means within rounding; the sheet's 3-decimal "
      f"means such as 4.522 and 3.812 round to the text's values)")
print(f"   HDL: the text's MC value 0.67 ± 0.37 is the sheet's LD group ({lvals('HDL(mmol/L)', 'LD').mean():.3f} ± "
      f"{lvals('HDL(mmol/L)', 'LD').std(ddof=1):.3f}); the sheet's MC group is "
      f"{lvals('HDL(mmol/L)', 'MC').mean():.3f} ± {lvals('HDL(mmol/L)', 'MC').std(ddof=1):.3f}")

# ------------------------------------------------------------------------------------------
wt = list(csv.DictReader(open(HERE / "s1_dataset" / "weight_data.csv", encoding="utf-8")))
gain = {g: np.array([float(r["Weight_Gain"]) for r in wt if r["Sample-ID"].startswith(g + "-")]) for g in GROUPS}
diff = sum(abs(float(r["Final_Weight"]) - float(r["Initial_Weight"]) - float(r["Weight_Gain"])) > 0.005 for r in wt)
obs("weight_data.xlsx. Weight_Gain group means and SDs (n - 1) are close to round numbers: " +
    ";  ".join(f"{g} {gain[g].mean():.4f} ± {gain[g].std(ddof=1):.4f}" for g in GROUPS) +
    f". In {diff} of 40 rows Weight_Gain differs by 0.01 from Final_Weight − Initial_Weight of the "
    "stored values. The article does not mention body weight.")

# ------------------------------------------------------------------------------------------
fc = HERE / "figure_comparison.csv"
if fc.exists():
    fr = list(csv.DictReader(open(fc, encoding="utf-8")))
    for fig in ("1", "4"):
        rr = [r for r in fr if r["figure"].startswith(fig)]
        obs(f"Fig {fig} against the sheet (figure_comparison.csv, written by make_overlays.py): "
            f"{sum(int(r['bar_agrees']) for r in rr)} of {len(rr)} bar tops equal the group mean and "
            f"{sum(int(r['err_agrees']) for r in rr)} of {len(rr)} error bars equal mean ± SD (n - 1), "
            f"within 2 px of the image.")
        for r in rr:
            flag = "" if r["bar_agrees"] == "1" and r["err_agrees"] == "1" else "   <- differs"
            print(f"   {r['figure']} {r['group']}: file {float(r['file_mean']):.3f} ± {float(r['file_sd']):.3f}, "
                  f"figure bar {r['figure_bar']} (bar - mean {r['bar_minus_mean']}), "
                  f"caps {r['figure_err_bottom']} to {r['figure_err_top']} (tol ±{r['tolerance']}){flag}")

# ------------------------------------------------------------------------------------------
kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    kv = list(csv.DictReader(open(kit, encoding="utf-8")))
    colmap = {"C": COLS[0], "D": COLS[1], "E": COLS[2], "F": COLS[3]}
    differ = 0
    for r in kv:
        cell = r["location"].split("]")[-1].strip()
        col, sheet_row = colmap[cell[0]], cell[1:]
        mine = next(x for x in rows if x["sheet_row"] == sheet_row)[col]
        differ += float(mine) != float(r["published"])
    obs(f"Transcription. The {len(kv)} values in the screen's replay kit equal this transcription "
        f"({differ} differ).")

# ------------------------------------------------------------------------------------------
sc = HERE / "screen" / "other_files_scan.csv"
if sc.exists():
    s = list(csv.DictReader(open(sc, encoding="utf-8")))
    obs("Other spreadsheets of the S1 Dataset (screen/other_files_scan.csv, from other_files_scan.R): "
        "blocks of 10 consecutive values fitted as a + b·z to every 10-draw window of R rnorm() "
        "(draws 0-4999 after 14 common seeds); a fit needs RMS residual below half the printed step.")
    files = []
    for r in s:
        if r["file"] not in files:
            files.append(r["file"])
    for f in files:
        rr = [r for r in s if r["file"] == f]
        fits = [r for r in rr if r["fits"] == "TRUE"]
        print(f"   {f}: {len(fits)} of {len(rr)} blocks fit" +
              ("" if not fits else " (" + ", ".join(f"{r['column']} rows {r['rows']} seed {r['seed']} draw {r['first_draw']}"
                                                    for r in fits) + ")"))

# ------------------------------------------------------------------------------------------
ss = HERE / "screen" / "screen_summary.csv"
if ss.exists():
    s = list(csv.DictReader(open(ss, encoding="utf-8")))
    hit = [r for r in s if r["hits"] != "0"]
    obs(f"rngdetect screen (CPU, version 0.6.1, main index) of {len(s)} single columns of the S1 Dataset "
        f"(screen/screen_summary.csv and screen/<column>/): {len(hit)} with a hit, "
        f"{sum(r['hits'] == '0' and not r['error'] for r in s)} clean, {sum(bool(r['error']) for r in s)} errors.")
    for r in hit:
        print(f"   {r['column_file']}: tier {r['best_tier']} {r['generator']} seed {r['seed']} from draw "
              f"{r['first_draw']} ({r['n_matched']} values, log10 chance {r['log10_chance']})")
    print("   clean: " + ", ".join(r["column_file"] for r in s if r["hits"] == "0"))
