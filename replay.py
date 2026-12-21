"""Regenerate values of the S1 Dataset of Bai et al. 2026, PLOS One 21(9): e0359161, from R's
set.seed(123); rnorm().

Three spreadsheets of the S1 Dataset (40 mice: NC, MC, LD, HD, 10 each) follow the same layout.
Each starts a fresh set.seed(123) and draws column by column, group by group:

    set.seed(123)
    for each column, for each group (NC, MC, LD, HD):
        rnorm(10, mean, sd)          # draws 40*column + 10*group onwards

- inflammatory_cytokines_data.xlsx: all 16 blocks (160 cells), stored with 7 significant
  digits but at most 6 decimal places;
- weight_data.xlsx, Initial_Weight: all 4 blocks (40 cells), 2 decimals;
- lipid_data.xlsx: the NC block of TC, TG, LDL and HDL and the HD block of HDL (50 cells,
  47 reproduce), 2 decimals.  The other 11 lipid blocks do not reproduce.  R's generator is implemented here in NumPy from its
documented algorithm (set.seed scrambling, Mersenne Twister, two 32-bit uniforms per normal,
Wichura's AS241 inverse normal); `Rscript replay.R` gives the same numbers from R itself.

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero if any cell other
      than the three listed lipid cells fails to reproduce)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 123
GROUPS = ["NC", "MC", "LD", "HD"]
N_PER_GROUP = 10

# Each sheet: transcription, the columns in drawing order, and the blocks that reproduce,
# as (column, group) -> (mean, sd).  Block (column j, group g) uses draws 40*j + 10*g + 0..9.
SHEETS = {
    "inflammatory_cytokines_data.xlsx": dict(
        csv=HERE / "inflammatory_cytokines_data.csv", stored="sig7",
        columns=["IL1β(pg/mL)", "IL18(pg/mL)", "TNF-α(pg/mL)", "CRP(mg/L)"],
        blocks={
            ("IL1β(pg/mL)", "NC"): (50, 5), ("IL1β(pg/mL)", "MC"): (150, 10),
            ("IL1β(pg/mL)", "LD"): (100, 8), ("IL1β(pg/mL)", "HD"): (60, 6),
            ("IL18(pg/mL)", "NC"): (30, 3), ("IL18(pg/mL)", "MC"): (100, 8),
            ("IL18(pg/mL)", "LD"): (70, 5), ("IL18(pg/mL)", "HD"): (40, 4),
            ("TNF-α(pg/mL)", "NC"): (20, 2), ("TNF-α(pg/mL)", "MC"): (80, 5),
            ("TNF-α(pg/mL)", "LD"): (60, 4), ("TNF-α(pg/mL)", "HD"): (35, 3),
            ("CRP(mg/L)", "NC"): (1, 0.1), ("CRP(mg/L)", "MC"): (5, 0.4),
            ("CRP(mg/L)", "LD"): (3, 0.3), ("CRP(mg/L)", "HD"): (1.5, 0.2),
        }),
    "weight_data.xlsx": dict(
        csv=HERE / "s1_dataset" / "weight_data.csv", stored="dec2",
        columns=["Initial_Weight", "Final_Weight", "Weight_Gain"],
        blocks={
            ("Initial_Weight", "NC"): (22.5, 1.2), ("Initial_Weight", "MC"): (22.6, 1.1),
            ("Initial_Weight", "LD"): (22.7, 1.0), ("Initial_Weight", "HD"): (22.8, 1.1),
        }),
    "lipid_data.xlsx": dict(
        csv=HERE / "s1_dataset" / "lipid_data.csv", stored="dec2",
        columns=["TC(mmol/L)", "TG(mmol/L)", "LDL(mmol/L)", "HDL(mmol/L)"],
        blocks={
            ("TC(mmol/L)", "NC"): (4.5, 0.3), ("TG(mmol/L)", "NC"): (1.2, 0.2),
            ("LDL(mmol/L)", "NC"): (2.0, 0.2), ("HDL(mmol/L)", "NC"): (1.2, 0.1),
            ("HDL(mmol/L)", "HD"): (1.2, 0.2),
        }),
}
# cells of those blocks that do not reproduce (listed in the README under "Not explained")
EXPECTED_MISSES = {("lipid_data.xlsx", "NC-01", "LDL(mmol/L)"),
                   ("lipid_data.xlsx", "HD-04", "HDL(mmol/L)"),
                   ("lipid_data.xlsx", "HD-10", "HDL(mmol/L)")}

# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


def printed(x):
    """The value as stored in the sheet: 7 significant digits, but at most 6 decimal places
    (so 47.197621... -> 47.19762, 162.24082... -> 162.2408, 0.90525253... -> 0.905253)."""
    decimals = min(6, 6 - int(np.floor(np.log10(abs(x)))))
    return round(x, decimals)


def stored(x, rule):
    """The value as stored in the sheet."""
    if rule == "dec2":
        return round(x, 2)
    # 7 significant digits, but at most 6 decimal places
    # (47.197621... -> 47.19762, 162.24082... -> 162.2408, 0.90525253... -> 0.905253)
    return round(x, min(6, 6 - int(np.floor(np.log10(abs(x))))))


# ---------------------------------------------------------------- generate and compare -----
out, misses, summary = [], set(), []
for sheet, cfg in SHEETS.items():
    rs = r_set_seed(SEED)                                  # each sheet restarts set.seed(123)
    z = rnorm_std(rs, 40 * len(cfg["columns"]))
    rows = list(csv.DictReader(open(cfg["csv"], encoding="utf-8")))
    assert len(rows) == 40, (sheet, len(rows))
    for (col, grp), (mean, sd) in cfg["blocks"].items():
        j, g = cfg["columns"].index(col), GROUPS.index(grp)
        p0 = 40 * j + 10 * g
        n_ok = 0
        for i in range(N_PER_GROUP):
            r = rows[10 * g + i]
            assert r["Sample-ID"] == f"{grp}-{i + 1:02d}", r["Sample-ID"]
            gen = float(mean + sd * z[p0 + i])             # R's rnorm(n, mean, sd) = mean + sd * norm_rand()
            pub = float(r[col])
            ok = stored(gen, cfg["stored"]) == pub
            n_ok += ok
            if not ok:
                misses.add((sheet, r["Sample-ID"], col))
            d = pub - gen
            out.append({"file": sheet, "sheet_row": r["sheet_row"], "Sample-ID": r["Sample-ID"],
                        "column": col, "draw": p0 + i, "published": r[col], "generated": repr(gen),
                        "diff": "0" if d == 0 else f"{d:.2e}"})
        summary.append(f"  {sheet:33s} {col:14s} {grp}  draws {p0:3d}-{p0 + 9:3d}  {mean:g} + {sd:g} * z   {n_ok} of 10")

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"R set.seed({SEED}) at the start of each sheet; rnorm(10, mean, sd) per column and group:")
print("\n".join(summary))
n_claimed = len(out) - len(EXPECTED_MISSES)
n_rep = len(out) - len(misses)
for m in sorted(misses):
    print("  not reproduced:", " ".join(m), "(expected)" if m in EXPECTED_MISSES else "(UNEXPECTED)")
print(f"{len(out)} cells in {len(summary)} blocks examined; {len(EXPECTED_MISSES)} lipid cells do not reproduce (listed)")
print(f"{n_rep} of {n_claimed} claimed cells reproduced as stored")
sys.exit(0 if misses == EXPECTED_MISSES else 1)
