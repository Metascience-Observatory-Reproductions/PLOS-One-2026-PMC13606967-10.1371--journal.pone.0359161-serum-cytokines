# Reproducing data in "Resmetirom attenuates atherosclerosis-associated dyslipidemia and vascular inflammation in high-fat diet-fed ApoE-/- mice" with a random number generator

**Summary**

- 247 values in three spreadsheets of the paper's S1 Dataset equal R's `set.seed(123)` followed by `rnorm(10, mean, sd)`, one call per column and group of 10 mice, each spreadsheet starting again from `set.seed(123)`: all 160 serum cytokine values (IL-1β, IL-18, TNF-α, CRP), all 40 initial body weights, and 47 of 50 serum lipid values in five 10-mouse blocks (the normal-control group of TC, TG, LDL-C and HDL-C, and the high-dose group of HDL-C).
- The means and SDs are round numbers (IL-1β: 50/5, 150/10, 100/8, 60/6 for NC, MC, LD, HD; TC NC 4.5/0.3).
- The paper says the cytokines "were measured by ELISA" and the lipids "were measured enzymatically", and describes the S1 Dataset as "Raw data for all quantitative analyses". It does not say any values were simulated.
- The Results text's 13 cytokine means ± SD, the abstract's "59.28%" IL-1β reduction and all 16 bars of Fig 4 equal the statistics of the cytokine sheet. Fig 1 equals the lipid sheet in 14 of 16 bars; in Fig 1D (HDL-C) the MC and LD bars carry the sheet's LD and MC values.

## Paper

Xuedong Bai, Wenjie Fei, Jingzhou Fang, Chaomin Kong, Yaqi Xiang, Yuele Tian, Limin Wei. "Resmetirom attenuates atherosclerosis-associated dyslipidemia and vascular inflammation in high-fat diet-fed ApoE-/- mice". *PLOS One* 21(9): e0359161 (2026). DOI: [10.1371/journal.pone.0359161](https://doi.org/10.1371/journal.pone.0359161). Europe PMC: [PMC13606967](https://europepmc.org/article/PMC/PMC13606967).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article ([doi:10.1371/journal.pone.0359161](https://doi.org/10.1371/journal.pone.0359161)) and download the supporting file "S1 Dataset. Raw data for all quantitative analyses" (`pone.0359161.s007.zip`; also at <https://pmc-oa-opendata.s3.amazonaws.com/PMC13606967.1/pone.0359161.s007.zip>). Unzip it; the folder `raw_data/` holds the spreadsheets.
   - `inflammatory_cytokines_data.xlsx`, sheet `inflammatory_cytokines_data`, cells C2:F41 (columns `IL1β(pg/mL)`, `IL18(pg/mL)`, `TNF-α(pg/mL)`, `CRP(mg/L)`; Sample-IDs NC-01 to HD-10). Transcribed in `inflammatory_cytokines_data.csv`.
   - `weight_data.xlsx`, sheet `weight_data`, cells C2:C41 (column `Initial_Weight`). Transcribed in `s1_dataset/weight_data.csv`.
   - `lipid_data.xlsx`, sheet `lipid_data`, cells C2:F11 (TC, TG, LDL, HDL of NC-01 to NC-10) and F32:F41 (HDL of HD-01 to HD-10). Transcribed in `s1_dataset/lipid_data.csv`.
   Each transcription is the whole sheet with a `sheet_row` column (the Excel row) added.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/PLOS-One-2026-PMC13606967-10.1371--journal.pone.0359161-serum-cytokines.git
   cd PLOS-One-2026-PMC13606967-10.1371--journal.pone.0359161-serum-cytokines
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   `replay.py` needs only NumPy: it re-implements R's default generator (Mersenne Twister with R's `set.seed` scrambling, and R's inversion method for `rnorm`), so R is not needed. For the R version, install R (base R only).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
R set.seed(123) at the start of each sheet; rnorm(10, mean, sd) per column and group:
  inflammatory_cytokines_data.xlsx  IL1β(pg/mL)    NC  draws   0-  9  50 + 5 * z   10 of 10
  inflammatory_cytokines_data.xlsx  IL1β(pg/mL)    MC  draws  10- 19  150 + 10 * z   10 of 10
  inflammatory_cytokines_data.xlsx  IL1β(pg/mL)    LD  draws  20- 29  100 + 8 * z   10 of 10
  inflammatory_cytokines_data.xlsx  IL1β(pg/mL)    HD  draws  30- 39  60 + 6 * z   10 of 10
  inflammatory_cytokines_data.xlsx  IL18(pg/mL)    NC  draws  40- 49  30 + 3 * z   10 of 10
  inflammatory_cytokines_data.xlsx  IL18(pg/mL)    MC  draws  50- 59  100 + 8 * z   10 of 10
  inflammatory_cytokines_data.xlsx  IL18(pg/mL)    LD  draws  60- 69  70 + 5 * z   10 of 10
  inflammatory_cytokines_data.xlsx  IL18(pg/mL)    HD  draws  70- 79  40 + 4 * z   10 of 10
  inflammatory_cytokines_data.xlsx  TNF-α(pg/mL)   NC  draws  80- 89  20 + 2 * z   10 of 10
  inflammatory_cytokines_data.xlsx  TNF-α(pg/mL)   MC  draws  90- 99  80 + 5 * z   10 of 10
  inflammatory_cytokines_data.xlsx  TNF-α(pg/mL)   LD  draws 100-109  60 + 4 * z   10 of 10
  inflammatory_cytokines_data.xlsx  TNF-α(pg/mL)   HD  draws 110-119  35 + 3 * z   10 of 10
  inflammatory_cytokines_data.xlsx  CRP(mg/L)      NC  draws 120-129  1 + 0.1 * z   10 of 10
  inflammatory_cytokines_data.xlsx  CRP(mg/L)      MC  draws 130-139  5 + 0.4 * z   10 of 10
  inflammatory_cytokines_data.xlsx  CRP(mg/L)      LD  draws 140-149  3 + 0.3 * z   10 of 10
  inflammatory_cytokines_data.xlsx  CRP(mg/L)      HD  draws 150-159  1.5 + 0.2 * z   10 of 10
  weight_data.xlsx                  Initial_Weight NC  draws   0-  9  22.5 + 1.2 * z   10 of 10
  weight_data.xlsx                  Initial_Weight MC  draws  10- 19  22.6 + 1.1 * z   10 of 10
  weight_data.xlsx                  Initial_Weight LD  draws  20- 29  22.7 + 1 * z   10 of 10
  weight_data.xlsx                  Initial_Weight HD  draws  30- 39  22.8 + 1.1 * z   10 of 10
  lipid_data.xlsx                   TC(mmol/L)     NC  draws   0-  9  4.5 + 0.3 * z   10 of 10
  lipid_data.xlsx                   TG(mmol/L)     NC  draws  40- 49  1.2 + 0.2 * z   10 of 10
  lipid_data.xlsx                   LDL(mmol/L)    NC  draws  80- 89  2 + 0.2 * z   9 of 10
  lipid_data.xlsx                   HDL(mmol/L)    NC  draws 120-129  1.2 + 0.1 * z   10 of 10
  lipid_data.xlsx                   HDL(mmol/L)    HD  draws 150-159  1.2 + 0.2 * z   8 of 10
  not reproduced: lipid_data.xlsx HD-04 HDL(mmol/L) (expected)
  not reproduced: lipid_data.xlsx HD-10 HDL(mmol/L) (expected)
  not reproduced: lipid_data.xlsx NC-01 LDL(mmol/L) (expected)
250 cells in 25 blocks examined; 3 lipid cells do not reproduce (listed)
247 of 247 claimed cells reproduced as stored
   ```
   Success is the last line `247 of 247 claimed cells reproduced as stored` and exit status 0. The script writes `compare.csv`, with the published value, the exact generated value and their difference for each of the 250 cells examined (the 247 claimed cells and the 3 lipid cells that do not reproduce).
5. **Check it by hand, without this repository's code.** Paste into a plain R session:
   ```r
   set.seed(123)
   nc <- rnorm(10, 50, 5)    # IL1b, NC-01 to NC-10
   mc <- rnorm(10, 150, 10)  # IL1b, MC-01 to MC-10
   print(signif(nc[1:3], 7))
   print(signif(mc[1:2], 7))
   set.seed(123)
   print(round(rnorm(3, 22.5, 1.2), 2))  # Initial_Weight, NC-01 to NC-03
   ```
   Output:
   ```
   [1] 47.19762 48.84911 57.79354
   [1] 162.2408 153.5981
   [1] 21.83 22.22 24.37
   ```
   These equal `inflammatory_cytokines_data.xlsx` cells C2, C3, C4 (NC-01 to NC-03: 47.19762, 48.84911, 57.79354) and C12, C13 (MC-01, MC-02: 162.2408, 153.5981), and `weight_data.xlsx` cells C2, C3, C4 (NC-01 to NC-03: 21.83, 22.22, 24.37).
6. **The other language.** `Rscript replay.R` draws the same blocks in R and compares them with the transcriptions; its last line is `247 of 247 claimed cells reproduced in R`.

## Dataset

The S1 Dataset (`pone.0359161.s007.zip`) holds six spreadsheets in `raw_data/`: lipids, cytokines, mechanistic readouts, body weights, RT-qPCR and IHC, each with one row per mouse (40 mice: NC, MC, LD, HD, 10 per group) or per replicate. What the paper says:

- Methods, "Serum lipid and cytokine measurements": "Total cholesterol (TC), triglycerides (TG), HDL-cholesterol (HDL-C) and LDL-cholesterol (LDL-C) were measured enzymatically. IL-1β, IL-18, TNF-α and C-reactive protein (CRP) were measured by ELISA."
- Methods, "Animals diet and treatment": "the remaining 30 ApoE-/- mice were randomized by computer-generated numbers to model control (MC, vehicle), low-dose resmetirom (LD, 3 mg/kg/day) or high-dose resmetirom (HD, 10 mg/kg/day) groups (n = 10/group)." This is the only random step the paper describes.
- Methods, "Statistical analysis": "All statistical analyses were performed using Python 3.11."
- Supporting information: "S1 Dataset. Raw data for all quantitative analyses."
- Data availability: "Raw datasets are also provided within the Supporting information as the compressed file “S2_Dataset.zip”." The same statement names a Figshare deposit (doi:10.6084/m9.figshare.33288447) for "The minimal data set".
- Fig 1 legend: "(A) Serum total cholesterol. (B) Serum triglycerides. (C) LDL-cholesterol. (D) HDL-cholesterol. Bars are mean ± SD; n = 10/group."
- Fig 4 legend: "Serum inflammatory cytokine profile. (A) IL-1β. (B) IL-18. (C) TNF-α. (D) CRP. Bars are mean ± SD; n = 10/group. One-way ANOVA with Tukey HSD vs MC."

Body weight is not mentioned in the article. The article contains no sentence with "simulat", "synthetic", "seed", "hypothetical" or "illustrat".

## Finding

```r
# R: the reproduced values of three spreadsheets of the S1 Dataset.
# Each spreadsheet starts again from set.seed(123) and draws column by column,
# group by group (NC, MC, LD, HD), 10 mice per group.

# inflammatory_cytokines_data.xlsx: all 160 values
set.seed(123)
il1b <- c(rnorm(10, 50, 5),      # IL1β NC-01 to NC-10, draws 0-9
          rnorm(10, 150, 10),    # IL1β MC, draws 10-19
          rnorm(10, 100, 8),     # IL1β LD, draws 20-29
          rnorm(10, 60, 6))      # IL1β HD, draws 30-39
il18 <- c(rnorm(10, 30, 3),      # IL18 NC, draws 40-49
          rnorm(10, 100, 8),     # IL18 MC
          rnorm(10, 70, 5),      # IL18 LD
          rnorm(10, 40, 4))      # IL18 HD
tnfa <- c(rnorm(10, 20, 2),      # TNF-α NC, draws 80-89
          rnorm(10, 80, 5),      # TNF-α MC
          rnorm(10, 60, 4),      # TNF-α LD
          rnorm(10, 35, 3))      # TNF-α HD
crp <- c(rnorm(10, 1, 0.1),      # CRP NC, draws 120-129
         rnorm(10, 5, 0.4),      # CRP MC
         rnorm(10, 3, 0.3),      # CRP LD
         rnorm(10, 1.5, 0.2))    # CRP HD, draws 150-159
# stored with 7 significant digits, at most 6 decimal places
stored <- function(x) round(x, pmin(6, 6 - floor(log10(abs(x)))))
cytokines <- data.frame(IL1b = stored(il1b), IL18 = stored(il18),
                        TNFa = stored(tnfa), CRP = stored(crp))

# weight_data.xlsx: Initial_Weight, all 40 values (2 decimals)
set.seed(123)
initial_weight <- round(c(rnorm(10, 22.5, 1.2),   # NC, draws 0-9
                          rnorm(10, 22.6, 1.1),   # MC
                          rnorm(10, 22.7, 1.0),   # LD
                          rnorm(10, 22.8, 1.1)),  # HD, draws 30-39
                        2)

# lipid_data.xlsx: the blocks that reproduce (2 decimals); the stream has
# 40 draws per column (TC, TG, LDL, HDL), 10 per group
set.seed(123)
z <- rnorm(160)
tc_nc  <- round(4.5 + 0.3 * z[1:10], 2)      # TC NC, draws 0-9
tg_nc  <- round(1.2 + 0.2 * z[41:50], 2)     # TG NC, draws 40-49
ldl_nc <- round(2.0 + 0.2 * z[81:90], 2)     # LDL NC, draws 80-89
hdl_nc <- round(1.2 + 0.1 * z[121:130], 2)   # HDL NC, draws 120-129
hdl_hd <- round(1.2 + 0.2 * z[151:160], 2)   # HDL HD, draws 150-159

print(cytokines, digits = 7)
print(initial_weight)
print(rbind(tc_nc, tg_nc, ldl_nc, hdl_nc, hdl_hd))
```

- **Distributions.** Every reproduced value is one normal draw, `mean + sd * z`, with a round mean and SD for each column and group (check 7 lists the cytokine recipes against the sheet's own means and SDs).
- **Stream positions.** Each of the three spreadsheets restarts `set.seed(123)`, so draws 0-39 give IL-1β, the initial body weights and the first lipid column alike (with different means and SDs). Within a sheet the draws run column by column and, within a column, group by group (NC, MC, LD, HD) and mouse by mouse. The cytokine sheet uses draws 0-159 with no gap; in the lipid sheet the five reproduced blocks sit exactly at the positions this layout gives them (0, 40, 80, 120 and 150).
- **Precision.** The cytokine sheet stores 7 significant digits; its six values below 1 (CRP, NC group) are stored with 6 decimals (check 6). Weights and lipids have 2 decimals. No reproduced column is derived from another.
- **Not reproduced in the same sheets.** The other 11 lipid blocks, three cells of the reproduced lipid blocks, and `Final_Weight` and `Weight_Gain` (see "Not explained").
- **Disclosure.** The paper does not say the values were simulated or generated.
- To run and check it, see "How to reproduce".

## Published vs generated values

Generated values are rounded as stored. Cytokine sheet: first and last mouse of each group. `compare.csv` has every cell with the exact generated value.

<table>
<tr><th rowspan="2">Sample-ID</th><th colspan="2">IL1β(pg/mL)</th><th colspan="2">IL18(pg/mL)</th><th colspan="2">TNF-α(pg/mL)</th><th colspan="2">CRP(mg/L)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>NC-01</td><td>47.19762</td><td>47.19762</td><td>27.91588</td><td>27.91588</td><td>20.01153</td><td>20.01153</td><td>1.011765</td><td>1.011765</td></tr>
<tr><td colspan="9">(Sample-IDs -02 to -09 in compare.csv)</td></tr>
<tr><td>NC-10</td><td>47.77169</td><td>47.77169</td><td>29.74989</td><td>29.74989</td><td>22.29762</td><td>22.29762</td><td>0.992869</td><td>0.992869</td></tr>
<tr><td>MC-01</td><td>162.2408</td><td>162.2408</td><td>102.0265</td><td>102.0265</td><td>84.96752</td><td>84.96752</td><td>5.57782</td><td>5.57782</td></tr>
<tr><td colspan="9">(Sample-IDs -02 to -09 in compare.csv)</td></tr>
<tr><td>MC-10</td><td>145.2721</td><td>145.2721</td><td>101.7275</td><td>101.7275</td><td>74.8679</td><td>74.8679</td><td>4.422443</td><td>4.422443</td></tr>
<tr><td>LD-01</td><td>91.45741</td><td>91.45741</td><td>71.8982</td><td>71.8982</td><td>57.15837</td><td>57.15837</td><td>3.210535</td><td>3.210535</td></tr>
<tr><td colspan="9">(Sample-IDs -02 to -09 in compare.csv)</td></tr>
<tr><td>LD-10</td><td>110.0305</td><td>110.0305</td><td>80.25042</td><td>80.25042</td><td>63.67599</td><td>63.67599</td><td>2.613891</td><td>2.613891</td></tr>
<tr><td>HD-01</td><td>62.55879</td><td>62.55879</td><td>38.03588</td><td>38.03588</td><td>33.27396</td><td>33.27396</td><td>1.657548</td><td>1.657548</td></tr>
<tr><td colspan="9">(Sample-IDs -02 to -09 in compare.csv)</td></tr>
<tr><td>HD-10</td><td>57.71717</td><td>57.71717</td><td>39.44443</td><td>39.44443</td><td>31.92761</td><td>31.92761</td><td>1.425084</td><td>1.425084</td></tr>
</table>

Initial body weight and lipids: first and last mouse of each reproduced block, and the three lipid cells that do not reproduce (marked *).

<table>
<tr><th>file</th><th>column</th><th>Sample-ID</th><th>draw</th><th>published</th><th>generated</th></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>NC-01</td><td>0</td><td>21.83</td><td>21.83</td></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>NC-10</td><td>9</td><td>21.97</td><td>21.97</td></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>MC-01</td><td>10</td><td>23.95</td><td>23.95</td></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>MC-10</td><td>19</td><td>22.08</td><td>22.08</td></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>LD-01</td><td>20</td><td>21.63</td><td>21.63</td></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>LD-10</td><td>29</td><td>23.95</td><td>23.95</td></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>HD-01</td><td>30</td><td>23.27</td><td>23.27</td></tr>
<tr><td>weight_data.xlsx</td><td>Initial_Weight</td><td>HD-10</td><td>39</td><td>22.38</td><td>22.38</td></tr>
<tr><td>lipid_data.xlsx</td><td>TC(mmol/L)</td><td>NC-01</td><td>0</td><td>4.33</td><td>4.33</td></tr>
<tr><td>lipid_data.xlsx</td><td>TC(mmol/L)</td><td>NC-10</td><td>9</td><td>4.37</td><td>4.37</td></tr>
<tr><td>lipid_data.xlsx</td><td>TG(mmol/L)</td><td>NC-01</td><td>40</td><td>1.06</td><td>1.06</td></tr>
<tr><td>lipid_data.xlsx</td><td>TG(mmol/L)</td><td>NC-10</td><td>49</td><td>1.18</td><td>1.18</td></tr>
<tr><td>lipid_data.xlsx</td><td>LDL(mmol/L)</td><td>NC-01</td><td>80</td><td>2.01</td><td>2.00 *</td></tr>
<tr><td>lipid_data.xlsx</td><td>LDL(mmol/L)</td><td>NC-10</td><td>89</td><td>2.23</td><td>2.23</td></tr>
<tr><td>lipid_data.xlsx</td><td>HDL(mmol/L)</td><td>NC-01</td><td>120</td><td>1.21</td><td>1.21</td></tr>
<tr><td>lipid_data.xlsx</td><td>HDL(mmol/L)</td><td>NC-10</td><td>129</td><td>1.19</td><td>1.19</td></tr>
<tr><td>lipid_data.xlsx</td><td>HDL(mmol/L)</td><td>HD-01</td><td>150</td><td>1.36</td><td>1.36</td></tr>
<tr><td>lipid_data.xlsx</td><td>HDL(mmol/L)</td><td>HD-04</td><td>153</td><td>1.01</td><td>1.00 *</td></tr>
<tr><td>lipid_data.xlsx</td><td>HDL(mmol/L)</td><td>HD-10</td><td>159</td><td>1.12</td><td>1.13 *</td></tr>
</table>

## Figures 1 and 4 compared with the S1 Dataset

Both figures are raster images in the article PDF. `make_overlays.py` calibrates each panel's y axis on two of its labelled ticks (every labelled tick then lies within 0.8 px of its calibrated position), reads each bar top and error-bar end off the image, and compares them with the mean and mean ± SD (n − 1) of the sheet's 10 values per group. The tolerance is ±2 px (`figure_comparison.csv`).

| panel | bars | sheet values (reproduced) | bar tops equal to the sheet mean | error bars equal to mean ± SD | tolerance |
|---|---|---|---|---|---|
| 1A TC | 4 | 40 (10) | 4 of 4 | 4 of 4 | ±0.030 mmol/L |
| 1B TG | 4 | 40 (10) | 4 of 4 | 4 of 4 | ±0.013 mmol/L |
| 1C LDL-C | 4 | 40 (9) | 4 of 4 | 4 of 4 | ±0.018 mmol/L |
| 1D HDL-C | 4 | 40 (18) | 2 of 4 | 2 of 4 | ±0.004 mmol/L |
| 4A IL-1β | 4 | 40 (40) | 4 of 4 | 4 of 4 | ±0.53 pg/mL |
| 4B IL-18 | 4 | 40 (40) | 4 of 4 | 4 of 4 | ±0.36 pg/mL |
| 4C TNF-α | 4 | 40 (40) | 4 of 4 | 4 of 4 | ±0.29 pg/mL |
| 4D CRP | 4 | 40 (40) | 4 of 4 | 4 of 4 | ±0.018 mg/L |

- **1A-1C and 4A-4D** plot the sheets' values: every bar top is within 0.007 mmol/L (Fig 1) or 0.12 pg/mL and 0.004 mg/L (Fig 4) of the sheet mean, and every error bar equals mean ± SD with the n − 1 SD.
- **1D (HDL-C)**: the NC and HD bars equal the sheet (1.187 ± 0.080 and 1.227 ± 0.129). The MC bar is drawn at 0.672 with caps at 0.301 and 1.046, which is the sheet's LD group (0.672 ± 0.371); the LD bar is drawn at 0.918 with caps at 0.820 and 1.018, the sheet's MC group (0.917 ± 0.096). The Results text gives the same MC value as the figure: "lower HDL-C (0.67 ± 0.37 vs 1.19 ± 0.08 mmol/L)".

## Figure overlays

Right panel: red dashes are sheet values reproduced by the generator, blue dashes the sheet's other values; the black circle with caps is the mean ± SD recomputed from the sheet, drawn just right of the published error bar.

![Fig. 1: published, and with the lipid_data.xlsx values drawn on top](overlays/figure_1_overlay.png)

Fig. 1 of Bai et al. 2026 (CC BY 4.0), with the lipid_data.xlsx values drawn on top.

![Fig. 4: published, and with the inflammatory_cytokines_data.xlsx values drawn on top](overlays/figure_4_overlay.png)

Fig. 4 of Bai et al. 2026 (CC BY 4.0), with the inflammatory_cytokines_data.xlsx values drawn on top.

## Supporting observations (`python checks.py`)

1. **Group sizes.** 10 mice per group, as in the Methods and the figure legends.
2. **Cytokine text.** All 13 mean ± SD pairs the Results give for the cytokines equal the sheet's at two decimals, e.g. IL-1β MC 152.09 ± 10.38 pg/mL, CRP MC 5.01 ± 0.54 mg/L.
3. **The abstract.** "suppressed interleukin-1β (IL-1β) by 59.28%": 1 − mean(HD)/mean(MC) = 59.28% in the sheet.
4. **Fig 4 tests.** One-way ANOVA F = 279-695; Tukey HSD p < 1e-14 for NC, LD and HD against MC for all four cytokines, consistent with the *** marks.
5. **Dose-response.** OLS slope of the cytokines across MC, LD, HD (0, 3, 10 mg/kg): p = 4.0e-17 to 7.9e-13, consistent with "all p < 0.001".
6. **Precision.** All 160 cytokine values have at most 7 significant digits and at most 6 decimals.
7. **Recipes against the sheet.** The rnorm means and SDs (e.g. CRP 1/0.1, 5/0.4, 3/0.3, 1.5/0.2) and the sheet's sample means and SDs (0.99/0.08, 5.01/0.54, 2.86/0.38, 1.53/0.13).
8. **Lipid text.** 11 of the 12 lipid mean ± SD pairs in the Results equal the lipid sheet. The twelfth, HDL-C MC "0.67 ± 0.37", is the sheet's LD group; the sheet's MC group is 0.917 ± 0.096.
9. **Weight gain.** `Weight_Gain` has group means and SDs 1.5000 ± 0.4001, 5.9010 ± 0.6013, 3.4990 ± 0.4991, 2.9010 ± 0.3009; in 12 of 40 rows it differs by 0.01 from `Final_Weight − Initial_Weight` of the stored values.
10. **Fig 1.** 14 of 16 bars and error bars equal the lipid sheet within 2 px; the two others are the swapped HDL-C MC and LD bars.
11. **Fig 4.** 16 of 16 bars and error bars equal the cytokine sheet within 2 px.
12. **Transcription.** The 110 values in the screen's replay kit equal this transcription (0 differ).
13. **Window scan** (`other_files_scan.R`, `screen/other_files_scan.csv`). Every 10-value group block of the six spreadsheets was fitted as `a + b * z` against every 10-draw window of R `rnorm()` (draws 0-4999 after 14 common seeds). Fits: cytokines 16 of 16, weights 4 of 12 (the `Initial_Weight` blocks), lipids 5 of 16 (the blocks above), IHC 0 of 48, mechanistic 0 of 24, RT-qPCR Ct 0 of 60. Every fit is seed 123 at the position the layout predicts.
14. **rngdetect screen** (`screen/`). 23 single columns of the S1 Dataset screened on CPU against the main index (24 generator families, 1,104 seeds): hits only in the cytokine control column and `Initial_Weight` (R, seed 123, draw 0); the other 21 columns, including the four lipid columns, are clean (10-value blocks at 2 decimals fall below the screen's threshold on their own).

## Not explained

- **Lipid blocks.** The MC, LD and HD groups of TC, TG and LDL-C and the MC and LD groups of HDL-C (110 cells) do not reproduce. The best fit of each over every window of the scan leaves an RMS residual of 0.025-0.114 mmol/L, against half a printed step of 0.005 (`screen/other_files_scan.csv`).
- **Three lipid cells** in reproduced blocks: LDL-C NC-01 is 2.01 (generated 2.0012), HDL-C HD-04 is 1.01 (generated 0.9983) and HDL-C HD-10 is 1.12 (generated 1.1251).
- **Final_Weight and Weight_Gain** do not reproduce (best RMS residual 0.063-0.237 in the sheet's units in the scan); the gain's group means and SDs are close to round numbers (check 9).
- **The swapped HDL-C groups** of Fig 1D and the Results text (checks 8, 10).
- **IHC, mechanistic and RT-qPCR sheets**: no generator found (checks 13, 14). Whether they were produced differently is not known.
- **Rounding.** Why the cytokine values have 7 significant digits but at most 6 decimals is not known.

## Open checks

- The Figshare deposit named in the data availability statement (doi:10.6084/m9.figshare.33288447) was not downloaded; whether it holds the same values is not checked.
- S4 Fig (cytokine correlations) and S5 Fig (PCA) also use these values and were not compared. Figs 3, 5, 6 and 7 were not compared with their sheets.
- No earlier version (preprint or thesis) of the work was searched for.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- Stream positions are 0-based indices into R's `rnorm` output after `set.seed(123)` (R ≥ 3.6 defaults: Mersenne Twister, Rejection sampling, Inversion). Each normal uses two 32-bit uniforms; `replay.py` re-implements `set.seed`, the Mersenne Twister and `qnorm` (Wichura AS241) in NumPy.
- `rnorm(n, mean, sd)` returns `mean + sd * z` for standard normal `z`; the screen's replay kit fitted 11 of the 16 groups (110 values) with the same means and SDs and stream positions; the other 5 groups (IL1β HD, TNF-α NC and HD, CRP NC and HD) fall below its evidence threshold on their own and are added here.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(10, 50, 5)` | 0–9 | 10 of 10 |
| F1B2 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(20, 150, 10)` | 10–19 | 10 of 10 |
| F1B3 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(30, 100, 8)` | 20–29 | 10 of 10 |
| F1B4 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(50, 30, 3)` | 40–49 | 10 of 10 |
| F1B5 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(60, 100, 8)` | 50–59 | 10 of 10 |
| F1B6 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(70, 70, 5)` | 60–69 | 10 of 10 |
| F1B7 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(80, 40, 4)` | 70–79 | 10 of 10 |
| F1B8 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(100, 80, 5)` | 90–99 | 10 of 10 |
| F1B9 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(110, 60, 4)` | 100–109 | 10 of 10 |
| F1B10 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(140, 5, 0.4)` | 130–139 | 10 of 10 |
| F1B11 | PMC13606967.1/pone.0359161.s007.zip.contents/raw_data/i | — (R's generator) | R: `set.seed(123)`, then `rnorm(150, 3, 0.3)` | 140–149 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `inflammatory_cytokines_data.csv` | the cytokine sheet, transcribed (with `sheet_row`) |
| `s1_dataset/` | the other spreadsheets of the S1 Dataset, transcribed (lipid, weight, IHC; mechanistic and RT-qPCR Ct made wide) |
| `s1_dataset_extract.py` | writes `s1_dataset/` from the unzipped S1 Dataset |
| `replay.py` | regenerates the 250 cells examined in NumPy and compares them; writes `compare.csv` |
| `replay.R` | the same in base R |
| `compare.csv` | file, sheet row, Sample-ID, column, stream position, published, generated and diff for every cell examined |
| `checks.py` | summaries, tests, the figure comparison and the scan results, no generator |
| `other_files_scan.R` | fits every 10-value group block of the six sheets to every window of R `rnorm()` for 14 seeds; writes `screen/other_files_scan.csv` |
| `make_overlays.py` | reads Figs 1 and 4 from the article PDF; writes `figure_comparison.csv` and `overlays/` |
| `figure_comparison.csv` | bar tops and error-bar ends read off Figs 1 and 4, against the sheets |
| `overlays/figure_1_overlay.png`, `overlays/figure_4_overlay.png` | each figure as published, and with the sheet's values drawn on top |
| `screen/` | `rngdetect` screen output for 23 single columns (`screen_summary.csv`, one folder per column) and the window scan |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
Rscript other_files_scan.R
python make_overlays.py   # needs the article PDF in sources/
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This work was supported by the 2025 Hebei Province Medical Science Research Project Plan (Grant No. 20250296)."
