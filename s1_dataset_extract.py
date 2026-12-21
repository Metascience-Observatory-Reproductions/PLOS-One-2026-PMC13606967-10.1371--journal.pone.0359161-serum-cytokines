"""Transcribe the six spreadsheets of the S1 Dataset (pone.0359161.s007.zip, folder raw_data/)
into s1_dataset/*.csv.

Reads sources/s007/raw_data/*.xlsx (the unzipped S1 Dataset; not part of this repository).
Wide sheets keep their columns, with `sheet_row` (Excel row) added.  Long sheets are also
written wide for other_files_scan.R: mechanistic_data by metric (40 mice each), qpcr_data
'Raw Ct' by gene (the 'Unknown' wells, 120 per gene, in sheet order).
Run:  python s1_dataset_extract.py   (needs pandas and openpyxl)
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources" / "s007" / "raw_data"
OUT = HERE / "s1_dataset"
OUT.mkdir(exist_ok=True)


def wide(name):
    d = pd.read_excel(SRC / f"{name}.xlsx")
    d.insert(0, "sheet_row", range(2, len(d) + 2))
    d.to_csv(OUT / f"{name}.csv", index=False, float_format=None)


for name in ["lipid_data", "weight_data", "ihc_data"]:
    wide(name)
m = pd.read_excel(SRC / "mechanistic_data.xlsx")
pd.DataFrame({k: g["value"].values for k, g in m.groupby("metric", sort=False)}).to_csv(
    OUT / "mechanistic_data_by_metric.csv", index=False)
r = pd.read_excel(SRC / "qpcr_data.xlsx", sheet_name="Raw Ct")
r = r[r.Run_Type == "Unknown"]
pd.DataFrame({k: g["Ct"].values for k, g in r.groupby("Gene", sort=False)}).to_csv(
    OUT / "qpcr_data_raw_ct_by_gene.csv", index=False)
print("wrote", sorted(p.name for p in OUT.glob("*.csv")))
