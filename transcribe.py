"""Transcribe the supplementary workbooks into CSV files, keeping the paper's own column names.

    python transcribe.py        (needs openpyxl; reads sources/*.xlsx, writes the two CSVs next to it)

sources/peerj-14-20915-s001.xlsx  = Supplemental Information 1 ("Raw clinical data comparing single-hole and
                                    multi-hole groups"), sheet "Sheet1": 260 rows x 21 columns
sources/peerj-14-20915-s002.xlsx  = Supplemental Information 2 ("Raw data on postoperative complications"),
                                    sheet "Sheet1": 260 rows x 6 columns
Both come from the PMC Open Access bucket (PMC13007633.1). Numbers are written exactly as stored in the
workbook (an integer stays an integer, 26.8 stays 26.8). The only change to a header is that the line break
inside the satisfaction column's name is replaced by a space.
"""
import csv
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
JOBS = [("sources/peerj-14-20915-s001.xlsx", "PeerJ-2026-PMC13007633-10.7717--peerj.20915-single-port-laparoscopy-ovarian-cysts.csv"),
        ("sources/peerj-14-20915-s002.xlsx", "supplement-2-complications.csv")]

for src, dst in JOBS:
    ws = openpyxl.load_workbook(HERE / src, data_only=True).worksheets[0]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [str(h).replace("\n", " ") for h in rows[0]]
    with open(HERE / dst, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["sheet_row"] + hdr)
        for i, r in enumerate(rows[1:], start=2):
            w.writerow([i] + [repr(v) if isinstance(v, float) else v for v in r])
    print(f"{dst}: {len(rows) - 1} rows, {len(hdr)} columns")
