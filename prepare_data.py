"""Convert the original Tracker spreadsheets into tidy CSV files.

The spreadsheets are the raw export of the video analysis (Tracker) done in
2022. They hold one block of columns (t, x, v_x) per video. This script only
reshapes them: no smoothing, no averaging, no points removed.

    python prepare_data.py /path/to/folder/with/xlsx

Outputs (already committed in data/):
    data/velocity_runs.csv   series, cone, angle_deg, video, t_s, x_cm, v_cm_s
    data/com_tracks.csv      video, x_cm, h_cm
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

OUT = Path(__file__).parent / "data"

# sheet name -> (cone, full opening angle of the rails in degrees)
VELOCITY_SHEETS = {
    "34 cgm": ("large_wood", 34),
    "44 cgm": ("large_wood", 44),
    "54 cgm": ("large_wood", 54),
    "64 cgm": ("large_wood", 64),
    "c pasta 44": ("plastic", 44),
    "c pequeño madera 44": ("small_wood", 44),
}


def velocity_runs(xlsx: Path) -> pd.DataFrame:
    rows = []
    for sheet, (cone, angle) in VELOCITY_SHEETS.items():
        raw = pd.read_excel(xlsx, sheet_name=sheet, header=None)
        # the header row is the one that holds the "t" labels
        hdr = next(i for i in range(10) if (raw.iloc[i] == "t").any())
        t_cols = [c for c in raw.columns if raw.iat[hdr, c] == "t"]
        for video, c in enumerate(t_cols, start=1):
            block = raw.iloc[hdr + 1:, [c, c + 1, c + 2]].apply(pd.to_numeric, errors="coerce")
            block.columns = ["t_s", "x_cm", "v_cm_s"]
            block = block.dropna(subset=["t_s", "x_cm"])
            block.insert(0, "video", video)
            block.insert(0, "angle_deg", angle)
            block.insert(0, "cone", cone)
            rows.append(block)
    return pd.concat(rows, ignore_index=True)


def com_tracks(xlsx: Path) -> pd.DataFrame:
    raw = pd.read_excel(xlsx, sheet_name="Hoja3", header=None)
    # (height, horizontal) column pairs; the sheet repeats one video, kept once
    pairs = [(1, 2), (5, 6), (8, 9), (11, 12)]
    rows = []
    for video, (ch, cx) in enumerate(pairs, start=1):
        block = raw.iloc[3:, [cx, ch]].apply(pd.to_numeric, errors="coerce").dropna()
        block.columns = ["x_cm", "h_cm"]
        block.insert(0, "video", video)
        rows.append(block)
    return pd.concat(rows, ignore_index=True)


if __name__ == "__main__":
    src = Path(sys.argv[1])
    OUT.mkdir(exist_ok=True)
    v = velocity_runs(src / "Todas las mediciones.xlsx")
    v.to_csv(OUT / "velocity_runs.csv", index=False)
    c = com_tracks(src / "CentroDeMasa (1).xlsx")
    c.to_csv(OUT / "com_tracks.csv", index=False)
    print(v.groupby(["cone", "angle_deg"]).video.agg(["nunique", "size"]))
    print(c.groupby("video").size())
