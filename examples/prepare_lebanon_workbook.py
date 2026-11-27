"""Update the archived Lebanon precipitation sheet on the dates supplied by the CDS extraction."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from openpyxl import load_workbook
import pandas as pd
import numpy as np


STATIONS = ("TRIPOLI", "RAFIC_HARIRI_INTL", "HOUCHE_AL_OUMARA")
START = "1997-01-01"
END = "2020-12-31"
WINDOW = "00:00–24:00 UTC (1997–2020)"
DESCRIPTION = (
    "ERA5-Land total precipitation at 00:00 UTC was assigned to the preceding date. "
    "The three archived grid cells and the 0.001 mm reporting precision were retained. "
    "Values before 1997 retain the legacy time convention."
)


def correction_payload(original, csv_file):
    dates = pd.date_range(START, END, name="Date")
    frame = pd.read_csv(csv_file, parse_dates=["Date"]).set_index("Date")
    if tuple(frame.columns) != STATIONS or not frame.index.equals(dates):
        raise ValueError("The correction must cover the three archived stations and every study date in order.")
    if not np.isfinite(frame.to_numpy()).all() or (frame < 0).any().any():
        raise ValueError("Each precipitation value must be finite and nonnegative.")
    book = load_workbook(original, read_only=True, data_only=True)
    try:
        tab = book["PCP_ERA5-Land"]
        rows = list(tab.values)
        if tuple(rows[0]) != ("Date", *STATIONS):
            raise ValueError("Unexpected precipitation sheet headings in the original workbook.")
        row_by_date = {pd.Timestamp(row[0]): i for i, row in enumerate(rows[1:], 2)}
        if len(row_by_date) != len(rows) - 1 or not all(date in row_by_date for date in dates):
            raise ValueError("The original workbook must contain each study date exactly once.")
        workbook_rows = [row_by_date[date] for date in dates]
        if workbook_rows != list(range(workbook_rows[0], workbook_rows[0] + len(dates))):
            raise ValueError("Expected consecutive workbook rows for the study period.")
        if book["README"]["A18"].value != "ERA5-Land (PCP)":
            raise ValueError("The workbook note on the ERA5-Land time convention is at an unexpected location.")
        return {
            "start_row": workbook_rows[0],
            "end_row": workbook_rows[-1],
            "rows": frame.to_numpy().tolist(),
            "window": WINDOW,
            "description": DESCRIPTION,
        }
    finally:
        book.close()


def save_workbook(original, output, payload):
    if original.resolve() == output.resolve():
        raise ValueError("Use a different path for the corrected workbook.")
    book = load_workbook(original)
    try:
        tab = book["PCP_ERA5-Land"]
        for row, values in enumerate(payload["rows"], payload["start_row"]):
            for col, value in enumerate(values, 2):
                tab.cell(row, col).value = value
        note = book["README"]
        note["D18"] = payload["window"]
        note["E18"] = payload["description"]
        output.parent.mkdir(parents=True, exist_ok=True)
        provisional = output.with_name(output.stem + ".pending" + output.suffix)
        book.save(provisional)
        provisional.replace(output)
    finally:
        book.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, help="Original validated Lebanon workbook")
    parser.add_argument("daily_csv", type=Path, help="Daily UTC precipitation produced by the extraction")
    parser.add_argument("output", type=Path)
    parser.add_argument("--patch-json", action="store_true",
                        help="Write the validated cell edits as JSON for an existing workbook editor")
    args = parser.parse_args()
    patch = correction_payload(args.workbook, args.daily_csv)
    if args.patch_json:
        args.output.write_text(json.dumps(patch, ensure_ascii=False) + "\n", encoding="utf-8")
    else:
        save_workbook(args.workbook, args.output, patch)
    print(f"Verified {len(patch['rows'])} dates in original workbook rows {patch['start_row']}–{patch['end_row']}.")


if __name__ == "__main__":
    main()

