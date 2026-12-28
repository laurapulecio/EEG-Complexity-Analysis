"""Deterministic extraction from archived Excel workbooks (not a raw EEG rerun)."""
import csv
import math
from pathlib import Path
from itertools import product
from openpyxl import load_workbook
from .config import SUBJECTS, CHANNELS, CONDITIONS, BANDS

LABELS = {"sedado": "SED", "ojos_abiertos": "EO", "ojos_cerrados": "EC"}
TABLES = (
    ("entropy_table.xlsx", "amplitude_entropy.csv", "historical_amplitude_entropy_bits", False),
    ("hurst_table.xlsx", "global_hurst.csv", "historical_global_hurst_unverified", False),
    ("hurst_results1.xlsx", "band_hurst.csv", "historical_band_rs_one_scale", True),
)

def extract_table(path, metric, banded):
    wb = load_workbook(path, read_only=True, data_only=True)
    rows = []
    try:
        for subject in SUBJECTS:
            for number, row in enumerate(wb[subject].iter_rows(min_row=2, max_col=4 if banded else 3, values_only=True), 2):
                if all(v is None for v in row):
                    continue
                condition, channel = LABELS[row[0]], row[1]
                band = row[2].lower() if banded else "broadband"
                value = float(row[3] if banded else row[2])
                if not math.isfinite(value):
                    raise ValueError("Nonfinite historical result")
                rows.append(dict(subject=subject, condition=condition, channel=channel,
                                 band=band, metric=metric, value=value,
                                 source=path.name, source_sheet=subject, source_row=number))
    finally:
        wb.close()
    keys = [(r["subject"], r["condition"], r["channel"], r["band"]) for r in rows]
    expected = set(product(SUBJECTS, CONDITIONS, CHANNELS, BANDS if banded else ["broadband"]))
    if len(keys) != len(set(keys)) or set(keys) != expected:
        raise ValueError(f"Missing or duplicated historical records in {path.name}")
    return sorted(rows, key=lambda r: (r["subject"], r["condition"], r["channel"], r["band"]))

def export_historical(archive, out):
    archive, out = Path(archive), Path(out)
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError("Historical output must be a fresh or empty directory")
    # Validate every source workbook before creating any new output files.
    extracted = [(filename, extract_table(archive/workbook, metric, banded))
                 for workbook, filename, metric, banded in TABLES]
    out.mkdir(parents=True, exist_ok=True)
    for filename, rows in extracted:
        with (out/filename).open("x", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"{filename}: {len(rows)} rows")
