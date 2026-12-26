"""Export the ``Data`` sheet of op4c00439_si_001.xlsx to CSV (cached values).

Usage:
    python scripts/export_excel_data.py op4c00439_si_001.xlsx tests/data/dataset.csv
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import openpyxl

FIRST_ROW = 7
# Excel column letter -> CSV column name (Data sheet, header row 5).
COLUMNS: dict[str, str] = {
    "A": "entry",
    "B": "material_name",
    "C": "data_source",
    "D": "molecular_formula",
    "E": "mw",
    "F": "n_c",
    "G": "n_h",
    "H": "n_n",
    "I": "n_o",
    "J": "n_metal",
    "K": "ob",
    "L": "ob100",
    "M": "n_coo",
    "N": "n_nitro",
    "O": "n_eng",
    "P": "n_azide",
    "Q": "n_n_o",
    "R": "n_n_n_not_aryl",
    "S": "n_other_explosophore",
    "T": "n_n_s",
    "U": "n_o2",
    "V": "n_c_triple_c",
    "W": "n_explosophores",
    "X": "explosophores_per_mw",
    "Y": "delta_h_cal_g",
    "Z": "delta_h_j_g",
    "AA": "t_init_c",
    "AB": "t_init_basis",
    "AE": "empirical_ss",
    "AF": "score_yoshida",
    "AG": "score_pfizer",
    "AH": "score_merck",
    "AI": "prob_excel",
}


def export(src: Path, dst: Path) -> int:
    """Write the dataset CSV and return the number of rows written."""
    ws = openpyxl.load_workbook(src, data_only=True)["Data"]
    rows = 0
    with dst.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(COLUMNS.values())
        for r in range(FIRST_ROW, ws.max_row + 1):
            if ws[f"B{r}"].value is None:
                continue
            record = []
            for col in COLUMNS:
                v = ws[f"{col}{r}"].value
                if col == "AE":
                    v = {"+": 1, "-": 0}.get(v)
                record.append("" if v is None else v)
            writer.writerow(record)
            rows += 1
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xlsx", type=Path)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    n = export(args.xlsx, args.csv)
    print(f"wrote {n} rows to {args.csv}")


if __name__ == "__main__":
    main()
