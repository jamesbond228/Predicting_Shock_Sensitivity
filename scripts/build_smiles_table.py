"""Convert the SMILES workbook (Entry 1-292) to tests/data/smiles.csv.

Adds ``review_status``:
    verified      SMILES present and formula matches the Excel dataset
    review_minor  formula mismatch with |MW diff| <= 1.5 (notation differences
                  such as Hill order or typos in the Excel formula; manual check)
    review_major  formula mismatch with |MW diff| > 1.5 (likely a wrong structure)
    not_found     no SMILES available

``smiles_source`` is ``pubchem`` here; ``resolve_names.py`` later adds
``opsin`` / ``manual`` rows for not_found entries.

Usage:
    python scripts/build_smiles_table.py \
        op4c00439_smiles_entry1_292.xlsx tests/data/smiles.csv
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import openpyxl

MINOR_MW_DIFF = 1.5

HEADER = [
    "entry",
    "material_name",
    "expected_formula",
    "expected_mw",
    "matched_query",
    "pubchem_cid",
    "status",
    "formula_match",
    "rdkit_formula",
    "mw_diff",
    "smiles",
    "inchikey",
    "review_status",
    "smiles_source",
    "unit_divisor",
    "note",
]


def review_status(smiles: object, formula_match: object, mw_diff: object) -> str:
    """Classify the reliability of one SMILES entry."""
    if not smiles:
        return "not_found"
    if formula_match is True:
        return "verified"
    if isinstance(mw_diff, (int, float)) and abs(mw_diff) <= MINOR_MW_DIFF:
        return "review_minor"
    return "review_major"


def build(src: Path, dst: Path) -> dict[str, int]:
    """Write the CSV and return counts per review_status."""
    ws = openpyxl.load_workbook(src, data_only=True).worksheets[0]
    counts: dict[str, int] = {}
    with dst.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(HEADER)
        for row in ws.iter_rows(min_row=2, values_only=True):
            if row[0] is None:
                continue
            (
                entry,
                name,
                exp_formula,
                exp_mw,
                query,
                cid,
                status,
                fmatch,
                rd_formula,
                _pc_formula,
                mw_diff,
                smiles,
                inchikey,
            ) = row[:13]
            rs = review_status(smiles, fmatch, mw_diff)
            counts[rs] = counts.get(rs, 0) + 1
            source = "pubchem" if smiles else ""
            values = [
                entry,
                name,
                exp_formula,
                exp_mw,
                query,
                cid,
                status,
                fmatch,
                rd_formula,
                mw_diff,
                smiles,
                inchikey,
                rs,
                source,
                "",
                "",
            ]
            writer.writerow(["" if v is None else v for v in values])
    return counts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xlsx", type=Path)
    parser.add_argument("csv", type=Path)
    args = parser.parse_args()
    print(build(args.xlsx, args.csv))


if __name__ == "__main__":
    main()
