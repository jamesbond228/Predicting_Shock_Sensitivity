"""Tests for SMILES-based feature extraction (requires RDKit).

Reference: ``tests/data/dataset.csv`` (Data sheet of op4c00439_si_001.xlsx)
and ``tests/data/smiles.csv`` (SMILES for Entry 1-292). Only rows whose
SMILES formula matches the Excel formula (``review_status == verified``,
91 compounds) are used as ground truth.
"""

from __future__ import annotations

import csv
from dataclasses import replace
from pathlib import Path

import pytest

pytest.importorskip("rdkit")

from shock_sensitivity import ShockSensitivityInput, predict  # noqa: E402
from shock_sensitivity.features import (  # noqa: E402
    compute_features,
    predict_from_smiles,
)

DATA = Path(__file__).parent / "data"

# Known errors in the workbook inputs (field -> reason), by Data-sheet entry.
# The Excel probability of these entries is based on the wrong value, so they
# are excluded from probability comparisons.
KNOWN_DATASET_ERRORS: dict[str, dict[str, str]] = {
    "13": {
        "mw": "workbook MW 247.3 is the hexahydrate per anion; counts exclude water"
    },
    "22": {
        "mw": "workbook formula C8H14NO4 / MW 188 lack one N (true C8H14N2O4, 202.2)"
    },
    "26": {
        "mw": "workbook MW 358.9 disagrees with its own formula C16H12Cl2N2O4 (367.2)"
    },
    "282": {
        "n_eng": "1,2,3-thiadiazole is not an ENG group (entry 18, same ring, has 0)"
    },
    "46": {
        "n_coo": (
            "p-ABSA acetamide counted as 1, but 0 for the same compound in entry 150"
        )
    },
    "152": {"mw": "workbook MW 423 disagrees with C14H14BF4IO2 (428.0)"},
    "264": {"mw": "workbook MW 136 disagrees with C4H10ClNO2 (139.6)"},
    "142": {
        "n_h": "workbook formula/n_H=33 impossible for this structure; true H is 31"
    },
    "196": {"n_coo": "C(=O)O-I counted 0 here but 1 for IBX (entry 61)"},
}


def _bad(entry: str, field: str) -> bool:
    return field in KNOWN_DATASET_ERRORS.get(entry, {})


def _divisor(row: dict[str, str]) -> int:
    """Workbook formulas are per 1/divisor of the SMILES (entry 13: 2)."""
    return int(float(row["unit_divisor"] or 1))


def _read(name: str) -> list[dict[str, str]]:
    with (DATA / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _verified() -> list[tuple[dict[str, str], dict[str, str]]]:
    dataset = {r["entry"]: r for r in _read("dataset.csv")}
    return [
        (row, dataset[row["entry"]])
        for row in _read("smiles.csv")
        if row["review_status"] == "verified"
    ]


def test_smiles_table_summary() -> None:
    rows = _read("smiles.csv")
    counts: dict[str, int] = {}
    for r in rows:
        counts[r["review_status"]] = counts.get(r["review_status"], 0) + 1
    assert len(rows) == 292
    assert counts == {
        "verified": 165,
        "not_found": 127,
    }
    sources = {r["smiles_source"] for r in rows if r["review_status"] == "verified"}
    assert sources == {"pubchem", "opsin", "manual"}


@pytest.mark.parametrize("field", ["n_c", "n_h", "n_o", "n_eng"])
def test_counts_match_dataset(field: str) -> None:
    pairs = _verified()
    assert len(pairs) == 165
    for smi_row, data_row in pairs:
        if _bad(smi_row["entry"], field):
            continue
        feats = compute_features(smi_row["smiles"])
        per_unit = getattr(feats, field) / _divisor(smi_row)
        assert per_unit == int(float(data_row[field])), smi_row["entry"]


def test_n_coo_matches_dataset_except_known_inconsistencies() -> None:
    mismatched = {
        smi_row["entry"]
        for smi_row, data_row in _verified()
        if compute_features(smi_row["smiles"]).n_coo / _divisor(smi_row)
        != int(float(data_row["n_coo"]))
    }
    assert mismatched == {e for e in KNOWN_DATASET_ERRORS if _bad(e, "n_coo")}


def test_mw_close_to_dataset() -> None:
    # The workbook MW is often rounded to an integer.
    for smi_row, data_row in _verified():
        if _bad(smi_row["entry"], "mw"):
            continue
        mw = compute_features(smi_row["smiles"]).mw / _divisor(smi_row)
        assert mw == pytest.approx(float(data_row["mw"]), abs=1.0), smi_row["entry"]


def test_known_mw_errors_are_real() -> None:
    """The exempted MW values really differ from the structure's MW."""
    pairs = {s["entry"]: (s, d) for s, d in _verified()}
    for entry in (e for e in KNOWN_DATASET_ERRORS if _bad(e, "mw")):
        smi_row, data_row = pairs[entry]
        mw = compute_features(smi_row["smiles"]).mw / _divisor(smi_row)
        assert abs(mw - float(data_row["mw"])) > 1.0, entry


def test_probability_from_smiles_matches_data_sheet() -> None:
    """Tolerance 2e-3: Data-sheet coefficients are rounded (5.3e-4) and its MW
    is rounded; the observed maximum is 1.5e-3 (entry 69)."""
    checked = 0
    for smi_row, data_row in _verified():
        if smi_row["entry"] in KNOWN_DATASET_ERRORS:
            continue
        _, res = predict_from_smiles(
            smi_row["smiles"],
            float(data_row["delta_h_cal_g"]),
            "cal/g",
            float(data_row["t_init_c"]),
        )
        assert res.probability == pytest.approx(
            float(data_row["prob_excel"]), abs=2e-3
        ), smi_row["entry"]
        # Classification at the default threshold must agree with Excel.
        assert res.is_shock_sensitive == (float(data_row["prob_excel"]) >= 0.1)
        checked += 1
    assert checked == 156


def test_pipeline_is_exact_when_mw_taken_from_dataset() -> None:
    """With the dataset MW, SMILES-derived inputs reproduce the Phase 1-2
    probability computed from the dataset's own structure columns."""
    for smi_row, data_row in _verified():
        if any(f != "mw" for f in KNOWN_DATASET_ERRORS.get(smi_row["entry"], {})):
            continue
        feats = compute_features(smi_row["smiles"])
        div = _divisor(smi_row)
        dh, t = float(data_row["delta_h_cal_g"]), float(data_row["t_init_c"])
        from_smiles = replace(
            feats.to_input(dh, "cal/g", t),
            mw=float(data_row["mw"]),
            n_o=feats.n_o // div,
            n_h=feats.n_h // div,
            n_c=feats.n_c // div,
            n_coo=feats.n_coo // div,
            n_eng=feats.n_eng // div,
        )
        from_dataset = ShockSensitivityInput(
            mw=float(data_row["mw"]),
            n_o=int(float(data_row["n_o"])),
            n_h=int(float(data_row["n_h"])),
            n_c=int(float(data_row["n_c"])),
            n_coo=int(float(data_row["n_coo"])),
            n_eng=int(float(data_row["n_eng"])),
            delta_h=dh,
            delta_h_unit="cal/g",
            t_init_c=t,
        )
        assert predict(from_smiles).probability == pytest.approx(
            predict(from_dataset).probability, rel=1e-12
        )


@pytest.mark.parametrize(
    "smiles,formula,n_coo,n_eng",
    [
        ("Cc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]", "C7H5N3O6", 0, 0),
        ("N#[N+]c1cc([N+](=O)[O-])cc([N+](=O)[O-])c1[O-]", "C6H2N4O5", 0, 1),
        ("CC(=O)Nc1ccc(S(=O)(=O)N=[N+]=[N-])cc1", "C8H8N4O3S", 0, 1),
        ("[N-]=[N+]=NCCN=[N+]=[N-]", "C2H4N6", 0, 2),  # two separate azides
        ("c1nnn[nH]1", "CH2N4", 0, 1),  # tetrazole: overlapping hits merged
        ("O=C(O)c1ccccc1", "C7H6O2", 1, 0),
        ("O=[N+]([O-])c1ccccc1", "C6H5NO2", 0, 0),  # nitro is not ENG
        ("Clc1cnns1", "C2HClN2S", 0, 0),  # 1,2,3-thiadiazole is not ENG
        ("c1ccc2[nH]nnc2c1", "C6H5N3", 0, 1),  # benzotriazole (3 adjacent N)
        ("c1cn[nH]c1", "C3H4N2", 0, 0),  # pyrazole: only 2 adjacent N
        ("c1ncn[nH]1", "C2H3N3", 0, 0),  # 1,2,4-triazole: no 3 adjacent N
        ("CC(C)(C#N)N=NC(C)(C)C#N", "C8H12N4", 0, 1),  # azo counted as in workbook
    ],
)
def test_known_structures(smiles: str, formula: str, n_coo: int, n_eng: int) -> None:
    feats = compute_features(smiles)
    assert feats.formula == formula
    assert feats.n_coo == n_coo
    assert feats.n_eng == n_eng


def test_manual_smiles_are_parseable_and_used() -> None:
    manual = _read("manual_smiles.csv")
    table = {r["entry"]: r for r in _read("smiles.csv")}
    for row in manual:
        if not row["smiles"]:
            continue
        assert compute_features(row["smiles"]).n_c >= 0
        # Either used (source=manual) or superseded by an agreeing OPSIN result.
        assert table[row["entry"]]["smiles_source"] in {"manual", "opsin"}


def test_formula_corrections_applied() -> None:
    """Corrected workbook formula/MW agree with the structure's MW (+-0.05)."""
    table = {r["entry"]: r for r in _read("smiles.csv")}
    corrections = _read("formula_corrections.csv")
    assert len(corrections) == 17
    for corr in corrections:
        row = table[corr["entry"]]
        assert row["review_status"] == "verified"
        assert row["expected_formula"] == corr["expected_formula"]
        assert abs(float(row["mw_diff"])) <= 0.05, corr["entry"]
        assert "workbook:" in row["note"]


def test_cids_and_inchikeys() -> None:
    table = {r["entry"]: r for r in _read("smiles.csv")}
    # CIDs supplied by the user (not verified); wrong PubChem hits are cleared.
    for entry, cid in {
        "18": "3775898",
        "67": "180504",
        "152": "11144414",
        "264": "68959799",
        "277": "25289",
    }.items():
        assert table[entry]["pubchem_cid"].replace(".0", "") == cid
    for entry in ("33", "70", "175"):
        assert table[entry]["pubchem_cid"] == ""
    for row in table.values():
        if row["smiles_source"] in {"opsin", "manual"}:
            assert len(row["inchikey"]) == 27, row["entry"]


def test_unknown_structures_stay_not_found_with_note() -> None:
    table = {r["entry"]: r for r in _read("smiles.csv")}
    for entry in ("114", "174"):
        assert table[entry]["review_status"] == "not_found"
        assert table[entry]["smiles"] == ""
        assert "unknown" in table[entry]["note"]


def test_corrected_and_user_supplied_entries() -> None:
    table = {r["entry"]: r for r in _read("smiles.csv")}
    expect = {
        "13": ("C16H10MgO10", "2"),
        "20": ("C12H5N7O12", ""),
        "22": ("C8H14N2O4", ""),
        "39": ("C5H4N2O3", ""),
        "142": ("C30H31NO3SSi", ""),
        "155": ("C6H5N3", ""),
    }
    for entry, (formula, divisor) in expect.items():
        row = table[entry]
        assert row["review_status"] == "verified" and row["smiles_source"] == "manual"
        assert compute_features(row["smiles"]).formula == formula
        assert row["unit_divisor"].replace(".0", "") == divisor
    # Entry 13: per-anion counts (C8H5O5, 2 carboxyl-type carbons, no ENG).
    f13 = compute_features(table["13"]["smiles"])
    assert (f13.n_c // 2, f13.n_h // 2, f13.n_o // 2, f13.n_coo // 2) == (8, 5, 5, 2)
    assert f13.n_eng == 0


@pytest.mark.parametrize("bad", ["", "   ", "not_a_smiles", "C1CC"])
def test_invalid_smiles_raises(bad: str) -> None:
    with pytest.raises(ValueError):
        compute_features(bad)
