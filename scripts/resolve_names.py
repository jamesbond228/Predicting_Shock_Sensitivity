"""Resolve SMILES for ``not_found`` entries from chemical names.

Sources, in order:
    1. OPSIN (name -> structure, via ``py2opsin``; needs Java) on several
       cleaned variants of the material name.
    2. ``tests/data/manual_smiles.csv`` (hand-written or user-supplied SMILES
       for abbreviations OPSIN cannot parse, and corrections of wrong hits).
       Optional columns: ``unit_divisor`` (the workbook formula is per 1/n of
       the SMILES, e.g. 2 for a salt with two anions), ``formula_override``
       (corrected formula where the workbook formula has a typo). Rows with
       either of these, or whose current status is ``review_*``, skip OPSIN.
       Rows with an empty ``smiles`` only record a note (structure unknown).

A candidate is accepted only if its element composition (including H) equals
the formula in the Excel ``Data`` sheet. This gate rules out wrong names but
cannot distinguish isomers, so every accepted row keeps its ``smiles_source``
and should be cross-checked (e.g. InChIKey in PubChem) before publication.

Anonymized entries (``Compound N``, ``AZ N``, intermediates) are skipped.

Before resolving, ``tests/data/formula_corrections.csv`` replaces workbook
formulas/MW that are wrong (typos, notation). An existing SMILES that passes
the gate with the corrected formula becomes ``verified`` (source unchanged).

For ``opsin``/``manual`` rows the InChIKey is computed with RDKit (to allow
cross-checking in PubChem); ``pubchem_cid`` is only filled from the manual file
and is user-supplied, not verified here.

Usage:
    python scripts/resolve_names.py tests/data/smiles.csv tests/data/dataset.csv \
        tests/data/manual_smiles.csv tests/data/formula_corrections.csv
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import warnings
from collections import Counter
from pathlib import Path

from py2opsin import py2opsin
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

warnings.filterwarnings("ignore", category=RuntimeWarning)  # OPSIN parse noise

ANON = re.compile(r"compound\s*\d+|AZ[\s-]?\d+|intermed|\bAPI\b", re.I)
TOKEN = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)")


def parse_formula(text: str) -> Counter[str] | None:
    """Element counts of a simple formula; ``None`` if it cannot be parsed."""
    total: Counter[str] = Counter()
    for part in re.split(r"\s*[·]\s*|\s*\.(?=[A-Z])", text.strip()):
        part = re.sub(r"\(([^()]*)\)(?!\d)", r"\1", part)  # "(C8H5O5)Mg0.5"
        if not part or "(" in part or ")" in part:
            return None
        if "".join(a + b for a, b in TOKEN.findall(part)) != part.replace(" ", ""):
            return None
        for elem, num in TOKEN.findall(part):
            total[elem] += float(num) if num else 1.0
    return total


def mol_composition(mol: Chem.Mol) -> Counter[str]:
    """Element counts including implicit hydrogens."""
    mol_h = Chem.AddHs(mol)
    return Counter(a.GetSymbol() for a in mol_h.GetAtoms())


def formula_ok(smiles: str, expected: str, divisor: int = 1) -> bool:
    """Return True if ``smiles`` / ``divisor`` has the composition ``expected``."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    want = parse_formula(expected)
    if mol is None or want is None:
        return False
    got = mol_composition(mol)
    if set(got) != set(want):
        return False
    return all(math.isclose(got[k] / divisor, want[k], abs_tol=1e-9) for k in want)


def _strip_stereo(smiles: str | None) -> str | None:
    """Canonical SMILES without stereo (names rarely define it reliably)."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return Chem.MolToSmiles(mol, isomericSmiles=False) if mol else None


def name_variants(name: str) -> list[str]:
    """Cleaned variants of a material name for OPSIN."""
    base = re.sub(r"\s+", " ", name).strip()
    variants = [base]
    no_paren = re.sub(r"\s*\([^)]*\)\s*$", "", base).strip()
    variants.append(no_paren)
    for v in list(variants):
        v2 = re.sub(r"\.\s*HCl$", " hydrochloride", v)
        v2 = re.sub(r"^(Methyl|Ethyl)-", lambda m: m.group(1).lower() + " ", v2)
        v2 = re.sub(r",-", "-", v2)
        v2 = re.sub(r"(\d)-(\w+) (benzo\w+)", r"\1-\2\3", v2)
        v2 = re.sub(r"(?<=\w) (benzene|picoline|azetidine)", r"\1", v2)
        variants.extend([v2, v2.lower()])
    seen: list[str] = []
    for v in variants:
        if v and v not in seen:
            seen.append(v)
    return seen


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("smiles_csv", type=Path)
    ap.add_argument("dataset_csv", type=Path)
    ap.add_argument("manual_csv", type=Path)
    ap.add_argument("corrections_csv", type=Path)
    args = ap.parse_args()

    with args.smiles_csv.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    with args.manual_csv.open(encoding="utf-8", newline="") as fh:
        manual = {r["entry"]: r for r in csv.DictReader(fh)}

    with args.corrections_csv.open(encoding="utf-8", newline="") as fh:
        corrections = {r["entry"]: r for r in csv.DictReader(fh)}

    # Step 1: corrected workbook formula/MW; re-gate the existing SMILES.
    for row in rows:
        corr = corrections.get(row["entry"])
        if corr is None:
            continue
        row["note"] = (
            f"{corr['note']} (workbook: {row['expected_formula']}, "
            f"MW {row['expected_mw']})"
        )
        row["expected_formula"] = corr["expected_formula"]
        row["expected_mw"] = corr["expected_mw"]
        if row["smiles"] and formula_ok(row["smiles"], row["expected_formula"]):
            mol = Chem.MolFromSmiles(row["smiles"])
            row["review_status"] = "verified"
            row["formula_match"] = "True"
            row["rdkit_formula"] = rdMolDescriptors.CalcMolFormula(mol)
            row["mw_diff"] = round(
                Descriptors.MolWt(mol) - float(row["expected_mw"]), 3
            )

    # Step 2: name resolution and manual SMILES.
    resolved = {"opsin": 0, "manual": 0}
    failed: list[str] = []
    for row in rows:
        entry = row["entry"]
        man = manual.get(entry)
        status = row["review_status"]
        anonymized = bool(ANON.search(row["material_name"]))
        if man is not None and not man["smiles"]:
            row["note"] = man["note"]  # structure unknown
            continue
        curated = man is not None and (
            man["unit_divisor"] or man["formula_override"] or status != "not_found"
        )
        if not (status == "not_found" and not anonymized) and not curated:
            continue
        expected = (man or {}).get("formula_override") or row["expected_formula"]
        divisor = int((man or {}).get("unit_divisor") or 1)
        found: tuple[str, str] | None = None
        if not curated:
            for variant in name_variants(row["material_name"]):
                smi = _strip_stereo(py2opsin(variant))
                if smi and formula_ok(smi, expected):
                    found = (smi, "opsin")
                    break
        if found is None and man is not None:
            if formula_ok(man["smiles"], expected, divisor):
                found = (man["smiles"], "manual")
        if found is None:
            failed.append(f"{entry}: {row['material_name']}")
            continue
        mol = Chem.MolFromSmiles(found[0])
        row["smiles"], row["smiles_source"] = found
        row["review_status"] = "verified"
        row["rdkit_formula"] = rdMolDescriptors.CalcMolFormula(mol)
        row["formula_match"] = "True"
        row["mw_diff"] = round(
            Descriptors.MolWt(mol) / divisor - float(row["expected_mw"]), 3
        )
        row["unit_divisor"] = str(divisor) if divisor != 1 else ""
        if man is not None and found[1] == "manual":
            row["note"] = "; ".join(x for x in (row["note"], man["note"]) if x)
            row["pubchem_cid"] = man.get("pubchem_cid", "")
        else:
            row["pubchem_cid"] = ""
        row["inchikey"] = Chem.MolToInchiKey(mol)
        resolved[found[1]] += 1

    with args.smiles_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print("resolved:", resolved)
    print("unresolved (non-anonymized):")
    print("\n".join(failed))


if __name__ == "__main__":
    main()
