"""Feature extraction from SMILES (requires RDKit).

Derives the structure-based model inputs ``mw, n_o, n_h, n_c, n_coo, n_eng``
from a SMILES string. Install with ``pip install "shock-sensitivity[rdkit]"``.

Conventions (calibrated against the ``Data`` sheet of ``op4c00439_si_001.xlsx``,
see ``tests/test_features.py``):

* Counts and molecular weight refer to the whole SMILES, including counter-ions
  and additional fragments, because the workbook formulas include them (e.g.
  the PF6 anion of HATU). Hydrate water is counted only if it is in the SMILES.
* ``n_coo``: number of carbonyl carbons single-bonded to an oxygen (carboxylic
  acids and carboxylates, esters, carbonates, peroxy acids/esters, acyloxy
  iodanes). Amides and ureas are not counted.
* ``n_eng``: number of energetic nitrogen groups. The workbook defines them as
  diazo, diazonium, azide, triazole (3 adjacent N) and tetrazole; nitro and
  nitrate groups are not counted. Acyclic azo compounds (N=N: azodicarboxylates,
  AIBN, azodicarbonamide) are also counted, because all 9 such compounds in the
  workbook have ENG = 1. Heteroaromatics with only two adjacent N (pyrazole,
  1,2,4-triazole, 1,2,3-thiadiazole) are not counted. Overlapping matches are
  merged into one group.

Limitations:
    * Only the first ``n_eng`` group types above are recognized; hypervalent
      or otherwise unusual azide/diazo notations may be missed.
    * Compounds with more than one energetic group (``n_eng`` > 1) could not be
      validated, because every verified compound in the workbook has at most 1.
    * The model was fitted on organic compounds; results for inorganic salts
      and metal complexes are not validated.
"""

from __future__ import annotations

from dataclasses import dataclass

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
except ImportError as exc:  # pragma: no cover
    raise ImportError(
        "shock_sensitivity.features requires RDKit: "
        'pip install "shock-sensitivity[rdkit]"'
    ) from exc

from .constants import DEFAULT_THRESHOLD
from .model import (
    EnergyUnit,
    ShockSensitivityInput,
    ShockSensitivityResult,
    predict,
)

__all__ = ["MolecularFeatures", "compute_features", "predict_from_smiles"]

# Carbonyl carbon bonded to a single-bonded O (acid, ester, carbonate, ...).
_COO_SMARTS = "[CX3](=O)[OX2,OX1-]"

# Energetic nitrogen groups; the matched N atoms of overlapping hits are merged.
_ENG_SMARTS: tuple[str, ...] = (
    "[#6,#7]=[N+]=[N-]",  # azide (N-form) and diazo (C-form)
    "[#6,#7][N+]#N",  # diazonium and alternative azide notation
    "[N;!R]=[N;!R]",  # acyclic azo (N=N)
    "[#7;R]~[#7;R]~[#7;R]",  # three contiguous ring N (triazole, tetrazole)
)

_COO_PATTERN = Chem.MolFromSmarts(_COO_SMARTS)
_ENG_PATTERNS = tuple(Chem.MolFromSmarts(s) for s in _ENG_SMARTS)


@dataclass(frozen=True)
class MolecularFeatures:
    """Structure-derived model inputs.

    Attributes:
        smiles: The (stripped) input SMILES.
        formula: Hill formula of the whole SMILES.
        mw: Average molecular weight of the whole SMILES [g/mol].
        n_c: Number of carbon atoms.
        n_h: Number of hydrogen atoms (implicit hydrogens included).
        n_o: Number of oxygen atoms.
        n_coo: Number of carboxyl-type carbonyl carbons (see module docstring).
        n_eng: Number of energetic nitrogen groups (see module docstring).
    """

    smiles: str
    formula: str
    mw: float
    n_c: int
    n_h: int
    n_o: int
    n_coo: int
    n_eng: int

    def to_input(
        self,
        delta_h: float,
        delta_h_unit: EnergyUnit | str,
        t_init_c: float,
    ) -> ShockSensitivityInput:
        """Combine the features with DSC data into a model input.

        Args:
            delta_h: DSC exotherm magnitude (positive).
            delta_h_unit: ``"J/g"`` or ``"cal/g"``.
            t_init_c: DSC initiation temperature [deg C].

        Returns:
            The validated model input.

        Raises:
            ValueError: If any DSC value is invalid (see
                :class:`~shock_sensitivity.model.ShockSensitivityInput`).
        """
        return ShockSensitivityInput(
            mw=self.mw,
            n_o=self.n_o,
            n_h=self.n_h,
            n_c=self.n_c,
            n_coo=self.n_coo,
            n_eng=self.n_eng,
            delta_h=delta_h,
            delta_h_unit=delta_h_unit,
            t_init_c=t_init_c,
        )


def _count_eng(mol: Chem.Mol) -> int:
    """Count energetic nitrogen groups, merging overlapping matches."""
    atom_sets: list[set[int]] = []
    for pattern in _ENG_PATTERNS:
        atom_sets.extend(set(match) for match in mol.GetSubstructMatches(pattern))

    groups: list[set[int]] = []
    for atoms in atom_sets:
        merged = set(atoms)
        rest: list[set[int]] = []
        for group in groups:
            if group & merged:
                merged |= group
            else:
                rest.append(group)
        groups = [*rest, merged]
    return len(groups)


def compute_features(smiles: str) -> MolecularFeatures:
    """Compute model inputs from a SMILES string.

    Args:
        smiles: SMILES of the compound (salts and mixtures are counted as a
            whole, see the module docstring).

    Returns:
        The structure-derived features.

    Raises:
        ValueError: If ``smiles`` is empty or cannot be parsed by RDKit.

    Examples:
        >>> f = compute_features("CC(C)(C#N)N=NC(C)(C)C#N")  # AIBN
        >>> f.formula, f.n_eng
        ('C8H12N4', 1)
        >>> f = compute_features("Cc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]")
        >>> f.formula, f.n_eng  # TNT: nitro groups are not energetic N groups
        ('C7H5N3O6', 0)
    """
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("smiles must be a non-empty string")
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles!r}")

    mol_h = Chem.AddHs(mol)
    counts = {1: 0, 6: 0, 8: 0}
    for atom in mol_h.GetAtoms():
        z = atom.GetAtomicNum()
        if z in counts:
            counts[z] += 1

    n_coo = len({match[0] for match in mol.GetSubstructMatches(_COO_PATTERN)})
    return MolecularFeatures(
        smiles=smiles.strip(),
        formula=rdMolDescriptors.CalcMolFormula(mol),
        mw=Descriptors.MolWt(mol),  # type: ignore[attr-defined]
        n_c=counts[6],
        n_h=counts[1],
        n_o=counts[8],
        n_coo=n_coo,
        n_eng=_count_eng(mol),
    )


def predict_from_smiles(
    smiles: str,
    delta_h: float,
    delta_h_unit: EnergyUnit | str,
    t_init_c: float,
    threshold: float = DEFAULT_THRESHOLD,
) -> tuple[MolecularFeatures, ShockSensitivityResult]:
    """Predict shock sensitivity from a SMILES string and DSC data.

    Args:
        smiles: SMILES of the compound.
        delta_h: DSC exotherm magnitude (positive).
        delta_h_unit: ``"J/g"`` or ``"cal/g"``.
        t_init_c: DSC initiation temperature [deg C].
        threshold: Probability threshold in [0, 1]; a compound is classified
            as shock-sensitive if ``probability >= threshold``.

    Returns:
        The extracted features and the model result. Check
        ``result.out_of_range`` for inputs outside the training-data range.

    Raises:
        ValueError: If the SMILES, DSC values or threshold are invalid.

    Examples:
        >>> feats, res = predict_from_smiles(
        ...     "N#[N+]c1cc([N+](=O)[O-])cc([N+](=O)[O-])c1[O-]",  # DDNP
        ...     delta_h=496,
        ...     delta_h_unit="cal/g",
        ...     t_init_c=126.0163,
        ... )
        >>> feats.n_eng, f"{res.probability:.3f}", res.is_shock_sensitive
        (1, '0.791', True)
        >>> res.out_of_range
        ()
    """
    feats = compute_features(smiles)
    result = predict(feats.to_input(delta_h, delta_h_unit, t_init_c), threshold)
    return feats, result
