# Shock Sensitivity Prediction

A Python implementation of the shock-sensitivity prediction model proposed by Margelefsky et al. (2025).
("Shock-Sensitivity Prediction Model", Margelefsky et al., Org. Process Res. Dev. 2025, 29, 418-429; SI workbook `op4c00439_si_001.xlsx`)

This package predicts the probability of shock sensitivity of energetic compounds using two types of information:

1. **Molecular structure** — molecular weight, elemental composition, and energetic functional groups.
2. **DSC measurements** — exothermic enthalpy and decomposition initiation temperature.

Molecular structure information can be provided either as manually calculated molecular descriptors or as a SMILES string (using RDKit).

The model calculates an oxygen-balance-related descriptor (OB100), energetic nitrogen group count (ENG), and DSC-derived features, and applies a logistic regression model to estimate shock-sensitivity probability.

### What can be calculated?

- Shock-sensitivity prediction probability (0–1).
- Binary classification based on a user-defined probability threshold.
- Intermediate model parameters, including OB100 and log-transformed exothermic enthalpy.
- Applicability-domain warnings when input features fall outside the training-data ranges.

**Important:** DSC data are required for prediction. A molecular structure or SMILES string alone is insufficient.

This package reproduces the published model; it does not independently determine experimental shock-test outcomes or guarantee the safety of a compound.
## Installation

```bash
pip install "git+https://github.com/jamesbond228/Predicting_Shock_Sensitivity.git"  # from GitHub
pip install -e .            # from a local clone: core model, no dependencies
pip install -e ".[rdkit]"   # adds SMILES-based feature extraction
pip install -e ".[dev]"     # tests, ruff, mypy
```

## Usage

From structure counts and DSC data (no dependencies):

```python
from shock_sensitivity import ShockSensitivityInput, predict

inp = ShockSensitivityInput(
    mw=227.13,
    n_o=6,
    n_h=5,
    n_c=7,
    n_coo=0,
    n_eng=0,  # TNT
    delta_h=2510.4,
    delta_h_unit="J/g",
    t_init_c=251.2195,
)
res = predict(inp, threshold=0.1)
print(f"{res.probability:.3f}", res.is_shock_sensitive)  # 0.518 True
print(res.out_of_range)  # () -> all inputs inside the training-data range
```

From a SMILES string (requires RDKit):

```python
from shock_sensitivity import predict_from_smiles

feats, res = predict_from_smiles(
    "N#[N+]c1cc([N+](=O)[O-])cc([N+](=O)[O-])c1[O-]",  # DDNP
    delta_h=496,
    delta_h_unit="cal/g",
    t_init_c=126.0163,
)
print(feats.formula, feats.n_eng)  # C6H2N4O5 1
print(f"{res.probability:.3f}", res.is_shock_sensitive)  # 0.791 True
```

Several compounds, and features only (`compute_features`):

```python
from shock_sensitivity import compute_features, predict_from_smiles

print(compute_features("O=C(O)c1ccccc1").n_coo)  # 1
for smiles, dh, t in [
    ("CC(C)(C#N)N=NC(C)(C)C#N", 1000, 100.0),
    ("O=C(O)c1ccccc1", 150, 250.0),
]:
    feats, res = predict_from_smiles(smiles, dh, "J/g", t)
    print(feats.formula, f"{res.probability:.4f}", res.out_of_range)
```

Notes:

- `res.out_of_range` lists inputs (`"ENG"`, `"OB100"`, `"log_dH"`, `"Tinit"`) outside
  the training-data range; the prediction is then an extrapolation.
- Invalid input (unparsable SMILES, `delta_h <= 0`, unknown unit, threshold outside
  [0, 1]) raises `ValueError`.
- Counts and MW refer to the whole SMILES including counter-ions; give the
  anhydrous compound unless the workbook basis includes hydrate water.
- A probability equal to the threshold is classified as shock-sensitive (`>=`).
  The Excel sheet returns "N/A" in that case.
- Coefficients come from the `Calculator` sheet. The `Data` sheet uses rounded
  coefficients (max probability difference 5.3e-4).
- The model is fitted to the 292 compounds of the workbook. Do not use these compounds
  to estimate generalization performance.

## Citation

This package reimplements the model of the following publication; if you use it,
please cite the original work (see also `CITATION.cff`):

> Margelefsky, E. L.; Dobson, B. C.; Chen, T.; Afanador, N. L. Predicting Shock
> Sensitivity from Differential Scanning Calorimetry Data and Molecular Structure:
> Beyond the Yoshida Correlation. *Org. Process Res. Dev.* **2025**, *29* (2),
> 418-429. https://doi.org/10.1021/acs.oprd.4c00439

```bibtex
@article{margelefsky2025shock,
  title   = {Predicting Shock Sensitivity from Differential Scanning Calorimetry
             Data and Molecular Structure: Beyond the Yoshida Correlation},
  author  = {Margelefsky, Eric L. and Dobson, Benjamin C. and Chen, Tao and
             Afanador, Nelson Lee},
  journal = {Organic Process Research \& Development},
  volume  = {29},
  number  = {2},
  pages   = {418--429},
  year    = {2025},
  doi     = {10.1021/acs.oprd.4c00439},
}
```

## License

The code is released under the MIT License (see `LICENSE`). The datasets in
`tests/data/` are not covered by this license (see below).

## Data and licensing

The package contains only the model code. The workbook-derived datasets in
`tests/data/` (`dataset.csv`, `smiles.csv`, ...) are used for verification, live in
the source repository only, and are not part of the wheel or the sdist. They derive
from the supporting information of the original publication (Margelefsky et al.,
Org. Process Res. Dev. 2025) and remain subject to its terms; some rows originate
from unpublished industrial data. If you use this package, cite that publication.

`tests/data/dataset.csv` is the `Data` sheet (383 compounds) exported with
`scripts/export_excel_data.py`. Structure fields (`ob100`, `n_eng`, ...) and
`prob_excel` exist for 292 rows only.

## SMILES table

`tests/data/smiles.csv` (Entry 1-292) has `review_status`, `smiles_source`,
`unit_divisor` and `note`:

| review_status | n | meaning |
|---|---|---|
| verified | 165 | formula equals the (corrected) Excel formula (pubchem 99, opsin 29, manual 37) |
| not_found | 127 | 125 anonymized (Compound N, AZ N, ...) + entries 114, 174 (structure unknown) |

`tests/data/formula_corrections.csv` holds workbook formulas/MW that were wrong
(17 entries; the original values are kept in `note`).

`scripts/build_smiles_table.py` builds the base table (PubChem workbook);
`scripts/resolve_names.py` applies the corrections, then fills `not_found` entries with
OPSIN (name -> SMILES) or `tests/data/manual_smiles.csv`, and replaces wrong hits listed there.
A candidate is accepted only if its element composition equals the Excel formula
(or the corrected `formula_override`); this cannot detect isomers, so `opsin` and
`manual` rows should be cross-checked (e.g. InChIKey) before publication.
Entries 293-383 are anonymized and have no SMILES.

`unit_divisor`: the workbook formula is per 1/n of the SMILES. Entry 13 (Mg
monoperoxyphthalate) is stored as the full salt (two anions + Mg), divisor 2;
divide counts and MW by it to get the workbook basis (OB100 is unaffected).

Feature definitions (`n_coo`, `n_eng`) were calibrated on the 91 PubChem rows and
reproduce all later-added rows (known workbook errors below).
`n_eng` follows the workbook definition (diazo, diazonium, azide, triazole with 3 adjacent N,
tetrazole; no nitro/nitrate). Acyclic azo (N=N) is also counted because all 9 such
compounds (azodicarboxylates, AIBN, azodicarbonamide) have ENG=1 in the workbook. The multi-group `n_eng` count (>1)
could not be validated: all verified rows have <=1.

Known workbook errors (excluded from probability tests, see `KNOWN_DATASET_ERRORS`
in `tests/test_features.py`): entry 13 MW is the hexahydrate while counts exclude
water; entry 22 formula/MW lack one N (DIAD is C8H14N2O4); entry 26 MW disagrees with
its formula; entry 142 n_H=33 is impossible (true 31); `n_coo` of entries 46 and 196
is inconsistent with identical motifs elsewhere; entry 282 `n_eng`=1 although 1,2,3-thiadiazole is not an ENG group (entry 18, same ring, has 0); entries 152 and 264 MW.

## Development

```bash
pip install -e ".[dev]"
pytest              # unit tests, workbook reproduction tests and doctests
ruff check . && ruff format --check .
mypy
```
