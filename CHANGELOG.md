# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/) and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.1.0] - 2026-12-26

### Added

- Core model `predict()` reproducing the `Calculator` sheet of
  `op4c00439_si_001.xlsx` (logistic regression on OB100, ENG, Tinit, log dH).
- Input validation, applicability-domain flags (`out_of_range`) and a
  `>=` threshold rule.
- SMILES feature extraction `compute_features()` / `predict_from_smiles()`
  (optional RDKit dependency).
- Typed package (`py.typed`).
