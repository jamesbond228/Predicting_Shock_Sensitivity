"""Shock-sensitivity prediction (Margelefsky et al., OPRD 2025).

Core model (no dependencies)::

    >>> from shock_sensitivity import ShockSensitivityInput, predict
    >>> inp = ShockSensitivityInput(227.13, 6, 5, 7, 0, 0, 2510.4, "J/g", 251.2195)
    >>> res = predict(inp)
    >>> f"{res.probability:.3f}", res.is_shock_sensitive
    ('0.518', True)

SMILES-based helpers (``compute_features``, ``predict_from_smiles``) need RDKit
and are imported lazily from :mod:`shock_sensitivity.features`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from .model import (
    EnergyUnit,
    ShockSensitivityInput,
    ShockSensitivityResult,
    calc_log_dh,
    calc_logit,
    calc_ob100,
    logistic,
    predict,
)

if TYPE_CHECKING:  # pragma: no cover
    from .features import MolecularFeatures, compute_features, predict_from_smiles

__all__ = [
    "EnergyUnit",
    "MolecularFeatures",
    "ShockSensitivityInput",
    "ShockSensitivityResult",
    "calc_log_dh",
    "calc_logit",
    "calc_ob100",
    "compute_features",
    "logistic",
    "predict",
    "predict_from_smiles",
]
__version__ = "0.1.0"

_LAZY = {"MolecularFeatures", "compute_features", "predict_from_smiles"}


def __getattr__(name: str) -> Any:
    """Import RDKit-dependent names on first access."""
    if name in _LAZY:
        from . import features

        return getattr(features, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
