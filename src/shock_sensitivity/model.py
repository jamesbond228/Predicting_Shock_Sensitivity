"""Shock-sensitivity logistic regression model.

Reimplementation of the ``Calculator`` sheet of ``op4c00439_si_001.xlsx``
(Margelefsky et al., Org. Process Res. Dev. 2025, 29, 418-429).

Differences from the spreadsheet (intentional):
    * A probability exactly equal to the threshold is classified as
      shock-sensitive (``>=``). The spreadsheet returns "N/A" in that case.
    * Invalid input raises ``ValueError`` instead of returning blank cells.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from enum import Enum

from . import constants as c


class EnergyUnit(str, Enum):
    """Unit of the DSC exotherm magnitude (Calculator!C14 drop-down)."""

    J_PER_G = "J/g"
    CAL_PER_G = "cal/g"


@dataclass(frozen=True)
class ShockSensitivityInput:
    """Compound-specific inputs (Calculator!D7:D16).

    Attributes:
        mw: Molecular weight [g/mol].
        n_o: Number of oxygen atoms.
        n_h: Number of hydrogen atoms.
        n_c: Number of carbon atoms.
        n_coo: Number of carboxyl groups.
        n_eng: Number of energetic nitrogen groups (diazo, diazonium,
            azide, triazole with 3 adjacent N, tetrazole; excluding nitro
            and nitrate groups).
        delta_h: DSC exotherm magnitude (positive = exothermic).
        delta_h_unit: Unit of ``delta_h``.
        t_init_c: DSC exotherm initiation temperature [deg C].

    Raises:
        ValueError: On non-finite values, ``mw <= 0``, ``delta_h <= 0``, an unknown
            unit, or negative / non-integer atom and group counts.
    """

    mw: float
    n_o: int
    n_h: int
    n_c: int
    n_coo: int
    n_eng: int
    delta_h: float
    delta_h_unit: EnergyUnit | str
    t_init_c: float

    def __post_init__(self) -> None:  # noqa: D105
        # Normalize the unit (frozen dataclass: use object.__setattr__).
        try:
            unit = EnergyUnit(self.delta_h_unit)
        except ValueError as exc:
            valid = [u.value for u in EnergyUnit]
            raise ValueError(
                f"delta_h_unit must be one of {valid}, got {self.delta_h_unit!r}"
            ) from exc
        object.__setattr__(self, "delta_h_unit", unit)

        for name in ("mw", "delta_h", "t_init_c"):
            if not math.isfinite(getattr(self, name)):
                raise ValueError(f"{name} must be a finite number")
        if self.mw <= 0:
            raise ValueError("mw must be > 0")
        if self.delta_h <= 0:
            raise ValueError("delta_h must be > 0 (log10 is taken)")
        for name in ("n_o", "n_h", "n_c", "n_coo", "n_eng"):
            value = getattr(self, name)
            if isinstance(value, bool) or int(value) != value or value < 0:
                raise ValueError(f"{name} must be a non-negative integer")


@dataclass(frozen=True)
class ShockSensitivityResult:
    """Model output (Calculator!D13:D20 and G12:G20)."""

    ob100: float
    log_dh_cal_per_g: float
    logit: float
    probability: float
    threshold: float
    is_shock_sensitive: bool
    out_of_range: tuple[str, ...]

    @property
    def uses_out_of_range_data(self) -> bool:
        """True if any input lies outside the training-data range."""
        return bool(self.out_of_range)


def calc_ob100(mw: float, n_o: int, n_h: int, n_c: int, n_coo: int) -> float:
    """Oxygen balance adjusted for carboxyl groups (Calculator!D13)."""
    return 100.0 * (2 * n_o - n_h - 2 * n_c - 2 * n_coo) / mw


def to_cal_per_g(delta_h: float, unit: EnergyUnit | str) -> float:
    """Convert a DSC exotherm magnitude to cal/g."""
    if EnergyUnit(unit) is EnergyUnit.J_PER_G:
        return delta_h / c.J_PER_CAL
    return delta_h


def calc_log_dh(delta_h: float, unit: EnergyUnit | str) -> float:
    """log10 of the exotherm magnitude in cal/g (Calculator!D15)."""
    return math.log10(to_cal_per_g(delta_h, unit))


def calc_logit(ob100: float, n_eng: float, t_init_c: float, log_dh: float) -> float:
    """Linear predictor of the logistic regression (Calculator!D17)."""
    interaction = (ob100 + c.OB100_OFFSET) * (t_init_c - c.TINIT_OFFSET)
    return (
        c.INTERCEPT
        + c.COEF_OB100 * ob100
        + c.COEF_ENG * n_eng
        + c.COEF_TINIT * t_init_c
        + c.COEF_LOG_DH * log_dh
        + c.COEF_INTERACTION * interaction
    )


def logistic(x: float) -> float:
    """Numerically stable logistic function (Calculator!D18)."""
    if x >= 0:
        return 1.0 / (1.0 + math.exp(-x))
    e = math.exp(x)
    return e / (1.0 + e)


def check_ranges(
    ob100: float, n_eng: float, t_init_c: float, log_dh: float
) -> tuple[str, ...]:
    """Names of variables outside the training-data range (Calculator!G12:G16)."""
    checks = (
        ("ENG", n_eng, c.RANGE_ENG),
        ("OB100", ob100, c.RANGE_OB100),
        ("log_dH", log_dh, c.RANGE_LOG_DH),
        ("Tinit", t_init_c, c.RANGE_TINIT),
    )
    return tuple(name for name, v, (lo, hi) in checks if not lo <= v <= hi)


def predict(
    inp: ShockSensitivityInput, threshold: float = c.DEFAULT_THRESHOLD
) -> ShockSensitivityResult:
    """Predict shock sensitivity for one compound.

    Args:
        inp: Compound-specific inputs.
        threshold: Probability threshold; a compound is predicted to be
            shock-sensitive if ``probability >= threshold``.

    Returns:
        Result with intermediate values, probability and classification.

    Raises:
        ValueError: If ``threshold`` is not within [0, 1].

    Examples:
        >>> inp = ShockSensitivityInput(227.13, 6, 5, 7, 0, 0, 2510.4, "J/g", 251.2195)
        >>> res = predict(inp)  # TNT
        >>> round(res.ob100, 2), round(res.probability, 3), res.is_shock_sensitive
        (-3.08, 0.518, True)
        >>> predict(inp, threshold=res.probability).is_shock_sensitive  # '>=' rule
        True
    """
    if not 0.0 <= threshold <= 1.0:
        raise ValueError("threshold must be within [0, 1]")

    ob100 = calc_ob100(inp.mw, inp.n_o, inp.n_h, inp.n_c, inp.n_coo)
    log_dh = calc_log_dh(inp.delta_h, inp.delta_h_unit)
    logit = calc_logit(ob100, inp.n_eng, inp.t_init_c, log_dh)
    prob = logistic(logit)
    return ShockSensitivityResult(
        ob100=ob100,
        log_dh_cal_per_g=log_dh,
        logit=logit,
        probability=prob,
        threshold=threshold,
        is_shock_sensitive=prob >= threshold,
        out_of_range=check_ranges(ob100, inp.n_eng, inp.t_init_c, log_dh),
    )
