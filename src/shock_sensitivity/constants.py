"""Model constants.

All values are taken from the ``Calculator`` sheet of the Supporting
Information workbook ``op4c00439_si_001.xlsx`` (Margelefsky et al.,
Org. Process Res. Dev. 2025, 29, 418-429). Cell references are given in comments.
"""

from __future__ import annotations

from typing import Final

# --- Logistic regression coefficients (Calculator!Y8:Y13) -----------------
INTERCEPT: Final[float] = -5.50112  # Y8
COEF_OB100: Final[float] = 0.30439951  # Y9
COEF_ENG: Final[float] = 1.95273285  # Y10
COEF_TINIT: Final[float] = -0.019553  # Y11
COEF_LOG_DH: Final[float] = 3.427159  # Y12
COEF_INTERACTION: Final[float] = 0.0042414  # Y13

# Interaction term: (OB100 + OB100_OFFSET) * (Tinit - TINIT_OFFSET)  (W13)
OB100_OFFSET: Final[float] = 8.71259
TINIT_OFFSET: Final[float] = 171.522

# --- Unit conversion and default threshold --------------------------------
J_PER_CAL: Final[float] = 4.184  # D15 formula
DEFAULT_THRESHOLD: Final[float] = 0.1  # D19

# --- Applicability domain (Calculator!E12:F16), inclusive bounds ----------
RANGE_ENG: Final[tuple[float, float]] = (0.0, 2.0)  # E12:F12
RANGE_OB100: Final[tuple[float, float]] = (-22.6, 5.1)  # E13:F13
RANGE_LOG_DH: Final[tuple[float, float]] = (1.5, 3.1)  # E15:F15
RANGE_TINIT: Final[tuple[float, float]] = (40.0, 364.0)  # E16:F16
