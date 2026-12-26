"""Pytest configuration: skip RDKit-dependent doctests when RDKit is missing."""

try:
    import rdkit  # noqa: F401
except ImportError:  # pragma: no cover
    collect_ignore = ["src/shock_sensitivity/features.py"]
