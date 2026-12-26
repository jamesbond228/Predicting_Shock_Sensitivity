"""Execute the Python code blocks of README.md so the examples cannot rot."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

README = Path(__file__).parent.parent / "README.md"
BLOCKS = re.findall(r"```python\n(.*?)```", README.read_text("utf-8"), re.S)


def test_readme_has_examples() -> None:
    assert len(BLOCKS) >= 3


@pytest.mark.parametrize("index", range(len(BLOCKS)))
def test_readme_example_runs(index: int) -> None:
    code = BLOCKS[index]
    if "shock_sensitivity import" in code and "predict_from_smiles" in code:
        pytest.importorskip("rdkit")
    exec(compile(code, f"<README block {index}>", "exec"), {})


def test_lazy_rdkit_exports() -> None:
    pytest.importorskip("rdkit")
    import shock_sensitivity as ss

    assert ss.compute_features("C").n_c == 1
    assert callable(ss.predict_from_smiles)
    with pytest.raises(AttributeError):
        ss.does_not_exist  # noqa: B018
