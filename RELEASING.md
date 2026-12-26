# Releasing

Repository: https://github.com/jamesbond228/Predicting_Shock_Sensitivity
PyPI project name: `shock-sensitivity` (import name `shock_sensitivity`).

## Status

- Done: MIT license, author, citation, project URLs, CI, build verification.
- Open: push the code, register the trusted publishers, TestPyPI dry run, release.

## 1. Check locally

```bash
pip install -e ".[dev]"
ruff check . && ruff format --check . && mypy && pytest
rm -rf dist build && python -m build && twine check --strict dist/*
```

## 2. Push to GitHub

```bash
cd shock_sensitivity
git init -b main
git add .
git commit -m "Initial commit: shock-sensitivity 0.1.0"
git remote add origin https://github.com/jamesbond228/Predicting_Shock_Sensitivity.git
git push -u origin main
```

Then open the Actions tab and wait until `CI` is green (all jobs).

## 3. GitHub environments

Settings -> Environments -> New environment: create `testpypi` and `pypi`.
For `pypi`, enable "Required reviewers" (yourself) so that a tag push cannot
publish without an explicit approval.

## 4. TestPyPI dry run

1. Create an account on https://test.pypi.org and enable 2FA.
2. Account settings -> Publishing -> "Add a new pending publisher":
   project name `shock-sensitivity`, owner `jamesbond228`, repository
   `Predicting_Shock_Sensitivity`, workflow `testpypi.yml`, environment `testpypi`.
3. GitHub -> Actions -> "Publish to TestPyPI" -> Run workflow.
4. Verify in a clean virtualenv:

```bash
python -m venv /tmp/t && /tmp/t/bin/pip install \
  --index-url https://test.pypi.org/simple/ \
  --extra-index-url https://pypi.org/simple/ shock-sensitivity
/tmp/t/bin/python -c "import shock_sensitivity as s; print(s.__version__)"
```

## 5. PyPI release

1. Create an account on https://pypi.org (2FA) and add a pending publisher
   (project `shock-sensitivity`, owner `jamesbond228`, repository
   `Predicting_Shock_Sensitivity`, workflow `release.yml`, environment `pypi`).
2. Make sure `__version__`, `CHANGELOG.md` and `CITATION.cff` carry the release
   version and date, commit and push.
3. Tag and push (the tag must equal the version; the workflow checks it):

```bash
git tag v0.1.0
git push origin v0.1.0
```

4. Approve the `pypi` deployment in the Actions run.
5. Verify: `pip install shock-sensitivity` in a clean virtualenv.

A version cannot be re-uploaded to PyPI. If something is wrong, fix it and
release the next version (a bad version can be yanked on the PyPI project page).

## 6. After the release

- Create a GitHub Release from the tag (copy the CHANGELOG entry).
- Add `pip install shock-sensitivity` to the README installation section.
- Optional: add an author e-mail to `pyproject.toml`; archive the release on
  Zenodo for a citable DOI.

## Notes

- `tests/data/*.csv` derive from the supporting information of the original
  publication and include unpublished company data. They stay in the repository
  and are excluded from the sdist and wheel on purpose (`MANIFEST.in`).
- Re-check that the name `shock-sensitivity` is still free before step 4.
