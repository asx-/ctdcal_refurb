# Contributing to ctdcal

## Setting up
Install [pixi](https://pixi.sh), then clone the repository and run the tests:

```
$ git clone https://github.com/asx-/ctdcal_refurb.git
$ cd ctdcal_refurb
$ pixi run test
```

| Command | What it does |
| --- | --- |
| `pixi run test` | Run the tests on Python 3.15 |
| `pixi run test-cov` | Run the tests with a coverage report |
| `pixi run lint` | Check for errors with ruff |
| `pixi run ctdcal --help` | Run the command line |
| `pixi run -e docs docs` | Build the documentation |
| `pixi run -e interactive install`, then `pixi run -e interactive jupyter lab` | Notebooks and the Streamlit prototype |
| `pixi run -e reference test` | Run the tests with the old library versions |

**Use the `reference` environment to process data for now.** The conversion and
calibration code does not work with pandas 3 yet, and the default environment has
pandas 3. `reference` has the versions from the old `environment.yml` (Python 3.11,
pandas 1.5, NumPy 1.26). It will be removed once the code supports pandas 3.

```
$ pixi run -e reference ctdcal process --config my_cfg.yaml --exchange-config my_exchange.yaml
```

Copy `ctdcal/cfg.yaml` and `ctdcal/exchange.yaml` to start your own config files.

`test_process_all.py` processes a small made-up cruise from raw files to Exchange files
and compares the result with known values. It needs the `reference` environment, and is
skipped in the default one.

Dependencies are listed in both `pyproject.toml` (for pip) and `pixi.toml` (for
development). When you add one, add it to both and commit the updated `pixi.lock`.

To check your changes at each commit, run `pixi run pre-commit install` once.

## Developing on new branch
Create feature/bug fix/etc. branch:

```
$ git checkout -b branch_name
```

Make changes and commit with a useful message:

```
$ git commit -m "useful commit message"
```

Push changes to GitHub:

```
$ git push origin branch_name
```

### Rules for pull request approval
* Test coverage must stay the same or increase. If you write new lines of code, you must write tests for it.
* Code must pass tests on the entire testing matrix (Python 3.15 on linux/mac/windows, and the `reference` environment)
* Code must pass `pixi run lint`
* Code must be documented following [numpydoc style docstrings](https://numpydoc.readthedocs.io/en/latest/format.html) to be compatible with Sphinx auto-documentation.
