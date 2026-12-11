# Contributing

Report issues with the input structure, expected behavior, actual behavior,
Python version, and operating system. Include a minimal example when possible.

For development, create a virtual environment and install from the checkout:

```text
python -m venv .venv
python -m pip install -e ".[release]"
```

Activate `.venv` before running the installation command. Keep changes focused
and describe how you checked them in the pull request. Do not commit generated
drawings, virtual environments, credentials, or distribution archives.

Before submitting a packaging change, run:

```text
python -m build
python -m twine check --strict dist/*
python -m pydrawglycan "Gal(b1-4)GlcNAc" --output build/glycan.svg
python -m pydrawglycan "PEPTS[Gal(b1-3)GalNAc]IDEK" --output build/glycopeptide.png
```

GitHub Actions checks package building and installed CLI rendering on Windows
and Linux with Python 3.10 and 3.13. GUI changes also need manual preview and
export checks on a desktop.

Contributions are provided under the project's MIT license.
