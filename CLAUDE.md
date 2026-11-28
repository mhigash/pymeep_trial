# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Purpose

A personal learning repo for PyMeep (MIT Meep's Python FDTD electromagnetics package). So far it holds only environment setup files: there are no scripts, tests, linter config or build step yet.

## Git

- Never run `git commit` or `git push` unless the user explicitly asks for it in that request. Edit files and leave the changes uncommitted, then tell the user what is ready to commit.
- Remote: `origin` = https://github.com/mhigash/pymeep_trial (branch `main`).

## Environment

- MIT Meep is installed from **conda-forge only**. The PyPI package named `meep` is an unrelated task runner; never `pip install meep`.
- The conda environment lives in the repo at `./meep-env/`. It is git-ignored, so never commit it. It is a prefix env (no name), so refer to it by path.
- Miniforge (Homebrew cask) provides `conda` and `mamba`.
- `environment.yml` pins Python 3.13 and `pymeep=1.35.1=nompi_*` (single-process build, no MPI). pymeep on conda-forge supports Python up to 3.14 only.

## Commands

```bash
# Create / recreate the environment
mamba env create -f environment.yml -p ./meep-env

# Run a script without activating
./meep-env/bin/python script.py

# Add a package (prefer conda-forge over pip inside this env)
mamba install -p ./meep-env -c conda-forge <pkg>
```

When you add a dependency, also add it to `environment.yml` so the env stays reproducible.

## Docs in the repo

`install-memo.md` records how the environment was set up and why (conda vs pip, Python version choice). Update it when the setup changes.
