# Memo: Installing conda and PyMeep

2026-11-28

## Summary

PyMeep 1.35.1 (MIT Meep's Python interface) is installed in a conda environment at `/Users/mhigash/Documents/code/pymeep/meep-env`, running Python 3.13. Conda came from Miniforge, installed with Homebrew. A short test simulation ran successfully. The earlier pip `venv` was later deleted. The environment can be rebuilt from `environment.yml` in this repo.

## Why not pip into the existing venv

- **The `meep` package on PyPI is unrelated.** `meep` 1.0.6 is a 4 KB task runner from 2018, not MIT Meep. It was not installed.
- **MIT Meep is officially distributed through conda-forge only.** Homebrew has no `meep` formula either.
- **The venv runs Python 3.15.2.** conda-forge builds of pymeep go up to Python 3.14, so 3.15 is not supported yet.
- **Building from source was rejected.** It needs libctl, harminv, HDF5, SWIG and more, and is slow and fragile on a new Python.

## Steps performed

1. Installed Miniforge (conda and mamba from conda-forge) with Homebrew. This links `conda` and `mamba` into `/opt/homebrew/bin`.

   ```bash
   brew install --cask miniforge
   ```

2. Checked which pymeep builds exist for macOS on Apple Silicon (osx-arm64). The latest was 1.35.1, with builds up to Python 3.14.

   ```bash
   mamba search -c conda-forge pymeep --platform osx-arm64
   ```

3. Created the environment inside the project folder with Python 3.13 and the non-MPI (single-machine) build of pymeep.

   ```bash
   cd /Users/mhigash/Documents/code/pymeep
   mamba create -y -p ./meep-env -c conda-forge python=3.13 'pymeep=1.35.1=nompi_*'
   ```

4. Ran a smoke test: a 2D cell with a point source and PML boundaries. It finished 100 timesteps in about 0.005 s and returned Ez ≈ -1.17 at the origin.

   ```python
   import meep as mp
   sim = mp.Simulation(cell_size=mp.Vector3(4, 4), resolution=10,
       sources=[mp.Source(mp.ContinuousSource(frequency=1),
                          component=mp.Ez, center=mp.Vector3())],
       boundary_layers=[mp.PML(1)])
   sim.run(until=5)
   print(sim.get_field_point(mp.Ez, mp.Vector3()))
   ```

## Recreating the environment (e.g. after cloning)

`environment.yml` pins the same Python and pymeep build. With Miniforge installed (step 1), run this from the repo root:

```bash
mamba env create -f environment.yml -p ./meep-env
```

`meep-env/` is listed in `.gitignore`, so it is never committed.

## How to use the environment

Run the one-time shell setup so `conda activate` works, then restart the terminal.

```bash
conda init zsh
```

Activate the environment and run scripts as usual:

```bash
conda activate /Users/mhigash/Documents/code/pymeep/meep-env
python your_script.py
```

- **Without activating:** `./meep-env/bin/python your_script.py`
- **VS Code:** choose `meep-env/bin/python` as the Python interpreter.
- **Adding packages:** `mamba install -p ./meep-env -c conda-forge matplotlib` (use conda-forge, not pip, where possible).

## Environment details and notes

| Item | Value |
| --- | --- |
| Machine | macOS (Darwin 25.6), Apple Silicon (arm64) |
| Conda distribution | Miniforge, Homebrew cask, binaries in `/opt/homebrew/bin` |
| Environment path | `/Users/mhigash/Documents/code/pymeep/meep-env` |
| Python | 3.13 |
| pymeep | 1.35.1, `nompi` build, from conda-forge |
| Environment spec | `environment.yml` (conda-forge, Python 3.13, pymeep 1.35.1 `nompi_*`) |
| Old venv | Python 3.15.2 pip venv, deleted 2026-11-28 (not needed for Meep) |

- For parallel runs with MPI, a separate environment with an `mpi_mpich_*` build of pymeep would be needed.
