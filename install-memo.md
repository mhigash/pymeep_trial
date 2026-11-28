# Memo: Installing conda and PyMeep

2026-11-28

## Summary

PyMeep 1.35.1 (MIT Meep's Python interface) is installed in a conda environment at `./meep-env` in the repo root, running Python 3.13. Conda comes from Miniforge, installed with Homebrew. The environment can be rebuilt from `environment.yml` in this repo.

## Why conda, not pip

- **The `meep` package on PyPI is unrelated.** `meep` 1.0.6 is a 4 KB task runner from 2018, not MIT Meep. Do not install it.
- **MIT Meep is officially distributed through conda-forge only.** Homebrew has no `meep` formula either.
- **Python version matters.** conda-forge builds of pymeep go up to Python 3.14, so newer Python versions are not supported yet.
- **Building from source is not worth it.** It needs libctl, harminv, HDF5, SWIG and more, and is slow and fragile.

## Steps

1. Install Miniforge (conda and mamba from conda-forge) with Homebrew.

   ```bash
   brew install --cask miniforge
   ```

2. Check which pymeep builds exist for your platform (here, macOS on Apple Silicon). The latest was 1.35.1, with builds up to Python 3.14.

   ```bash
   mamba search -c conda-forge pymeep --platform osx-arm64
   ```

3. From the repo root, create the environment with Python 3.13 and the non-MPI (single-machine) build of pymeep.

   ```bash
   mamba create -y -p ./meep-env -c conda-forge python=3.13 'pymeep=1.35.1=nompi_*'
   ```

4. Run a smoke test: a 2D cell with a point source and PML boundaries. It should finish 100 timesteps and print a field value at the origin (Ez ≈ -1.17).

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

From the repo root, activate the environment and run scripts as usual:

```bash
conda activate ./meep-env
python your_script.py
```

- **Without activating:** `./meep-env/bin/python your_script.py`
- **VS Code:** choose `meep-env/bin/python` as the Python interpreter.
- **Adding packages:** `mamba install -p ./meep-env -c conda-forge matplotlib` (use conda-forge, not pip, where possible).

## Environment details and notes

| Item | Value |
| --- | --- |
| Conda distribution | Miniforge (Homebrew cask) |
| Environment path | `./meep-env` (repo root, git-ignored) |
| Python | 3.13 |
| pymeep | 1.35.1, `nompi` build, from conda-forge |
| Environment spec | `environment.yml` |

- For parallel runs with MPI, a separate environment with an `mpi_mpich_*` build of pymeep would be needed.
