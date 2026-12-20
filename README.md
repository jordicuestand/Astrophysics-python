# Astrophysics-python

These Python experiments accompany the book *Astrofísica – La física del origen, evolución y destino del Universo* (*Astrophysics – The Physics of the Origin, Evolution, and Destiny of the Universe*).

## Available experiments

| Book chapter | Experiment | What you can explore |
| --- | --- | --- |
| 2 | [Stellar parallax](02_distance_measurement/01_stellar_parallax/README.txt) | How the apparent path of a star depends on its distance and ecliptic latitude |
| 3 | [Two-body problem](03_newtonian_mechanics/01_two_body_problem/README.md) | How the initial speed of a spacecraft affects its orbital energy and trajectory around Earth |
| 8 | [Hubble's law](03_cosmology/01_hubble_law/README.md) | How the local motions of galaxies affect estimates of the Hubble constant |
| 8 | [ΛCDM expansion](03_cosmology/02_lcdm_expansion/README.MD) | How the expansion rate H(a) varies with the scale factor a |

## Choosing the Python command

The examples use `python`. Open PowerShell or Command Prompt on Windows, or a terminal on Linux or macOS. Run `python --version`. If it reports Python 3, use the commands as written.

If `python` is unavailable or points to a different version, try the command that matches your installation.

- **Windows** — Try `py --version` if you have the Python launcher. If it reports Python 3, use `py` in place of `python`.
- **Linux and macOS** — Try `python3 --version`. If it reports Python 3, use `python3` in place of `python`.

Use the same command to install packages and run the experiments. For example, if you use `py`, replace `python -m pip` with `py -m pip`. If you use `python3`, replace it with `python3 -m pip`.

## Running an experiment

Use Python 3 with NumPy and Matplotlib. The two-body problem also requires SciPy.

From the `Astrophysics-python` repository root, run one of these commands to see the default results.

```text
python 02_distance_measurement/01_stellar_parallax/stellar_parallax.py
python 03_newtonian_mechanics/01_two_body_problem/two_body_problem.py
python 03_cosmology/01_hubble_law/hubble_law.py
python 03_cosmology/02_lcdm_expansion/lcdm_expansion.py
```

Each script prints numerical results and displays a figure. To try a different example, edit the parameters near the top of the script and run it again.

## Planned experiments

- [Blackbody spectrum and Wien's displacement law](04_radiation/README.md)
- Radial velocity of a star orbiting a common centre of mass with an exoplanet
