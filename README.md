# Astrophysics-python

Eight Python experiments accompany *Astrofísica – La física del origen,
evolución y destino del Universo*. Each guide includes the initial settings,
a figure, questions to explore and the limits of the model.

## Find an experiment in the book

Page numbers refer to the printed page and the page counted from the
start of the complete v6 PDF. The cosmology directory keeps its original
prefix `03` and corresponds to Chapter 8. The [radiation experiments](04_radiation/README.md)
connect Chapters 2 and 4 to the technical appendix.

| Chapter and guide | Printed pages | PDF pages | First run and reference figure |
|---|---|---|---|
| 2 · [Stellar parallax](02_distance_measurement/01_stellar_parallax/README.md) | 55–58 | 54–57 | A star at 10 pc and 45° traces an [ellipse](02_distance_measurement/01_stellar_parallax/images/02_stellar_parallax.png) with semiaxes 0.1000″ and 0.0707″. |
| 3 · [Two-body problem](03_newtonian_mechanics/01_two_body_problem/README.md) | 85–91, 96–105 | 83–89, 94–103 | Starting at 100 km with 90% of circular speed, the spacecraft [hits Earth](03_newtonian_mechanics/01_two_body_problem/images/01_Custom_Earth_rocket.png) after 333.54 s. |
| 2, 3 · [Stellar radial velocity](03_newtonian_mechanics/02_radial_velocity/README.md) | 71, 88–90 | 70, 86–88 | A Jupiter-mass planet in a one-year orbit around a solar-mass star produces a [stellar signal](03_newtonian_mechanics/02_radial_velocity/images/radial_velocity_example.png) with semi-amplitude 24.61 m/s at 60°. |
| 8 · [Hubble’s law](03_cosmology/01_hubble_law/README.md) | 230–238 | 225–233 | The [fit to 50 galaxies](03_cosmology/01_hubble_law/images/hubble_law_example.png) gives 69.56 km/s/Mpc with seed 42. |
| 8 · [H(a) in a flat ΛCDM universe](03_cosmology/02_lcdm_expansion/README.MD) | 249–250 | 244–245 | [H(a) and the density fractions](03_cosmology/02_lcdm_expansion/images/lcdm_expansion_example.png) give H(1) = 70 km/s/Mpc and matter–dark-energy equality at a ≈ 0.754. |
| 8, A9.4 · [Scale factor over time](03_cosmology/03_scale_factor/README.md) | 249–250, 333–334 | 244–245, 325–326 | In the reference model, [accelerated expansion](03_cosmology/03_scale_factor/images/scale_factor_example.png) begins about 6.13 billion years before today. |
| 2, A9.2 · [Planck spectra and stellar colour](04_radiation/01_blackbody_spectrum/README.md) | 48–50, 328–330 | 47–49, 320–322 | Compare [blackbody models](04_radiation/01_blackbody_spectrum/images/blackbody_spectrum_example.png) for Betelgeuse, the Sun, Sirius A and Rigel across the visible band (400–700 nm). |
| 2, A9.2 · [Wien’s displacement law](04_radiation/02_wien_law/README.md) | 48–50, 329–330 | 47–49, 321–322 | Check the [four stellar peaks](04_radiation/02_wien_law/images/wien_law_example.png) and the peak at 1.0634 mm for the cosmic microwave background (CMB) at 2.725 K. |

## Set up Python

Use a terminal in the `Astrophysics-python` directory. Check `python --version`.
If needed, use `python3` on Linux or macOS or `py` on Windows to select
Python 3. Create a virtual environment using that command.

```text
python -m venv .venv
```

If Python reports that `ensurepip` is missing, install the matching
`venv` package for your Python version or, if you already have
`virtualenv`, use `python -m virtualenv .venv` to create the environment.

Activate it using the command for your shell.

| Shell | Command |
|---|---|
| Linux or macOS (bash or zsh) | `source .venv/bin/activate` |
| Windows PowerShell | `.\.venv\Scripts\Activate.ps1` |
| Windows Command Prompt | `.venv\Scripts\activate.bat` |

Install the [dependencies](requirements.txt) in the active environment.

```text
python -m pip install -r requirements.txt
```

All eight scripts use NumPy and Matplotlib. The spacecraft and
scale factor calculations also use SciPy. A tested combination is Python 3.10.12, NumPy 1.24.2,
Matplotlib 3.5.1 and SciPy 1.8.0. The dependency list allows other
compatible versions. No astronomical data downloads are needed.

## Run one experiment

From the repository root, choose one command.

```text
python 02_distance_measurement/01_stellar_parallax/stellar_parallax.py
python 03_newtonian_mechanics/01_two_body_problem/two_body_problem.py
python 03_newtonian_mechanics/02_radial_velocity/radial_velocity.py
python 03_cosmology/01_hubble_law/hubble_law.py
python 03_cosmology/02_lcdm_expansion/lcdm_expansion.py
python 03_cosmology/03_scale_factor/scale_factor.py
python 04_radiation/01_blackbody_spectrum/blackbody_spectrum.py
python 04_radiation/02_wien_law/wien_law.py
```

Each script prints numerical results and opens a figure. Change parameters
near the top of the script, save it and run again. Where available, set
`save_figure = True` to save a PNG in the experiment's `output/` folder. The reference images are in `images/`.

For a desktop check, run each command with an interactive Matplotlib
backend such as TkAgg or QtAgg. Check that the window opens, resize it,
zoom in, restore the original view and close it. The terminal should
return to the prompt. If only text appears, check that your Python
installation supports Tk or Qt and has access to a graphical display.

## Check the laboratory

With the original settings, run the [regression tests](tests/test_lab.py)
from the repository root.

```text
python -m unittest discover -s tests -v
```

The tests render figures without a desktop using Matplotlib's Agg backend.
They check the reference results, limiting cases, invalid inputs, finite
values, local links and optional save locations. Restore the original
settings after experimenting to reproduce the reference results.
