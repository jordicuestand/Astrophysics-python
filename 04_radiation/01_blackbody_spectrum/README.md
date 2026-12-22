# Planck's law and the colours of stars

Why does Betelgeuse look red while Rigel looks blue-white? Start with
the light each star emits **within the visible band**. Then find the
peak of its entire spectrum. These two observations answer different
questions.

This experiment connects §2.2.3, figures 15–16 (printed pages 48–50,
PDF pages 47–49), with appendix A9.2 and figure 109 (printed pages
328–330, PDF pages 320–322).

## Run the experiment

Use Python 3, NumPy and Matplotlib. Follow the [setup instructions](../../README.md)
and run this command from the repository root.

```text
python 04_radiation/01_blackbody_spectrum/blackbody_spectrum.py
```

Inside the experiment folder, run `python blackbody_spectrum.py`.
The [script](blackbody_spectrum.py) starts with these settings.

```python
temperatures_k = (3500, 5772, 9940, 12100)
cold_temperatures_k = (2.725, 3.0)
min_um = 0.05
max_um = 3.0
n_points = 29501
show_classical = False
save_figure = False
```

![Four stellar blackbody spectra with a shaded visible band, alongside the 2.725 K cosmic microwave background and a 3 K reference](images/blackbody_spectrum_example.png)

## Read the stellar spectra

A star's **effective temperature** is the temperature of a blackbody
that emits the same total power per unit surface area as the star,
integrated over all wavelengths. The four adopted temperatures are
approximate. The smooth curves show the corresponding blackbody models.
For Rigel the calculation uses 12,100 K. Figure 15 in the v6 book
labels Rigel at 25,000 K, so use the values below for this comparison.

| Star | Effective temperature | Sampled peak of Bλ | Region | Bλ at 450 nm / Bλ at 650 nm |
|---|---:|---:|---|---:|
| Betelgeuse | 3,500 K | 0.8279 µm | Near infrared | 0.38 |
| Sun | 5,772 K | 0.5020 µm | Visible | 1.12 |
| Sirius A | 9,940 K | 0.2915 µm | Ultraviolet | 2.17 |
| Rigel | 12,100 K | 0.2395 µm | Ultraviolet | 2.52 |

The stellar panel uses logarithmic axes to show all four peaks.
The vertical axis gives spectral radiance at the emitting surface.
A star’s apparent brightness also depends on its size, distance and
the light absorbed along the way. The curve colours are labels.

1. **Find the shaded band** from 0.40 to 0.70 µm (400–700 nm). Follow
   Betelgeuse from blue (0.45 µm) to red (0.65 µm). Its radiance rises
   towards the red. Rigel’s falls. The last column quantifies this
   difference using two samples of each curve. It is a simple comparison,
   distinct from a calibrated colour index measured through filters.
2. **Locate the Sun's peak** near 502 nm. Sunlight spans the entire
   visible band. The combined response of our eyes to that broad
   spectrum makes [sunlight appear white from space](https://solar-center.stanford.edu/SID/activities/SunDetermine.html).
   A single wavelength cannot predict a star's perceived colour.
3. **Compare Sirius A and Rigel.** Both model peaks lie in the ultraviolet.
   Both stars still emit throughout the visible band. Their higher
   blue-to-red ratios help explain their white to blue-white appearance.

Real [stellar spectra](https://www.astronomy.ohio-state.edu/pogge.1/Ast162/Unit1/sptypes.html)
contain absorption lines from the stellar atmosphere. Molecules can
also produce broad absorption bands in cool stars. Composition, surface
gravity and wavelength-dependent opacity shape the spectrum. Interstellar
dust can redden the light reaching an observer. The model captures the
broad temperature trend and omits these details.

## From starlight to the CMB

The right panel shows the **cosmic microwave background (CMB) at 2.725 K**
and a 3 K comparison. The CMB is relic radiation from the early Universe.
Its temperature describes the radiation field. The model peaks at
**1.0634 mm**, about 1,000 times the scale of a near-infrared stellar
peak. At 3 K the peak is 0.9659 mm.

Read the horizontal axis in millimetres here. The vertical axis retains
the same radiance units as the stellar panel, with a much smaller numerical
scale. The grid extends from 50 to 3,000 µm in 29,501 samples. Check
all six peaks with [Wien’s displacement law](../02_wien_law/README.md).

## How the calculation works

For wavelength $\lambda$ in metres and temperature $T$ in kelvin,
Planck's law gives spectral radiance per unit wavelength.

$$
B_\lambda(\lambda,T) =
\frac{2hc^2}{\lambda^5}\frac{1}{\exp(hc/(\lambda k_\mathrm{B}T))-1}
$$

The [SI constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
are Planck's constant $h$, the speed of light $c$ and Boltzmann's
constant $k_\mathrm{B}$. The function `planck_lambda` returns watts per
square metre of projected area, per steradian and per metre of wavelength.
Multiplying by $10^{-9}$ converts the density to a per-nanometre basis
and another factor of $10^{-3}$ converts watts to kilowatts.

For $x=hc/(\lambda k_\mathrm{B}T)$, the script evaluates the second factor
as $e^{-x}/(1-e^{-x})$ to avoid overflow. It uses `expm1` for the
denominator to keep accuracy at small $x$. Extremely small radiances can
round to zero.

## Revisit figure 109

Set `temperatures_k = (3000, 4000, 5000)` and `show_classical = True`.
Keep the original wavelength limits and sample count. The left panel
returns to linear axes and the sampled peaks are 0.9659, 0.7244 and
0.5796 µm. The dashed curve gives the Rayleigh–Jeans approximation
$2 c k_\mathrm{B} T / \lambda^4$ at 5,000 K. It approaches the Planck
curve at long wavelengths and rises beyond the plot at short wavelengths.

Try `n_points = 60`. The stellar grid spacing grows from 0.0001 to
0.05 µm. Which peak moves furthest from the Wien prediction? Restore
the defaults afterwards.

Use nonempty sequences of positive finite temperatures, positive finite
bounds with `min_um < max_um`, and an integer sample count of at least
three. If the largest sample lies at an endpoint, the script reports no
interior peak. Widen the interval or refine the grid.

Set `save_figure = True` to write `output/blackbody_spectrum.png` in this
experiment's folder. Each save replaces that copy. The reference figure
in `images/` stays unchanged.
