# Wien’s law from stars to the cosmic microwave background

Which of the four stars in the [Planck experiment](../01_blackbody_spectrum/README.md)
has its model peak in visible light? Use temperature alone to predict
the peak wavelength. Then compare with the dots on the Planck curves.

See §2.2.3, figures 15–16 (printed pages 48–50, PDF pages 47–49),
and appendix A9.2 (printed pages 329–330, PDF pages 321–322).

## Run the experiment

Use Python 3, NumPy and Matplotlib. See the [setup instructions](../../README.md)
and run this command from the repository root.

```text
python 04_radiation/02_wien_law/wien_law.py
```

Inside this experiment's folder, run `python wien_law.py`.
The [script](wien_law.py) starts with these settings.

```python
cold_temperatures_k = (2.725, 3.0)
hot_temperatures_k = (3500, 5772, 9940, 12100)
save_figure = False
```

![Wien peaks for Betelgeuse, the Sun, Sirius A and Rigel relative to visible light, and the cosmic microwave background at 2.725 K compared with 3 K](images/wien_law_example.png)

## Match the peaks to the stars

The left panel plots peak wavelength vertically. Its **horizontal band**
covers approximately 400–700 nm (0.40–0.70 µm), the same wavelengths
shaded vertically in the Planck figure. Moving right towards hotter stars
moves the peak down towards shorter wavelengths.

| Object | Adopted temperature | Wien prediction | Sampled Planck peak |
|---|---:|---:|---:|
| Betelgeuse | 3,500 K | 0.827935 µm | 0.8279 µm |
| Sun | 5,772 K | 0.502039 µm | 0.5020 µm |
| Sirius A | 9,940 K | 0.291526 µm | 0.2915 µm |
| Rigel | 12,100 K | 0.239485 µm | 0.2395 µm |
| Cosmic microwave background (CMB) | 2.725 K | 1.063403 mm | 1.0634 mm |
| Rounded reference from A9.2 | 3 K | 0.965924 mm | 0.9659 mm |

The extra digits are useful for comparing calculations. The stellar
temperatures are approximate, and the table gives blackbody predictions.
The Planck program finds the highest sample on a finite grid. This
program uses the inverse relation

$$
\lambda_{\max} = \frac{b}{T},
\qquad b \simeq 2.897771955 \times 10^{-3}\ \mathrm{m\,K}.
$$

The [NIST wavelength displacement constant](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
applies to the maximum of $B_\lambda$, spectral radiance per unit wavelength.
A spectrum per unit frequency, $B_\nu$, has a different peak because
equal intervals of wavelength correspond to unequal intervals of frequency.
Converting the frequency of that peak with $c/\nu$ gives a different
wavelength.

## What does the peak tell us about colour?

A star's **effective temperature** is the temperature of a blackbody
emitting the same total power per unit surface area. Only the Sun's model
peaks inside the visible band. Its light looks white from space because
our eyes combine light across that band. The peak near 502 nm alone
would give a misleading impression of its colour.

Betelgeuse peaks in the near infrared. Within the visible band its
model gives more red than blue light. Sirius A and Rigel peak in the
ultraviolet and have relatively stronger blue light. Return to the
Planck curves at 450 and 650 nm to see why [stars of different temperatures
can look red or blue-white](https://science.nasa.gov/resource/whats-up-february-2019-skywatching-from-nasa/).

Real stellar atmospheres introduce absorption lines and bands, and
interstellar dust may redden the observed spectrum. The highest point
in a measured spectrum can shift. Inferring an effective temperature
from that point alone is therefore only an approximation.

## Compare the CMB with the book's examples

The right panel uses **millimetres**. The CMB is relic radiation with
a nearly blackbody spectrum at **2.725 K**. The 3 K point illustrates
the rounded example in A9.2. Cooling from 3 K to 2.725 K moves the
wavelength peak about 10% further towards long wavelengths. The result
1.0634 mm rounds to the book's 1.06 mm.

1. Read the temperatures where the stellar curve crosses the two edges
   of the visible band. Check with $T=b/\lambda_{\max}$, converting
   400 and 700 nm to metres first. Which stars fall outside this interval?
2. Set `hot_temperatures_k = (3000, 4000, 5000)` to compare with
   figure 109. At 3,000 K expect 0.965924 µm. Why does the value at
   3 K have the same digits when expressed in millimetres?
3. Restore the four stellar temperatures and multiply each peak in
   metres by the corresponding temperature. Repeat for the CMB. The
   products should agree with $b$ within the displayed precision.

Use a nonempty list or tuple of positive finite temperatures in kelvin
for each panel. The program labels up to four examples per panel and
prints all examples. Set `save_figure = True` to write `output/wien_law.png`
in this experiment's folder. Each save replaces that copy and leaves
the reference figure in `images/` unchanged.
