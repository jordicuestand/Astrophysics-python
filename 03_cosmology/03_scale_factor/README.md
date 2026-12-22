# How the scale factor changes with time

When did cosmic expansion start accelerating in the model used in the
[H(a) experiment](../02_lcdm_expansion/README.MD)? This experiment puts
the scale factor and its rate of change on a common time axis.

See Chapter 8, printed pages 249–250 (PDF pages 244–245), and appendix
A9.4, printed pages 333–334 (PDF pages 325–326). The appendix illustrates
the exponential solution for constant H.

## Run the experiment

Use Python 3, NumPy, SciPy and Matplotlib. Follow the [setup instructions](../../README.md)
and run this command from the repository root.

```text
python 03_cosmology/03_scale_factor/scale_factor.py
```

Inside the experiment folder, run `python scale_factor.py`.
The [script](scale_factor.py) starts with these settings.

```python
H0 = 70.0
Omega_r = 0.00009
Omega_m = 0.30
Omega_lambda = 0.69991
a_min = 0.1
a_max = 2.0
n_points = 501
save_figure = False
```

**Today is t = 0 and a = 1.** Negative times are in the past and
positive times in the future. One Gyr is a billion years. This choice
of origin also works for a universe with only a cosmological constant,
in which $a$ tends to zero only as $t$ tends to minus infinity.

![Scale factor and its rate of change, with the onset of acceleration marked in both panels](images/scale_factor_example.png)

| Event in the reference model | Scale factor | Time relative to today |
|---|---:|---:|
| Start of the plotted interval | 0.1 | −12.92622 Gyr |
| Onset of acceleration | 0.598634 | −6.13389 Gyr |
| Today | 1 | 0 Gyr |
| Distances following the expansion double from today | 2 | +10.68234 Gyr |

The first point is the user-selected start of the graph. The computed
time span depends on the chosen densities and Hubble constant.

## How to read the two panels

On the left, the slope of $a(t)$ initially decreases and then increases.
The right panel plots this slope in units of $H_0$. Its minimum (red dot)
marks the change from deceleration to acceleration. The Hubble parameter
$H=\dot a/a$ can keep falling throughout this change. This distinction
explains the U-shaped curve discussed in the [guide to figure 94](../02_lcdm_expansion/README.MD).

The transition occurs when $2\Omega_\Lambda a^4-\Omega_m a-2\Omega_r=0$.
The program finds a root when the sign changes inside the interval.
Matter and dark energy reach equal density later, at $a\approx0.75398$.

## From H(a) to a(t)

For an expanding, spatially flat universe the Friedmann equation gives

$$
E(a)=\frac{H(a)}{H_0}
=\sqrt{\frac{\Omega_r}{a^4}+\frac{\Omega_m}{a^3}+\Omega_\Lambda}.
$$

Since $\dot a=aH$, the time elapsed since today is

$$
t(a)=\frac{1}{H_0}\int_1^a\frac{da'}{a'E(a')}
=\frac{1}{H_0}\int_0^{\ln a}\frac{du}{E(e^u)}.
$$

The second form uses $u=\ln a$. The program converts $1/H_0$ to Gyr
and uses SciPy's adaptive quadrature for each scale factor. On the
expanding branch time increases with $a$, so plotting each pair
$(t(a),a)$ gives $a(t)$. The grid includes today and the acceleration
transition whenever they occur inside the interval.

## Check the limiting cases

Write $\tau=H_0t$ with consistent units. For the default $H_0$,
$\tau=t/(13.96846\ \mathrm{Gyr})$. Set the three densities together
and compare with these [solutions of the Friedmann equation](https://ned.ipac.caltech.edu/level5/March19/Wise/paper.pdf#page=3)
shifted to give $a(0)=1$.

| Model | Ωᵣ, Ωₘ, ΩΛ | Scale factor | Time to reach a = 2 |
|---|---|---|---:|
| Radiation only | 1, 0, 0 | $\sqrt{1+2\tau}$ | 20.953 Gyr |
| Matter only | 0, 1, 0 | $(1+3\tau/2)^{2/3}$ | 17.027 Gyr |
| Cosmological constant only | 0, 0, 1 | $e^\tau$ | 9.682 Gyr |

1. Compare the slopes in the three models. Which one grows steeper
   throughout the plot?
2. Restore the reference densities and double `H0`. The time intervals
   halve while the transition occurs at the same scale factor.
3. Set `a_min = 1.1` to examine only the future. The origin of the time
   axis stays fixed at today, even when today lies outside the plot.

Choose a positive finite `H0` in km/s/Mpc, non-negative density parameters
summing to one within $10^{-10}$, finite bounds with `0 < a_min < a_max`
and an integer `n_points` of at least two. Very early epochs can become
indistinguishable in time at floating-point precision. This simplified
model omits curvature, changes in the radiation content and evolving dark
energy. It follows only the expanding branch.

Set `save_figure = True` to save `output/scale_factor.png` in this experiment's
folder. Repeating the save replaces your output and leaves the reference
figure in `images/` unchanged.
