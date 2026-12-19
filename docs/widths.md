# What the absorption lines can tell us

[Morning notes](../MORNING.md) · [Prediction of the eclipses](spectra.md) · [The first tests](methods.md#motions-along-the-line-of-sight)

Two stars can contribute to one absorption line. When their projected
speeds differ, the line can get broader even if its middle barely moves.
If the brighter set of lines follows the outer star, a single measured
velocity may move in the opposite direction to the eclipsing pair.
This is one way to explain the [sign disagreement](intervals.md).
[Santerne et al.](https://arxiv.org/abs/1505.02663) discuss the complementary
information in widths and velocities of blends. We cannot separate the
physical contributions uniquely here.

![Two pairs of real spectra and the fitted widths of all transits](../figures/width.png)

The figure shows an exploratory check using TESS phases. It includes all
68 Gaia spectra with accepted velocities, including 11 with invalid
archive broadening. The two coloured traces in each row average the three
centred calcium lines in 20 km/s bins. Circles in the other panels are
Gaussian widths fitted in native pixels. The much stricter test
[using Gaia alone](spectra.md) came later.

## Which profile predicts a withheld spectrum?

For each line around 850.035, 854.444 and 866.452 nm, fit a smooth
absorption shape for every modelled component. Use fixed Gaussian
basis functions with centres from −180 to +180 km/s every 30 km/s and
sigma 30 km/s. The fitted coefficients can be negative. These are
empirical shapes with an arbitrary continuum. They do not give a
chemical abundance or a light fraction. The common velocity zero is
absorbed into the shapes.

- Use native samples within ±300 km/s. Weight by the inverse square of
  the median flux error in each transit, normalized to a common scale.
  Project out a constant and slope for each line and transit including
  test dates. A line with at most two samples carries zero weight.
- At each trial velocity law solve a linear fit with a unit penalty
  on the sum of squared coefficients. Optimize shifts from several
  starting points. The archive periodogram sets the short-frequency
  neighbourhood. Refine by up to half an inverse observing span. Each
  fit estimates its own phase. The search peak is selected on all
  dates. The omissions test transfer *conditional on this choice*.
- Divide the spectral baseline into six equal intervals. Fit to all
  but one interval and predict the omitted profile shapes. Compare
  the total weighted squared residual on withheld samples. A positive
  gain means lower error than the single moving spectrum.

| Model | TIC 360951739 | TIC 289095474 |
|---|---:|---:|
| Two visible members of the short orbit | ≈0% | −0.12% |
| One fast member and one slow component | **+4.41%** | **+1.51%** |
| Same, neglecting the delay in the short phase | +4.17% | +1.60% |
| Two fast members and a slow component | +1.87% | −0.24% |

The preferred fast-plus-slow model improves 5/6 and 4/6 date blocks.
One fast speed reaches the lower limit in the first row for
TIC 360951739. Fitting an additional profile is no guarantee of a
useful velocity. The earlier Fourier model of the entire wavelength
band did worse when given a slow component. The calcium regions,
methods and comparisons were chosen after examining these data.
None of the gains is a formal confidence level.

[Fit with free short clocks](../results/gaia-profiles.csv) · [Alternate component assignments](../results/component-check.csv)
· [Earlier TESS-phase fits](../results/line-templates.csv) and [folds](../results/line-blocks.csv)
· [After removing invalid widths at fixed TESS phase](../results/valid-templates.csv)
· [Basis and projection](../src/eclipsetiming/line_templates.py) · [Fast-pair comparison](../src/eclipsetiming/component_check.py)

## A separate measurement of the widths

Gaia’s [epoch parameter table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)
reports a broadening parameter called vbroad in km/s. It uses a rotational
kernel. Several effects can broaden a line. A large value by itself
does not establish fast rotation. Of 29 and 39 velocities, 27 and 30
have valid widths. The rest have invalidation code 16. Those transits
can have valid individual velocities. A different field, outlier_status,
marks unusual values of otherwise valid quantities.

In the Gaia-only test, calculate each withheld date block’s component
speeds from the spectra of the other dates. Fit an intercept and a
nonnegative slope predicting squared vbroad from squared speed
difference, using only valid measurements outside the block. Use
the same training fit for the speeds on both sides of the split.
The comparison uses the fast sine alone. This is a simple width
diagnostic. No identity between vbroad and a second moment is assumed.

| Model of speed difference | Gain on 27 widths | Gain on 30 widths |
|---|---:|---:|
| Add the relative wide motion | +89.2% | +64.5% |
| Reverse the wide motion | −37.1% | −4.7% |
| Add the wide motion, predicting width instead of squared width | +78.8% | +64.1% |

Each of the six blocks improves for both stars using the original
direction. The gains are fractions of the original sum of squared
errors. The width estimates and velocities use the same spectra.
With both training and scoring restricted to valid-width spectra the
first row becomes 89.1% and 65.7%. For TIC 289095474 the squared-width
gain changes to **−10.5%** if the three unusually broad transits are
also removed. See [the dates and what the flags mean](spectra.md#the-three-visits-that-matter-most).

[Predicted widths by transit](../results/profile-width-predictions.csv) ·
[Scores](../results/profile-broadening.csv) · [Flags](../data/derived/gaia-width.csv)
· [Dropping two](../results/trimmed-broadening.csv) · [Dropping three](../results/broad-widths.csv)

## What the earlier width checks measured

The initial test used u from the TESS short phase and v from Gaia
astrometry. For a mixture of two constant shapes with weights p and
1 − p, the extra variance is p(1 − p)(K u + D v)². Expanding this
gives a cross term proportional to u v. Its sign traces D when K is
positive. We measure a common Gaussian width with a separate continuum,
slope and depth for each line. A fitted width is only a proxy for the
variance of the mixture.

- Adding the cross term to a constant plus u² and v² reduces the blocked
  squared error of squared width by 80% and 52%. Centring the window
  on the reported velocity still gives a positive gain for the main
  window. For TIC 289095474 the fixed ±225 km/s window loses 4%, and
  the weakest line alone loses 8% in the main window.
- An alternate measurement uses the negative real cross product of
  Fourier coefficients of separate lines at the first frequency of
  the window. A pure translation of complete profiles cancels from
  this product. Finite windows and unrelated features interfere.
  For TIC 360951739, adding the cross term **loses 12%** at this
  frequency and gains 33% at the second. TIC 289095474 gains 11%
  and 4%. We retain both frequencies.
- The [matched pairs](../results/line-width-pairs.csv) differ by at
  most 0.085 in short velocity u, with |u| at least 0.45 in each visit.
  Their wide velocities differ by at least half the observed range in v.
  They were chosen by predicted separation, using an example mass
  and a speed fitted from the same spectra. Six of seven agree in
  Gaussian width. The remaining pair gives a difference of −12 km/s.
  The first Fourier measure agrees in all seven. Five pairs have
  two valid Gaia widths, all in the predicted order.
  [Archive comparison](../results/gaia-width-pairs.csv)
- Shift an empirical spectrum or two co-moving Gaussian components
  on the actual grid, retain missing samples and add independent
  noise with the archive uncertainties. In 64 noise draws per model
  neither translation produces a signed cross term as large as
  observed for either field. Two sets of moving Gaussians predict
  the right sign but give median cross terms of +186 and −214,
  against +279 and −517 measured. This is a material discrepancy.
  Reversing both long velocities reverses the sign. These are
  [limited simulations](../results/line-simulation-check.csv),
  without correlated instrument or stellar changes.

[Width variants](../results/line-width-check.csv) · [Fourier tests](../results/line-width.csv)
· [Matched visits and rank fits](../src/eclipsetiming/line_width.py)
· [Synthetic spectra](../src/eclipsetiming/line_simulation.py) · [Visit profiles](../results/line-powers.csv)

## What happened in other fields?

Apply the same Gaia-only fit to the ten other fields with extracted
spectra. Four show smaller total held-out residuals with one fast
and one slow component. A gain in one column does not imply that the
other column improves. These are selected systems. They cannot give
the false-positive rate of a survey.

| Field | Spectral gain over one shape | Valid widths | Squared-width gain over short motion |
|---|---:|---:|---:|
| TIC 350100733 | −1.13% | 30 | +5.3% |
| HD 108526 | +5.65% | 9 | +86.0% |
| HD 268852 | −0.76% | 17 | +3.8% |
| TIC 374017545 | −0.55% | 0 | — |
| TIC 302133881 | −1.14% | 27 | −22.5% |
| TIC 364112579 | −0.14% | 50 | 0.0% |
| CzeV968 | +5.16% | 15 | −3.3% |
| HP Aur | +2.91% | 1 | — |
| HD 80003 | −10.13% | 15 | +3.5% |
| V2031 Cyg | +1.17% | 23 | +0.1% |

**HP Aur** is a useful counterexample. Two fast profiles improve its
spectra by 7.71% over one profile and by 4.94% over a fast and a slow
one. Their speeds are 102.8 and 117.8 km/s. [Lacy et al., Table 3](https://arxiv.org/pdf/1310.3856#page=45)
give 104.87 and 123.66 km/s. The fit recovers the two scales approximately.
The formal uncertainties of the historical measurements are much smaller
than the discrepancies. This test gives no comparable precision. A third
visible component makes the prediction worse and reaches a parameter
limit. See the [pre-TESS timing test](hpaur.md).

**HD 108526** has only sixteen spectra and nine valid widths. Its
two-profile prediction improves the width errors in all five usable
time blocks. Set A to the spectroscopic value of −1.52 and fit the
short clock to the four usable TESS sector medians. A [SuperWASP check](../results/profile-wasp.csv)
finds the corrected eclipse roughly one minute before that prediction
over 21 nights. The constant-period prediction is fifteen minutes
early. Using all 23 qualifying raw nights changes the advantage.
The two-profile clock is five minutes late and the one-profile clock
is only 1.5 minutes early. Omitting each TESS sector in turn on the
corrected sample puts the discrepancy for the two-profile clock between
0.5 and 5 minutes. The earlier timing-only version ranges from 15.5
minutes early in the data to 17.5 minutes late. Three observing seasons
give little leverage. [Original comparison](../figures/wasp.png).

**RAVE in TIC 360951739** still favours a single shape. Shift the empirical
profiles from Gaia to the exposure interval on 27 May 2012. Average
over the reported span, blur to the RAVE resolution, and allow a common
wavelength registration and individual line depths and continua.
The weighted residual sums are 44.8 for one profile and 65.8 for two
at ±225 km/s. Most of the difference comes from the weakest line.
[Alternate resolutions and windows](../results/profile-rave.csv) ·
[Original Gaussian check](../results/rave-shapes.csv)

[Comparison table](../results/comparison-tests.csv) · [Methods](../src/eclipsetiming/comparison_profiles.py)
· [Alternate histories](../src/eclipsetiming/profile_archives.py)
· [Period search and velocity fits](../results/comparison-profiles.csv)
· [Fold scores](../results/comparison-broadening.csv) · [Model comparison](../results/component-check.csv)
