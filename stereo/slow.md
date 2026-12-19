# Does the slower motion have the right period?

[The iron feature](absorption.md) · [Test order](absorption-plan.md) · [Earlier calcium analysis](../docs/spectra.md) · [Morning notes](../MORNING.md)

**For TIC 360951739 the weaker features move in the predicted
direction and pick out a period close to the 895 days measured on
the sky.** I would take the slow spectrum seriously. The stars
still overlap in these data. There is no secure mass measurement
for any component.

For TIC 289095474 the velocity changes at other wavelengths are
too ambiguous to confirm the result from the calcium lines. The
strong TESS result for that field concerns the change in the
eclipse times themselves.

## The slow velocity

The calcium fit gives three numbers. K is the fast star’s projected
orbital speed amplitude in km/s. A and B multiply the velocity
of the centre of light from Gaia’s sky orbit. The broad pattern
travels at the speed from the short orbit plus A times this
velocity. The narrow pattern travels at B times this velocity.
Both share a constant velocity. The signs use the same choice of
orbit node throughout. Opposite signs mean opposite long-term motion.

| TIC 360951739 | K, km/s | A | B |
|---|---:|---:|---:|
| Original calcium result | 53.8 | +2.64 | −4.33 |
| TESS eclipse timing and Gaia sky orbit | | +2.36 | |
| Other wavelengths, short phase set by TESS | 52.6 | +2.78 | −4.68 |
| [Separate velocity origins](../results/hi-slow-fit.csv) | 52.0 | +2.68 | −4.63 |

The third row only takes the **phase** of the inner orbit from the
[TESS clock](../results/timing.csv) corrected for the changing light
time. It fits K, A, B and the common velocity, widths and strengths
using the other wavelengths. It does not use the calcium speed
estimates as constraints. The fit assumes a circular short orbit,
a common stellar atmosphere template, constant strengths, and the
published geometry of the long orbit. Both widths are nuisance
parameters. In particular, the slow width reaches the lower limit
of 2 km/s. No rotation measurement is implied.

* In the [fixed-shape scan](../results/hi-slow-scans.csv) the fast
  motion comes from calcium and widths from the full spectrum. The
  maximum outside calcium is at B = −4.50, implying a 44.8 km/s
  range on the observation dates. Calcium predicts 43.1. Omitting
  one time interval at a time gives −4.625 to −4.000 on this grid.
* A nearly stationary, very strong line can imitate motion when
  the mean spectrum has been removed. Here B = −0.001 reduces
  the weighted squared error by 35.9 against the fast profile alone.
  B = −4.33 reduces it by 59.4. A component moving the opposite way
  at +4.33 gets zero weight. The [full curves](../results/hi-slow-curves.csv)
  show why this distinction matters in the second field.
* In the fit with TESS phases and free velocities, removing each
  date block gives B between −4.84 and −4.18. Removing each of four
  wavelength intervals gives −5.39 to −4.22. Varying the temperatures
  or abundance gives −4.87 to −4.46. The different fits all use the
  same original observations.
* TIC 289095474 is a counterexample. The preferred speed in the
  fixed-shape scan is nearly zero with an implausible line strength.
  Flexible widths and strengths give unstable solutions. The
  1.64 from calcium is poorly constrained by the remaining wavelengths.

## Do the dates matter?

For these controls I used the widths and common velocity fitted
to **calcium alone** and the original fast curve. I allowed only
the two nonnegative strengths to vary at the other wavelengths.
All scores below are decreases in weighted squared error from
the fast template alone. They share a baseline within each test.

* In TIC 360951739, the original 29 visits in 25 date groups give
  **56.45**. I exchanged whole groups with the same number of
  transits. The best of 20,000 shuffled sets gave 32.56. I also
  changed the signs of residual spectra around the fast model
  in groups, keeping the times. The best of 20,000 gave 35.88.
  Neither test matched the data, including a repeat dropping the
  entire region past the last calcium line. The [details](../results/hi-slow-dates.csv)
  give both stars, each interval and each omission.
* [Phase trials](../results/hi-slow-phase.csv) with a 0.0625 km/s
  velocity grid peak within 0.002 cycle of the prediction.
  A one-year sine wave with the same velocity amplitude, choosing
  its best phase, gives 6.04. A scaled version of Earth’s velocity
  along this direction, with either sign, gives at most 0.23.
  It is a check for a signature fixed near the observer. Gaia has
  its own motion about the Sun.
* The residual and date tests depend on an assumed model, substantial
  choices already informed by the spectra, and an assumption that
  dates can be exchanged or residuals flipped. Other periods and
  targets were examined. A frequency of zero matches in these
  simulations cannot be converted to a probability of a triple.

## Remove the period constraint

I scanned 1,201 frequencies equally spaced between one cycle in
3,000 days and one in 100, with 64 phases. I searched the strongest
local peaks more finely. I tried a sine with a 20 km/s amplitude
and the eccentric shape from Gaia with the calcium amplitude.
I held the reference wavelength, broadening and atmosphere fixed.
I kept only the time-varying part of each spectrum. Here are the
best periods in days using those amplitudes for TIC 360951739.

| Treatment of broad pattern | Sine | Eccentric | Sine dropping reddest interval | Eccentric dropping reddest interval |
|---|---:|---:|---:|---:|
| Fitted strength on calcium velocity curve | 883 | 886 | 878 | 892 |
| Fitted strength on 55 km/s sine phased by TESS, no long shift | 883 | 882 | 879 | 891 |
| Leave broad pattern in data | 890 | 907 | 886 | 909 |

With no correction for the fast star, freeing the amplitude near
the best sine gives **890 days and 19.6 km/s**. The two shapes
have similar scores. Less than two cycles are covered and the
models share templates and data. The differences of a few days
do not justify a more precise orbit. The point is the agreement
with a prediction made from a different observable.

The same search on TIC 289095474 gives a 634-day sine with no
broad correction and a 649-day sine with calcium velocities.
The latter correction gives 1,382 days with the eccentric shape.
These are poorly constrained fits. I would keep the original
744-day astrometric period as a comparison only.

[Period scans](../results/hi-slow-period.csv) · [Local maxima and free amplitudes](../results/hi-slow-peaks.csv)
· [Calculation](../src/eclipsetiming/hi_slow_period.py)

## What still disagrees

On 27 May 2012, [RAVE](../docs/widths.md) observed TIC 360951739.
A comparison using the calcium profiles trained on Gaia gives
weighted squared errors of 44.8 for one shape and 65.8 for two
within ±225 km/s. Two strong lines and a third weaker one can
weight the stars differently from the rest of the spectrum.
The original [results for all windows](../results/profile-rave.csv)
are retained. [Kovalev’s double-line candidate and the new tests](rave.md)
explain why a detection of two patterns can coexist with a
disagreement about their separation. The [physical interpretation](../docs/inner.md)
remains conditional on which component produces which lines.
