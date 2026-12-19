# Can eclipse times predict motion in old spectra?

[Timing search](free-period.md) · [Test plan](free-period-spectra-plan.md) · [Measurements](../results/free-period-lines.csv) · [Reproduce](reproduce.md#search-for-a-wider-orbit)

**The 899-day orbit for TIC 360951739 gave a smaller prediction error
than the 420-day orbit in 28 of 29 Gaia spectra.** Twenty-five spectra
predate the first TESS eclipse we measured. The longer orbit did better
in 24 of those 25.

For 10 February 2016 the 899-day model predicted motion toward us at
15.7 km/s. The 420-day model predicted motion away at 20.4 km/s.
Both speeds are relative to the system. That date gave the largest
difference in the scores.
The middle panel is a typical comparison. The right panel shows the
one win for the shorter orbit.

![Three observations of the middle calcium line and prediction errors for all 29 spectra](../figures/free-period-spectra.png)

## How to read the picture

The dots at the top are Gaia brightness samples at different wavelengths.
A dip marks light absorbed by calcium. Motion along our line of sight
shifts the wavelength of the dip. Lines from several stars can overlap.

If light has farther to travel, an eclipse arrives later. If that delay
grows by one second per day, the pair is moving away at about 3.47 km/s.
The slope of each timing curve therefore predicts a speed on every date.
The two periods fit many of the same eclipses and give very different
speeds between them.

We divided the spectra into six time intervals. Using five intervals,
we fitted two overlapping line shapes, the speed amplitude of one star
in the close pair, and a multiplier for the slow pattern. We used those
fits to predict the remaining interval. The short orbital phase and the
pair’s changing speed came from TESS. Only a local slope and offset for
each line were fitted to the omitted spectrum. We repeated this for
each interval without using Gaia’s sky orbit or catalogue velocities.

The lower panel scores all three calcium lines together. Each point
shows the percentage reduction in weighted squared error from switching
to 899 days. The three examples above are the highest, median and lowest
percentages, picked after scoring. Each upper panel shows the middle
line alone. The visit numbers distinguish observations on the same day.

## What changed the answer?

| TIC | Timing model vs rival | Smaller error by spectrum | By interval | Reduction in total squared error |
|---|---|---:|---:|---:|
| 360951739 | 912 vs 417 days, sine | 26/29 | 6/6 | 15.1% |
| 360951739 | 899 vs 420 days, ellipse | 28/29 | 6/6 | 17.4% |
| 289095474 | 749 vs 382 days, sine | 26/39 | 5/6 | 2.8% |
| 289095474 | 745 vs 375 days, ellipse | 20/39 | 5/6 | 1.9% |

For 360951739 the 899-day model also reduced error by **5.0%** against
a constant eclipse clock, **4.7%** when compared with setting the pair’s
wide velocity to zero and **18.1%** compared with reversing it. The last
two checks keep the same short phase and allow the other pattern to move.
Changing the wavelength window, the penalty on line shapes or the
broadening selection gave reductions of 14.4–21.9% against the 420-day
alternative. All six intervals favoured the longer period each time.

For 289095474 the difference between ellipses fell to 0.1% after keeping
valid widths and removing [three broad observations](spectra.md#the-three-visits-that-matter-most).
The constant clock edged out both. Its period from eclipse times is
repeatable. The spectra give weak evidence for this particular motion.

## How close is the speed?

After the [fixed comparison](free-period-spectra-plan.md) we let the
spectra [rescale the speeds](free-period-speed-check.md) without changing
the periods or phases. A value of +1 for the pair is the prediction.

| Model for 360951739 | Pair | Omitting one time interval | Other line pattern |
|---|---:|---:|---:|
| 899 days | +1.14 | +1.11 to +1.22 | −1.73 |
| 420 days | −0.11 | −0.51 to +0.08 | −0.06 |
| 912 days, sine | +0.90 | +0.85 to +1.06 | −1.51 |
| 417 days, sine | −0.23 | −0.56 to −0.005 | +0.14 |

The 899-day curve got the direction right. The best spectral fit wanted
14% more speed. The other pattern moved the opposite way. For the 420-day
curve both fitted motions were weak. Even allowing this freedom, the
899-day model reduced prediction error by 8.5% compared with 420 days.

These are retrospective tests of selected stars. They reuse spectra
from [earlier work](spectra.md), and the training sets overlap. The
28 wins describe a comparison between two models. They give no detection
probability. A circular inner orbit, stable line shapes and a particular
assignment of the blended light all enter the calculation. The [2012 RAVE
spectrum](../stereo/rave.md) remains a separate difficulty.

## Check a number

For each transit, sum `weight × (flux − prediction)²` across the rows in
[the line table](../results/free-period-lines.csv). The `ellipse` and
`ellipse-other` columns give predicted brightness on the observed
wavelength grid, including the fitted local background. These sums
reproduce the corresponding [per-transit scores](../results/free-period-spectra.csv)
for `variant = base`. For the total percentage, sum across transits
before taking the ratio.

[Prediction code](../src/eclipsetiming/free_spectra.py) · [Training fits and intervals](../results/free-period-folds.csv) · [Free multipliers](../results/free-period-speed.csv) · [Sources](sources.md)
