# A bright band moves past the eclipse

[Morning notes](../MORNING.md) · [Step through the actual exposures](../docs/reproduce.md#offline-viewers) · [Kepler timing test](k2.md) · [Brightenings](flash.md)

**Read one column from the bottom up.** It covers one 33-hour
turn of the pair. Each little rectangle is a Kepler exposure. A
narrow dip repeats near zero, where the deeper eclipse happens.
A much broader band of light moves past it over the course of the
observing run. The white circle marks the [July brightening](flash.md).

![Kepler exposures in order by orbit, with a broad bright stripe drifting across the eclipse](../figures/hi-orbits.png)

**This matters for timing.** When the light outside eclipse is
rising, the deeper eclipse tends to look early. When it is falling,
the eclipse tends to look late. A dark patch on one of the stars
could change both the light outside eclipse and the shape of the
dip. We have a correlation and some predictive power. The data
leave its cause open.

## How far does the band move?

I fitted a broad wave to each of the 58 well-covered orbits in
the 2017 run. The crest of the first harmonic starts about **4 hours
after** the predicted eclipse, reaches **7 hours after** and ends
about **2 hours before**. Its semi-amplitude grows from 1.3% to 3.8%
of the measured light. These numbers describe a fitted wave. The
brightest individual point can fall somewhere else.

One steady sinusoid fitted across the run gives a period 11.2 minutes
shorter than the orbit. That number is a poor description of either half.

| Observations | Wave period in hours | Difference from the orbit |
|---|---:|---:|
| K2, first half | 32.98 | 4 min longer |
| K2, second half | 32.69 | 14 min shorter |
| K2, all | 32.73 | 11 min shorter |
| TESS 45 | 31.07 | 111 min shorter |
| TESS 46 | 33.40 | 29 min longer |
| TESS 72 | 32.82 | 5 min shorter |

In the first TESS visit this component all but disappears for some
orbits. Its phase is poorly defined there. Forcing the full K2
frequency into any TESS visit fits worse than fixing the frequency to
the orbital one, even with a fresh amplitude and phase for each visit.
During the 79.6 days of K2 observations the two fitted frequencies
drift apart by only one third of a turn.

A more flexible model with one fixed and one moving wave does better
in K2. The following numbers are scatter in the omitted half of
the run, as a percentage of the measured light. Each row fits the
same nuisance terms to the omitted observations. The wave itself
is set entirely by the other half.

| Wave used for prediction | First half predicts second | Second predicts first |
|---|---:|---:|
| No first harmonic | 1.84% | 1.40% |
| At the orbital period | 1.64% | 1.29% |
| One freely fitted period | 1.90% | 1.53% |
| Fixed and moving components | 1.36% | 1.14% |

Even the two-component model changes its preferred period difference
from 30 minutes to 15 minutes between halves. I would leave the
stellar rotation period unassigned.

The direct fit uses 2,549 K2 measurements. I excluded points closer
than 0.065 cycle to either eclipse and an interval from an hour before
to four hours after each selected brightening. The nuisance terms are
a constant, a trend, and fixed sine and cosine components at twice
and three times the orbital frequency. I searched within 8% of the
orbital frequency. Changing the mask gives a difference of 10 to 15
minutes for one wave over the full run. Correcting the flux for
telescope roll gives 11.4 minutes. Artificial 2% sine waves at the
orbital frequency, added to the residuals of the two-wave fit with
the same sampling, return within 1.8 minutes of the input period
for four starting phases. This checks the effect of gaps in that
particular experiment.

## Measuring two things from separate points

![Two extreme examples, all eclipse timings against the inferred slope and a test on six omitted groups](../figures/hi-wave.png)

The top examples are the steepest fitted rise and fall, selected by
the coloured points alone. I used only the dark points in the shaded
band to time each eclipse. The dashed lines show a robust fit with
three harmonics to the light **0.11 to 0.39 cycle on either side** of
each expected primary eclipse. The timing window extends just 0.10
cycle in each direction. Every selected eclipse has data on both
sides and no exposure belongs to both fits for that eclipse.

The **56** well-sampled deeper eclipses are timed against the
[velocity prediction](k2.md) fixed before looking at the K2 light
curve. That prediction shifts only 13 seconds across the run. The
measured centres vary by about **eight minutes** from earliest to
latest relative to the reference period.

- The rank correlation between the slope and the time error is
  **−0.80**. With two or four harmonics it is −0.81 or −0.82.
  The simple difference between median light on opposite sides
  gives −0.76. Rolling the slope series through all 56 possible
  alignments, only the original gives so large an absolute rank
  correlation. The slow changes, irregular gaps and choice of test
  after seeing the data prevent interpreting that count as a
  discovery significance.
- The relation is mostly slow. Remove a linear trend from each
  series and the correlation is −0.81. Compare changes between
  consecutive orbits and it falls to −0.33 across 53 pairs.
- Refit synthetic symmetric 3.2% eclipses on the estimated wave at
  the actual timestamps. Their timing scatter is **33 seconds**.
  With the symmetrized TESS eclipse shape it is **46 seconds**.
  The real scatter is **130 seconds**. Subtracting the fitted wave
  from the data leaves **113 seconds** and a correlation of −0.65.
  Smooth changes in the baseline explain only part of what we see.
- Artificial dips a quarter of an orbit either side give correlations
  of −0.20 and −0.21. The changing light is centred near the bright
  image in K2, with offsets sensitive to the pointing fit. The
  fourth-order correction gives 0.03 pixel over the full run and
  0.11 pixel in the first half. The component stars remain unresolved.

## Can the slope help predict an eclipse that was left out?

I held out six consecutive groups in turn, excluding an extra two
orbits from training on either side. Both versions know the date
and the velocity prediction. The extra version also knows the slope
from the surrounding light. The slope uses measurements on both
sides, so this is a retrospective prediction. I tested the timing
and the fit to the original 661 measurements in the eclipse windows.

| How the training times were used | Timing RMS before → with slope | Light curve RMS, parts per million |
|---|---:|---:|
| One offset for the run | 157 → 112 s | 1,060 → 947 |
| A smooth trend with date | 107 → 85 s | 939 → 892 |
| Interpolate between neighbouring dates | 103 → 105 s | 928 → 944 |
| Model the two coordinates of pointing | 150 → 161 s | 1,034 → 1,098 |

For the smooth trend, **five of six groups** improve in both tests.
The RMS timing error decreases for all twelve choices of smoothing
length and noise, though one gives larger brightness errors.
Removing five orbits that overlap possible brightenings leaves
109 → 88 seconds. The middle four groups also improve with straight
interpolation, but predictions at the two ends get worse. The slope
lies outside the training range in 15 of 56 predictions, including
eight of the last nine. Holding out only one eclipse at a time with
no extra gap gives just 45 → 44 seconds for the smooth model.

The smooth calculation uses a Matérn 3/2 covariance with length
seven orbits and a noise-to-signal ratio of 0.5. Sensitivity tests
use lengths of 3, 7, 14 and 28 orbits and ratios of 0.25, 0.5 and 1.
The training data set the intercept and any slope coefficient. All
comparisons reuse the same light curve.

## What this changes

**No timing correction has been applied.** In TESS sectors 45 and
46, adding the slope makes predictions worse. Sector 72 has a strong
correlation but much of it follows the date. The average of the
two neighbouring shallow times gives a rank correlation of only
+0.14 with the deeper time in K2. The averages scatter by 568 seconds
in 48 pairs, against 129 seconds for the deeper time. They are too
noisy to decide whether the small shifts are shared. The two kinds
of eclipse can respond differently to a changing surface, as in
other binaries studied by [Tran et al.](https://arxiv.org/abs/1305.4639)
and [Balaji et al.](https://arxiv.org/abs/1412.8101).

For the [three-season check](three.md), requiring both flanks leaves
56, 30 and 13 deeper times. On this subset the 2021 season falls
120 seconds early relative to a straight line from 2017 to 2023.
Subtracting the three-harmonic wave gives 107 seconds early. Vary
the number of harmonics and the roll correction and it remains
87–108 seconds early. The changing light is a source of uncertainty
worth keeping in the error budget.

[Measured harmonics](../results/hi-drift-cycles.csv) · [Periods and transfer](../results/hi-drift-fits.csv) · [Frequency scans](../results/hi-drift-scan.csv) · [Injections](../results/hi-drift-injection.csv)

[Individual measurements](../results/hi-wave-measurements.csv) · [Fits](../results/hi-wave-fits.csv) · [Tests by group](../results/hi-wave-cv.csv) · [Predictions](../results/hi-wave-forecasts.csv) · [Consecutive orbits](../results/hi-wave-steps.csv)

[Date controls](../results/hi-wave-dates.csv) · [Each held eclipse](../results/hi-wave-held.csv) · [Positions](../results/hi-wave-source.csv) · [Deep and shallow times](../results/hi-wave-pairs.csv) · [Paired test](../results/hi-wave-correlation.csv) · [Three seasons](../results/hi-wave-three.csv) · [Test order](README.md#is-the-2017-timing-drift-related-to-the-changing-light-curve)
