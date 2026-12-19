# A two-minute check using three dates

[Morning notes](../MORNING.md) · [Kepler measurements](k2.md) · [Observing plan](README.md)

**The 2021 eclipses came about two minutes early.** Use Kepler in
2017 and TESS in 2023 to set a constant period. This leaves 2021
for a test. The median came **122 seconds early**. With light travel
time inferred from Gaia’s orbit and all 31 catalogue velocities, the
prediction was **133 seconds early**.

![Three timing measurements and the predicted effect of omitting Gaia dates](../figures/hi-three.png)

The first and last dots sit on both lines by construction. The
curve between them is a prediction. There is one middle measurement.
Removing the last six velocities flips the prediction to 16 seconds
late. The measured time still comes from the light alone.

## Why this is useful

If we started a clock a minute late, that would move all three points
together. If the period was a little off, its error would accumulate
evenly with the number of turns. Either way the middle dot would
still be on the line between the other two. Its departure from that
line measures a change in the timing.

| Observing season | Deep eclipses | Representative cycle | Median arrival relative to reference |
|---|---:|---:|---:|
| K2 in 2017 | 56 | −1161.5 | +499.49 s |
| TESS 45 and 46 in 2021 | 33 | 12 | −7.63 s |
| TESS 72 in 2023 | 14 | 536.5 | −57.26 s |

Each row uses the median cycle number and the median timing offset.
Half-integer entries here come from even numbers of deep eclipses.
The straight line gives +114.72 s in 2021. The difference from
−7.63 s is −122.35 s. The same data give the [K2 forecast test](k2.md)
when the roles of the visits change. Counting the two versions as
independent evidence would overstate the case.

A quadratic can also run through the three points perfectly. The
measurement alone cannot tell us why this happened. A change in the
short orbit, a changing light path and a changing shape of the
eclipse are all possible contributors.

## How much could the result move?

- **Choice of measurements.** All 90 combinations of ten full K2
  reductions and nine choices for TESS put the 2021 season 91–141
  seconds early. Using just half of K2 in additional checks extends
  the range to 77–141 s. These are repeated reductions of the same
  observations.
- **Sampling.** I drew blocks of five K2 eclipses and two TESS
  eclipses with replacement within each season. The middle 95% of
  20,000 resampled values were 75–146 s early. Larger blocks of
  15 and seven gave 63–145 s. This cannot capture errors common to
  a whole season. A constant clock would have to miss at least one
  of the three medians by 61 s or more, even with its period and
  start time free.
- **Reference period.** The straight-line subtraction cancels changes
  of constant period for the three fixed representative points.
  Recomputing medians can reorder individual eclipses. [Changing the
  period](../results/hi-three-epoch.csv) by up to ±1.5 s before taking
  medians gives 120–128 s early. Changing the assumed cycle count by
  one turn would require a different period by about 101 or 226 s
  in the two intervals. Within each of these observing runs the
  [estimated period](../results/hi-three-drift.csv) differed by at
  most 5.5 s from the reference. The 1980s are a separate question.
- **Gaia.** At a fixed velocity scale, drawing the seven relevant
  orbital parameters with their catalogue covariance gives a central
  95% range of 87–171 s early for the prediction. Repeating the
  velocity fit without one group of dates at a time gives anything
  from 231 s early to 16 s late. The calcium-line estimate from all
  dates gives 193 s early. The velocity uncertainty matters.

If the change is entirely due to light travel on the orbit measured
by Gaia, the three dates imply a projected semimajor axis of about
137 light seconds and a velocity semiamplitude of about 1.84 km/s.
This is a conditional calculation. With one measurement of curvature
there is no separate test left for the assumed shape of that orbit.

[Three-date calculations](../src/eclipsetiming/hi_leverage.py) ·
[Measurement choices](../results/hi-three-reductions.csv) ·
[Velocity omissions](../results/hi-three-omissions.csv) ·
[Resampling](../results/hi-three-sampling.csv) ·
[Omitting TESS visits](../results/hi-three-sensitivity.csv) ·
[Predictions for STEREO made from these three dates](../results/hi-transfer-expected.csv)
