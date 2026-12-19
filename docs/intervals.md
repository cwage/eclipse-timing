# Can the speed of a star predict the gaps between eclipses?

[Morning notes](../MORNING.md) · [How the clocks were measured](methods.md) · [Mass and velocity interpretation](physical.md) · [Full figure](../figures/intervals.png)

Yes, in some of these fields. The clearest agreement is **TIC 364112579**.
The clearest disagreement is **TIC 289095474**. That contrast is useful
because an unresolved system has several sources of light. A published
radial velocity may track a mixture of their absorption lines.

The [subsequent spectral test](spectra.md) allows two moving shapes
in the calcium lines. It recovers the timing direction for TIC 289095474,
with [three unusually influential visits](../figures/three-visits.png).
Here we test the velocities published for a single component.

![Timing residuals and the changing intervals within TESS sectors for three stars](../figures/intervals.png)

The upper row shows when each deep eclipse arrives on average during
a TESS visit. The lower row discards that average and measures how much
the time between successive deep eclipses changes *within* the visit.
Each dot is a sector. The horizontal coordinate is the fraction of the
wide orbit since periastron. For a fixed underlying period, the gaps grow
longer as the system moves away and shorter as it approaches.

One way to read the middle panel is to follow the dark dots near the
right of both rows. Over those visits the eclipses are still early,
but the gap between them is **longer** than usual. The delay is climbing.
The dots follow the green curve. The orange curve uses the velocity
of a blended spectrum. It predicts the opposite change.

## Which measurements entered which prediction?

For the primary timing result, Gaia supplies the shape of the orbit in
space and the TESS eclipse times set one signed multiplier, A. In the new
test the multiplier comes entirely from Gaia. Fit these components to
each series of valid Gaia DR4 velocities with a matching uncontaminated
spectrum.

- A constant speed and a sine and cosine for the short period. Start
  at the strongest Lomb–Scargle peak between 0.1 and 10 cycles per day.
  Refine by at most half the inverse span in frequency.
- The velocity corresponding to the derivative of the Gaia astrometric
  orbit, times A. For the next iteration, evaluate the short sinusoid
  at times corrected by the current estimate of the travel delay. Stop
  at a change under one part in a million in A or 20 steps. The
  short-period fit, the sign and the scale need no TESS flux or timings.
- Repeat using velocities from the calcium lines and using a second
  short harmonic. Omit each sixth of the velocity baseline once,
  keeping the original frequency search interval.

Given that predicted delay, fit only a period and a reference time to
the TESS sector medians. Withhold one season at a time. A gap longer
than 85 days separates seasons. Evaluate deep and shallow eclipses
separately. Use the original four timing datasets where they overlap the
survey. The target list, the event windows and the cycle counts were
already known. These are retrospective tests. In particular, the
objects were selected in part because of their Gaia velocities.

| TIC | Sectors / seasons | A from velocities | A from deep times | Deep error in s, constant → Gaia | Shallow error in s, constant → Gaia |
|---|---:|---:|---:|---:|---:|
| 360951739 | 8 / 5 | +1.54 | +2.36 | 371 → 131 | 383 → 146 |
| 289095474 | 11 / 7 | +0.66 | −1.42 | 226 → 330 | 254 → 358 |
| 364112579 | 10 / 5 | +0.92 | +0.93 | **58.9 → 6.5** | **58.5 → 16.7** |
| 302133881 | 12 / 5 | +1.14 | +1.10 | 189 → 18 | 198 → 64 |
| 12799122 | 9 / 5 | −0.56 | −0.47 | 16 → 10 | 39 → 30 |
| 367106469 | 4 / 4 | −1.22 | −0.92 | 382 → 130 | 367 → 152 |
| 461772368 | 7 / 4 | +1.44 | +1.07 | 81 → 26 | 139 → 71 |
| 14207118 | 6 / 4 | −0.33 | −1.41 | 81 → 62 | 103 → 116 |
| 30407196 | 41 / 4 | −1.65 | −1.02 | 61 → 45 | 134 → 141 |

Errors are RMS values for held-out sector medians. The fitted A from deep
eclipse times is shown for comparison. Both error columns use the A from
velocities. Three fields had fewer than four seasons and were left unscored,
TIC 350100733, 135422623 and 374017545. HP Aur (367106469) has a better
measurement with a [different procedure](hpaur.md) for its deep eclipses.

For [TIC 302133881](survey.md) the earlier 35 s result uses a published
two-orbit solution, including its own outer period and phase. The 18 s
result here combines the Gaia astrometric shape with a velocity fit we
made. They use the same Gaia transit spectra.

For [TIC 364112579](roberts.md), 55 velocities predict a projected
semimajor axis of 59.1 light seconds. The scale ranges from +0.80 to
+1.04 across velocity block omissions. The calcium series gives +0.98.
All ten deep and nine of ten shallow sector medians benefit from
using the signed velocity scale in place of a constant-period clock.
All five withheld seasons improve for both eclipses.

For **TIC 289095474**, using this velocity scale makes all eleven deep
predictions worse. All six block omissions keep the positive sign, as
do the calcium fits. The astrometric node ambiguity can flip both
coefficients together. It cannot remove a disagreement in their relative
sign. The sign is evidence against interpreting the single velocity as
the motion of the eclipsing pair. See the [line-profile tests](methods.md#motions-along-the-line-of-sight).

[Velocity fits and variants](../results/velocity-coefficients.csv) · [All 12 objects](../results/velocity-timing.csv) · [Individual sectors](../results/velocity-sectors.csv) · [Calculation](../src/eclipsetiming/velocity_clock.py)

## An independent feature of the same light curves

A light-travel delay D has a slope of v/c. If the intrinsic period is
P seconds, a slowly changing distance stretches each interval by
approximately P × v/c. A recession speed of 16 km/s would stretch
the 20.58-hour gaps of TIC 289095474 by just under four seconds each.

In each sector we take the median slope between all pairs of eclipse
timing residuals of the same type, using the nominal clock for the
horizontal axis. This avoids using noisy measured times on both axes.
Require eight events spanning ten days, skipping fits at the search
limits. Compute the model slope in exactly the same way on the same
dates. Multiply the slope by c to express it as an equivalent speed.
This is a measurement of spacing, with an arbitrary zero point until
the intrinsic period is known.

Compare three models for the slopes. Each learns a constant zero point
from the other seasons. The second adds the prediction fixed by velocities.
The third sets A using only the other seasons' sector timing medians.
The table gives RMS error in **km/s**, for the deep events in the direct
apertures. The smooth curves in the figure show instantaneous values
and use the full fitted period for a shared zero point. All numerical
tests use the actual finite observing intervals and held-out zero points.

| TIC | One constant | Gaia velocity scale | Scale from other seasons’ eclipse times | A from spacing alone |
|---|---:|---:|---:|---:|
| 360951739 | 8.60 | 2.92 | 2.93 | +1.92 |
| 289095474 | 13.69 | 19.10 | **4.18** | **−1.53** |
| 364112579 | 8.04 | **2.24** | 2.39 | +1.10 |
| 302133881 | 7.04 | 3.01 | 3.00 | +1.07 |

The shallow spacing estimates are noisier. For TIC 289095474 the timing
prediction reduces their error from 22.70 to 13.41 km/s. For TIC 360951739
the change is just 33.13 to 31.68 km/s, and the sign of the locally fitted
coefficient is unstable. We keep that distinction in the results.

### Stress tests

- The deep-event spacing coefficient for TIC 289095474 ranges from −1.66
  to −1.40 when leaving out a season. Both TESS-SPOC flux columns give
  −1.47. Subtracting the [24.31-hour variation](variation.md) with
  either global or sector-specific amplitude gives −1.53. Ordinary
  least squares in the custom aperture gives −1.73.
- For TIC 360951739 the two pipeline variants give +2.54 and +2.33
  using TESS-SPOC until S66 and recalculated QLP in S93 and S100.
  The agreement between reductions is limited by shared images.
- We also used [artificial eclipses](../results/artificial-events.csv)
  a quarter cycle either side of the real ones. With no delay, the
  estimated spacing coefficients were +0.73 and +0.19 for 360951739
  and +0.53 and +0.10 for 289095474. Positive and negative injections
  recover their signs but can miss the coefficients appreciably.
  **The local spacing measurement can be biased.** Its role is a
  check on direction and timing. Use the full sequence for scale.

[All speed comparisons](../results/speed.csv) · [Sector measurements](../results/speed-sectors.csv) · [Pipeline, wave and injection results](../results/speed-checks.csv) · [Method](../src/eclipsetiming/speed.py)
