# Do three seasons predict the later eclipses?

[Morning notes](../MORNING.md) · [Explore the exposures](reproduce.md#offline-viewers) · [Data sources](sources.md) · [Order of the tests](decisions.md#rebuilding-the-clocks-with-early-photometry-only)

Use early TESS measurements to set an orbital period and a starting
time for each star. Take the changing light travel time from Gaia.
Hold those predictions fixed for every later TESS observation.
How close do they come?

![Two single eclipses above all nine later visits](../figures/early.png)

**One point in either top panel is one exposure.** The images are in
the [local viewer](reproduce.md#offline-viewers). The two examples use the second
of the two middle eclipses in the visits with the largest absolute
median shift predicted by the two-profile model for each star. The
viewer opens to the same event when each star is selected. Choosing
these two for display exaggerates the difference in a typical visit.
The lower panel includes every later visit.

## What was fixed?

| Target | Training sectors | Training dips | Later sectors | Later dips |
|---|---|---:|---|---:|
| TIC 360951739 | 11, 12, 38, 39, 65, 66 | 103 | 93, 100 | 32 |
| TIC 289095474 | 18, 19, 25, 52 | 96 | 58, 59, 73, 78, 79, 85, 86 | 149 |

There are three training seasons in each row, with a gap above 85 days
between seasons. The last scored eclipses are about 974 and 920 days
after the end of training, respectively. This is a retrospective test.
We knew the targets, the aperture cuts and the earlier results when
we chose the comparison. The test does not estimate discovery significance.

1. Start at the strongest period in the archived single-velocity search
   using Gaia alone. Fold the first TESS visit at this approximate
   period. Pick the minimum of 80 median brightness bins with at least
   three data points each. This supplies a starting phase.
2. Fit a symmetric trapezoid to the deep eclipse in each training
   sector. Use the medians of the flat half-widths and ingress durations
   for the common shape. Average the template over the observed cadence.
   The template is fixed before evaluating later sectors.
3. Keep a window of ±0.14 cycles around each expected primary in the
   rough clock. Require eight samples, one within 0.035 cycle and
   coverage out to ±0.085 cycle on both sides. Fit a quadratic
   background and nonnegative eclipse depth. Scan 27 shifts within
   ±0.065 cycle, then refine the best minimum. No accepted timing or
   training shape hit a fit limit. All models use the same windows.
4. Write y for the measured shift from this rough clock in seconds,
   n for its integer cycle and Z for the line-of-sight position of
   Gaia’s centre of light in light seconds. Compute Z at the nominal
   time of each rough cycle. Fit the [two coefficients of a straight
   line](methods.md#the-two-clocks) to median(y) − A median(Z) against
   median(n) in each training sector. Restore A Z for the forecasts.
   The constant clock uses A = 0. The [single and double profile
   versions](spectra.md) use a fixed A from the spectra. A final
   comparison fits A to the early TESS times too.
5. Subtract each forecast from the measured time of each later eclipse.
   A positive value means late. Separately fix the centre to the
   forecast and refit only the background and depth to the later
   brightness samples. Sum squared residuals in percentage points.
   This second score never uses a fitted time from the later visit.

[Implementation](../src/eclipsetiming/early.py) · [Shapes](../results/early-shapes.csv)
· [Training measurements](../results/early-training.csv) · [Clocks](../results/early-clocks.csv)
· [Individual later events](../results/early-events.csv) · [Visit scores](../results/early-visits.csv)

## How far off were the forecasts?

Take the median signed error in each later visit. Below are the root
mean squares of those medians in seconds. Each visit counts equally.

| Data setting the delay | TIC 360951739, two visits | TIC 289095474, seven visits |
|---|---:|---:|
| Constant period | 455 | 497 |
| One moving spectrum | 213 | 810 |
| One fast and one slow spectrum | **44** | **16** |
| Two spectra with the three broad outliers and invalid widths omitted | — | 723 |
| Fit the size of the delay to early TESS times | 31 | 15 |

Using two spectra beats a constant period in each of the nine visits.
Fitting the delay directly to early TESS times also beats the constant
clock in all nine. The interesting result is the agreement with the
independently estimated scale of the changing part. Early photometry
itself already constrains the timing well.

In **sector 73**, the median measured time was 674 seconds late on the
constant clock. The median predicted shift using the two spectra was
680 seconds late. Taking each measured time minus its own prediction
first gives a **+9.4 second** median error. Differences of medians need
not equal medians of differences. The viewer opens on an individual
eclipse with a +53 second error. For the whole visit, the one-profile
prediction missed by 1,095 seconds, and the fit omitting the three
unusual spectra by 976 seconds. See [why those dates matter](spectra.md#the-three-visits-that-matter-most).

The individual eclipse errors for the two-profile clock have RMS
**52 and 54 seconds**. The largest misses are 111 and 142 seconds.
All 32 and 149 accepted times, respectively, lie closer to this clock
than to the constant one. The smallest advantage is about 70 seconds.
The same ordering holds for the residual sums of squares of each
individual light curve. Across 5,027 and 15,248 samples the total
squared residuals fall by **74% and 61%**, respectively. The events
share the clock, much of the delay, the data reduction and instrumental
effects. Treating 181 as the number of independent experiments would
greatly overstate the evidence.

## Changing the measurement

Compare a Gaussian with the same full width at half depth. Repeat with
a separate [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc) PDCSAP
reduction, substituting corrected [QLP](clock.md) fluxes in sectors 93
and 100. The second extraction has different cuts and accepts 29 and
167 eclipses. It shares the underlying TESS images. Rebuild the initial
phase, templates and clock for every reduction.

| Extraction and shape | TIC 360951739 constant → two spectra, s | TIC 289095474 constant → two spectra, s |
|---|---:|---:|
| Aperture trapezoid | 455 → 44 | 497 → 16 |
| Aperture Gaussian | 446 → 52 | 481 → 28 |
| Pipeline trapezoid | 431 → 60 | 484 → 39 |
| Pipeline Gaussian | 434 → 59 | 483 → 40 |

In all four cases the two-profile clock wins on timing and on the
brightness residuals for each accepted event. Timing errors change
by tens of seconds with the measurement procedure. The results give
no argument for precision at the level of a few seconds per event.

## What breaks the sweep?

The fixed three-season split is favourable. Reset the short clock
after each new season, using all earlier sectors. The visit comparison
is still 9 out of 9, while individual comparisons become **32/32 and
138/149**. With equal weight given to seasons through a median per
season, sector 85 instead favours the constant period. The median
errors are −6 s and −22 s for the constant and two-profile clocks.
Every tested combination still gives a smaller overall visit RMS
for the two profiles. The samples overlap heavily.

| Seasons used for the initial fit, TIC 289095474 | Later visits improved | Later events improved | Constant RMS, s | Two-profile RMS, s |
|---|---:|---:|---:|---:|
| 3 | 7/7 | 149/149 | 497 | 16 |
| 4 | 5/5 | 71/94 | 149 | 30 |
| 5 | 4/4 | 69/78 | 172 | 21 |
| 6 | 2/2 | 24/34 | 89 | 16 |
| Update after each season, starting with 3 | 7/7 | 138/149 | 270 | 24 |

These rows keep one median per training sector and the original
early trapezoid. [All checks](../results/early-checks.csv) include
using each event, using each season, and using only the two most
recent seasons. The latter fits only a straight line after subtracting
each fixed delay. [Predictions by event](../results/early-check-events.csv)
· [Comparison code](../src/eclipsetiming/early_checks.py)

The [earlier chronological test](../results/profile-forward.csv)
updates after every season and keeps the original Gaussian windows,
cycle counts and reference ephemeris. It gives 59 and 32 seconds with
the spectral delay instead of 531 and 261 for a constant period.
The [19-visit test](spectra.md) uses both earlier and later seasons.
Keeping these three tests separate explains their different scores.

## Where the images came from

Every dot displayed in [the viewer](reproduce.md#offline-viewers) maps to a retained
[MAST TESScut](https://mast.stsci.edu/tesscut/) exposure. See the
[sky and time corrections](methods.md#pixel-reduction-and-times). The
[frame extraction](../src/eclipsetiming/frames.py) checks the original
light curve before reducing the storage precision of its individual
pixels to 32-bit floating point. Summing the aperture again agrees
within 0.032 parts per million in all 20,275 frames. This checks
bookkeeping and rounding. It says nothing about instrumental accuracy.

The default image is one sky-subtracted exposure with a common display
stretch for that visit. The optional light-lost view subtracts it
from a median of that event’s exposures at least 0.075 cycles away
from the measured centre. The subtraction is a visual aid. No
position or time fit uses it. The [archived frames](reproduce.md#offline-viewers)
retain the aperture mask and the indices into the original series in `curves.npz`.
The [viewer generator](../src/eclipsetiming/viewer.py) embeds those
data and the complete reader in one local file.
