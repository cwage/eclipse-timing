# An odd eclipse and two other brief changes

[Morning notes](../MORNING.md) · [The clock comparison](roberts.md) · [Image at full size](../figures/excess.png)

One orange square in the [four-sector plot](../figures/recheck.png)
sits far below its neighbours. The shallow eclipse of TIC 364112579 at
cycle 1589.5 in sector 100 looks about four minutes early. All 53 samples
in the measurement window are present at 200-second spacing. The odd
shape survives the clock correction.

We kept the outlier. Dropping it shifts the shallow sector median by
4.1 seconds in QLP and 2.6 seconds in our own aperture. Across the
ten visits the prediction error with the four QLP clocks corrected
changes from 11.13 to 10.82 seconds. This one event has little effect
on the [timing result](../results/excess-influence.csv).

![Three sky-subtracted TESS images, measured eclipse loss and excess light with the corresponding light curves](../figures/excess.png)

**Sector 66 is the most interesting of these brief changes.** The light
rises sharply on the way out of a deep eclipse. It stays above the usual
curve for several exposures and fades. A flare is possible. A bright
residual can also come from crossing a darker part of a stellar surface,
changing eclipse shape, or a systematic error. We cannot assign it to
a specific star.

## What the images show

The first image in each row is a single sky-subtracted TESS exposure.
The next is the median loss of light during deep eclipses from the
[detector measurements](../data/derived/cohort-stamps.csv). The last
shows the mean difference over seven exposures compared with other
orbits at the same phase. We subtract the residuals in windows on
either side. The brightest positive pixel lands inside the aperture
in all three. Each image spans 13 by 13 real detector pixels.

| Sector | Centre, BTJD | Phase | Excess in aperture | QLP SAP | After allowing a time shift | Distance from eclipse loss |
|---|---:|---:|---:|---:|---:|---:|
| 66 | 3101.20558 | 0.057 | 0.63% | 0.47% | 0.34% | 0.44 pixel |
| 100 | 4084.06856 | 0.518 | 0.49% | 0.39% | 0.09% | 0.10 pixel |
| 103 | 4175.32570 | 0.584 | 0.33% | 0.29% | 0.32% | 0.81 pixel |

The percentages compare the median of seven exposures to the average of
two side medians in each aperture. They can differ from the flux summed
in the mean difference image. The distance is between positive 3 × 3
centroids in two maps. About 21 arcseconds fit in one TESS pixel.
Several fainter stars are within one pixel of the target. A close map
match is useful for checking gross misidentifications.

### Alternative explanations

- **Timing and shape.** Fit a shifted interpolation of the usual flux
  with free depth, baseline and slope over approximately ±100 minutes.
  The time shifts are −120, −207 and −45 seconds, respectively. Much of
  the sector 100 excess can be absorbed by the shift. A brief brightening
  can itself bias the fitted time. This test cannot distinguish which
  came first. The three cases need not have the same cause.
- **Pointing and background.** TESS-SPOC gives a seven-exposure excess
  of 0.401% in SAP and 0.403% in PDCSAP in sector 66. Its two position
  corrections change by a combined 0.0003 pixel relative to the
  side windows. The largest single step near the event is at the 72nd
  percentile of individual steps in this sector. Fit a quadratic in
  the two position coordinates plus a background term elsewhere in the
  sector, excluding ±0.20 day and iterating outlier cuts. The excess
  remains 0.482% and 0.441%. QLP’s measured aperture positions supply a
  different check in the other sectors. The largest local step in
  sector 103 exceeds 99% of single steps, and the centroid match is
  poorest there. Treat it with particular caution.
- **Other apertures.** In sector 66 the QLP aperture and detrended small
  and large apertures all give positive values between 0.39% and 0.47%.
  For sector 100 the corresponding range is 0.24–0.57%. All the products
  use the same exposures. Several positive readings are one observation.

### How the search was done

The event in S100 was noticed first. We then inspected all 70,745 accepted
exposures in the eight 200-second visits. Use the fixed velocity amplitude
and the linear ephemeris learned from the earlier shallow eclipses.
For each exposure interpolate the flux in every other orbit in that
sector at the same phase. Require at least six valid comparisons and
skip gaps longer than 1.5 cadences. Subtract their median.

For each of 65,159 positions with 61 consecutive samples, compare a
central window of 3, 7 or 13 points with symmetric windows 13 to 30
samples away. Rank both signs by the size of the contrast divided by
1.4826 times the median absolute deviation of that smoothed series.
The figure shows the three highest positive scores **among sector
maxima using seven points**. The windows overlap and the search was
exploratory. No significance or event rate follows from these ranks.
In particular, the largest negative feature in S100 is about 73 minutes
before the positive one and its background window overlaps that signal.

[Scan](../results/excess-search.csv) · [Peaks of both signs](../results/excess-peaks.csv) · [Measurements](../results/excess-pixels.csv) · [Fluxes](../results/excess-curves.csv) · [Other apertures](../results/excess-controls.csv) · [Maps](../results/excess-maps.csv)
