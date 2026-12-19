# Can TESS recover the wider orbit on its own?

[Reading guide](guide.md) · [Interactive comparison](reproduce.md#offline-viewers) · [Check the spectra](free-period-spectra.md) · [Repeat the search](reproduce.md#search-for-a-wider-orbit)

**TIC 360951739 eclipses every 31½ hours. The arrival times drift back
and forth by several minutes over roughly 900 days.** We measured that
long cycle without giving the fit Gaia’s orbit. Gaia saw the combined
light of the system move on the sky with a period of 895 days.

If the eclipsing pair moves around a third body, the light has farther
to travel during part of the orbit. We can test that explanation because
the changing delay predicts a speed. The 899-day timing model beat its
420-day rival in [28 of 29 spectra](free-period-spectra.md).

For **TIC 289095474**, 250 eclipses gave 745 days. Gaia measured 744.
The timing estimate changed little when we left out a season. The spectra
barely distinguished 745 days from 375 days.

These are two previously selected systems. The [19-hour pair from the
comet video](original.md) is a different star. We knew the Gaia results
before designing this check. It tests the information in the eclipse
times and makes no claim of discovery.

![The same 136 measured eclipses compared with the short alternative and then Gaia’s projected orbit](../figures/free-period-orbit.png)

On 23 May 2020 one model predicts an eclipse 6 minutes 50 seconds late.
The other says 7 minutes 46 seconds early. **We have no TESS measurement
for that eclipse.** Most of the disagreement falls in gaps like this one.

## What the timing search picked

| System | Deep eclipses | Runs / seasons | Sine wave | Elliptical orbit | Gaia sky orbit |
|---|---:|---:|---:|---:|---:|
| TIC 360951739 | 136 | 8 / 5 | 912.2 days | 899.5 days | 895.1 days |
| TIC 289095474 | 250 | 11 / 7 | 748.7 days | 745.3 days | 744.4 days |

The [plan](free-period-plan.md) named the sine wave as the primary test.
Allowing an elliptical orbit was a check on the shape. The few days
between the best fits and Gaia tell us how close those estimates came.
They do **not** give the uncertainty.

![Timing error across the 100 to 3,000 day search for each pair](../figures/free-period-scan.png)

The [input](../data/derived/events.csv) gives a cycle number, measured
date and offset from a reference clock for each dip. At every trial we
refit the short period and start time. We give equal total weight to each
observing run. No Gaia period, phase, eccentricity or velocity enters the
search. We saved the fits before [comparing with Gaia](../results/free-period-comparison.csv).

| In-sample timing error, seconds RMS | Constant clock | Best sine | Next sine | Best ellipse | Competing ellipse |
|---|---:|---:|---:|---:|---:|
| 360951739 | 239 | 31 | 46 at 417 days | 28 | 42 at 420 days |
| 289095474 | 165 | 55 | 69 at 382 days | 54 | 59 at 375 days |

The competing orbit is the best solution more than 10% away in period.
RMS means root mean square. The rival can fit many of the same visits
by completing extra cycles while TESS was looking elsewhere.

## What happens if we hide a season?

We removed a whole season, repeated the search and predicted the missing
eclipses. Each run contributes its median signed error. Here is the RMS
of those errors over the runs. Smaller is better.

| System | Constant | Steady period drift | Sine | Ellipse | Range of ellipse periods |
|---|---:|---:|---:|---:|---:|
| 360951739 | 370 s | 867 s | 245 s | 129 s | 876–964 days |
| 289095474 | 226 s | 286 s | 21 s | 16 s | 744–746 days |

For 360951739 the sine missed the two 2019 visits by about seven and
eight minutes. The ellipse improved on a constant clock in all eight
runs, but losing the 2023 season moved the answer to 964 days. **About
900 days** is the useful precision. For 289095474 both models improved
all eleven runs. Its period is more stable than its shape.

[Errors by run for the sine](../results/free-period-held.csv) · [Errors for the ellipse](../results/free-period-ellipse-held.csv) · [Different test using three early seasons](early.md)

## How much agrees with Gaia?

We projected Gaia’s orbit along the line of sight and fitted one signed
scale and a vertical offset. Gaia measures the combined light, while the
eclipses follow the close pair. We left the period, phase and shape fixed.

- **360951739** gave an eccentricity of 0.323 from TESS and 0.328 from
  Gaia. The model curves differ by 14 seconds RMS across the full time
  span, including gaps. The rival differs by 265 seconds. An earlier
  [search in weak spectral lines](../stereo/slow.md#remove-the-period-constraint)
  found a cycle near 890 days.
- **289095474** hit every [eccentricity limit](../results/free-period-limits.csv)
  we tried from 0.2 to 0.9. Model disagreement is 9 seconds at TESS
  dates and 92 seconds on an evenly spaced grid, fitting the scale and
  offset separately on each grid. We cannot infer the orbit’s shape
  reliably here.

These numbers compare two calculations. The only TESS timing measurements
are the dots. We have fewer than three long cycles for either system.

## Checks on the result

**Start again from brightness.** We found the short period from the first
two runs, fitted a trapezoid to the dips and counted cycles across the
gaps without the old clock or eclipse list. For 360951739 the two TESS
reductions gave 901 and 908 days with the elliptical model. For 289095474
they gave 744 and 745 days. The reductions use the same light. See the
[new midpoints](../results/free-period-midpoints.csv), [fits](../results/free-period-light.csv)
and [time correction](clock.md).

**Use other telescopes.** ASAS-3, ASAS-SN and WISE give no clear verdict.
For all nine available series, resampling visits or 14-day blocks gives
a 95% interval spanning zero for the difference between the two ellipses.
Only one of nine sine comparisons excludes zero, ASAS-SN V for 289095474.
[All comparisons](../results/free-period-archive.csv)

**A future check.** For the planned 2027 observations, the competing
ellipses differ by about 2¼ minutes in [sector 114](https://tess.mit.edu/observations/sector-114/)
for 360951739 and 9 minutes in [sector 124](https://heasarc.gsfc.nasa.gov/docs/tess/sector124_summary.html)
for 289095474, comparing median offsets. These are [exploratory predictions](../results/free-period-future.csv).
The [original forecasts and scoring rules](reproduce.md#forecasts) remain unchanged.

<details>
<summary>Search grid, simulated clocks and data files</summary>

The [sine search](../src/eclipsetiming/free_period.py) uses 12,001
evenly spaced frequencies and refines the minima. Using equal weight per
eclipse, medians per run or a 50–5,000 day range keeps the best periods
within three days of the originals. Shallow dips alone favour 917 and
750 days. The first star’s shallow result is weak, with RMS errors of
219 and 222 seconds for the two best periods.
[Scan samples](../results/free-period-scan.csv) · [All minima](../results/free-period-peaks.csv)

The [ellipse search](../src/eclipsetiming/free_kepler.py) uses a line
plus two projections of the eccentric anomaly. It starts at 1,201
frequencies with 20 phases at each of five nonzero eccentricities plus
a circle, then refines the best candidates. The main upper limit is 0.7.
A denser grid returned the same winners within 0.01 day even with seasons
removed. [Ellipse fits](../results/free-period-ellipses.csv) use
`omit = -1` for the full data.

The [simulations](../results/free-period-stress.csv) use the observed
cycles, adjacent pairs of residuals about a local line and an extra
independent offset per run with a standard deviation of 0, 30 or 60
seconds. Each search uses 2,401 frequencies over the same range. None of
4,096 constant clocks per scenario matched the observed absolute decrease
in mean squared error. These assumed errors cannot establish a false-alarm
rate for the original search.

With a true 417-day sine and 30 seconds of run offsets, 182 of 4,096
simulations landed within 10% of 912 days. At 60 seconds that rose to 848.
With the actual best sine injected and 30 seconds of run offsets,
3,988 of 4,096 returned within 10% of 912 days. The [wider grid](../results/free-period-injections.csv)
uses 128 phases per trial period and amplitudes of 300 and 600 seconds.
The [ellipse simulations](../results/free-period-draws.csv) refine two
candidate periods per draw. They recovered the 899-day orbit within 10%
in 128, 115 and 89 of 128 draws at the three noise levels.

[Additional checks and their order](free-period-checks.md) · [Observing methods](methods.md) · [Data sources](sources.md)

</details>
