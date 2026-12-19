# Test for a change in eclipse depth

An exploratory look at [the local fits](../results/inner-lag-pooled.csv)
for the colour comparison showed a change in TIC 360951739.
The quadratic-baseline trapezoid depths in our aperture run from 3.455%
in sector 11 to 3.764% in sector 100. Sector 93 is 3.730%. These use
the same eight visits as the timing study. The cadence went from
30 minutes to ten minutes to about three minutes. Treat this as an
after-the-fact lead. Any claimed change needs tests against that cadence
sequence and light from neighbours.

## Before fitting a trend

- Use the measured orbital clock throughout. Inspect both dips, and
  repeat on TIC 289095474. Tabulate cadence and extraction for each
  visit. Keep separate results for aperture and archive photometry.
- Use the best sampled dates as a template. Change only the timestamps
  and exposure averaging to match each actual sector, and measure how
  much of a slope this causes by itself. Include the effects of the
  local baseline and finite windows. Compare to the same estimators
  applied to the data.
- Integrate the missing light over a fixed window. Smearing changes
  maximum depth but should largely preserve this area. Check for shape
  changes after dividing by area. A fixed contaminating flux changes
  the scale of both dips together.
- Check the first and second halves of each season, the longest and
  shortest exposures separately where possible, alternative baselines,
  apertures and crowding. Compare repeat camera orientations. Include
  formal error and sensitivity to changing the reduction separately.
- If a slope persists, examine duration and dilution independently.
  Only calculate a possible change of inclination conditionally, using
  the range of acceptable eclipse geometries. A slope alone cannot
  establish nodal precession, and selection precludes a blind test.
  Preserve the original clocks regardless of outcome.
