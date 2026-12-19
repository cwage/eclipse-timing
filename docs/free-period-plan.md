# Can the eclipse times recover a long period on their own?

19 December 2026. Written before running this search. The two systems,
the earlier fits and the Gaia periods are already known. This is a check
on where the information comes from. Target selection was retrospective.

## What goes into the search

Use only [the measured TESS midpoints](../data/derived/events.csv)
for TIC 360951739. Repeat on TIC 289095474 as a comparison. The file
at the start of this test has SHA-256
`a2bbb35218b3e1ef67aafc3afb77e935aeaca006e8f8d2c93ca263c3d8f913dc`.
These measurements predate this test. The [windows and cycle counts](methods.md)
are fixed. Use integer cycles for the primary analysis, with no
further rejections. Fit the half-integer cycles separately.

The short reference clock is just a coordinate system. Recover its
spacing from the event file itself, and refit a zero point and slope at
every trial. Keep the observed offsets out of the time coordinate by
using nominal cycle times. No Gaia orbital parameters, spectra, velocity
measurements, preferred range around an expected period, or external
clock predictions enter the search. Save the fits before comparing
the periods with the other observations.

## Which fits count

1. Fit the individual deep eclipse times. Give each observing run
   (TESS sector) equal total weight, divided equally over its events.
   Compare a straight line, quadratic drift and a line plus a sinusoid
   of free phase and amplitude. Search frequencies from 1/3000 to
   1/100 per day, as in the earlier spectral scan. Keep distinct local
   minima and test both endpoints. The primary answer is the period
   with smallest weighted root mean square error for the sinusoid.
2. Leave out each whole season (gaps greater than 85 days) in turn.
   Select the period again using only the remaining seasons, predict
   the missing times and compare the median signed errors by sector.
   Summarize across sectors by root mean square. Also check equal
   weight per eclipse, one median per sector, the shallow dips alone,
   and an extended 50–5000 day range. Keep the main analysis unchanged.
3. Test sensitivity to waveform. Fit a projected Kepler ellipse
   with free phase and eccentricity up to 0.7 over the same period
   range. At each trial fit the two projected amplitudes and the line
   by least squares. Check other minima and season omissions. Treat a
   high eccentricity at the boundary, or a change under omission,
   as a warning. More free parameters can fit a handful of visits.

## What could the observing dates do?

Keep the exact cycle coverage. Resample the scatter around a local
line within each sector in adjacent pairs. Test additional independent
timing offsets common to each sector with standard deviations of
0, 30 and 60 seconds. These are stress scenarios. Their sizes and
independence are assumptions.

- Run the full sinusoid scan on constant clocks with this noise.
  Record the absolute improvement over a refitted linear clock.
- Add the noise to the best sinusoid and measure how often the scan
  returns to within 10% of its period. Repeat on a range of other
  periods with randomly chosen phases and 300 or 600 seconds of
  amplitude. Look for different true periods that land in the same
  region of the scan.
- Report alternatives even if the best period agrees with Gaia.
  The trials condition on selected stars and estimated noise. They
  cannot establish a false-alarm probability for the original search.

Agreement in the full sample would be interesting. Calling the period
secure would also require stable recovery across seasons, satisfactory
held-out predictions and little competition from other solutions.
