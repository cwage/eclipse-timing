# Checks added after seeing the period search

The [original plan](free-period-plan.md) used TESS eclipse times with
fixed event windows. The sinusoidal search selected about 912 and
749 days. An ellipse fit selected about 899 and 745 days, with the
second shape at the upper eccentricity limit. A second, denser grid
gave the same best solutions including all season omissions.
This prompted three follow-ups. The original ranking stays fixed.

## From brightness alone

Check whether the choice of windows or the old short clock steered
the result. Read the saved TESS flux arrays for the two selected stars
and the existing sample of sectors. Use both our own pixel sums and
the separate pipeline reduction, correcting the [QLP time issue](clock.md)
on the two visits without TESS-SPOC. Both reductions use the same light.

- Find the short period with a box search on the first two sectors
  over 0.25 to 3 days. Test widths from 0.025 to 0.10 day.
- Align the deeper dip locally in each sector. Learn a trapezoid
  shape from the runs, keeping the same shape for all the deep dips
  of a given star and reduction. Fit the individual dips at the
  actual exposure cadences. Use the drift in local phases to check
  the whole number of short cycles across gaps.
- Repeat the long-period searches on those newly measured times,
  without the original timings, shapes, velocities or Gaia orbits
  as inputs. Record the best competing period and the number and
  size of any changes under the other extraction.

## Do the shapes agree between visits?

After fitting, compare the timing-derived waveform with Gaia's projected
orbit. The overall sign and scale can differ between the motion of the
combined light and the eclipsing pair. Compare the shapes after fitting
only an offset and one signed scale over equally spaced dates throughout
the time span, including the gaps. Check whether the predicted curves
converge or separate in the gaps. Report how sensitive the inferred
period and shape are to hypothetical sector timing offsets and the
eccentricity boundary.

## An observation that could distinguish models

Use the projected times of the planned 2027 TESS visits for a comparison
of the two strongest separated timing periods. All earlier forecasts
stay unchanged. Neither this comparison nor any retrospective check
counts as a new observation.

## Other telescopes

Added after the orbit comparison and before scoring these new clocks on
external photometry. Earlier analyses used the same archived observations
to compare differently defined clocks. No independent target selection
or wholly new data are implied.

Evaluate the original TESS-only sinusoid and ellipse and their best
competitors more than 10% away in period. Use the saved ASAS-3 and ASAS-SN
brightness measurements by band, and both WISE bands with the standard
selection. Give every schedule the same measurements, with the original
TESS Gaussian width for both eclipses. Hold all timing parameters fixed.
Fit depth, a constant background and two orbital harmonics separately
in each series. In the infrared remove a separate visit mean from each
basis vector and the data. Use equal weights within each series. Compare
squared residuals after fitting the brightness terms. Resample 14-day
blocks for the ground data and whole visits for WISE. Refit the brightness
terms in each draw. Include all results even if negative or ambiguous.
