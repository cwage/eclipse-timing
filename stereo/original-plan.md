# TIC 33445288, checks after the clip

The [clip](https://x.com/cwage/status/2134188664259293228) shows the 19-hour star
from the comet field. The two main timing targets in this repository are
different stars. This check leaves their tables and clocks unchanged.

The TESS project already had the period, five visits, two dips, an orbit
on the sky and a velocity curve. Qiang et al. had already labelled the
star an eclipsing binary candidate. I rechecked the plotted dates, the
two depths, Gaia periods and the earlier entry before drawing the figure.
The prominence of the 19-hour period was known before this test.

## Questions

1. Does the largest periodogram peak stay near 19 hours when one of
   six time intervals is removed? Use only the 44 published speeds in
   each period search, then repeat with calcium cores from the same 44
   spectra. Count all failures and report other peaks. Use 0.1 to
   10 cycles per day as in the original analysis.
2. Train a sine at the TESS period, with free phase, offset and
   amplitude, without one time interval at a time. Predict the missing
   dates. Compare with a constant, half the period and twice the period.
   Also test a phase and sign fixed by the deep eclipse. Report the
   difference between the observed crossing time and the deep eclipse.
3. Is the longer orbit visible? A quick look at the five TESS epochs
   showed the observation times all on the same side of the predicted
   delay. A velocity fit with the slow term changed the scatter by
   less than 0.2 km/s. Treat this as a separate, weak test. Check
   whether a delay actually helps timings out of sample. Distinguish
   a photocentre orbit, physically associated light and a measured
   dynamical link.
4. Check for measurable distortion from a second set of absorption
   lines. Compare one moving component with an added slowly moving
   component, and separately a component moving opposite the fast
   one. Test on dates, lines and fits left out of training. If the
   profiles are inconclusive, keep that result.

This is a robustness exercise on a selected, previously studied star.
None of the checks establishes priority. The two velocity reductions
share photons and the observation times are uneven.
