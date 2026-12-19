# A speed test away from the calcium lines

[Earlier plan](north-plan.md) · [Gaia profiles](../docs/spectra.md) · [Results](absorption.md)

The fixed-velocity comparison already showed a small advantage
for the two-profile model in TIC 360951739 even outside ±380 km/s
about the three calcium lines. The 25 better dates of 29 are a
reason to follow this up. The same comparison for TIC 289095474
showed no consistent improvement. The choice to pursue this test
is informed by these outcomes. No independent velocities have yet
been inferred from these other lines here.

## What the original solution predicts

In the [two-profile fit](../results/gaia-profiles.csv) the speed of
the faster component relative to the system is K times a sine wave
plus A times the velocity v of the Gaia photocentre orbit. The slow
component travels at B times v. The fitted B is −4.328 for the first
field, a range of speeds from about −14 to +29 km/s on the dates of
the spectra. For the second it is +1.642. The scale may be hard to
measure even when the direction is clear. A nearly stationary
component leaves a line derivative after subtracting the mean.
Multiplying its strength by a large factor while dividing its speed
by the same factor can give almost the same signal.

## Tests

* Use only the samples in 846.5–869.5 nm outside ±380 km/s of
  each of the three strong lines, common to every observation.
  Use the same noise scales and remove a fourth-degree continuum
  and the weighted time mean as in the held-date comparison.
  Start with the same temperatures, widths and velocity zero
  derived from the full-range fit. Keep the fast track fixed.
  Use a nonnegative coefficient for each star. Profile the slow
  scale B from −12 to +12, including both signs, the calcium
  prediction, no motion, and arbitrarily small displacements.
  Retain the full curve and repeat for both targets. A positive
  gain over zero alone does not measure the speed.
* Refit the common velocity origin, widths and strengths using
  only these wavelengths. Check the nearly static limit and
  relaxed assumptions about the faster component. Repeat with
  larger 470 and 570 km/s masks. Split into the four wavelength
  intervals left between and beyond the masked lines. Check what
  fraction of the total comes from a single interval, night or
  group of dates and what remains after dropping it.
* At the calcium prediction, fit the expected *change* with each
  exposure after subtracting the broad component. Recover a slow
  speed from the collection of dates with minimal assumptions
  about the clock. Compare the phase, direction and amplitude with
  the predictions. Check annual alternatives and shifts of the
  outer-orbit phase. Explore shuffled dates with night clustering
  retained, tests against nearby spectral patterns and injection
  of known shifts in residuals. Keep model-dependent simulations
  separate from the data. Do not interpret the scatter as white
  Gaussian noise or the exploratory comparisons as a discovery
  significance.
* A stronger check should vary the fast velocities independently
  of calcium or use the TESS ephemeris, and check for contamination
  from the eclipsing companion. Flag all tests that use the common
  spectral time series or TESS information. The older RAVE spectrum
  in the first field favours one calcium profile. Keep it in view.

The prospective 2027 comparisons stay fixed.

## Freeing the period and looking at the individual lines

The calcium-calibrated slow profile scored well in the first
field. It was nearly unchanged with modest changes to the excluded
interval. Its largest contribution came from the short region
beyond the third calcium line. After seeing that result I compared
the eight most negative and eight most positive predicted speeds.
There is a visible shift near 869.1 nm. That picture is a way to see
the measurement. Its choice was informed by the data.

Next, vary period from 100 to 3,000 days, and vary phase. Try a sine
wave and the published eccentric shape with the calcium amplitude.
First hold the fast image of the spectrum fixed to the original
short + long velocity prediction. Then replace it by a description
that uses TESS to phase the short orbit and does not use the long
spectroscopic orbit, or project out the broad component more
flexibly. Include the whole useful band, a test dropping the reddest
interval and the second field. A nearby maximum would be informative.
Both the fast assignment and the choice of shape can favour the
catalogue period. Fewer than two cycles of the predicted long
orbit were observed for TIC 360951739.

Use means on the original wavelength grid for the two groups at
the extremes. See how much of the shift in light survives fitting
a local continuum and measuring a line position without any
assigned speed. Compare a few speed groups, allowing the shift of
each to be inferred without assuming the sign of the motion. Look
at each group and both repeats of the trend. The expected order
of the groups still comes from the calcium prediction. Treat single
pixels and weak individual exposures with caution.
