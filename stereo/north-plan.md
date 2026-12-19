# A separate LAMOST test of TIC 289095474

The DR12 search gave one medium-resolution visit to Gaia source
560038622728260864. I inspected the catalogue position, signal,
flags and identifying fields for 783810003. Three individual
exposures have blue signal-to-noise ratios of about 3, 4 and 12.
Only the last clears the threshold of 10 in both bands used on
TIC 350100733. No target velocities or flux samples from LAMOST
have been inspected yet.

Use the exposure times and the locked Gaia profiles to calculate
the predicted speeds of the single moving profile and the two
components. Include the variant that omits three unusually broad
Gaia observations. Set an approximate common zero point from
Gaia single-star velocities and the single-profile shifts. A
velocity for a blend will depend on which reference is used.
Keep the model shifts separate from this choice of zero point.

Compare the single-profile model with the superposition using a
common velocity origin. Hold the Gaia separation fixed. Fit
physically broadened photospheric templates to Gaia's 39 RVS
spectra first to see how the expected widths and relative
strengths depend on the model. Check the regions outside the
calcium cores. Use those results to form additional expectations
before opening the LAMOST fluxes. Check differing stellar
temperatures, the sign and separation of the features, and what
can actually be distinguished after accounting for noise. Report
the final exposure and the whole night separately, and keep
the blue and red results visible. Check other stars on the same
spectrograph for a shared wavelength shift.

This is a cross-instrument prediction with little signal. The
observing night falls near a projected speed maximum. The strong
and weak Gaia solutions may give very similar separations at this
epoch. A broad line at a single phase cannot establish the sign
of the longer motion. The targets, Gaia spectra and TESS data had
already been studied in detail before the LAMOST search.

## Predictions before inspecting LAMOST flux or velocity

[Time choices](../data/derived/hi-north-times.csv) · [Position table](../results/hi-north-predictions.csv)

The SHA-256 digest of the predictions is
`40c08cc12a25d169cd1b17c77b9362b69f8e6b520a90ec39b4744e92157509cc`.
Against the common zero point −7.67 km/s the last exposure should
show one profile near +26 km/s, or two near +77 and +5. The version
omitting the three broad spectra predicts +61 and −2 instead. The
72 versus 63 km/s separation difference is much smaller than the
nominal resolution element. The final exposure header midpoint
is one minute later than calculated from the catalogue start minute.
Keep both times. The combined fibre mask is 128, [NEARWHOPPER](https://www.lamost.org/dr12/v2.0/doc/mr-data-production-description).
The individual catalogue fibre masks are zero.

Fit the Gaia RVS spectra with broadened PHOENIX models at the
predicted velocities, first in the full region and then without
±380 km/s around any calcium line used to determine the shifts.
Use a common additive velocity and a separate projected rotation
width and line strength for each component. Check all observations,
a common set of 27 omitting invalid and outlying widths, and the
sensitivity to temperature, fixed spectral features and matching the
individual line shapes. Apply the same approach to the other primary
target, TIC 360951739. Independent widths and strengths here are
nuisance parameters. Only compare apparent line depths in similar
passbands. Doppler shifts remain the primary predictions.

## Calcium and other features

An initial test gave shared velocity offsets of about +24 and −19
km/s from the two full spectral fits to TIC 360951739 and 289095474.
Subtracting the fixed pattern at each wavelength moved the second
to −6 km/s. Excluding the calcium region left plausible moving
features at +24 for the first target, and unstable fits on the
northern one. Test this impression on the six blocks already used for
the calcium fits. Fit only the training blocks’ spectra and their
own mean pattern. Predict the individual withheld fluxes at
wavelengths common to all transits. Use the original Gaia solutions
omitting the same block. The search starting frequency was found
using all published velocities. This is an internal check on the
models. Neither the frequency search nor the sample is blind.

Try 6,000 K for both components of TIC 360951739, and 6,500 K for
the fast profile and 7,600 K for the other one in TIC 289095474.
For the single model use 6,000 and 7,600 K respectively. Vary the
atmospheres and the width of the excluded region. Compare one and
two profiles, a slow component that stays still, and a slow component
that moves the opposite way. Include a check with the faster pattern
alone. Hold the Gaia shifts fixed for each comparison. The LAMOST
target fluxes and reported velocities are still untouched.

## Line shapes before opening LAMOST

The [Gaia calibration](../results/hi-rvs-shapes.csv) and the
[predictions at LAMOST wavelengths](../results/hi-north-shapes.csv)
have SHA-256
`f9a260d7f9ff5a34a9b42b91227ce38e03bfed899bd7e083a7d3fcda8f6acf0d`
and `4db1d9465d78d34ccbdf6ade2b30131f41ed4e2de5b849c2053dc6d26e385359`.

Use the full set of 39 spectra, fit the changes across time,
and start with the solar-composition 6500 K and 7600 K templates.
That gives projected width parameters 79 and 76 km/s. For the last
exposure the predicted velocities are +78 and +6 km/s, with
about 20% and 23% of the line contribution assigned to the faster
component in blue and red after a model colour adjustment.
The one-profile prediction is +22 km/s and 85 km/s broadening.
The shift from the preceding table comes from the change of
velocity reference to the physical templates.

Primary comparison on 84743755 and secondary on all three exposures
at native sampling. Use the same wavelength blocks as on TIC
350100733 with H-alpha excluded. Use inverse variance, allow for the
continuum and a single line-depth factor per arm. Check a correction
for the velocity zero point, allow the two strengths to vary, avoid
the magnesium region, test other temperatures and fit the width and
velocity of an empirical single component. Inspect nearby fibres 2
and 4 and the highest signal controls selected without their measured
velocities. Report whether artificial noisy spectra with the forecast
separation could actually be distinguished. A poor fit to both will
be informative about the model assumptions.

## After seeing the catalogue results and first direct fits

The catalogue reports +342 and +30 km/s in blue and red for the
last integration. The earlier two are discordant too. In the original
reduction I found narrow positive spikes as high as 73 in units
of the supplied per-sample uncertainty after fitting a local
continuum. They passed the pixel mask. Keep all those results.
Add a repeat masking samples more than six quoted errors above a
31-sample median, including four samples on either side, before
fitting the continuum. Also compare 5 and 8 and equal weights.
These are sensitivity tests prompted by the observed spectra.

## What the displacement alone contributes

With the spike masking the one-profile prediction does a little
better than the nominal pair. The ordering can change with temperature.
The pair based on all Gaia dates does much better than the one with
27. Those last two choices differ in **both** velocity origin and
separation, as well as strength and width. Keep the shapes as given
and separately give each prediction freedom to shift all its lines by
one common amount. Also allow the blend fraction to change. Compare
with using the 27 dates for both line calibration and the clock.
Repeat the check across the atmosphere grid.

H-alpha has been excluded from all the preceding fits, including
the red velocity. I have seen the catalogue red velocities and the
whole-arm summary statistics. Try the same fixed shapes in the
unused central window of ±1,300 km/s around vacuum 6564.614 Å.
Use the broad flux profile from each PHOENIX model with a polynomial
baseline, one free strength and the published inverse variances.
Compare 850 and 1,100 km/s, baseline degree and what happens when
the centre near the terrestrial line is omitted. Recover the best
common displacement of the predicted line and check other fibres.
The star can have a variable core, and sky subtraction in the red
can matter. One night cannot map any emission to an orbit.
