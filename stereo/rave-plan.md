# Another test with the 2012 RAVE observation

[Measured 2012 spectrum](../data/derived/rave-flux.csv) · [Previous fits](../results/profile-rave.csv) · [Saved predictions](../results/hi-rave-forecast.csv)

The original RAVE velocity of +51.39 km/s was already known.
A fit to the three calcium lines in this same file favoured
one profile. I also looked at the raw calcium minima before
planning this comparison. I have read [Kovalev (2026)](https://doi.org/10.3847/1538-4365/aebf86)
and checked the schema and beginning of the machine-readable Table 2.
I have not inspected its row for observation 20120527_1259m74_069
or fitted the RAVE wavelengths outside calcium.

Using the shapes calibrated on calcium alone gives the following
[forecast](../results/hi-rave-forecast.csv), hash
`ac0f59f47889676b6957e731ae1d8d573456c80849529c62f072d04a965bf434`.

* One peak near **+57.6 km/s**, or two near **+73.2 and +10.7 km/s**
  separated by **62.5 km/s**. The binary model has a broader component
  on the more positive side. The TESS phase check gives +71.1 and
  +10.7. Exposure times use uniform weighting across the reported
  start and end. The actual integration time covers part of that span.
* In Kovalev’s table add HRV to the velocities. Expect +6.2 for
  the single fit and +21.8 and −40.7 km/s for the double before adding
  it. Order the latter by velocity, since either might be labelled
  primary. Check the SB2 flag, projected widths and fit statistics.
  Two fitted velocities for an unselected star alone would not identify
  two real stars. Every spectrum was fitted with both models.
* Fit physical templates as in the earlier Gaia tests directly
  to RAVE’s 846.5–869.5 nm window outside ±380 km/s of the triplet.
  Convert the air wavelength grid to vacuum. Use the RAVE HRV as
  the velocity removed by the reduction. Compare the forecasted
  separation including tests allowing a common shift, resolution
  and the strength ratio to change. Look at calcium and the iron
  feature separately. Check additional wavelengths available in
  RAVE and the sensitivity to the continuum. Estimate how much
  noise would obscure or imitate the separation.

This is a check on the transfer of the calibration. The published
fits use the same photons as the earlier RAVE tests.
