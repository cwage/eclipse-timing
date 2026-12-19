# Looking for the other absorption lines

[Morning notes](../MORNING.md) · [Bright star](lamost.md) · [Hydrogen check](hydrogen.md)

**The faint absorption lines alone are inconclusive.** TIC 350100733
eclipses every 1.37 days. If a cooler star supplies a little of the
light, we might detect its own absorption lines moving opposite
the bright star. A speed near 155 km/s emerged from a search of
the blue spectrum. This gave us a specific place to look in the
[hydrogen line](../figures/hi-halpha.png). The hydrogen result is
more consistent under field corrections than the absorption result.

## What was fitted

Use the three high-signal visits in [the LAMOST study](lamost.md).
Align the bright spectrum in the two bands separately using a
5,700 K [PHOENIX](https://www.aanda.org/articles/aa/full_html/2013/05/aa19058-12/aa19058-12.html)
model. The [Göttingen library](https://phoenix.astro.physik.uni-goettingen.de/)
provides surface spectra on a common wavelength grid. I convolved
them with a Gaussian for the instrument and a
[rotational broadening kernel](https://iopscience.iop.org/article/10.3847/1538-3881/ae173e)
with linear limb darkening 0.6. At [nominal resolution](https://www.lamost.org/dr9/v2.0/doc/mr-data-production-description)
the best apparent rotation speeds averaged **61 km/s in blue and
57 in red**. They vary with temperature and assumed resolution.
Turbulence, spots, blends and calibration also affect line shape.

Average the exposures within each night. Subtract the common
spectrum and project out a smooth baseline, line strength,
small shifts and broadening changes. Apply the same operations to
a trial spectrum. Test whether the residuals follow the velocity
predicted for a companion. A parameter K multiplies the sine of
the short orbital phase, with the same velocity of the pair as in
the Gaia model. The bright star has K near −70 km/s in this
convention. Positive K means moving the other way.

The first trial used a 3,800 K model broadened by 20 km/s. We
searched −350 to +350 km/s with 80 to 260 as the main positive
range. In each 50 Å section the calculation takes the dot product
of the residuals and the trial spectrum. It weights by the inverse
measured residual variance and divides by the weighted length of
the trial spectrum. Neighbouring samples are correlated.
**The scores below are not numbers of standard deviations.**

## How it failed some checks

- The blue peak is at +155 km/s, with score 7.26. All eight
  wavelength sections have positive contributions there.
  The red band alone has a score of only 0.49 there. With
  both bands the score is 7.10, and the fitted template
  strength is 0.27% of local light. Template mismatch makes this
  an unreliable estimate of the actual fraction of starlight.
- Omit a wavelength section and the joint peak stays at 155–160.
  Use just the two November nights and the peaks are 155 in blue,
  170 in red. **Leave out Nov 30 and the combined peak runs to
  the lower limit of 80.** The three nights are far from a full
  sample of the orbit.
- Shifting the wavelengths randomly in each section gave no match
  this strong in 20,000 trials. Shuffling night labels separately
  in each section gave 63 matches in 20,000 searches. Keep the
  whole spectrum together and there are only six possible orders,
  one as strong as observed. The first two tests break associations
  between sections which real instrumental effects might share.
- I repeated the test on ten other stars on the same spectrograph.
  **Every one had a positive blue contribution at 155**, although
  none matched the target score. For a direct check I subtracted
  changes shared by the other stars as a fractional correction.
  At half strength the combined peak stayed at 155. At full
  strength it moved to the edge at 80. Using the brightest half
  also gave 80. Correcting the spectra this way adds noise and
  can introduce structure. We do not know the right correction.

## A test in 31 Gaia spectra

I fixed K at 155 before testing this track in Gaia. We had
already used the same spectra for the bright star’s orbit and
widths. This is a separate instrument with a different wavelength
range. I aligned the spectra on their archive velocities, searched
846.5–869.5 nm and kept the same faint template.

The fixed score was 3.75. Letting the amplitude vary produced
two broad maxima near 100 and 170, with 100 slightly better.
The wavelengths outside the three calcium windows favour 155.
Those windows themselves give only a weak match. This division
was made after looking at the full result.

| Control | Fixed at 155 | Search from 80 to 260 |
|---|---:|---:|
| Reassign the 31 residual spectra to different dates | 274 / 50,000 | 704 / 50,000 |
| Flip signs together within each of 24 observing groups | 1,159 / 50,000 | 1,290 / 50,000 |

These are counts reaching the observed score in the corresponding
test. A group joins successive transits less than a day apart.
Leaving out any one group kept the fixed score positive, between
2.62 and 4.43. Both controls can underestimate confusion from
systematic changes that track orbital phase, such as starspots or
line shape changes. Gaia’s single-velocity product did not flag
any of the 31 as double-lined.

## Sensitivity

I added artificial spectra with speeds of 100, 155 or 210 km/s
and two choices of temperature and broadening to the actual
observations. The LAMOST analysis then re-estimated the bright
alignment. The Gaia analysis kept the published velocities.
With 1% or 2% added light, the two-band LAMOST peak landed within
20 km/s of the inserted speed in all six cases at each level.
At 0.3% this fell to two out of six. With field correction it
was six out of six. In Gaia the corresponding result was four
out of six at each level. These trials share real noise, and
an existing peak can either help or hurt. This exercise sets
no completeness limit.

[Order of the tests](README.md#first-search-in-the-medium-resolution-spectra) ·
[Bright fits](../results/hi-mrs-profiles.csv) ·
[Peaks](../results/hi-mrs-peaks.csv) ·
[Field check](../results/hi-mrs-response.csv) ·
[Wavelength controls](../results/hi-mrs-controls.csv) ·
[Omissions](../results/hi-mrs-omissions.csv) ·
[Gaia tracks](../results/hi-rvs-forecast.csv) ·
[Gaia sensitivity](../results/hi-rvs-peaks.csv) ·
[Controls](../results/hi-rvs-controls.csv) ·
[Injections](../results/hi-mrs-injections.csv)
