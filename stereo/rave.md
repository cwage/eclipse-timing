# Someone else picked out two spectra here

[Morning notes](../MORNING.md) · [Gaia iron feature](absorption.md) · [2012 prediction before opening the published row](rave-plan.md)

**Kovalev (2026) selected the same RAVE observation of TIC 360951739
as a double-lined spectroscopic binary candidate.** Its two velocities
are 51.69 km/s apart. The Gaia model gives 62.51. Agreement on the
presence of two sets of lines and disagreement on their speeds can
both be true.

![RAVE data, two fits to the weakest calcium line, predicted and published speeds](../figures/hi-rave.png)

## Identification and credit

* RAVE J124627.7−764226, observation **20120527_1259m74_069**,
  is 0.58 arcsec from the position used here. The observation ID
  matches exactly. [RAVE DR6](https://doi.org/10.3847/1538-3881/ab9ab9)
  lists 27 May 2012, 09:44:54–11:01:45 UTC, total exposure 3,170
  seconds. We average uniformly over the 4,611-second span because
  we lack individual integration times. The [spectrum](https://www.rave-survey.org/files/fits/20120527/RAVE_20120527_1259m74_069.fits)
  has a nominal resolving power near 7,500.
* [Kovalev, *Searching for Double-lined Spectroscopic Binaries in the RAVE Survey*](https://doi.org/10.3847/1538-4365/aebf86)
  fitted both single and double models. In [machine-readable Table 2](https://content.cld.iop.org/journals/0067-0049/287/2/72/revision1/apjsaebf86t2_mrt.txt)
  this row has `SB2=true`. I counted 2,813 such flags in 518,302
  spectra, matching the paper’s visually selected sample. See
  [the matched row](../data/derived/hi-kovalev.csv). The label is
  significant here since both fits exist even for unselected stars.
* [Gaia’s separate product for double lines](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_intro/ssec_cu6spe_epochdataprod.html)
  gave no double velocities for any of the four targets. The 29
  single-velocity records for TIC 360951739 all have
  `rv_assumed_sb2=false`. The same request for Gaia DR4 source
  10618984517597696, classified SB2 in the two-body table, returned
  32 pairs of velocities. [All four fields and the control](../data/derived/hi-doubles.csv).
* [Bashi & Tokovinin (2024)](https://arxiv.org/abs/2411.17819)
  had also flagged the object as a possible triple. The RAVE fit
  provides outside support for a blend. The assignment of the two
  patterns to a particular pair and a distant companion is a
  further interpretation.

## Comparing like with like

RAVE moves this spectrum to the rest frame estimated using its own
heliocentric velocity, +51.39 km/s. Kovalev reports residual speeds
relative to this shift. Add it back to the two entries +24.87
and −26.82. The barycentric correction from the Sun in this direction
at the time is less than 0.001 km/s. All velocities below are in km/s.

| Method | Higher velocity | Lower velocity | Separation |
|---|---:|---:|---:|
| Gaia prediction, full calcium solution | +73.20 | +10.70 | 62.51 |
| Use the short phase and delay from TESS | +71.14 | +10.70 | 60.45 |
| Published RAVE fit | +76.26 ± 4.33 | +24.57 ± 3.40 | 51.69 |

The quoted formal errors omit template and identification uncertainty.
The catalogue’s single-star solution gives +51.25 km/s and its
reduced chi-square is 0.697 versus 0.678 for two. Its projected
widths for the two components are 47 and 31 km/s. The corresponding
Gaia calcium template widths are 50 and 12. The line patterns can
trade width for separation. I have paired them by the velocity
order here. A single date does not identify them through time.

Omitting one Gaia time block at a time changes the predicted
difference to 54.8–66.4 km/s. Nearly all that change is in the
fast velocity. Varying the seven astrometric inputs jointly using
Gaia’s covariance, holding the spectroscopic coefficients and
inner phase fixed, gives a central 95% range of 61.93–63.08.
The sky orbit uncertainty alone does little to close the gap.
[Forecasts](../results/hi-rave-forecast.csv) · [20,000 covariance draws summarized](../results/hi-rave-astrometry.csv)

## What I found by fitting the recorded light

The [earlier empirical calcium templates](../results/profile-rave.csv)
transferred poorly to this spectrum. The weighted squared error
was 44.8 for one profile versus 65.8 for two, with most of the
difference in the weakest line. That test held the Gaia separation
fixed. Kovalev allowed the velocities and stellar templates to vary.

For this new check I converted RAVE’s air grid to vacuum using the
inverse of the [Morton relation](https://www.sdss4.org/dr12/spectro/spectro_basics/).
I compared the PHOENIX profiles to the 440 samples in 846.5–869.5 nm
outside ±380 km/s of the calcium lines, with a fourth-degree continuum
and an overall line-depth scale. At the predicted velocities the pair
reduces the weighted squared error by 57.4 relative to the smooth
continuum. The single template reduces it by 54.6. A quadratic
continuum reverses that small preference. Using additional wavelengths
or omitting the iron feature also changes the result.
[Fixed comparisons](../results/hi-rave-fit.csv)

Next I moved both profiles together, then varied the gap in 1 km/s
steps. The joint fit adds the three calcium windows out to ±225 km/s,
each with a separate depth, offset and slope. I maximized the
improvement in all four regions at the same velocities. Negative
gaps were allowed. The approximate hot models use 7,000 and 6,400 K.
“Published widths” uses those temperatures, Kovalev’s widths, equal
initial contributions and a single shift at each trial velocity.
It is a comparison with similar assumptions, using different
stellar models from the paper.

| Line shapes | Best gap, joint fit | Advantage of 52 over 63 in weaker lines | Advantage of 52 over 63 jointly |
|---|---:|---:|---:|
| Gaia calcium | 44 | 0.67 | 17.76 |
| Gaia weaker features | 47 | 0.44 | 21.57 |
| Hot, Gaia calcium widths | 53 | 1.56 | 12.74 |
| Hot, published widths | 53 | 1.37 | 9.48 |

The last two columns give decreases in weighted squared error.
Freeing the mixture can shrink these differences. Using the Gaia
calcium widths, the joint advantage falls from 17.76 to about 5.8.
[Summaries](../results/hi-rave-velocity.csv) · [Entire separation curves](../results/hi-rave-separation.csv)

## Noise and real examples

In simulated spectra with the Gaia calcium shapes and a true
63 km/s gap, the weaker features picked the correct separation
in only 53% of trials against 52. Including calcium raised this to
71%. Only 25 of 10,000 joint trials favoured 52 as strongly as the
real observation did. I used the best common shift at each injected
gap, then changed the signs of observed residuals in 5 Å groups in
each region. There are only a few independent groups per calcium
line. Both the sign test and a repeat adding independent Gaussian
noise assume the template is adequate. These experiments measure
the sensitivity of that particular fit. [All noise trials summarized](../results/hi-rave-noise.csv)

There is also a direct control with the same stars. I blurred each
Gaia spectrum to nominal RAVE resolution and sampled on RAVE’s
wavelength grid. The comparison uses 426 non-calcium and 102 calcium
samples with full coverage. The original noise remains in the
Gaia spectra and is correlated by the smoothing. I used the RAVE
relative weights for the same fits. The predictions for each Gaia
date omit its time block from the original velocity fit.

Two Gaia dates had the same order with predicted spacing above
55 km/s. Using the fixed calcium shapes the fits gave 68 and 54 for
predictions of 70.0 and 60.6. With the hotter, broader secondary
template the fits instead gave **−68 and −61**. The component
assignment reversed. Only two dates closely match this geometry.
[All 29 dates and RAVE on common samples](../results/hi-rave-control.csv)

**Bottom line.** The signed velocities in the 2012 spectrum are
sensitive to model choice. I would retain the published candidate
classification, the measured discrepancy, and the separate evidence
for a slow pattern in [four years of Gaia observations](slow.md).
I would keep the [masses](../docs/inner.md) conditional.
