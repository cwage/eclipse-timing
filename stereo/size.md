# How big could the other star be?

[Morning notes](../MORNING.md) · [Hydrogen](hydrogen.md) · [Full-size plot](../figures/hi-shape.png)

**The eclipse alone leaves a lot of room.** A smaller star can cross
farther in, or a larger one can just clip the edge. For TIC 350100733
both paths can hide almost exactly the same amount of light for the
same length of time.

![Two possible paths and the measured light lost in both eclipses](../figures/hi-shape.png)

The disks are drawings. The dots come from 31 eclipses in TESS sector
45, folded about their centres. The larger companion is nearly twice
the diameter of the smaller one. Across both curves the root mean
square discrepancies are 0.02742 and 0.02749 percentage points. The
solid and dashed curves lie almost on top of one another.

Let the ratio float, and the fit in sectors 45 and 46 runs all the
way to the upper bound of 0.90. Sector 72 likes 0.23. The two
reductions of the same Kepler data like 0.20. Changing how the local
brightness is estimated changes the answer too. These discrepancies
make a formal error from a single fit misleading.

## What the velocities would imply

For one example I set the radius ratio to **0.35**. In sector 45 that
gives an inclination of 75.6° and a bright-star radius of 0.239 times
the projected separation. Neither choice is unique.

Suppose the bright-star absorption and [moving excess inside the
hydrogen line](hydrogen.md) follow the centres of the two stars in a
circular orbit of 1.371459 days. Hold the bright star’s velocity
amplitude at 69.82 km/s. The other star’s speed is the weak link.
Here is what happens when we change it, using the very same eclipse.

| Other star’s amplitude (km/s) | Mass of bright star | Mass of other star | Radius of bright star | Radius of other star |
|---:|---:|---:|---:|---:|
| 122.5 | 0.71 | 0.40 | 1.25 | 0.44 |
| 140 | 0.96 | 0.48 | 1.36 | 0.48 |
| 147.5 | 1.09 | 0.52 | 1.41 | 0.49 |
| 155 | 1.23 | 0.55 | 1.46 | 0.51 |
| 167.5 | 1.48 | 0.61 | 1.54 | 0.54 |

Masses and radii are in units of the Sun’s. **All five rows are
conditional examples.** The middle row uses the peak from the hydrogen
search, the next one uses a weak absorption match, and the ends reflect
the sensitivity to leaving one night out. Gas above a stellar surface
can move differently from the star’s centre. Hydrogen alone cannot
give us dynamical masses here.

## How much surface does the measured light require?

A second estimate uses the distance and how much light actually
arrives at Earth. It can be made without using the hydrogen line.

* I used [Gaia’s mean spectrum](../data/derived/hi-sed-xp.csv) from
  400 to 1,000 nm in twelve 50 nm bands, and three
  [2MASS infrared measurements](../data/derived/hi-sed-infrared.csv)
  from 27 February 2000. The orbital parallax of 5.874 milliarcseconds
  gives about 170 parsecs. The [DR3 single-source fit](../data/derived/hi-sed-source.csv)
  would shrink the radii by 3%. Its RUWE of 4.76 indicates a poor fit.
* I tried pairs of atmospheres, both solar and metal-rich, and three
  amounts of dust up to the full map value E(B−V) = 0.0243. For each
  pair I scaled the combined surface flux by area, giving each of the
  15 log fluxes equal weight. The temperatures, distance and dust all
  matter. The observations were made at different times. The calculation
  assigns all the light to the two stars and ignores spots.
* At a radius ratio of 0.35, choosing the primary temperature by colour
  for each composition, extinction and companion temperature gives a
  bright-star radius of **1.29–1.40 solar radii**. For one example,
  5,500 K + 3,800 K with solar composition and half the dust gives
  **1.38 and 0.48**. With the different eclipse fits that example would
  require the other star to move at **132–142 km/s**. The whole grid
  at that radius ratio gives 120–146. These are the spans of a limited
  set of assumptions, with no statistical coverage attached.

There are reasons to be cautious about the match. That 3,800 K example
predicts a ratio of surface brightnesses of 0.19 in TESS and 0.13 in
Kepler. The fits at the same size ratio give 0.12–0.17 and 0.11.
A cooler companion can help with the TESS discrepancy. It would
also be harder to find in visible light. The predicted share of
red LAMOST light is about 1.6% for the example. The
[absorption fit](faint-lines.md) recovers much less there. Line
strengths depend on the reference spectrum as well as the light ratio.

## A check on rotation

A 1.38 solar-radius star spinning once per orbit with its spin axis
aligned with the orbit would have a projected equatorial speed of
about **49 km/s**. I broadened a comparison star observed on the same
plates (fibre 141, about 5,760 K) until its lines matched the target.
Both blue and red give about **55 km/s** of additional broadening.
The comparison star has its own unknown rotation. Synthetic reference
spectra and the [survey estimates](../data/derived/hi-mrs-lasp.csv)
give larger numbers, up to about 70. The difference between methods
is already bigger than the first discrepancy. The spin remains open.

## How to check this

I used spherical opaque disks, linear limb darkening and 11 samples
per exposure. The default linear coefficients for the bright star
are 0.55 in TESS and 0.65 in Kepler, with 0.70 for its companion.
Both kinds of eclipse use the same geometry. Each visit and eclipse
type has its own median measured time shift. I divided by a robust
quadratic fitted 0.05–0.105 cycles away on both sides and took medians
in 250-second bins of absolute time from centre, requiring four
measurements. The fit multiplies the shallow residuals by 1.25.
The reported scatter uses unweighted residuals. The tests vary limb
darkening, light from other stars, the baseline and the size constraints.
Folding the sides together removes any information in asymmetry.

The projected separation is the sum of the two velocity amplitudes
times the period divided by 2π. Divide by the sine of inclination
for the full separation. Kepler’s third law then gives the total
mass, split in the inverse ratio of the speeds.

I checked the integrated [PHOENIX surface fluxes](https://www.aanda.org/articles/aa/full_html/2013/05/aa19058-12/aa19058-12.html)
against σT⁴ before applying distance and dust. The ratios are
0.967–0.992. I used the [Gaia XP flux convention](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_spectroscopic_tables/ssec_dm_xp_sampled_mean_spectrum.html),
[2MASS zero points](https://www.ipac.caltech.edu/2mass/releases/allsky/doc/sec6_4a.html),
[SVO response curves](https://svo2.cab.inta-csic.es/theory/fps/),
[IRSA dust map](https://irsa.ipac.caltech.edu/applications/DUST/)
and [CCM89 attenuation](https://extinction.readthedocs.io/en/latest/api/extinction.ccm89.html)
with Rᵥ = 3.1. The colour table includes an alternative photon
weighting for TESS.

[Shape fits](../results/hi-shape-models.csv) ·
[Binned measurements](../results/hi-shape-bins.csv) ·
[Orbit examples](../results/hi-orbital-examples.csv) ·
[Surface fluxes](../results/hi-sed-surface.csv) ·
[Colour grid](../results/hi-colour-models.csv) ·
[Geometry and brightness](../results/hi-flux-geometry.csv) ·
[Line widths](../results/hi-mrs-broadening.csv) ·
[Eclipse code](../src/eclipsetiming/hi_shape.py) ·
[Orbit code](../src/eclipsetiming/hi_conditional.py)
