# A second set of lines in TIC 360951739

[Morning notes](../MORNING.md) · [A free period and checks](slow.md) · [How the calcium fit works](../docs/spectra.md) · [The other field](north.md)

**The strongest new result is the motion.** If the longer orbit
seen in Gaia’s positions also produces the change in eclipse times,
a star on the far side of the common centre of mass should move
the opposite way. The [original fit](../results/gaia-profiles.csv)
found a candidate in three strong calcium lines. We can now see
the expected motion elsewhere in the spectrum.

![Iron feature at two sets of dates, and all 29 velocity measurements](../figures/hi-iron.png)

## Reading the figure

An element in a star absorbs some of the light at particular
wavelengths. When the star moves away from us more quickly, that
indentation in the spectrum moves to longer wavelengths. Here the
movement is about four samples on Gaia’s original scale.

**Left.** Gaia observed this object 29 times. I sorted the dates by
the velocity of the slow component predicted from calcium. For
each set I averaged the measured light at the original wavelengths.
The two colours show the eight lowest and eight highest predicted
velocities. The wider, faster line pattern is still in the data.
The feature is near [neutral iron at 869.1 nm](https://personales.unican.es/carballor/inves/2023GaiaDR3RecioBlanco.pdf#page=26).
It can contain other absorption too.

| Group | Spectra | Centre, nm | Measured, km/s | Predicted, km/s | Measured leaving out one date group, km/s |
|---|---:|---:|---:|---:|---:|
| Lower | 8 | 869.140 | 12.5 | 13.2 | 10.0 to 15.5 |
| Middle | 13 | 869.169 | 22.5 | 23.2 | 20.0 to 27.5 |
| Higher | 8 | 869.237 | 46.0 | 47.5 | 45.0 to 47.0 |

The shift between the extremes is **33.5 km/s measured, 34.3
predicted**. A different zero point would shift all three speeds
together. The calculation takes 869.10343 nm from the deepest
nearby sample of the broadened model. It fits a dip with Gaussian
width 14 km/s plus a straight local continuum, searching −35 to
+85 km/s in 0.5 km/s steps over the same wavelength window for
each group. The grid spacing describes the computation.

Giving all spectra equal weight gives the same shift of 33.5.
Subtracting the estimated faster pattern first gives 34.0.
Trying widths of 11 and 21 km/s gives 32.0 and 36.5. The date
ranges in the table come from omitting groups of visits separated
by less than a day. These ranges measure sensitivity to the sampling.
I chose this feature and illustration after seeing which regions
contributed most. The line by itself cannot establish the orbit.
[All 29 dates](../results/hi-iron-visits.csv) · [Flux at every sample](../results/hi-iron-flux.csv)
· [Centres and alternatives](../results/hi-iron-centres.csv)

**Right.** This comparison does away with the sorting. I searched
each spectrum separately for the best fit to a narrow stellar
template, without a second component or an orbital curve in the
search. The same colour marks the same dates as at left. The curve
is the velocity predicted for the slow component from calcium. For
this plot the reference velocity and line width come from fitting
the calcium windows. The samples used to measure the dots all lie
outside them.

* For a search from −120 to +120 km/s, **22 of 29** positions are
  within 10 km/s. The median absolute difference is **4.4 km/s**.
  A flat line through the median of these measurements misses by
  16.5 km/s. The opposite motion misses by 25.9 km/s.
* Some measurements are way off. The labels on the four triangles
  give their actual velocities. Two spectra taken close together
  can overlap on this scale. Widening the search to ±400 km/s
  leaves 20 within 10, one at the search limit.
* I first fitted an additional broad component phased from TESS.
  The median miss was 4.5 km/s over ±120 and ±200. It grew to **278
  km/s** over ±400. At such large trial shifts even the template’s
  calcium lines can enter the usable wavelengths. Blends and noise
  give competing peaks. Widening the mask to ±570 still leaves a
  median miss of 79 km/s in that broad search. The figure uses
  the simpler single-template check. The per-date fits are useful
  for seeing the trend. They would be poor catalogue velocities.
  [Every search](../results/hi-slow-visits.csv) · [Summary](../results/hi-slow-accuracy.csv)

## Did the other wavelengths predict held dates better?

I split the Gaia baseline into six equal time intervals. For each
one I took the original single- and two-profile [calcium fits
omitting those dates](../results/gaia-profiles.csv). On the remaining
spectra, I fitted a common velocity offset, separate broadening
widths and nonnegative line strengths. I used those to predict the
held spectra. The table counts individual transits and date blocks
for which the pair reduced the weighted squared residual. Each row
uses the same wavelengths on all dates for that target.

| Field | Wavelengths | Better transits | Better blocks | Reduction |
|---|---|---:|---:|---:|
| 360951739 | Full | 26/29 | 6/6 | 1.475% |
| 360951739 | Outside calcium | **25/29** | **6/6** | 0.491% |
| 289095474 | Full | 31/39 | 5/6 | 0.893% |
| 289095474 | Outside calcium | 17/39 | 2/6 | −0.059% |

The changes are small because the error includes all the noisy
wavelengths between lines. The rows overlap and the six training
sets share dates. The original period search used all the Gaia
single velocities. This tests spectral predictions within the
archive. Only the [TESS observations](../docs/early.md) and the
[other instruments](north.md) give separate data sets.

In TIC 360951739 the five alternate atmosphere choices all favour
two profiles in aggregate outside calcium, with 4–6 of the 6 blocks
better. Widening the exclusion from ±380 to ±470 or ±570 km/s still
leaves 23 or 22 better transits. A motionless second component leaves
no signal after removing the fixed spectrum. Reversing its direction
often drives its strength to zero. Those two controls test much the
same thing.

For TIC 289095474 the sign changes as temperatures and masks vary.
A [single visit by LAMOST](north.md) cannot resolve the ambiguity.
The two fields warrant different levels of confidence.

## What was fitted

I used all the [accepted Gaia spectra](../data/derived/hi-gaia-coverage.csv).
The [Gaia epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_intro/ssec_cu6spe_epochdataprod.html)
give samples every 0.025 nm. Keep 846.5 to 869.5 nm. For the main
outside test drop everything within 380 km/s of 850.035, 854.444
and 866.452 nm. The original velocity fits used ±300 km/s.
The remaining 652 and 609 samples per date include a mixture of
features. The table label `metals` means this entire complement.

I used [PHOENIX](https://www.aanda.org/articles/aa/full_html/2013/05/aa19058-12/aa19058-12.html)
spectra sampled in log wavelength, with the model settings in
[the library](../src/eclipsetiming/hi_hot.py). Start at 6,000 K
for both profiles of the first system. For the second use 6,500
and 7,600 K, taking the hotter model for the single profile. Start
at solar composition and log gravity 4. Broaden with a rotation
kernel with linear limb darkening 0.6 and an instrumental Gaussian,
resolving power 11,500 for Gaia and 7,500 for LAMOST. The temperatures
and widths here describe templates.

On each transit subtract a fitted polynomial through degree four
from the data and templates. Scale the residuals by the reciprocal
of that transit’s median quoted flux error. The principal time-series
test also removes the mean spectrum with the corresponding squared
weights. Held spectra get only the mean residual pattern of the
training dates. The per-date search in the figure skips this last
step. The full and alternate reductions are saved.

[Choices in order](north-plan.md) · [Follow-up plan](absorption-plan.md)
· [Shapes](../results/hi-rvs-shapes.csv) · [Validation](../results/hi-rvs-validation.csv)
· [Held transits](../results/hi-rvs-validation-visits.csv) · [Further checks](slow.md)
