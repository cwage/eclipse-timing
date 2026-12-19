# What a camera watching the Sun caught

[Full STEREO results](results.md) · [Morning notes](../MORNING.md) · [Test plan](README.md) · [Earlier velocities](../docs/fleming.md)

**This is a third system, TIC 350100733.** The dim star beside two
much brighter ones is the point of interest. In [the original STEREO-A
image](https://secchi.nrl.navy.mil/postflight/hi_1/L0/a/img/20080708/20080708_000901_s4h1A.fts)
it takes up a few pixels. The image in the figure is one summed observation,
30 short exposures, with the broad sky glow removed. The graph uses four
years of measurements. It takes many images to see the dip.

![The two neighbours stay nearly level while the third star dims at about half an hour after the original TESS prediction](../figures/hi-first.png)

The original TESS period is about 32 hours and 55 minutes. Wind that
clock back to 2007–10. Every year, the deepest dip in the STEREO light
curve comes later than expected. A fit to 2,373 brightness measurements
puts the centre **32½ minutes late** and the dip **3.28% deep**. A second
extraction through a small circular aperture gives **36 minutes** and
**3.56%**. The vertical orange line marks the original prediction.

The points combine many cycles into 15-minute intervals. The camera made
one observation roughly every 40 minutes. Successive eclipses land at
different points between observations, filling in the shape. A single
measurement can have as much scatter as the entire dip. The fitted depth
and time come from the individual measurements. The bars show formal errors
given the model and noise estimates. They omit systematic uncertainties.

| STEREO-A window | Measured lateness | Wider orbit from TESS | One shorter period |
|---|---:|---:|---:|
| 2007 | 32 min | 27 min | 36 min |
| 2008, development | 32½ min | 27 min | 34 min |
| 2009 | 31 min | 28 min | 31 min |
| 2010 | 35 min | 26 min | 29 min |

The wider-orbit prediction uses Gaia’s orbit shape and fits three numbers
to just three TESS visits. A change of **0.57 seconds** in the period
also brings the early observations close. I used those four years to
choose that change, so the agreement in the last column is a fit.
The first later check in 2011 gives about 12 minutes late. Other years
can test how the difference evolves.

The star was already an X-ray source of interest in 1989. It appears
in the [Kostov et al. candidate list](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J/ApJS/279/50/table2).
The result here is an older photometric record of the eclipses. The
cause of the timing changes, the exact number of cycles back to 1985
and priority for identifying the eclipses remain open.

[Numbers](../results/hi-first.csv) · [Brightness bins](../results/hi-first-bins.csv) · [Calibration stars](../data/derived/hi-stars.csv) · [Original exposure checks](../data/derived/hi-A08-times.csv) · [Code](../src/eclipsetiming/hi_first.py)

## Where does the light go?

![TESS image of the field, the measured light loss at three orbital phases, one light curve and the two neighbours](../figures/hi-where.png)

The top row uses real TESS pixels. I compared 40 minutes around the
predicted centre with the hour on each side marked in orange, interpolating
linearly between the two baselines. At the deep eclipse in sector 72 the
central interval loses 2.86% of the light, and at the shallow one 0.44%.
The corresponding centres of missing light fall within 2.6 and 3.1 arcseconds
of the catalogue target. The two bright stars in the STEREO picture are
248 and 350 arcseconds away. All three TESS fields place both dips within
7 arcseconds of the target. The limited resolution still permits an
unresolved source very close to it.

The last panel on the top row is a useful control. The broad variation in
this system leaves a small apparent loss at three quarters of a turn
(0.12% in this sector). At one quarter the sign reverses (−0.23%).
The [other sectors](../results/hi-tess-where.csv) have smaller signals
between eclipses. This window test measures changes over a few hours.
It can pick up smooth variations as well as eclipses.

The bottom graph is a single TESS eclipse after dividing by a quadratic
baseline fitted to the outer data. Use halfway down and halfway back up to
read off a width of about 73 minutes. Repeating that across [46 complete
events](../results/hi-tess-midpoints.csv) gives a [median width](../results/hi-tess-half.csv)
of 71–72½ minutes in the three sectors. This timing method assumes
no particular shape for the eclipse.

## Can a single period fit both sets of dates?

The shorter clock misses sector 72 by **247 seconds**. To give every
constant period a chance, I let both the period and the reference time
vary. The question is how small the largest miss among the three TESS
visits can be while the clock still fits each of the four earlier ranges
in the figure.

For the original extraction at least one TESS visit must be missed by
**111 seconds**. Measuring TESS halfway down and up gives **102 seconds**.
Doubling the widths of the early ranges gives 72 seconds with the original
TESS reduction and as little as **55 seconds** with a different baseline
fit. These are consistency bounds for specified intervals. They are
sensitive to the widths used. They supply no probability that a particular
cause is correct.

[All reductions](../results/hi-constant.csv) · [TESS predictions](../results/hi-tess.csv) · [Independent numerical check](../tests/test_hi_constant.py) · [Image measurements](../results/hi-tess-maps.csv)
