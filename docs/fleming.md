# The velocity measurements from 1985–87

[Return to the morning notes](../MORNING.md)

**Follow-up.** [STEREO](../stereo/first-four.md) and [K2](../stereo/k2.md)
supply intermediate observations. A search by the Kepler identifier
also found a 2017 report of the eclipses. This page records the
earlier test using the velocities and TESS alone.

An old name connects the TESS light curve of TIC 350100733 to an X-ray
survey. [SIMBAD](https://simbad.cfa.harvard.edu/simbad/sim-id?Ident=TYC%20841-1368-1)
lists it as TYC 841-1368-1, 1E 1022.6+1121 and 2E 2284. In 1989
[Fleming, Gioia and Maccacaro](https://ntrs.nasa.gov/citations/19890060999)
reported it as a candidate RS Canum Venaticorum system, a type of active
binary. Their study singled out photometric light curves as a missing test.

![15 early velocities, Gaia velocities and four successive primary eclipses in TESS sector 72](../figures/fleming.png)

The upper plots apply exactly the same TESS reference epoch and period to
both sets of velocities. The green curve uses only the Gaia measurements to
estimate a mean and a sine amplitude. The left panel shows the cost of
extrapolating that phase so far back. The lower panel shows four consecutive
cycles in 2023. Each point comes from one accepted TESS image. The roughly
1.37-day repetition contains narrow dips on a broader brightness variation.
The cause of the broad wave is a separate question.

## How close is the period?

I checked [the transcription](../data/literature/fleming1989.csv) visually
against [Table III on printed page 696](https://articles.adsabs.harvard.edu/pdf/1989AJ.....98..692F#page=5).
These are the 15 entries between 1E 1022.6+1121 and the next source in the
left-hand column. Add 2,440,000 to the printed heliocentric Julian dates.
They span 452 days, with 12 of 15 points in the last 17 days. Times were
printed to 0.01 day. Their time scale is assumed UTC and approximately
converted to barycentric TDB. The quoted velocity errors range from 0.81
to 1.74 km/s. All data are retained. The fits have equal weight per entry.

| Input | Period in days | How it was obtained |
|---|---:|---|
| Early velocities alone | 1.371873 | Strongest Lomb–Scargle peak from 0.1 to 10 cycles per day |
| Same search, omit one night at a time | 1.371770–1.371959 | Twelve reruns using the observing night defined by integer BTJD |
| Gaia catalogue velocities alone | 1.371458 | Same period search |
| TESS reference | 1.371459 | Fixed epoch and period used for timing |
| Gaia calcium cores | 1.371448 | Line centres measured from the same spectra as the Gaia velocities |

The difference of about 36 seconds between the first and fourth rows is
the difference between two period estimates. It does **not** establish
a period change. When left free, the sine and cosine at the TESS period
fit the old data with a semi-amplitude of 67.6 km/s, comparable to the
70.0 km/s in the modern Gaia fit. The residual RMS of 13.0 km/s is much
larger than the tabulated velocity errors.

## Where extrapolation breaks down

On the original TESS clock the best early phase offset is +0.107 cycle,
or about 3.5 hours. The modern sine fitted to Gaia has 6.3 km/s RMS on
the training observations and 36.4 km/s RMS when transferred to the
early ones. The TESS linear refit and the three-parameter wide fit yield
34.5 and 26.4 km/s respectively on the early measurements. Both miss
the historical points by more than four times the training scatter.
Even the sign of the wide amplitude changes when the TESS fit is switched
from sector medians to individual events.

There are about 9,200 cycles between the main early observing run and the
TESS epoch. A change of about 1.4 seconds in the adopted average period
can accumulate the observed phase difference over that baseline. One
whole cycle corresponds to roughly 12.8 seconds of average period. We
lack a secure count over the gap. Sampling aliases, variable line shapes,
a clock error and real changes in the orbit remain possible.

The useful historical result is the agreement on the short binary period
and the modern detection of eclipses. Determining whether the period
evolved would need intermediate timings or velocities.

## Audit trail

- [1989 paper](https://doi.org/10.1086/115170) and [table scan](https://articles.adsabs.harvard.edu/pdf/1989AJ.....98..692F#page=5)
- [Per-observation predictions](../results/fleming-epochs.csv), [peak alternatives](../results/fleming-peaks.csv), [night deletions](../results/fleming-periods.csv) and [model comparison](../results/fleming-transfer.csv)
- [Calculation](../src/eclipsetiming/fleming.py) and [time of the check in the analysis sequence](decisions.md)
