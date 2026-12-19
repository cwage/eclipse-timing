# Eclipse timing with TESS and Gaia

[The 19-hour clip](docs/original.md) · [Guide by star](docs/guide.md) · [Plot index](docs/guide.md#plot-index) · [Illustrated notes](MORNING.md) · [Reproduce the analysis](docs/reproduce.md)

## The star in the video

**TIC 33445288** dims twice every **19 hours and 10 minutes**. TESS
measured the light. Gaia measured how fast the bright star was moving
towards or away from us. Searching the 44 Gaia velocities on their own
recovers the same period to the nearest minute.

[See the plot](figures/tic-33445288.png) · [TESS measurements](data/derived/original-light.csv) · [Gaia velocities](data/derived/original-speeds.csv)

The evidence strongly favours two stars eclipsing each other. A third
star is plausible. An [earlier catalogue](docs/original.md#priority-and-provenance)
already flagged an eclipsing binary candidate.

## Can we predict when an eclipse will arrive?

This test uses **two other systems**, TIC 360951739 and TIC 289095474.
If an eclipsing pair travels around a third star, its light takes longer
to reach us during the farther part of that orbit.

We used the first three TESS seasons for each pair to set the short
orbital clock. Accounting for the changing distance inferred from
Gaia spectra improved the median timing error in all nine later
observing runs. In December 2023 the error for TIC 289095474 fell
from 11 minutes to 9 seconds across 16 eclipses.

![Two light curves and the timing errors for all nine later visits](figures/early.png)

We selected these stars after seeing the archive. [Giving each season
equal weight](docs/early.md#what-breaks-the-sweep) changes the outcome for
one of the nine visits. The [2027 predictions](MORNING.md#a-test-with-new-light)
are a separate test.

## Where to look next

- [All nine visits](docs/early.md) and [individual timing errors](results/early-events.csv)
- [Evidence for a wider eclipse in TIC 360951739](docs/depth.md) and the limits of that interpretation
- [Data sources and prior work](docs/sources.md) and the [order of the tests](docs/decisions.md)

The checkout includes the code, CSV measurements, results and figures.
The [quick check](docs/reproduce.md#quick-check) rebuilds the 19-hour plot
and seven tables from those files. The [full replay](docs/reproduce.md#replay-bundle)
uses a separate local archive of spectra, pixels and interactive viewers.
