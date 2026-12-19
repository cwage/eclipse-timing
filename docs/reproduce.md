# Reproducing the measurements

[Overview](../README.md) · [Reading guide](guide.md) · [Data sources](sources.md)

## Quick check

Run the commands from the project root with GNU Make and uv. The
[Python version](../.python-version) is 3.12.9. The [lockfile](../uv.lock)
pins the libraries. Setup may download them.

```sh
make setup
```

Recompute the velocity period for TIC 33445288, repeat the omitted-date
checks, draw its light and velocity plot and score the timing predictions
for the two other systems. This uses only CSVs in the checkout. It reads
the previously fitted eclipse times for the two timing targets. Extracting
those times from light curves requires the full replay.

```sh
make highlights
```

The [script](../tools/highlights.py) compares seven tables and the plot
byte for byte in a temporary directory. On the original Linux environment
the 44 velocities give 19 h 10 min. The row for TIC 289095474, sector 73,
has median errors of +674.0 and +9.4 seconds.

Check Python style and types, the test suite, Markdown links and the
[product hashes](../data/manifest.csv).

```sh
make check
```

The check covers 654 files in Git, including the interactive viewer.
With the data bundle absent, tests that require its contents are marked
as skipped. A partial bundle fails verification. The five historical
`report` entries preserve old hashes and are outside the current checks.

## Search for a wider orbit

Repeat the [timing search](free-period.md) for two eclipsing pairs and
test the fitted orbits against [Gaia spectra](free-period-spectra.md).
Everything needed is in Git. After setup this runs offline.

```sh
make periods
```

The [example](../tools/periods.py) searches periods from 100 to 3,000 days,
leaves out whole observing seasons and tests simulated observations.
It then compares the fits with Gaia and other surveys. It rebuilds 16 tables,
three plots and the [interactive viewer](#offline-viewers) in a temporary
directory and compares each file byte for byte with the saved copy.

The last lines report the **wider orbit** from the elliptical fit. Each
count gives the number of spectra where that fit predicted the calcium
lines better than the alternative. We chose the best competing fit whose
period differed by more than 10%.

| System | TESS eclipse times | Gaia sky motion | Shorter alternative | Better predictions |
|---|---:|---:|---:|---:|
| TIC 360951739 | 899 days | 895 days | 420 days | 28 of 29 spectra |
| TIC 289095474 | 745 days | 744 days | 375 days | 20 of 39 spectra |

The spectra distinguish the two periods clearly for TIC 360951739.
For TIC 289095474 the difference is small. We knew Gaia’s periods
when we selected the pairs and kept them out of the timing fits.

To stop before any comparison with Gaia or other archives, run just
the fits, simulated measurements and omission tests. Their only data
input is [the list of TESS eclipse times](../data/derived/events.csv).

```sh
make period-fit
```

To repeat only the spectral comparison, start from the saved timing fits.
The two [Gaia DR4](sources.md#observations-and-geometry) files contain
[29 spectra of TIC 360951739](../data/derived/spectra-360951739.npz) and
[39 of TIC 289095474](../data/derived/spectra-289095474.npz).
Together they take less than 1 MB. The [width flags](../data/derived/width-quality.csv)
let you check how the result changes when broad lines are excluded.

```sh
make period-spectra
```

To remeasure the eclipses from two TESS light curve reductions, first
restore the [replay bundle](#replay-bundle).

```sh
make period-light
```

As a check on the inputs, we repeated the three stages in a clean
directory with the code and no reference table, forecasts or prior
results. We added only these files from `data/derived/` at each step.

| Stage | Added inputs | Matching output tables |
|---|---|---:|
| Remeasure eclipses | `curves.npz`, `pipeline.npz`, `qlp.npz` | 2 |
| Fit the original timing series | `events.csv` | 9 |
| Predict the calcium lines | `spectra-360951739.npz`, `spectra-289095474.npz`, `width-quality.csv` | 4 |

All 15 tables matched byte for byte. This checks which data the code
uses. We already knew the catalogue periods when we chose the targets.

## Replay bundle

The matching archive lives locally at
`dist/eclipse-timing-data-2026-12-19.tar.gz`. It contains the 72 NumPy
archives under `data/derived/` and two offline viewers. Each member
has a size and SHA-256 digest in the tracked manifest. The archive
itself has 241,488,308 bytes and SHA-256
`c6d6ef58b78370fd446c876d5845f00c062b750369739c850b06668125899ed4`.

**For the full replay**, place that archive at the path above.
The [restore tool](../tools/bundle.py) checks the complete set of names,
sizes and hashes before installing missing files. A fresh checkout already
has the two spectral files. Restore verifies those and adds the other
72 files. It refuses to replace a different local file.

```sh
make restore
```

Check all 726 current products and run the tests with the archive present.

```sh
make check-full
```

For a clean reproduction, the [replay tool](../tools/replay.py) copies
the code, measurement files and reference tables into a temporary
directory. It starts without saved results, plots, viewers or raw downloads.
It runs the numerical analyses, recreates the figures and viewers and
checks their hashes. The [Makefile](../Makefile) lists each stage.
After setup the replay runs offline. On Linux, the larger stages use
a systemd user scope limited to 20 GB with swap disabled. Stages run
in sequence with a single thread per numerical library.

```sh
make replay
```

The hashes check the exact saved reduction. A different platform, font
or numerical library can change a plot or the last digit of a table.
Inspect those differences before updating the record.

## Offline viewers

Open [figures/free-period.html](../figures/free-period.html) locally
in a browser. Pick either star, compare two candidate orbits and click
**Largest difference**. Then click **Next measured eclipse** to see
an actual measurement. **Compare with Gaia** switches the second curve
to the prediction from the motion on the sky. The file works offline.

Two other viewers in the project root require the bundle.

| File | Contents |
|---|---|
| `eclipses.html` | [181 deep eclipses](early.md) in nine visits. Select a dot or move the time slider to see the corresponding 13 × 13 exposure. |
| `bursts.html` | [Brightenings between eclipses](../stereo/flash.md) seen by Kepler and TESS in TIC 350100733. |

The pixel arrays for `eclipses.html` are in `data/derived/early-frames.npz`
and the corresponding light curves in `data/derived/curves.npz`.
The Kepler pixels and times are in `data/derived/hi-k2.npz`.
The [period tests](../tools/check_free_viewer.py), [eclipse tests](../tools/check_viewer.py)
and [brightening tests](../tools/check_bursts.py)
use Node, local Chrome or Chromium and a pinned Playwright version.
The first run may fetch Playwright. The browser checks run with networking
disabled in the browser context. Check the wider-orbit viewer alone
from a Git checkout.

```sh
make period-browser
```

With the bundle installed, check all three viewers.

```sh
make browser
```

## Packaging from the original research directory

Build the data archive and its checksum in `dist/` from the existing
measurements and viewers. The tool verifies each archived file against
the manifest. The archive remains outside Git.

```sh
make bundle
```

To carry the whole project together, the optional portable archive adds
the code, Markdown, measurements and results to the same data. It runs
the checks and replay in a fresh extraction. Both packaging commands
refuse to replace a different archive with the same name.

```sh
make portable
```

## Original archive reductions

The source files in `data/raw/` are large. The [download inventory](../data/downloads.csv)
records 18,110 files. The [reference notebook](../data/reference/README.md)
comes from the separate TESS project. The [original clip measurements](original.md#priority-and-provenance)
also came from that project. Their import is separate from the downloads
below. The exploratory selection for the original four fields is incomplete.

**The following steps contact external archives.** Repeating the STEREO
search alone takes thousands of requests. Services and files change.
The QLP archive in particular has a [documented clock issue](clock.md).
Use the saved inputs for the original numerical comparison.

```sh
make fetch
```

Compare the original files with the download list.

```sh
make verify-raw
```

Repeat the reductions with the sample manifests, event lists, forecasts
and compact inputs present. An existing result must agree byte for byte.
New trials should use separate output paths.

```sh
make extract
```

## Forecasts

The [pointings](../results/pointings.csv) and
[additional pointing](../results/pointing-364112579.csv) are plans.
After actual exposures are available, the manual commands below
request the selected TESS visits and JPL positions and score the
[frozen predictions](../src/eclipsetiming/score.py). There is no background job.

```sh
make score SECTOR=114
```

```sh
make score SECTOR=124
```

Scores are written to `results/followup/`. The primary statistic is
the absolute median signed timing error, with at least five accepted
deep events. TIC 364112579 has a separate comparison using a fixed
velocity coefficient and its own test of the shallow events. The same
commands also score the [two spectral models](../results/predictions-profiles.csv)
on identical deep eclipses in separate files. See the [scoring rules](decisions.md#supplementary-clocks-for-2027).
