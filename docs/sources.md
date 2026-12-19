# Data and prior work

[Morning notes](../MORNING.md) · [Reproduction](reproduce.md) · [Source files and hashes](../data/downloads.csv) · [Compact products](../data/manifest.csv)

Snapshot through 19 December 2026. This is a local observing notebook.
The astronomical observations, pipelines and published catalogues belong
to their respective teams. Files in this project include excerpts,
calibrated measurements, independent reductions and figures. A missing
entry in the searches below says little about discovery priority.

## Observations and geometry

- **NASA TESS**, funded by the NASA Explorer Program. The
  [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/missions-and-data/tess)
  serves [TESScut](https://mast.stsci.edu/tesscut/) calibrated full-frame
  image cutouts. The project uses 13 × 13 pixels per visit.
  [Visit list](../data/derived/visits.csv) · [comparison fields](../data/derived/cohort-visits.csv)
  · [additional fields](../data/derived/extra-visits.csv).
- **TESS-SPOC**. The [SPOC full-frame products](https://archive.stsci.edu/hlsp/tess-spoc)
  comprise independently extracted light curves from the same telescope
  exposures. The [index](../data/derived/pipeline-index.csv) gives MAST
  paths or AWS keys. Five additional [early visits](../data/derived/roberts-ffi.csv)
  are used in the timing reproduction.
- **MIT Quick-Look Pipeline**. [MAST product description and timing advisory](https://archive.stsci.edu/hlsp/qlp).
  Read the [clock note](clock.md) before reusing these files. The
  [product list](../data/derived/qlp-index.csv) has exact v01 filenames
  and numbers of matched exposures. Later releases can differ.
- **TESS All-Sky Rotation Survey**. [MAST light curves](https://archive.stsci.edu/hlsp/tars)
  and Boyle et al. Table 2 in [March](https://doi.org/10.5281/zenodo.18342591)
  and [May 2026](https://doi.org/10.5281/zenodo.19917941). The
  [identifier crosswalk](../data/derived/cohort-crosswalk.csv) uses Gaia
  DR3 IDs. The [sector index](../data/derived/cohort-index.csv) contains
  893 light curve products. A rotation catalogue can include eclipses.
- **ESA Gaia and the Gaia Data Processing and Analysis Consortium**
  (DPAC). The project uses public data from the [Gaia Archive](https://gea.esac.esa.int/archive/).
  The main products are DR4 gaia_source, [nss_two_body_orbit](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html),
  [nss_multiple_orbits](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_multiple_orbits.html),
  variability statistics, epoch astrometry, photometry, and [RVS epoch products](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_intro/ssec_cu6spe_epochdataprod.html).
  The one-velocity solution for a blended object can be misleading.
  The [single-star RVS table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)
  defines the broadening validity and time-series outlier flags used in
  the [three-visit comparison](spectra.md#the-three-visits-that-matter-most).
  See [release issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues).
  Query text and product names are in [fetch.py](../src/eclipsetiming/fetch.py)
  and [cohort_fetch.py](../src/eclipsetiming/cohort_fetch.py).
- **JPL Horizons**. [Vector API](https://ssd-api.jpl.nasa.gov/doc/horizons.html)
  for TESS spacecraft −95 relative to the Solar System barycentre every
  three hours. Project the interpolated ICRF position onto the target direction.
  [Clock implementation](../src/eclipsetiming/tess.py).
- **Planned coverage**. [Sector 114](https://tess.mit.edu/observations/sector-114/)
  and [sector 124](https://heasarc.gsfc.nasa.gov/docs/tess/sector124_summary.html).
  The [original forecasts](../results/predictions-2027.csv),
  [separate TIC 364112579 calculation](../results/predictions-364112579.csv)
  and [additional spectral clocks](../results/predictions-profiles.csv)
  use nominal pointing and dates. They remain unscored.

## Catalogues and credit

| Prior work | What it establishes here |
|---|---|
| [Pinsonneault et al. (2026), Tab1](https://doi.org/10.5281/zenodo.25397634) | Starting point for the comparison study of 159 sources. [Public reconstruction](../src/eclipsetiming/parents.py) |
| [Roberts (2026), v2](https://doi.org/10.5281/zenodo.25149326) | A Gaia DR4 and TESS timing search on 1,839 systems. [Four exact ID matches](../data/derived/roberts-tested.csv) here. [Replay and limitations](roberts.md) |
| [Bashi and Tokovinin (2024)](https://arxiv.org/abs/2411.17819) | Previously flagged TIC 360951739 and HD 268852 as possible triples. TIC 374017545 is in their acceleration table. |
| [Zhou (2024)](https://doi.org/10.3847/2515-5172/ad686b) and [associated PPM table](https://doi.org/10.5281/zenodo.13145789) | TIC 289095474 and HD 108526 were already classed as eclipsing in July 2024. [Two rows matched by TIC and DR3](../data/derived/zhou-2024.csv) |
| [Zhou (2026), full compilation](https://doi.org/10.5281/zenodo.25402338) | [The HD 108526 row](../data/derived/zhou-135422623.csv) gives EA+ELL and points back to Zhou’s 2024 study. |
| [Qiang et al.](https://doi.org/10.3847/1538-4357/adc2fc) | Rotation label for TIC 360951739, eclipse labels for 289095474 and 135422623 as recorded in the [original credit check](../data/reference/README.md#credit). |
| [Martinho et al., ExoMiner++ 2.0](https://doi.org/10.5281/zenodo.17707413) | [Exact target matches](../data/derived/exominer.csv) in the full-frame and two-minute vetting tables. FP concerns a planet interpretation. A stellar dip can be real. |
| [Kostov et al., table 2](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J/ApJS/279/50/table2) | The unvetted list includes 360951739, 350100733 and 135422623. The [Project VULTUR report](https://skydex.org/vultur-kostov-eb-candidates) also associates the HD 108526 eclipses with the target. |
| [Kliapets et al. (2025)](https://arxiv.org/abs/2511.20908) | Three frequencies close to twice the orbital frequency of 289095474. [Measured separately from the 24-hour variation](variation.md). |
| [Borkovits (2022)](https://www.mdpi.com/2075-4434/10/1/9) | Equations for the [conditional light-time and dynamical estimates](physical.md). |

The Zenodo records used for table extraction list CC BY 4.0. The
project selects columns, joins identifiers and remeasures timing
quantities. See the [catalogue loader](../src/eclipsetiming/archives.py)
and [parent sample](../src/eclipsetiming/parents.py) for filenames
and SHA-256 digests. The original four [NASA validation reports](../data/reference/README.md#what-was-tested)
also record short-period signals.

[CDS VizieR](https://vizier.cds.unistra.fr/), [SIMBAD](https://simbad.cds.unistra.fr/)
and the [AAVSO Variable Star Index](https://www.aavso.org/vsx/) supplied
identifications and checks. We kept the [catalogue rows](../data/derived/prior-matches.csv),
[queries including misses](../data/derived/prior-counts.csv) and the
[exact search procedure](../src/eclipsetiming/prior.py). Most joins
use a TIC or Gaia DR3 identifier. VSX uses a 10-arcsecond cone.
A cone may include a near neighbour.

## Ground and historical measurements

- [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html)
  star IDs 120943015, 10277017, 58632848 and 150131227 for TICs 360951739,
  289095474, 350100733 and 135422623 respectively. Credit Shappee et al.
  (in preparation), [Kochanek et al. (2017)](https://doi.org/10.1088/1538-3873/aa80d9)
  and [Shappee et al. (2014)](https://doi.org/10.1088/0004-637X/788/1/48).
- [ASAS-3](https://www.astrouw.edu.pl/asas/) sources 124628−7642.4,
  102516+1106.1 and 122815−4139.6. [SuperWASP archive](https://wasp.cerit-sc.cz/)
  source 1SWASP J122814.84−413932.9. [Survey and visit processing](../src/eclipsetiming/ground.py).
- [RAVE DR6](https://doi.org/10.3847/1538-3881/ab9ab9), observation
  20120527_1259m74_069 of TIC 360951739. The [line fits](../results/rave-predictions.csv)
  include uncertainties beyond the formal velocity error.
- [Kovalev (2026)](https://doi.org/10.3847/1538-4365/aebf86)
  includes the exact RAVE observation of TIC 360951739 in the list
  of visually selected double-lined candidates. [Published row](../data/derived/hi-kovalev.csv)
  from [Table 2](https://content.cld.iop.org/journals/0067-0049/287/2/72/revision1/apjsaebf86t2_mrt.txt). The spectrum was taken in 2012.
  [The test against our predictions](../stereo/rave.md) came after the
  timing, calcium and weaker-line analyses.
- [SDSS APOGEE DR17 visits](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=III%2F286%2Fallvis)
  and [bitmasks](https://www.sdss4.org/dr17/irspec/apogee-bitmasks/).
  [HD 268852](hd268852.md) was the useful match.
- [Fleming, Gioia and Maccacaro (1989)](https://doi.org/10.1086/115170),
  Table III. [Transcribed rows](../data/literature/fleming1989.csv)
  and [identification check](fleming.md).
- [Lacy et al. (2014)](https://doi.org/10.1088/0004-6256/147/1/1), available
  as a [2013 preprint](https://arxiv.org/abs/1310.3856). [HP Aur calculation](hpaur.md)
  using [elements](../data/literature/hpaur.csv) and
  [recorded minima](../data/literature/hpaur-minima.csv).

## Additional methods

- [Santerne et al. on blended line patterns](https://arxiv.org/abs/1505.02663)
  give background on the joint use of velocities and [line widths](widths.md).
- [Johnston et al. on U Gru](https://arxiv.org/abs/2210.06491) discuss
  how an eclipse can modulate observed variability. See the [visibility test](visibility.md).
- [Orosz et al. on KIC 6131659](https://doi.org/10.1088/0004-637X/761/2/157),
  equations 3 and 4, give the close-pair light travel correction and
  the contribution of eccentricity used in the [midpoint test](inner.md).
