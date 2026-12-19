# The sector 100 time correction

[Morning notes](../MORNING.md) · [Timing methods](methods.md) · [Sources](sources.md)

[What the four affected visits did to a published measurement for TIC 364112579](roberts.md)

**TIC 360951739 really does eclipse early relative to the original
TESS clock.** One public reduction exaggerated the difference. On
the 14 primary windows that pass both sets of cuts, its original
timestamps give a median 766 seconds early. The same measured light
with recalculated timestamps gives **720 seconds early**. Our own
aperture measured on those same exposures gives **727 seconds early**.

![Clock differences between QLP and recalculated times and fourteen paired eclipse timings](../figures/clock.png)

Here “early” is relative to BTJD 1611.014572626 plus 1.312591980681
days per cycle. The wide-orbit forecast already predicted an early
arrival. The original [17-event result](../results/forecast-replay.csv)
is 724 seconds early compared to a forecast of 681 seconds early near
the sector centre. The matched 14-event subset and the 17-event
analysis use different exposure cuts. Neither number is the error
of a new 2027 prediction.

## Which files and times?

The [MAST QLP page](https://archive.stsci.edu/hlsp/qlp) describes
a spacecraft position problem beginning during sector 99 and a
second problem beginning in sector 102. On 19 December 2026 it marked
the sector 100–103 files examined here as pending replacement. This
describes the downloaded **v01 snapshot**. Check the actual file and
its [digest](../data/downloads.csv) before applying any correction
to a different copy. The main analysis has always used the retimed
TESScut series in this project.

The problem is large compared with the timing precision. In the seven
affected products below, QLP time minus the spacecraft time varies by
less than 0.003 s across each sector. The target-specific light travel
correction varies by 99–160 seconds. A single constant offset at the
start of a sector would miss this drift.

| TIC | Sector | Archive minus recomputed, all exposures | Median effect on a deep eclipse | Matched events |
|---:|---:|---:|---:|---:|
| 360951739 | 100 | −117 to −7 s | −46 s | 14 |
| 135422623 | 100 | −175 to −15 s | −79 s | 13 |
| 135422623 | 101 | −276 to −176 s | −225 s | 13 |
| 364112579 | 100 | −106 to −4 s | −39 s | 30 |
| 364112579 | 101 | −236 to −107 s | −176 s | 33 |
| 364112579 | 102 | −123 to +1 s | −54 s | 31 |
| 364112579 | 103 | −231 to −124 s | −176 s | 32 |

The fourth column is the median of event-by-event differences on SAP
flux. It can differ from subtracting two sector medians. On all 166
events it tracks the timestamp difference near the eclipse to within
0.38 s. The median absolute difference between the two **flux**
measurements on the recalculated clock is 7.7 s. One event differs by
215 s. It is HD 108526 cycle 1723, previously flagged for a 230-minute
gap and no exposure within one template width of the centre. It stays
in [the full results](../results/qlp-events.csv).

## Checks on the matching

We compared [23 products](../data/derived/qlp-index.csv) across five
fields from sector 56 onward, using 252,792 QLP frames.

1. Require the same sector, camera, detector and nominal 200 s cadence.
   Undo the TESScut barycentric correction. Use the elapsed time from
   the first frame to assign relative frame numbers. Match to the QLP
   cadence numbers relative to their own first entry. Require matching
   endpoints, monotonicity, near-integer spacing and an exact match for
   every QLP entry. Sector 102 lacks 62 intermediate QLP exposures.
2. Recompute TDB arrival times from TESS positions and the target
   direction. Where available, compare these to TESS-SPOC by actual
   cadence ID. In 11 **earlier** products, all 105,219 matched exposures
   agree to within 0.008 seconds. The extra TESS-SPOC exposure 959971
   for TIC 289095474 in sector 78 has no corresponding frame in these
   other files. There is no direct TESS-SPOC comparison here for the
   seven affected products.
3. The 16 earlier QLP files have small residual offsets. Their medians
   fall within 0.002 s of 2.00 − 0.02 × CCD number, from +1.98 s
   on CCD 1 to +1.92 s on CCD 4. [TESS DRN 30, §2.1](https://tasoc.dk/docs/release_notes/tess_reprocessing-sector_14_19_drn30_v02.pdf#page=6)
   documents a two-second shift and 0.02 s staggered detector
   readouts for earlier mission products. The numerical match is a
   clue. That note covers sectors 14–19 and cannot establish the
   cause here. We did not apply a general correction based on it.
4. Use quality-zero QLP fluxes on the intersection with the TESS
   aperture cuts, keeping values within 25% of the median. Use the
   same exposures and same local model in each fit. Compare QLP
   aperture and detrended flux separately. No measured dip is needed
   to compute the timestamps.

[Per-file clock test](../results/qlp-clock.csv) · [Sector summaries](../results/qlp-eclipses.csv) · [Implementation](../src/eclipsetiming/qlp.py)
