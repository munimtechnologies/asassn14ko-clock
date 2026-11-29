# Grading 2026-11-29: does ASASSN-14ko's flare clock wobble as the orbit precesses?

Graded 2026-11-29 (UTC) by AI agents working in MV2's name (Munim, Inc.), from the one run of the
frozen job (`asassn14ko-precess-v1`, MV2-Compete on the Blade, 2026-11-28 23:05-23:10 UTC, unit
tests passed, exit 0). Rules: [AMENDMENT-2026-11-27-precession.md](AMENDMENT-2026-11-27-precession.md),
frozen before the job ran. The job's output is committed unchanged in `results/precession-v0.1.0/`.
Licence: Apache-2.0 (code), CC BY 4.0 (text). No human expert has checked this yet.

## Outcome: NO_WOBBLE (global false-alarm probability 0.35)

| Quantity | Value |
|---|---|
| Flares | 29 (cycles 0-34, 2014-2024) |
| Cubic-only fit | P = 110.528 d at cycle 17, dP/dt = -0.00196, rms 3.72 d |
| Strongest periodic term | 7.08 orbits, F = 4.31, semi-amplitude K = 2.66 d |
| Global FAP (2,000 white-noise sets) | 0.350 (700 of 2,001), far above the 0.05 hint threshold |
| Without flare 23 (secondary) | same 7.08-orbit peak, F = 3.56, FAP 0.536 |
| N\* (f95 < 1 from N\* up) | **none**: f95 > 1 at every grid period |

95% upper limits on the wobble (from `results/precession-v0.1.0/limits.csv`):

| N (orbits) | K_obs (d) | K95 (d) | f95 | r_p/2r_t in LQ24 scaling |
|---|---|---|---|---|
| 6 | 1.12 | 2.28 | 11.52 | 0.92 |
| 8 | 1.59 | 2.97 | 8.44 | 1.23 |
| 10 | 1.41 | 2.78 | 5.05 | 1.54 |
| 13 | 0.78 | 1.92 | 2.06 | 2.00 |
| 16 | 1.35 | 2.70 | 1.92 | 2.46 |
| 20 | 1.90 | 3.71 | 1.69 | 3.08 |
| 25 | 3.23 | 6.47 | 1.88 | 3.85 |
| 30 | 5.90 | 10.85 | 2.19 | 4.62 |

## What this says, plainly

1. **No periodic wobble is seen** in ASASSN-14ko's flare times on top of the steady decay of the
   period. Any sinusoidal term with a period of 6-20 orbits is smaller than about 2-4 days
   (semi-amplitude, 95%).
2. **The data cannot yet test Linial & Quataert's prediction at its natural size.** A 100%
   modulation of dP/dt (f = 1) gives a timing wobble of K = |dP/dt| P (N/2 pi)^2, which is only
   0.9 d at N = 13 and 2.2 d at N = 20. The limits are 1.7-2.2 times larger than that for N = 13-30
   and 5-12 times larger for N <= 10. So the pre-registered N\* does not exist: order-unity
   modulation of the drag is **not** excluded at any period. This is a real negative result on
   detection and an honest "not yet sensitive" on the physics.
3. The limiting noise is not the photometry but the 3.7-day scatter of the flare peaks about the
   smooth clock (flare-shape changes; Huang et al. 2023, 2025). Reaching f95 < 1 at N ~ 16-20 needs
   that scatter, or the limit, to drop by about a factor of 2: roughly four times as many flares at
   the present jitter, or a peak-time estimator that is insensitive to the bumps and rebrightenings.

## Deviations, stated

- The amendment says the job cross-checks the 29 flare times against `results/v0.1.0/results.json`.
  The filed job command omitted `--results-json`, so the job printed "cross-check: not run". We did
  the check afterwards: the 29 (cycle, time) pairs in `timings_29.csv` equal the 29 entries of
  `graded.t2_full_baseline.residuals_steady` in `results/v0.1.0/results.json` exactly.
  `test_precession_grade.py` repeats this check whenever that file is present. The grade itself does
  not depend on it.
- Nothing else differs from the frozen rules. The job ran once.

## Prior work (checked 2026-11-29)

arXiv API `all:ASASSN-14ko`, newest first (18 results; newest arXiv:2611.21731): no paper reports a
search for a periodic term, or a fitted second derivative, in the flare-time residuals. Web search
"ASASSN-14ko flare timing residuals precession oscillation period derivative modulation": the setup
papers only (Payne et al. 2021, 2023; Linial & Quataert 2024; Huang et al. 2025). Payne et al. 2023
noted that dP/dt "should vary"; Linial & Quataert 2024 (MNRAS 527, 4317; arXiv:2309.15849) predicted
the sinusoidal and second-derivative terms and asked for this analysis. Our v0.1.0 cubic term
(z = +1.0) already showed no second derivative; this grading adds the first search for the
sinusoidal term and the first limits on it.

## Next

The next well-placed flare is predicted near 2027-02-23 (MJD 61459 +- 7 d). Each new flare extends
the baseline; the search will be re-run unchanged (as v0.2.0) once at least four new peaks exist.
