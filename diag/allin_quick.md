# All-in quick head-to-head: moored box, plain geometric vs SWENSE all-in

**L2 mesh:** SWENSE all-in is closer to the experiment in pitch (3.27° vs 3.17°, +3 %; plain geometric 2.91°, −8 %) and much closer in the wave (trough at x = −1: −2.7 mm vs −28.7 mm). Plain geometric is closer in surge (+7 % vs +9 %) and heave (+8 % vs +13 %). SWENSE costs 2.0× the core-hours (0.32 vs 0.16).

**Day 4 mesh:** plain geometric is closer in pitch (3.26°, +3 %; SWENSE all-in 2.24°, −29 %) and heave (+6 % vs +14 %). SWENSE all-in is closer in surge (+12 % vs +19 %) and the wave (trough −1.0 mm vs −7.7 mm). SWENSE costs 2.5× the core-hours (0.18 vs 0.07).

## Set-up

- **Build.**
  - Scratch branch `allin-quick` (worktree `fwt_allin`) from `swense-speed-safe` 46073d4, with 2392d09 (zoneFixedPoint) cherry-picked cleanly as 9656ea8.
  - SWENSE is built into `speed/gravity/build/{bins,libs}/ai` with the fluxinator gravity hook.
  - Plain geometric is the existing `g1` binary (a099755). The cherry-pick does not touch plain.
  - Not pushed. Nothing on master. This note is not committed.
- **SWENSE all-in:** geometric gravity (`interfaceForces.gravity.model geometric`), zoneFixedPoint, alphaHExact, alphaIExactReset, and the atmosphere brake (pc totalPressure, Uc pressureInletOutletVelocity on phiComp).
- **Plain all-in:** waveIsoFoam with geometric gravity.
- **Cases:**
  - L2 SWENSE = `speed/gravity/swmoored/geometric` (geometric + brake) plus the three keys. That base differs from M1 only in those keys and the gravity model. The partner is the dd49517 plain geometric L2 run `speed/gravity/moored/geo`.
  - Day 4 SWENSE = M2b plus geometric gravity and the brake. Day 4 plain = P1 (Training Day 3 plain mooredBox, same mesh) plus geometric gravity.
- **Batch runs, 0-23 s:**
  - L2 SWENSE: job 115066, 2 cores (as the partner).
  - Day 4 plain: job 115067, serial (as P1).
  - Day 4 SWENSE: job 115068, 2 cores (as M2b).
- **Metrics:** window 13.04-23 s.
  - a1 = first harmonic, H = mean per-cycle crest − trough. The Stokes II phase is fitted at x = −2 of the SWENSE all-in run of each mesh (the analytic incident).
  - Trough as in troughs.py.
  - Max air \|U\| = over air cells (α < 0.5, \|z\| < 0.29 m) in the written fields, every 1 s on L2 and every 0.1 s on Day 4.

## Gate (200 steps, no body)

| case | steps | max\|Uc\| | max\|pc\| | max\|alpha1 − alphaI\| | verdict |
|---|---|---|---|---|---|
| tutorial waveIsoFoamSWENSE_coarse, all-in | 200 | 0 | 0 | 0 | **pass** (exact) |
| Day 4 wave-only, all-in (extra, has plainBodyZone) | 86 | 5e-16 at step 2, 6e-14 at step 10, 6e-5 at step 40, 8.8e-4 at step 80 | 0.0089 | 1.4e-5 | not exact: round-off grows |

The tutorial has no plainBodyZone, so zoneFixedPoint is inert there. On Day 4 wave-only, where the zone is active, the all-in build starts at round-off but amplifies it to about 1e-3 m/s. The same case with basic gravity (fp build, G2) stayed exactly 0 over 239 steps, so the loss comes from geometric gravity combined with zoneFixedPoint. The cause is not established. A likely candidate: with geometric gravity alpha1 and alphaI are no longer bit-identical (fluxinator advector), and lam = min(1, ρ/ρI) amplifies the difference.
The runs went ahead because the requested gate passed. 1e-3 m/s is small against the moored Uc (0.1-1 m/s).

## L2 mesh

| | plain geometric (dd49517) | SWENSE all-in | plain basic | SWENSE off basic (R1) | SWENSE M1 basic+zfp | SWENSE geo no-zfp | plain L4 basic | experiment |
|---|---|---|---|---|---|---|---|---|
| a1 at x = −2 (mm, vs Stokes II) | 61.1 (+2.2%) | 59.8 (+0.1%) | 60.9 (+2.0%) | 59.8 (+0.1%) | 59.8 (+0.1%) | 60.0 (+0.5%) | 58.4 (-2.3%) | 59.75 (Stokes II) |
| H at x = −2 (mm) | 129.7 (+8.5%) | 120.0 (+0.4%) | 130.3 (+9.0%) | 119.9 (+0.4%) | 119.9 (+0.4%) | 121.8 (+1.9%) | 125.7 (+5.2%) | 119.5 |
| phase at x = −2 vs Stokes II | -5° | +0° | -5° | -0° | +0° | -0° | -2° |  |
| a1 at the box, x = −0.25 | 57.3 (-4.1%) | 59.3 (-0.8%) | 56.3 (-5.7%) | 61.1 (+2.3%) | 59.2 (-1.0%) | 57.5 (-3.7%) | 59.1 (-1.1%) | 59.75 |
| H at the box, x = −0.25 | 126.9 (+6.2%) | 120.3 (+0.7%) | 123.0 (+2.9%) | 133.2 (+11.4%) | 120.0 (+0.4%) | 122.2 (+2.3%) | 129.6 (+8.5%) | 119.5 |
| phase at the box vs Stokes II | -7° | +1° | -8° | -1° | +1° | -2° | -6° |  |
| trough at x = −1 (mm, err) | -75.5 (-28.7), spread 0.4 | -49.5 (-2.7), spread 0.5 | -74.5 (-27.7), spread 1.1 | -58.5 (-11.7), spread 8.5 | -49.7 (-2.9), spread 0.3 | -57.9 (-11.1), spread 4.5 | -48.8 (-2.0), spread 0.1 | −46.8 (Stokes II) |
| surge (mm) | 117.0 | 119.1 | 118.4 | 121.4 | 120.3 | 123.1 | 118.3 | 109.1 |
| heave (mm) | 58.8 | 61.7 | 56.8 | 60.2 | 61.8 | 58.1 | 59.6 | 54.7 |
| pitch (°) | 2.91 | 3.27 | 6.07 | 3.38 | 3.21 | 3.61 | 2.93 | 3.17 |
| line 1 tension amp (N) | 0.554 (mean 0.718) | 0.608 (mean 0.742) | 0.599 (mean 0.751) | 0.688 (mean 0.802) | 0.626 (mean 0.756) | 0.627 (mean 0.754) | 0.586 (mean 0.762) | load cells 0.40, 0.36, 0.49, 0.46 |
| max air \|U\| max / mean (m/s) | 1.70 / 1.00 (10 writes) | 3.33 / 1.93 (10 writes) | 4.36 / 3.69 (10 writes) | 6.33 / 4.93 (10 writes) | 1.74 / 1.47 (10 writes) | 1.85 / 1.68 (10 writes) | n/a |  |
| steps | 4586 | 8580 | 23447 | 27260 | 11411 | 10235 | 23545 |  |
| wall time | 293 s on 2 | 581 s on 2 | 849 s on 2 | 1571 s on 2 | 726 s on 2 | 864 s on 2 | 1396 s on 8 |  |
| core-hours | 0.163 | 0.323 | 0.472 | 0.873 | 0.403 | 0.480 | 3.102 |  |


Experiment (BOX3): surge 109.1 mm, heave 54.7 mm, pitch 3.17°. Line tension load cells 0.40, 0.36, 0.49, 0.46 N; every CFD run is above them.

## Day 4 mesh

| | plain geometric | SWENSE all-in | plain basic (P1) | SWENSE m0 basic | SWENSE M2b basic+zfp | experiment |
|---|---|---|---|---|---|---|
| a1 at x = −2 (mm, vs Stokes II) | 57.4 (-4.0%) | 60.2 (+0.7%) | 58.0 (-2.9%) | 60.4 (+1.1%) | 60.1 (+0.6%) | 59.75 (Stokes II) |
| H at x = −2 (mm) | 119.6 (+0.0%) | 120.2 (+0.6%) | 122.9 (+2.9%) | 122.0 (+2.1%) | 119.9 (+0.3%) | 119.5 |
| phase at x = −2 vs Stokes II | -6° | +0° | -3° | -1° | -0° |  |
| a1 at the box, x = −0.25 | 57.0 (-4.7%) | 58.6 (-1.8%) | 56.5 (-5.4%) | 58.1 (-2.7%) | 58.7 (-1.8%) | 59.75 |
| H at the box, x = −0.25 | 122.5 (+2.5%) | 118.3 (-1.0%) | 123.5 (+3.4%) | 125.9 (+5.3%) | 118.9 (-0.5%) | 119.5 |
| phase at the box vs Stokes II | -11° | +1° | -6° | -1° | +2° |  |
| trough at x = −1 (mm, err) | -54.5 (-7.7), spread 2.8 | -47.8 (-1.0), spread 0.1 | -50.7 (-3.9), spread 0.2 | -54.3 (-7.5), spread 5.1 | -47.8 (-1.0), spread 0.2 | −46.8 (Stokes II) |
| surge (mm) | 129.4 | 122.4 | 120.6 | 121.7 | 120.6 | 109.1 |
| heave (mm) | 57.7 | 62.4 | 58.1 | 59.9 | 62.5 | 54.7 |
| pitch (°) | 3.26 | 2.24 | 2.42 | 2.57 | 2.05 | 3.17 |
| line 1 tension amp (N) | 0.717 (mean 0.840) | 0.622 (mean 0.746) | 0.587 (mean 0.755) | 0.627 (mean 0.747) | 0.613 (mean 0.747) | load cells 0.40, 0.36, 0.49, 0.46 |
| max air \|U\| max / mean (m/s) | 1.24 / 0.75 (100 writes) | 3.44 / 1.03 (100 writes) | 6.84 / 4.59 (100 writes) | 10.06 / 5.43 (100 writes) | 3.61 / 1.93 (100 writes) |  |
| steps | 1713 | 2103 | 10765 | 12804 | 4293 |  |
| wall time | 259 s on 1 | 326 s on 2 | 538 s on 1 | 1077 s on 1 | 410 s on 2 |  |
| core-hours | 0.072 | 0.181 | 0.149 | 0.299 | 0.228 |  |


## One line per mesh

- **L2:** SWENSE all-in is closer to the experiment in pitch (+3 % vs −8 %) and the wave (trough −2.7 vs −28.7 mm). Plain geometric is closer in surge and heave by 2-5 points. SWENSE all-in costs 2.0× the core-hours (0.32 vs 0.16) and takes 1.9× the steps (8580 vs 4586).
- **Day 4:** plain geometric is closer in pitch (+3 % vs −29 %) and heave (+6 % vs +14 %). SWENSE all-in is closer in surge (+12 % vs +19 %) and the wave (trough −1.0 vs −7.7 mm). SWENSE all-in costs 2.5× the core-hours (0.18 vs 0.07).

## Notes

- **Geometric gravity changes plain far more than SWENSE.** Plain pitch: L2 6.07 → 2.91°, Day 4 2.42 → 3.26°. SWENSE pitch: L2 3.21 (M1) → 3.27°, Day 4 2.05 (M2b) → 2.24°.
- **Plain geometric still generates a different wave.** At the box (x = −0.25) its a1 is −4.1 % (L2) and −4.7 % (Day 4), and its phase is 7° and 11° behind Stokes II. SWENSE all-in is within 1-2 % and 1° there.
- **Plain geometric has the lowest air \|U\| on both meshes:** max 1.70 / 1.24 m/s, against SWENSE all-in 3.33 / 3.44 m/s.
