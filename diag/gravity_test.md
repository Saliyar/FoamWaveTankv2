# Geometric gravity model (fluxinator) in plain waveIsoFoam, maxCo 0.5

**Question.** Does fluxinator's geometric gravity model remove the spurious air velocity just above the free surface? That
velocity sets the time step in plain and SWENSE runs (`diag/speed_L2.md`).

**Answer.** Yes:
- **Wave only:** max air |U| near the surface ÷2.1 and steps ÷1.42. H moves by 2–3 % at 3 of 10 gauges, from more
  reflection (Kr 0.11 → 0.13).
- **Moored box L2:** air |U| ÷3.9, steps ÷5.1 and wall time ÷2.9. Pitch drops from 1.9× the experiment to 0.92× of it.
  The moored PASS rule holds.

Plain waveIsoFoam only: no SWENSE change, nothing on master, Training repo untouched.

## Step 0: fluxinator

- **Source and build:**
  - github.com/isoAdvector/fluxinator, commit `1fc049b` (2026-11-20).
  - Built against OpenFOAM v2506 with no version adjustments, into
    `/gpfs/hpc-home/projects/dtu_00075/people/sitali/fluxinator/platforms/linux64GccDPInt64Opt/{lib,bin}`.
- **How the solvers call the gravity model:**
  - `gravityModel::New(mesh, default)` runs in `createFields.H`, after the advector.
  - The model is chosen by `interfaceForces.gravity.model` in `system/fvSchemes`.
  - On each outer corrector, `gravityForce.H` computes `gravityF = gravity->force()` before `UEqn`.
  - `UEqn` and `pEqn` use `surfaceTensionForce() + gravityF` in place of `- ghf*snGrad(rho)`.
  - `force() = -ghf*snGrad(rho)`, with `rho` looked up by the name `"rho"`.
  - With more than one outer corrector, `gravityNewTimeWeight` blends the old and new force.
- **geometric model:**
  - Looks up the object `"reconstructionScheme"` as type `Foam::fluxinatorVoF::reconstructionSchemes`, and stops with a
    fatal error if it is missing.
  - On every call, it sets gh from the interface centroids in the interface cells and in `nLayers` (default 2) rings of
    point neighbours. Elsewhere gh is g·x. Then `ghf = interpolate(gh)`.
  - It uses the reconstruction made at the start of the advection step (from α at the old time). It does not
    reconstruct again.
  - ghRef comes from `constant/hRef` (default 0).
- **constantHeight model:** fixes gh at a given `interfacePoint`, the exact height of a flat interface:
  `force = -(g·interfacePoint - ghRef)·snGrad(rho)`. It is only meant for flat-interface tests.
- **Run-time switches and defaults:**

  | Switch | interIsoGoam default | fluxinator default |
  |---|---|---|
  | gravity model | basic | geometric |
  | PIMPLE `convectionNewTimeWeight` | 1 (implicit) | 0 (explicit; needs `interfaceUpwind`) |
  | PIMPLE `ddtCorr` | yes | no |
  | `nInitialReconstructions` | 0 | 3 |

  With `nOuterCorrectors > 1`, `convectionNewTimeWeight`, `gravityNewTimeWeight` and `outerNewTimeWeight` default to 0.5.
- **Moving mesh: nothing blocks it.**
  - fluxinator keeps interIsoFoam's mesh-motion path: `mesh.update()`, gh recomputed when the mesh changes, `correctPhi`,
    `Uf`.
  - The isoAdvector makes U relative to the mesh when `mesh.moving()`, as in stock.
  - The models read `mesh.C()` and `mesh.Cf()` on every call.
  - None of the cases in `run/` has a moving mesh.
- **Conflicts with our isoAdvection setup:**
  1. **Advector type.** waveIsoFoam uses the stock `Foam::isoAdvection` (geometricVoF). The geometric model only accepts
     fluxinatorVoF's reconstruction.
  2. **Headers.** The two VoF libraries have headers with the same names and the same include guards, so one source file
     cannot include both.
  3. **fluxinatorVoF is not bit-identical to stock.** The differences are lazy reconstruction, old-time storage and a
     rewritten plicRDF boundary normal. Effect, both with basic gravity:
     - residuals differ at about 1e-8 (relative) from step 17;
     - U differs by 0.07 m/s after 3 s;
     - H after 23 s differs by at most 0.4 %.
  4. **gh reference.** The models use `constant/hRef`; waveIsoFoam uses `seaLevel`. The two must agree (seaLevel is 0
     here).

## Step 1: hook in waveIsoFoam (commit `a099755` on swense-speed-safe)

- **Build.** The hook is compiled only when `FLUXINATOR_DIR` points to a built fluxinator. It links fluxinator's
  `fluxinatorVoF` and `gravityModels` libraries and copies no fluxinator source.
- **Selection.** The model is selected as in interIsoGoam: `interfaceForces { gravity { model geometric; } }` in fvSchemes.
- **What the entry switches.** With the entry, the interface is advected by fluxinatorVoF's isoAdvector. That advector
  sits in its own source file (`waveIsoAdvectorFluxinatorVoF.C`), behind `waveIsoAdvectorInterface.H`.
- **hRef check.** At start, the solver checks that hRef matches seaLevel.
- **Defaults.** Without the entry, or without `FLUXINATOR_DIR`, the solver code is unchanged.
- **GATE: passed.** Day 4 wave-only case, 135 steps. Hooked build without the entry against master 0da9a16:
  - all 334 written field and gauge files are bit-identical;
  - the logs are identical apart from a CPU-time line.

## Step 2: wave only (Day 4 WaveOnly/waveIsoFoam)

**Runs.** Medium mesh (3800 cells), 23 s, maxCo 0.5, serial, all on g-04-c0286 at the same time:
- **m0:** master;
- **basic:** hooked build, `model basic` (fluxinatorVoF advector, standard force) — the "standard" run;
- **geo:** hooked build, `model geometric`, nLayers 2.

**Air velocity.** "Max air |U|" is the maximum over the writes (every 0.1 s) in each window, over cells with α < 0.5 whose
centre is 0–0.1 m above the local surface. The surface is eta(x) = z_bottom + Σ α dz over the column.

**Table 1a: per 1 s window.**

| Window | m0 max air \|U\| [m/s] | basic | geo | m0 mean dt [ms] | basic | geo |
|---|---|---|---|---|---|---|
| 0–1 s | 0.286 | 0.286 | 0.087 | 25.0 | 25.0 | 27.0 |
| 1–2 s | 0.751 | 0.751 | 0.279 | 29.4 | 29.4 | 50.0 |
| 2–3 s | 0.802 | 0.799 | 0.376 | 16.4 | 16.4 | 26.3 |
| 3–4 s | 0.942 | 0.920 | 0.490 | 17.9 | 17.9 | 25.0 |
| 4–5 s | 1.691 | 1.685 | 0.646 | 12.5 | 12.5 | 20.0 |
| 5–6 s | 1.323 | 1.523 | 0.620 | 11.9 | 12.0 | 19.6 |
| 6–7 s | 1.409 | 1.309 | 0.599 | 12.2 | 12.2 | 19.6 |
| 7–8 s | 1.156 | 1.236 | 0.669 | 12.0 | 12.5 | 16.7 |
| 8–9 s | 1.282 | 1.169 | 0.615 | 12.3 | 12.5 | 17.2 |
| 9–10 s | 1.419 | 1.395 | 0.718 | 11.9 | 12.7 | 16.4 |
| 10–11 s | 1.297 | 1.200 | 1.006 | 12.2 | 12.5 | 16.7 |
| 11–12 s | 1.236 | 1.425 | 0.756 | 11.2 | 11.6 | 15.6 |
| 12–13 s | 2.571 | 2.514 | 1.014 | 10.9 | 11.2 | 16.4 |
| 13–14 s | 1.589 | 1.383 | 0.795 | 11.5 | 11.4 | 15.2 |
| 14–15 s | 2.492 | 2.700 | 1.104 | 10.8 | 10.6 | 15.4 |
| 15–16 s | 1.315 | 1.501 | 0.824 | 11.1 | 11.5 | 15.2 |
| 16–17 s | 2.680 | 2.894 | 1.331 | 10.3 | 10.1 | 14.9 |
| 17–18 s | 1.397 | 1.641 | 0.823 | 11.0 | 10.9 | 15.2 |
| 18–19 s | 2.860 | 2.895 | 1.161 | 9.9 | 10.1 | 15.2 |
| 19–20 s | 1.464 | 1.456 | 0.824 | 10.9 | 11.4 | 14.9 |
| 20–21 s | 2.708 | 2.816 | 1.160 | 10.3 | 10.0 | 14.9 |
| 21–22 s | 1.349 | 1.566 | 0.811 | 10.9 | 11.0 | 15.2 |
| 22–23 s | 2.539 | 2.780 | 1.194 | 10.3 | 9.8 | 14.5 |
| **3–23 s, mean of windows** | **1.736** | **1.800** | **0.858 (÷2.10)** | | | |
| **3–23 s, peak** | 2.860 | 2.895 | 1.331 (÷2.18) | | | |

**Table 1b: wave height over the last 5 periods (13.04–23 s), against Stokes II (H = 0.1195 m).**

| x [m] | m0 H/Hth | basic H/Hth | geo H/Hth | geo vs basic | basic vs m0 |
|---|---|---|---|---|---|
| −2.00 | 0.993 | 0.992 | 0.995 | +0.3 % | −0.1 % |
| −1.50 | 0.952 | 0.949 | 0.920 | **−3.1 %** | −0.3 % |
| −1.00 | 1.075 | 1.078 | 1.090 | +1.1 % | +0.2 % |
| −0.50 | 1.086 | 1.091 | 1.114 | **+2.1 %** | +0.4 % |
| −0.25 | 1.043 | 1.042 | 1.059 | +1.6 % | −0.1 % |
| 0.25 | 0.911 | 0.912 | 0.903 | −1.0 % | +0.1 % |
| 0.50 | 0.958 | 0.957 | 0.942 | −1.5 % | −0.2 % |
| 1.00 | 1.047 | 1.048 | 1.043 | −0.5 % | +0.1 % |
| 1.50 | 1.084 | 1.084 | 1.108 | **+2.2 %** | +0.1 % |
| 2.00 | 0.994 | 0.995 | 1.000 | +0.5 % | +0.1 % |
| **Mean over gauges** | 1.014 | 1.015 | 1.018 | +0.3 % | 0.0 % |
| **RMS error vs theory** | 6.0 % | 6.1 % | 7.6 % | | |

**Table 1c: cost.**

| | m0 | basic | geo |
|---|---|---|---|
| Steps | 1885 | 1870 | 1316 (÷1.42 vs basic) |
| Wall time (clock) | 51 s | 48 s | 41 s |
| ExecutionTime | 41.9 s | 39.3 s | 31.8 s (−19 % vs basic) |
| Cost per step | 22.2 ms | 21.0 ms | 24.2 ms (+15 %) |
| p_rgh iterations per step | – | 51.8 | 51.1 |

**Reading the results.**
- **Air velocity.** The geometric model halves the spurious air velocity in every window after 2 s.
- **Time step.** dt grows by 30–50 %. The steps fall by 1.42×, less than the 2.1× drop in velocity. A likely reason is that
  the next-fastest cells, away from the surface, start to set the step.
- **Wave height.** The mean wave height barely changes (+0.3 %). The along-tank pattern of H strengthens: its spread
  (max−min)/(max+min) goes from 0.089 to 0.104. That pattern repeats every ~2 m (L/2), which looks like a partial standing
  wave, so geometric gravity probably raises reflection. This is not the README's Co problem, which inflated H itself, but
  3 gauges still move by more than 2 %, so the stop rule applies.
- **Cost per step.** It is 15 % higher, against the README's 3–6 %. The pressure iterations are unchanged, so the extra
  time is in building gh: interface marking, rings and stencils on every call.

## Step 2b: reflection fit, wave only (no new run)

**Method.**
- At each of the 10 gauges, fit the 13.04–23 s signal by least squares with a mean and 3 harmonics of T. The
  first-harmonic complex amplitude is Z(x).
- Fit Z(x) = a_I e^{−ikx} + a_R e^{+ikx}, with Kr = |a_R|/|a_I|, in three ways:
  - all 10 gauges, k from linear theory (L = 4.040 m);
  - all 10 gauges, k fitted;
  - each gauge pair (Goda–Suzuki), skipping pairs with |sin(k Δx)| < 0.3, which leaves 41 pairs.
- Script: `speed/gravity/kr.py`; output: `wave/kr.txt`.

**Table 1d: incident wave and reflection.**

| | m0 | basic | geo |
|---|---|---|---|
| Incident H_I (all 10, linear k) | 0.1137 m | 0.1137 m | 0.1135 m (−0.2 %) |
| **Kr, all 10, linear k** | 0.108 | **0.110** | **0.131** |
| Misfit of the linear-k fit (RMS, relative to \|Z\|) | 7.0 % | 7.0 % | 7.2 % |
| Kr, all 10, k fitted | 0.102 | 0.104 | 0.125 |
| Fitted wavelength | 4.168 m | 4.168 m | 4.171 m |
| Misfit of the fitted-k fit | 3.7 % | 3.7 % | 4.0 % |
| Kr, gauge pairs: median (IQR) | 0.114 (0.089–0.147) | 0.114 (0.090–0.147) | 0.133 (0.108–0.175) |

**What this shows.**
- **More reflection, same incident wave.** The incident wave is the same in all three runs (within 0.2 %). Geometric
  gravity raises the reflection coefficient from 0.110 to 0.131, about +0.02 or +19 %, whichever fit is used.
- **That explains the H changes.** The stronger along-tank H pattern in Table 1b comes from this extra reflected wave,
  not from a change in the incident wave. This is unlike the README's Co problem, which changed the wave height itself.
- **Wavelength.** The fitted wavelength is 3.2 % longer than linear theory in all three runs, so that comes from the base
  scheme and mesh, not from the gravity model.

## Step 3: moored box L2 (AR1 plain L2, Day 4 moored regular wave)

**Runs.**
- Mesh: the AR1 L2 mesh copied from `FoamWaveTank_AR1_runs/plain_L2` (4068 cells).
- Settings: 23 s, maxCo 0.5, 2 cores, fields written every 1 s.
- m0, basic and geo ran at the same time on g-04-c0286, with the same builds as step 2.
- m0 reproduces the original plain_L2 step count exactly (23 265 steps).

**Measurements.**
- **Max-Co cell:** Co rebuilt from the written phi with the AR1 `speed/a3.py`.
- **Max air |U|:** air cells (α < 0.5) above, and within 0.1 m of, the nearest interface-cell centre (0.01 < α < 0.99),
  taken at every 1 s write. This mesh has refinement, so the column method of Table 1a does not apply.
- **K:** the time mean of Co/dt_prev over 1–23 s, as in `speed_L2.md`. It reproduces 516 1/s for plain_L2.
- **Motions:** first-harmonic amplitude A1 over 13.04–23 s (fit of a mean + 3 harmonics). The experiment (Wu et al.
  BOX3) is fitted over 30–39.97 s, as in the AR1 series.

**Table 2a: cost and time step.**

| | m0 | basic | geo |
|---|---|---|---|
| Steps | 23 265 | 23 447 | **4 586 (÷5.11 vs basic)** |
| Cost per step | 37.3 ms | 35.4 ms | 60.2 ms (+70 %) |
| ExecutionTime / wall time | 868 / 894 s | 830 / 849 s | 276 / 293 s (÷2.9) |
| K = Co/dt, time mean 1–23 s | 516 1/s | 521 1/s | 101 1/s |
| Max-Co cell, t = 5 s (x, z, α1, \|U\|) | −0.377, 0.041, 1e-6, 2.16 m/s | −0.377, 0.041, 4e-7, 2.17 m/s | −0.339, 0.026, 0, 0.96 m/s |
| Max-Co cell, t = 12 s | 0.341, 0.080, 1e-3, 2.55 m/s | 0.386, 0.012, 2e-3, 3.39 m/s | 0.339, 0.015, 1e-3, 0.33 m/s |
| Max-Co cell, t = 20 s | 0.344, 0.079, 6e-4, 2.56 m/s | 0.351, 0.072, 5e-4, 2.58 m/s | 0.335, 0.065, 1e-3, 0.40 m/s |
| Max air \|U\| near the surface, 3–23 s writes: mean (max) | 3.53 (4.34) m/s | 3.51 (4.36) m/s | **0.89 (1.70) m/s, ÷3.9** |

- **The max-Co cell stays in the same place.** In all three runs it is an air cell beside the box, just above the free
  surface (|x| ≈ 0.34–0.39 m).
- **But the velocity there drops.** With geometric gravity, |U| in that cell falls from 2.2–3.4 m/s to 0.3–1.0 m/s.
- **What then sets the step.** The binding Co then comes from small cells near the box and the mesh-relative flux, not
  from spurious velocity.
- **Cost per step.** It rises 70 % here (15 % in wave only), while the linear solves per step are unchanged (p_rgh 170
  against 168 iterations). The extra time is the gh build on every call: interface marking, rings and the parallel
  stencil setup.
- **Net result.** The run is still 2.9× faster in wall time.

**Table 2b: motions. A1 with the mean in brackets; window 13.04–23 s.**

| Quantity | m0 | basic | geo | Experiment A1 | geo vs basic | basic vs exp | geo vs exp |
|---|---|---|---|---|---|---|---|
| Surge A1 [mm] | 117.6 (13.0) | 118.4 (13.2) | 117.0 (8.2) | 109.1 | −1.2 % | +8.5 % | +7.3 % |
| Heave A1 [mm] | 56.7 (−12.5) | 56.8 (−12.5) | 58.8 (−11.7) | 54.7 | +3.5 % | +3.9 % | +7.5 % |
| Pitch A1 [deg] | 6.37 (2.81) | 6.07 (2.76) | 2.91 (0.59) | 3.17 | **−52 %** | **+92 %** | **−8 %** |
| Line-1 tension A1 [N] | 0.59 (0.74) | 0.60 (0.75) | 0.55 (0.72) | 0.36–0.49* | −7.5 % | above all | above all, but closer |

\*Experiment load cells A1: 0.400 / 0.360 / 0.492 / 0.460 N. Which channel is line 1 is unknown. All four are below both
runs, so geo (0.55 N) is closer to the experiment than basic (0.60 N), whichever channel it is.

**What the motions show.**
- **Pitch is the large change.** Standard gravity gives about twice the measured pitch amplitude, in both m0 and basic.
  Geometric gravity gives 2.91° against 3.17° measured. The geo time trace still peaks at about 7–8° against about 4°
  measured, so a strong higher harmonic remains (figure).
- **Surge is unchanged.**
- **Heave rises 3.5 %.** That moves it slightly further from the experiment, but it stays within 5 % of basic.
- **Mean offsets.** The mean surge and mean pitch offsets also drop (13 → 8 mm, 2.8° → 0.6°).
- **Figure:** `/gpfs/hpc-home/projects/dtu_00075/people/sitali/FoamWaveTank_AR1_runs/speed/gravity/moored/geo_vs_exp.png`
  (geo and master plain L2 against the experiment).

## Verdict against PASS

**First round (wave only): FAIL, stopped at step 2.**
- **H within 2 % of standard: no.** 3 of 10 gauges are off by 2.1–3.1 %, though the mean is +0.3 %.
- **Max air \|U\| down by at least 2×: yes** (÷2.1 mean, ÷2.2 peak).
- **Moored steps and motions:** not run in this round.

**Second round, moored rule (steps ≥ 1.5× fewer than basic; each motion within 5 % of basic or closer to the
experiment): PASS.**
- **Steps:** ÷5.1 (4 586 against 23 447). Wall time is ÷2.9.
- **Surge:** −1.2 % from basic.
- **Heave:** +3.5 % from basic.
- **Pitch:** −52 % from basic, but −8 % from the experiment against +92 % for basic.
- **Line-1 tension:** −7.5 % from basic, and closer to all four experimental load cells.

**Open points before porting to SWENSE:**
- **Reflection.** In wave only, Kr rises from 0.11 to 0.13 (Table 1d).
- **Cost of gh.** Each step costs 15–70 % more, which a cheaper gh build (for example reusing the stencils) could reduce.

## SWENSE (waveIsoFoamSWENSE, Rev1)

Commits `96e1dd9` and `9da2048` on swense-speed-safe, not pushed. Built only with FLUXINATOR_DIR, with the same switch as
plain waveIsoFoam (fvSchemes `interfaceForces { gravity { model basic | geometric; } }`).

### Step 0a: plain moored runs (no new run)

Max Co per 1 s, from the Co printed before each step:

| s | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| basic | .53 | .56 | .52 | .53 | .55 | .55 | .57 | .53 | .53 | .52 | .60 | .61 | .56 | .57 | .55 | .56 | .53 | .52 | .58 | .58 | .53 | .52 | .55 |
| geometric | .78 | .66 | .74 | .60 | .62 | .58 | .60 | .64 | .56 | .62 | .63 | .66 | .57 | .68 | .56 | .66 | .59 | .58 | .57 | .79 | .59 | .66 | .57 |

- **Overshoot.** Geometric overshoots maxCo 0.5 more than basic: up to 0.79 against 0.61. Its steps are about 5× longer,
  so the Co of the next step is less well predicted.
- **Water volume.** The domain mean of alpha.water falls by 1.23 % in basic and 1.18 % in geometric over 23 s (maximum
  deviation 2.28 % in both). This is the wave entering the tank and the exchange in the relaxation zones, not a
  conservation error: the two runs end 0.05 % apart.

### Step 0b: where gravity enters Rev1 (line numbers at `9808997`)

- **Solve, complementary term:**
  - `swenseUcEqn.H:416`: `-ghf*snGrad(Drho)` in the Uc momentum equation;
  - `swensePcEqn.H:32`: `phig = -ghf*snGrad(Drho)*rAUf*|Sf|`.
- **Solve, incident face term** (`faceG = snGrad(pInc - rhoI gh) + ghf snGrad(rhoI)`, `swenseUcEqn.H:303`). It reaches
  the Uc and pc equations as `faceLim = (1 - lamf) faceG` wherever lam < 1. **limitedClosure and plainBodyZone are on in
  both the Day 4 wave-only case and swense_L2,** so this term is active: in the body zone and in the limited cells the
  solver solves the total equation through it.
- **Discrete incident hydrostatics** (`swenseHydroDiscrete.H:33,50`; on in Day 4 wave-only through `incidentHydrostatic
  discrete`, off in swense_L2): the column march uses `ghf`, so that the hydrostatic part of faceG is exactly 0.
- **Incident pressure balance** (`swenseBalanceFlux.H:27`, off in both cases): `ghf*snGrad(rhoI)`.
- **Cell-centre gh** (unchanged by the port):
  - `p = pInc + pc + Drho gh` and `p_rgh = p - rho gh`: `swensePcEqn.H:115,119,122`, `swenseTimeLoop.H:190-191`,
    `swenseSetup.H:360-379,991-992`;
  - `pcAtmosphereConsistent`: `swensePcEqn.H:42`;
  - reset in zone: `swenseResetInZone.H:66,108,112,139`.
- **Definitions and the moving mesh:** `swenseSetup.H:351-352`, `swenseTimeLoop.H:77-78`.
- **Logs only** (keep ghf): `swenseUcEqn.H:259`, `swenseZoneSourceLog.H:28`, `swenseUcCellLog.H:116`, `swenseBudget.H:105`,
  `swenseTheorem.H:66,98`.

My first plan treated faceG and the discrete hydrostatics as switches that are off by default. Both are on in these
cases; see Gate B.

### Step 0c: the gravityModel API of fluxinator

- **Names are fixed.** The geometric model reads the registered `"reconstructionScheme"` and the volScalarField `"rho"`
  from the mesh registry. `calculateGhf()` is private; only `force()` and `ghf()` are public.
- **Two isoAdvectors.** The alpha1 advector, built first, registers its reconstruction under that name. The alphaI one
  fails to register, silently, exactly as with the two stock isoAdvections now.
- **Adapter (`swenseGeometricGravity.H`), no copied source.** There is one model instance per interface. Around the alphaI
  instance's `force()` the registry is swapped:
  - alpha1's reconstruction is checked out and alphaI's checked in;
  - rho is renamed to a temporary name and rhoI to `"rho"`;
  - both are restored after the call, and `ghf()` is kept as ghI_f.

### Implementation

With the entry, both alpha1 and alphaI are advected by the isoAdvector of fluxinatorVoF, through the advector wrapper of
waveIsoFoam (which gains `advect(Sp)` and `reconstruction()`).

- **basic:** every term is unchanged, apart from the forced reconstruction below.
- **geometric:**
  - **Uc and pc:** `-(ghA_f snGrad(rho) - ghI_f snGrad(rhoI))` in place of `-ghf snGrad(Drho)`.
  - **faceG, the discrete hydrostatic march and the balance flux:** ghI_f in place of ghf. So where the closure adds faceG
    back, the total is the geometric `-ghA_f snGrad(rho)`.
  - **pc and p:** they keep the cell-centre gh.
- **Forced reconstruction.** Both fractions are reconstructed again, forced, once per alpha update. The fluxinator advector
  reconstructs at the end of `advect()`, but SWENSE changes alpha1 (relaxation) and alphaI (reset) after that.

### Gate A: switch off — PASS

The hooked build without the entry is bit-identical to master `0da9a16`, built from an export, on the Day 4 SWENSE
wave-only case:
- 218 steps to 2.5 s;
- Time, deltaT, Courant and `SWENSE check` lines identical;
- 451 files in the time directories and postProcessing identical.

The check was repeated after each code change.

### Gate B: pure waves, switch on — FAIL as specified

**The premise does not hold in this case, even on master.**
- In master, Uc is 2.1e-4 m/s at step 1 and alpha1 − alphaI is 6.9e-6 from step 2. Later these reach about 1 m/s and
  0.3–0.6.
- The cause is the reset and relaxation of alphaI and the limited closure.
- So "Uc = 0 and alpha1 = alphaI every step" cannot hold for basic either.

**What holds exactly.** Where alpha1 = alphaI bit for bit (step 1, the only such step), the geometric run gives
max|ghfA − ghfI| = 0 and max|F| = 0. The two gh fields and the two products are identical, as designed.

**Three versions of the port** (Day 4 SWENSE wave-only, 23 s, serial; all with the fluxinator advector):

| | basic | geometric v1 (stale reconstruction) | geometric v2 (faceG with ghf) | geometric v3 (final) |
|---|---|---|---|---|
| Steps to 23 s | 2 021 | (stopped at 2.2 s: dt 8× below basic) | 7 204 | **2 059** |
| Wall time | 154 s | – | 470 s | 159 s |
| max\|Uc\| median over steps | 0.93 m/s | about 7.9 m/s (at 2 s) | 3.96 m/s | 1.10 m/s |
| Mean air \|Uc\| (band \|z\| < 0.29), median | 0.094 m/s | – | 0.372 m/s | 0.099 m/s |
| max\|Δη\| vs basic, 10 gauges | – | – | 1.7–9.2 mm | **2.4–5.8 mm** |

- **v1: stale reconstruction.** gh came from interfaces reconstructed before the relaxation and reset. The term was then
  non-zero where alpha1 = alphaI after relaxation.
- **v2: faceG with ghf.** In the closure cells the total gravity was `-ghA_f snGrad(rho) + (ghI_f − ghf) snGrad(rhoI)`.
  The largest Uc sat in air cells with alpha1 ≈ 0 and alphaI 0.02–0.3.

Final version (v3), first-harmonic wave height over 13.04–23 s:

| x [m] | −2.0 | −1.5 | −1.0 | −0.5 | −0.25 | 0.25 | 0.5 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|---|
| Stock master-equivalent (Day 4 `wave_off`), H1 [mm] | 121.0 | 117.6 | 118.5 | 120.3 | 119.7 | 116.0 | 114.2 | 117.4 | 116.6 | 118.0 |
| Basic, fluxinator advector, H1 [mm] | 121.0 | 117.5 | 118.4 | 120.3 | 119.7 | 116.0 | 114.3 | 117.4 | 116.6 | 118.0 |
| Geometric, H1 [mm] | 120.5 | 119.4 | 119.6 | 119.8 | 119.5 | 117.4 | 115.7 | 117.6 | 116.8 | 118.0 |
| Geometric vs basic | −0.4 % | +1.6 % | +1.0 % | −0.5 % | −0.2 % | +1.2 % | +1.2 % | +0.2 % | +0.1 % | −0.1 % |
| max\|Δη\| geometric vs basic, 0–23 s [mm] | 2.4 | 3.5 | 2.9 | 3.1 | 2.6 | 3.3 | 5.8 | 4.7 | 5.5 | 3.7 |

- **The 0.1 mm criterion is out of reach in this case for any change.** Swapping only the advector (stock → fluxinator,
  both basic) already moves the gauges by 1.2–2.8 mm, although H1 changes by at most 0.1 %.
- **Geometric changes H1 by −0.5 to +1.6 %.** That is within the 2 % stop rule used for plain in round 1.
- **No gain in wave-only SWENSE.** Steps are +2 %, and the air |Uc| is unchanged.

### Step 3: moored L2

**Not run (stop rule of Gate B).** The cases are ready in `speed/gravity/swmoored/{basic,geometric}`:
- the swense_L2 mesh and settings;
- the atmosphere brake (pc totalPressure U Uc phi phiComp; Uc pressureInletOutletVelocity phi phiComp);
- the gravity entry.

Each is run with `run_swmoored.sh <case> sw1 2`.

### Verdict against PASS

**Gate A exact: yes. Gate B exact: no.**
- Only the exactness invariant holds (F = 0 where alpha1 = alphaI).
- The gauges differ from basic by up to 5.8 mm, but the 0.1 mm limit is unreachable because the case is not
  pure-SWENSE.

So the moored PASS (steps ÷1.5, motions) is **untested**.

## Files

- **Runs, builds and scripts:** `/gpfs/hpc-home/projects/dtu_00075/people/sitali/FoamWaveTank_AR1_runs/speed/gravity/`:
  - `build/build_plain.sh` builds m0 (master export), g1 (hooked) and s0 (branch without fluxinator);
  - `gate/` holds the 135-step bit-identity runs;
  - `wave/{m0,basic,geo}` hold the 23 s runs;
  - `airU.py` computes Table 1a; `wave/H.txt` is the output of the Training `Tools/compareSWENSE.py waves`;
  - `kr.py` computes Table 1d;
  - `moored/{m0,basic,geo}` hold the moored runs (`run_moored.sh`); `moored_an.py` computes Tables 2a and 2b (output in
    `moored/an.txt`); `fig_geo_exp.py` makes `moored/geo_vs_exp.png`.
- **SWENSE runs and scripts** (same directory):
  - `build/build_swense.sh` builds sm0 (master `0da9a16` export) and sw1 (hooked branch); libraries go to `build/libs/`;
  - `swgateA2/sm0` and `swgateA4/sw1` are the Gate A runs (`swgate_cmp.py`);
  - `swwaveD/{basic,geometric}` hold the final Gate B runs (`swgateB.py` writes `gateB.txt`; `swH.py` writes `H.txt`;
    `advector_vs_stock.txt` compares the advectors);
  - `swwaveB/` holds v2 of the port and `swwave/` v1 (stopped);
  - `coVol.py` computes the max Co per 1 s and the volume drift;
  - `swmoored/` holds the moored cases, ready and not run.
