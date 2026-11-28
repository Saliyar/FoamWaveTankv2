# Geometric gravity model (fluxinator) in plain waveIsoFoam, maxCo 0.5

**Question.** Does fluxinator's geometric gravity model remove the spurious air velocity just above the free surface? That
velocity sets the time step in plain and SWENSE runs (`diag/speed_L2.md`).

**Answer.** Partly, and the test stopped at step 2:
- Max air |U| near the surface: about 2× lower.
- Steps: 1.42× fewer.
- Wave height: changes by more than 2 % at 3 of 10 gauges, which triggers the stop rule.

The moored case (step 3) was not run. Plain waveIsoFoam only: no SWENSE change, nothing on master, Training repo untouched.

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

## Step 3: moored box L2

Not run: the step 2 stop rule applies.

## Verdict against PASS

**FAIL, stopped at step 2:**
- **H within 2 % of standard: no.** 3 of 10 gauges are off by 2.1–3.1 %, though the mean is +0.3 %.
- **Max air \|U\| down by at least 2×: yes** (÷2.1 mean, ÷2.2 peak).
- **Moored steps down by at least 1.5×: not tested.** Wave-only steps are down only 1.42×.
- **Motions: not tested.**

## Files

- **Runs, builds and scripts:** `/gpfs/hpc-home/projects/dtu_00075/people/sitali/FoamWaveTank_AR1_runs/speed/gravity/`:
  - `build/build_plain.sh` builds m0 (master export), g1 (hooked) and s0 (branch without fluxinator);
  - `gate/` holds the 135-step bit-identity runs;
  - `wave/{m0,basic,geo}` hold the 23 s runs;
  - `airU.py` computes Table 1a; `wave/H.txt` is the output of the Training `Tools/compareSWENSE.py waves`.
