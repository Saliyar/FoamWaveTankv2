# All-in SWENSE fixes: exactness, air velocity, cost (branch allin-quick)

Status: **F1 and F4 met. F2 and F3 not met after 7 of 10 runs.** I stopped with 3 runs left: no remaining candidate for F3 passed a size check without changing pitch.

| Commit | Content |
|---|---|
| fc9b689 | bug 1 fix, key `geoReconSync` |
| 81e3e3f | Courant-limiter log (logging only) |
| f273ef1 | `airFill zero` (partial F2 gain; default unchanged) |

Not pushed. Plain waveIsoFoam is untouched (no plain file changed; the plain binary `g1` is the same).

## Finish line

- F1 exact (pure wave, zone active, and tutorial; 2000 steps)
- F2 L2 max air \|U\| ≤ 1.2 × 1.70 = 2.04 m/s
- F3 L2 core-hours ≤ 1.3 × 0.163 = 0.21
- F4 wave at box within 1 % of Stokes II, trough within 3 mm, pitch within 5 % of 3.17° (3.01-3.33)

## Bug 1 (F1): the two interface reconstructions traced back with different velocities

**Mechanism.** With geometric gravity, alpha1 and alphaI are re-reconstructed after the incident step (`swenseGravityForce.H`, the forced `reconstruct(true)` of both advectors).
- plicRDF with `interpolateNormal` (fluxinator `plicRDF.C`, `interpolateNormal()`: `p = C − U_·dt`) starts its normal iteration from the previous normals traced back with the velocity the reconstruction was built on.
- The alphaI reconstruction is built on `incident.UInc()`, which swenseIncidentStep.H has already moved to the new level.
- The alpha1 reconstruction is built on `U`, which still holds `UInc(level n) + Uc` from alphaStep.H.
- So with alpha1 = alphaI bit for bit the two start points differ. Measured at the forced reconstruct: max\|U − (Uc + UInc)\| = 1.7-3.0e-4 m/s. Normals identical before; 5.5e-14 apart after.
- That gives ghfA ≠ ghfI (3.3e-15 at step 2), so the gravity force is non-zero. zoneFixedPoint's lam = min(1, ρ/ρI) amplifies it: Uc grows from 5e-16 to 9e-4 m/s in 80 steps on Day 4 wave-only.
- The tutorial was exact because it uses `isoAlpha`, which keeps no state and uses no velocity.

**Fix (fc9b689, `geoReconSync`, controlDict, default off).** `U = Uc + UInc` (current level) for the two forced reconstructions only; U is restored afterwards. File: `applications/solvers/waveIsoFoamSWENSE/swenseGravityForce.H` (the forced-reconstruct block). `geoExactLog` logs the differences.

**Proof.**

| gate | steps | max\|Uc\| | max\|pc\| | max\|alpha1 − alphaI\| |
|---|---|---|---|---|
| Day 4 wave-only (zone active), before | 80 | 8.8e-4 | 8.9e-3 | 1.4e-5 |
| Day 4 wave-only, `geoReconSync` | 2101 | 0 | 0 | 0 |
| tutorial, `geoReconSync` | 2000 | 0 | 0 | 0 |
| Day 4 wave-only, `geoReconSync` + `airFill zero` | 2059 | 0 | 0 | 0 |
| tutorial, `geoReconSync` + `airFill zero` | 2000 | 0 | 0 | 0 |

## F2 / F3: where the extra steps and the fast air come from (measured, not fixed)

- **What sets the step.** The time step is set by the bulk Courant number in every step, for both codes (13-23 s). Median dt: SWENSE 2.24 ms against plain 4.68 ms, so SWENSE takes 2.1× the steps at the same maxCo 0.5.
- **Flux Courant rate at the written times.** SWENSE 198-270 1/s against plain 82-92 1/s.
- **Per-step limiter log (run 5, all 3353 steps 13-21 s).** The limiter is always an air cell (99 %) within 0.3 m of the box, about 0.07 m above still water. Two regimes:

| regime | share of steps | terms at the limiting cell (N/m³) | what it is |
|---|---|---|---|
| smooth air flow around the box roof and corners | 73 % | convection 50, pc gradient 85, residual 0.7; lam = 1, closure 0 | air at ~1 m/s, almost all Uc. Consistent with the imposed incident air stream (`airFill air2air`, \|UInc\| 0.16-0.50 m/s) relative to the moving box (up to 0.38 m/s). Plain has no imposed air stream. |
| interface spike | 27 % | gravity and pc gradient each ~8000, more than 10× convection | the first air cell (alpha1 ≈ 0) above an interface cell with an alpha1/alphaI mismatch. The same cells hold the max air \|U\| (F2). |

- **Spike mechanism (candidate, size-checked).**
  - The Stokes II incident is not discretely balanced. The incident face residual G_f = snGrad(pInc − ρI gh) + ghI_f snGrad(ρI) is 250-320 N/m³ (median), up to 1540 N/m³, at incident-interface faces (about 3 % of ρw g). This estimate approximates ghI from the alphaI column.
  - In a pure wave it is dropped identically.
  - Next to the box, 65 of 84 such faces carry a mismatch. zoneFixedPoint keeps lam_f ≈ 0.5-0.7 of G_f there. When such a face borders a pure-air cell (ρ ≈ 1.4 kg/m³), the air cell receives about 200-900 N/m³, the ~800 N/m³ gravity/pc imbalance logged in the spike cells (run 2).
  - zoneFixedPoint's per-unit-mass bound holds per cell but not for the lighter neighbour across a face.
  - Exactness needs lam_f = 1 on matched interface faces, so the clean cure is G_f ≈ 0: a discretely balanced incident pressure with the geometric gh.
  - `incidentHydrostatic discrete` (`swenseHydroDiscrete.H`) builds that, but refuses the refineMesh L2 mesh ("cell has two cells above") and changed the body loading on Day 4 (diag/trough_zoneG.md E4).

## Runs (batch, L2 moored 0-23 s, 2 cores unless stated)

| run | job | change (on top of all-in 9656ea8) | F1 | F2 air \|U\| max (m/s) | F3 core-h (steps) | F4 wave at box / trough err / pitch | verdict |
|---|---|---|---|---|---|---|---|
| A1 (before) | 115066 | – | ✗ (9e-4 in 80 steps) | 3.33 ✗ | 0.323 (8580) ✗ | −0.8 % / −2.7 / 3.27° ✓ | baseline |
| 1 | 115140 | `geoReconSync` | ✓ | 4.40 ✗ | 0.329 (8584) ✗ | −0.8 % / −2.7 / 3.24° ✓ | **bug 1 fixed** (fc9b689) |
| 2 | 115144 | run 1 + per-cell term log, lee side | (as 1) | (diagnostic) | 0.334 | – | spike = gravity/pc imbalance, closure face term small |
| 3 | 115150 | + `geoGravDrho` (−ghA snGrad(Drho), ghA in faceG) | ✓ (by construction) | 2.93 ✗ | 0.483 (12866) ✗ | −6.2 % ✗ / −0.0 (spread 19.6) / 3.57° ✗ | rejected, code removed |
| 4 | 115188 | + lam = 1 − \|Δα\|/0.01 | ✓ (gate) | 3.59 ✗ | 0.420 (11355) ✗ | −2.6 % ✗ / −0.5 / 3.66° ✗ | rejected, code removed |
| 5 | 115219 | run 1 + Courant-limiter log, serial | (as 1) | (diagnostic) | 0.266 (1 core) | – | limiter regimes above (81e3e3f) |
| 6 | 115233 | run 1 + `airFill zero` | ✓ | **2.26** ✗ (−49 %) | 0.312 (8119) ✗ | −0.9 % / −2.7 / 3.25° ✓ | partial gain (f273ef1) |
| 7 | 115240 | run 6 + lam_f = 0 on mismatched faces touching air | ✓ (gate) | 2.05 ✗ | 0.407 (11029) ✗ | −0.8 % / −0.9 / 3.61° ✗ | rejected, code removed |

Plain geometric reference (dd49517): air 1.70, 0.163 core-h (4586 steps), wave −4.1 %, trough −28.7 mm, pitch 2.91°.

**Pattern.** Every change that puts the plain total equation on faces next to the box (runs 4 and 7) raises pitch by 13-15 % and adds steps, because the limiter moves to the air at the roof edge. Removing the imposed incident air (run 6) halves the air peak and leaves F4 unchanged, but cuts steps by only 5 %: the interface spikes then set the step.

## Best configuration now

all-in + `geoReconSync` + `airFill zero`:

| F1 | F2 | F3 | F4 |
|---|---|---|---|
| exact | 2.26 m/s (target 2.04, misses by 11 %) | 0.31 core-h (target 0.21, 1.9× plain) | met (−0.9 %, −2.7 mm, 3.25° = +2.5 %) |

It is closer to the experiment than plain geometric in wave (−0.9 % vs −4.1 %), trough (−2.7 vs −28.7 mm) and pitch (+2.5 % vs −8 %), at 1.9× the cost.

## Next (not done)

F3 needs the interface spikes gone without touching lam_f at matched faces. That means a discretely balanced incident pressure (G_f ≈ 0 with ghI_f): the column march of `swenseHydroDiscrete.H` extended to 2:1 refined faces, or an incident pressure built from the same geometric gh. That is a formulation change with its own exactness and loading gates, so I did not attempt it in the remaining 3 runs.


---

# Round 2: why 1.9× the steps, and the fix (29 Nov 2026)

Status: **F1 held, F2 met (1.98 m/s), F4 held except the wave at the box (−1.5 % against 1 %), F3 not met (0.24-0.25 core-h against 0.21).** 6 of 6 runs used.

Steps on L2: 8119 → 5883 (plain 4586). In steady state SWENSE now takes 1.21× plain's steps. Half of the remaining total excess is start-up.

New commit: 69a67c0, `incidentNoResetSource` (default off). `incidentPressureBalance` is an existing key.

## Step 1: same-instant comparison (S1_plain job 115368, S1_sw job 115369; serial, fields every 0.25 s)

SWENSE here is all-in + `geoReconSync` + `airFill zero` (f273ef1). Courant rate = 0.5 Σ|φ_rel|/V per cell. Region is relative to the box centre.

| t (s) | code | limiter: rate 1/s | region | x−x_b, z−z_b (m) | d_box (m) | h (mm) | α1 | \|U\| | \|UI\| / \|Uc\| / αI | top 20: median rate / \|U\| / h (mm) | top 20 regions |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 21 | plain | 175 | front | -0.276, +0.069 | 0.179 | 8.5 | 0.0000 | 1.56 | – | 64 / 0.45 / 8.2 | roof 1, front 8, lee 2, other 9 |
| 21 | SWENSE | 250 | front | -0.226, +0.053 | 0.128 | 5.9 | 0.0000 | 1.35 | 0.19 / 1.23 / 0.000 | 96 / 0.49 / 6.2 | roof 8, front 12 |
| 21.25 | plain | 106 | front | -0.122, +0.055 | 0.029 | 8.1 | 0.0233 | 0.68 | – | 90 / 0.15 / 6.2 | roof 3, front 9, other 8 |
| 21.25 | SWENSE | 281 | front | -0.158, +0.043 | 0.063 | 8.1 | 0.0003 | 2.61 | 0.16 / 2.77 / 0.000 | 262 / 2.15 / 8.1 | roof 5, front 15 |
| 21.5 | plain | 93 | lee | +0.205, +0.043 | 0.103 | 7.5 | 0.0012 | 0.23 | – | 83 / 0.27 / 7.1 | lee 20 |
| 21.5 | SWENSE | 162 | front | -0.169, +0.035 | 0.071 | 8.2 | 0.0004 | 1.39 | 0.20 / 1.54 / 0.000 | 145 / 1.06 / 8.2 | front 20 |
| 21.75 | plain | 76 | lee | +0.102, -0.063 | 0.004 | 6.2 | 0.9992 | 0.53 | – | 74 / 0.53 / 6.1 | lee 20 |
| 21.75 | SWENSE | 190 | lee | +0.229, +0.054 | 0.132 | 5.3 | 0.0003 | 0.75 | 0.28 / 0.85 / 0.000 | 143 / 0.81 / 6.8 | front 3, lee 17 |
| 22 | plain | 79 | lee | +0.227, +0.078 | 0.129 | 5.9 | 0.0006 | 0.48 | – | 69 / 0.33 / 5.9 | front 7, lee 13 |
| 22 | SWENSE | 235 | lee | +0.129, +0.031 | 0.029 | 8.2 | 0.0000 | 2.03 | 0.20 / 2.00 / 0.025 | 128 / 0.58 / 8.2 | front 2, lee 18 |
| 22.25 | plain | 99 | roof | -0.096, +0.088 | 0.021 | 6.2 | 0.0021 | 0.26 | – | 85 / 0.21 / 6.2 | roof 19, lee 1 |
| 22.25 | SWENSE | 106 | roof | -0.095, +0.097 | 0.029 | 6.2 | 0.0004 | 0.33 | 0.04 / 0.34 / 0.000 | 96 / 0.37 / 8.2 | roof 10, lee 10 |
| 22.5 | plain | 95 | front | -0.222, +0.063 | 0.119 | 7.7 | 0.0018 | 0.30 | – | 92 / 0.17 / 6.2 | roof 12, front 8 |
| 22.5 | SWENSE | 119 | front | -0.188, +0.026 | 0.087 | 8.2 | 0.0004 | 0.59 | 0.06 / 0.54 / 0.000 | 94 / 0.40 / 8.0 | roof 5, front 15 |
| 22.75 | plain | 107 | front | -0.133, +0.081 | 0.038 | 8.2 | 0.0017 | 0.69 | – | 94 / 0.61 / 8.2 | front 20 |
| 22.75 | SWENSE | 78 | roof | -0.108, +0.099 | 0.038 | 8.2 | 0.0003 | 0.74 | 0.18 / 0.67 / 0.000 | 66 / 0.55 / 8.2 | roof 11, front 9 |

Means over the 8 phases: limiter rate plain 104 1/s (max 175), SWENSE 178 1/s (max 281). Limiter \|U\| plain 0.59, SWENSE 1.22 m/s. Same cell size (7.3 mm).

Air within 0.3 m of the box (alpha1 < 0.5), all 8 phases, \|U\| by region:

| region | plain: mean / p95 / max (m/s) | SWENSE: mean / p95 / max | SWENSE − plain mean |
|---|---|---|---|
| roof (\|x\| < 0.11, above box) | 0.23 / 0.43 / 0.78 | 0.19 / 0.40 / 1.83 | -0.04 |
| front (x < −0.1) | 0.23 / 0.44 / 1.62 | 0.34 / 0.82 / 2.61 | +0.11 |
| lee (x > 0.1) | 0.27 / 0.48 / 0.88 | 0.22 / 0.52 / 2.34 | -0.05 |
| within 0.05 m of the box | 0.27 / 0.50 / 1.01 | 0.27 / 0.59 / 2.34 | -0.00 |
| all | 0.24 / 0.45 / 1.62 | 0.25 / 0.60 / 2.61 | +0.01 |

Map (mean over the 8 phases, 2 cm bins in box-relative coordinates): `diag/allin_step1_map.png`.

**Answer.** SWENSE's roof air flow is not absent in plain. It is present at the same speed (roof mean 0.23 m/s plain, 0.19 m/s SWENSE; map difference ≈ 0 above the roof). The earlier "imposed air stream at the roof" explanation (round 1) was wrong.
What SWENSE adds is a tail: patches of fast air low on the front and lee faces, just above the waterline. Maxima are 2.3-2.6 m/s where plain has 0.9-1.6, and up to +0.6 m/s on the 8-phase mean.
Each patch is a horizontal jet (Uc ≈ ±2 m/s) that starts in the first air cells above the surface where the incident field still holds a trace of water (alpha1 ≈ 0, alphaI 0.003-0.28), and rolls up into a ~5 cm vortex.

## Step 2: term budget (per unit mass, m/s²)

Jet origin cells against pure-air cells (run 2 cell log of round 1, 20 cells 0.02-0.06 m behind the lee face, 13-23 s):

| cells | rows | lam median | closure cell term (inc + clo) | closure face term | pressure + gravity | convection | \|Uc\| median |
|---|---|---|---|---|---|---|---|
| origin: air, alphaI > 0.001 | 1903 | 0.04 | 12-23 (by alphaI band) | 13-29 | 29-47 | 44 | 0.7-1.8 |
| pure air, alphaI = 0 (lam = 1) | 11107 | 1.00 | 0 | 0 | 3 | 2 | 0.33 |

S1_sw limiter cell, 21-23 s (725 steps): air 100 %, alphaI = 0 in 73 %. Median \|a\|: pressure + gravity 74, convection 50, closure face 17.7, closure cell 10.0.

**Term named: the reset (Z2/Z3) inside the incident inertia term** (`swenseUcEqn.H`, the incTerm block: `ddt(rho UI) + div(rhoPhi UI) − lam [ddt(rhoI UI) + div(rhoPhiI UI)]`).
- These terms are in conservative form, so they contain UI·S with S = ddt(ρ) + div(ρφ).
- The transport gives S = 0, but the exact reset changes alphaI (and alpha1) after the transport, so S = (reset increment)(ρ1 − ρ2)/dt.
- zoneFixedPoint bounds lam·r_I/ρ by r_I/ρI, but r_I/ρI itself contains UI·S_I/ρI. In a cell with a trace of incident water (ρI ≈ 5-30 kg/m³) a reset of 1e-3 is a 3-20 % mass change per step.
- Size check before the run: 0.3 m/s × 450 kg/m³/s / 5 kg/m³ ≈ 27 m/s². Logged in run 3b: mean 26.7 m/s², max 447 m/s², in air cells with lam < 1.
- It is horizontal where UI is horizontal, which matches the jets.

Candidates not supported:
- brake/atmosphere inflow: the limiter is never at the atmosphere;
- zone lam on air faces: the closure face term is of the same size, but it is needed where lam ≈ 0 (plain form), and run 7 of round 1 removed it with no step gain.

## Step 3: one-run tests (L2 moored, 0-23 s, 2 cores)

All on top of all-in + `geoReconSync` + `airFill zero`.

| run | job | change | F1 (2000-step gates: Day 4 wave-only, zone active / tutorial) | F2 air max / mean of maxima (m/s) | F3 steps / core-h | wave at box / trough err (mm) / pitch mean, h1, h2 (°) |
|---|---|---|---|---|---|---|
| run 6 (round 1) | 115233 | – | 0 / 0 | 2.26 / 1.72 ✗ | 8119 / 0.312 ✗ | −0.9 % / −2.7 / +1.12, 3.25, 3.56 |
| 3a | 115370 | `incidentPressureBalance` | 0 / 0 (2059 / 2000 steps) | 4.51 / 1.99 ✗ | 6273 / 0.264 ✗ | −1.6 % ✗ / −1.9 / +1.01, 3.35, 3.52 |
| 3b | 115371 | `incidentNoResetSource` (69a67c0) | 0 / 0 (2059 / 2000) | 2.23 / 1.17 ✗ (9 % over) | 6098 / 0.241 ✗ | −0.8 % / −2.7 / +1.05, 3.28, 4.01 |
| 5 | 115437 | 3a + 3b | 0 / 0 (2059 / 2000) | **1.98 / 1.34 ✓** | **5883** / 0.252 ✗ | −1.5 % ✗ / −2.0 / +0.96, 3.21, 3.57 |
| 6 | 115438 | run 5 config, serial event diagnostic | – | – | (5831, 1 core) | – |
| plain geometric | – | – | – | 1.70 / 1.00 | 4586 / 0.163 | −4.1 % / −28.7 / +0.59, 2.91, 3.78 |
| experiment | | | | | | pitch +0.37, 3.17, 1.62 |

Flux Courant rate at 14 / 17 / 20 s (1/s): run 6 163 / 93 / 258; 3b 122 / 81 / 126; run 5 103 / 84 / 99; plain 92 / 82 / 92.

**Pitch by harmonics.** Every code, including plain L4 (+0.83, 2.93, 3.60), has a second harmonic 2.2-2.5× the experiment's, at a different phase. SWENSE's mean is 0.4-0.5° above plain's, and its first harmonic is within 2-6 % of the experiment. No run changes this picture, so F4 pitch is held in the sense that nothing got worse than run 6.

**3a moves the wave at the box** from −0.8 % to −1.5/−1.6 %, outside the 1 % line (trough improves, −2.7 → −2.0 mm). With the balance, p is rebuilt with pIncHeld.

## Why F3 is still not met (run 5: 5883 steps, 1.28× plain; 77 ms per step against plain 64 ms)

Steps by interval (plain / run 5):

| interval | plain | run 5 | ratio |
|---|---|---|---|
| 0-3 s | 343 | 679 | ×1.98 |
| 3-6 s | 584 | 884 | ×1.51 |
| 6-13 s | 1513 | 1731 | ×1.14 |
| 13-23 s | 2146 | 2589 | ×1.21 |

1. **Start-up is half of the excess** (+636 of +1297 steps in 0-6 s). SWENSE has the ramped wave at the box from t = 0; plain's tank is calm until the wave arrives from the inlet. This is not a defect.
2. **In steady state the excess is one event per wave period** (run 6 diagnostic, per-step limiter log, 13-23 s). In the first eighth of the period SWENSE takes 644 steps against plain's 303 (dt median 1.42 ms); in the other seven eighths, 1868 against plain's 1843.
   - The limiter is then an air cell at the front, x − x_b ≈ −0.21 m, 0.04 m above the CoG, with \|U\| 2.27 m/s (median) and \|Uc\| 2.31.
   - It has alphaI = 0 and lam = 1 in 98 % of the steps, so the closure is off there.
   - Budget: convection 62, pressure + gravity 34, closure cell (here the bracket ρ Uc·∇UI) 12.8 m/s².
3. **Per-step cost:** SWENSE is 1.1-1.2× plain per step (71 ms without the balance, 77 ms with it). At equal steps it would cost about 0.19 core-h.

**Candidate for the event (size-checked, no run left; not proven).** The dropped incident residual in real air next to the incident surface (your candidate "incident terms in real-air cells where alphaI = 0").
- With lam = 1 the Uc equation assumes the incident field satisfies its own momentum equation.
- In the air cells just above the incident surface UI is a blend from the water velocity (0.36 m/s) to the air value (0 with `airFill zero`) over one or two cells. When the crest passes, ∂UI/∂t ≈ 0.36 m/s / 0.04 s ≈ 9 m/s², with no incident pressure gradient to match it.
- 9 m/s² over the 0.25 s of the event gives about 2.3 m/s, the measured jet speed.
- Test for a next round: lam = 0 (plain total equation) in air cells where UI is blended (alphaI = 0 within the blend thickness of the incident surface), or a blend that keeps UI = 0 in every cell with alphaI = 0. Either must keep the gates exact (at alpha1 = alphaI both sides are identical for any lam).

## Recommended configuration now

- **Leanest with all F4 lines held:** all-in + `geoReconSync` + `airFill zero` + `incidentNoResetSource` (3b). F1 exact, air 2.23 m/s (9 % over F2), 0.24 core-h (1.48× plain), wave −0.8 %, trough −2.7 mm, pitch h1 +4 %.
- **Adding `incidentPressureBalance` (run 5):** meets F2 (1.98 m/s) and has the fewest steps (5883), but the wave at the box is −1.5 %.

---

# Round 3: the leftover air puff (29 Nov 2026)

Status: **one proven piece found and fixed (commit below); the step count did not fall.** F1 held, F2 now met without the pressure balance (2.00 m/s), F4 held, F3 not met (6261 steps, 1.37× plain).

New commit: f062621, `zoneFixedPointLamOld` (default off) and `ucCellLogStart`.

## Candidates tested

| # | candidate | test | result |
|---|---|---|---|
| 1 | dropped incident residual where UI is blended in air (round 2 proposal) | size check redone | rejected: the ~9 m/s² lasts 0.04 s per cell, giving 0.36 m/s, not 2.3 m/s |
| 2 | incident face term mixes the alphaI-interface face gh with the cell-centre gh in pInc − ρI gh | \|G_f\| at incident-interface faces logged both ways on Day 4 wave-only (139 steps) | rejected: cell-centre gh median 144, p90 514, max 1295 N/m³; interface cell gh median 1518, p90 10006, max 11090 N/m³. Key removed. |
| 3 | lam drops too quickly for small mismatches; lam = min(1, 2 ρ/ρI) | L2 moored, jobs 115443 (P1), 115444 (P2, + balance) | rejected: steps 6193 / 6009, air 2.75 / 3.45 m/s, event unchanged. Key removed. |
| 4 | one-step kick when the incident water leaves an air cell | patch log, job 115500 (P3): 346 cells in front of the box, every step 20-23 s | **proven**, see below |

## The kick (proven)

Energy input to Uc over the event (20.9-21.3 s, patch in front of the box, P3 = all-in + sync + airFill zero + noResetSource + balance):

| cells | pc + gravity | convection | bracket (inc) | closure cell | closure face |
|---|---|---|---|---|---|
| air, alphaI = 0 | +12 | −402 | **+496** | 0 | +66 |
| air, alphaI > 0 | −295 | −45 | **+1135** | −834 | +266 |
| water side | −35 | −19 | +8 | −2 | +4 |

The source cells are those the surface crosses; Uc reaches 6-8 m/s in them. One of them, step by step (cell 3852):

| t (s) | alpha1 | alphaI | ρI | lam | UI_x | Uc_x | a_x closure cell (m/s²) | predicted |
|---|---|---|---|---|---|---|---|---|
| 21.1123 | 0.0000 | 0.1055 | 106.4 | 0.009 | +0.273 | +0.27 | −16 | −4 |
| 21.1161 | 0.0000 | 0.0522 | 53.1 | 0.019 | +0.274 | +0.07 | −8 | +0 |
| 21.1198 | 0.0000 | 0.0001 | 1.1 | 0.896 | +0.040 | **−8.13** | **−2930.0** | **−2929.7** |
| 21.1204 | 0.0000 | 0.0000 | 1.0 | 1.000 | +0.019 | −7.13 | −7 | −4 |

Prediction: −(ρ0 − lam ρI0)(UI − UI0)/Δt/ρ. The time part of the UI inertia terms keeps the old-time incident mass ρI0, while lam = ρ/ρI is evaluated at the new time. When the incident water leaves a real-air cell in one step, lam jumps from 0.02 to 1 and the term is −52 ΔUI/Δt on 1 kg/m³ of air. The time step falls from 3.7 ms to 0.5 ms.

**Fix (`zoneFixedPointLamOld`):** lam = min(1, ρ/ρI, ρ0/ρI0) (`swenseUcEqn.H`, the zoneFixedPoint lam line). At ρ = ρI at both levels lam = 1, so the fixed point is unchanged.

Gates with the key (2000 steps): Day 4 wave-only (zone active) 2059 steps and tutorial 2000 steps, Uc, pc, alpha1 − alphaI = 0.

Same window with the fix (job 115518, Q3): largest closure-cell acceleration 136 m/s² (was 2930), max \|Uc\| in the patch 2.55 m/s (was 8.1), dt minimum 1.35 ms (was 0.5 ms).

## Scoreboard (L2 moored, 2 cores)

| run | job | configuration | steps / core-h | air max / mean of maxima (m/s) | wave at box / trough err (mm) / pitch mean, h1, h2 (°) |
|---|---|---|---|---|---|
| 3b (round 2) | 115371 | all-in + sync + airFill zero + noResetSource | 6098 / 0.241 | 2.23 / 1.17 | −0.8 % / −2.7 / +1.05, 3.28, 4.01 |
| Q1 | 115514 | 3b + `zoneFixedPointLamOld` | 6261 / 0.251 | **2.00 / 1.10** | −0.8 % / −2.8 / +1.05, 3.26, 4.08 |
| Q2 | 115515 | Q1 + `incidentPressureBalance` | 5838 / 0.257 | 2.46 / 1.53 | −1.6 % / −1.9 / +0.98, 3.14, 3.63 |
| plain geometric | – | – | 4586 / 0.163 | 1.70 / 1.00 | −4.1 % / −28.7 / +0.59, 2.91, 3.78 |

Steps per eighth of the wave period, 13-23 s (5 periods): plain 303 263 239 216 245 297 280 291; Q1 507 411 599 339 295 316 234 181; Q2 620 447 291 295 259 225 194 165.

## What remains

The once-per-period excess is still there after the fix: about 2× plain's steps in the first two or three eighths of the period, fewer than plain in the last three. With the kick removed, no single term dominates the energy input in the patch any more (Q3: bracket +983 against closure cell −966 in mismatch air cells; closure face +163 to +234; pressure + gravity −173 to +40), and the air there moves at up to 2.5 m/s.
The largest remaining accelerations in air are the closure face term (up to 2081 m/s² in cells with lam 0.07-0.2) and pressure + gravity (up to 1904 m/s²). Whether they cancel face by face is not established.

## Recommended configuration now

all-in + `geoReconSync` + `airFill zero` + `incidentNoResetSource` + `zoneFixedPointLamOld`: F1 exact, F2 met (2.00 m/s), F4 held (wave −0.8 %, trough −2.8 mm, pitch h1 +3 %), cost 1.37× plain's steps.

---

# Round 4: Air2Air on, cause of the mesh-dependent air speed found (30 Nov 2026)

Set-up for every run here: all-in + `geoReconSync` + `incidentNoResetSource` + `zoneFixedPointLamOld`, **`airFill air2air`**, momentum blend on, zone active. L2 moored 0-23 s on 2 cores unless stated. Map of the solver: `diag/swense_map.md`.

Finish line: EXACT; COST ≤ 0.21 core-h (1.3 × 0.163; today's plain run costs 0.126); AIR ≤ 2.04 m/s; WAVE within 1 %, trough within 3 mm; MOTIONS against plain L4 and the experiment.

## Cause 1 (proven by its fix): the pressure jump of the wave model on the incident surface

**Plain words.** The incident pressure is the blend γ·p_W + (1 − γ)·p_A (`swenseIncident.C` blendCell, the two `p +=` lines). The Stokes II water pressure is not zero on its own surface (tens of pascals), and the air pressure starts from −ρa·g·z. So pInc jumps across the incident surface. The incident face term G_f = snGrad(pInc − ρI·gh) + ghI_f·snGrad(ρI) (`swenseUcEqn.H`, `faceG`) then carries that jump divided by the cell size on the faces of the first dry layer. It acts wherever lam_f < 1, i.e. at mismatched cells next to the body, on air. The maths note names it: in finite-volume form the pressure residual of the blend is "the pressure jump of the wave model" (momentum_swense_Rev1, Section 8, Corollary 4).

**Measured (riLog, RIFAR: far from the body, per unit incident mass, m/s²):**

| first dry layer above the incident surface | 33 mm cells (L2) | 8.3 mm cells (L4) |
|---|---|---|
| pressure-face part, Air2Air (jobs 118283, 118285) | 83 | 338 |
| pressure-face part, zero fill (118284, 118286) | 82 | 338 |
| inertia part r_c | 3.0 | 12.7 |
| pressure-face part with the fix, `water` (118339, 118340) | 21 | 26 |

- 83 × 0.033 and 338 × 0.0083 give the same pressure step on both meshes: the force grows as 1/h.
- It is the same for both air fills, so Air2Air is not the cause.
- Second dry layer: 0.6 m/s²; water side: below 0.1 m/s².

**Fix: `incidentPressureContinuous` (waveProperties; off, air, water), commit 776fdd0.**
- `water`: p_W is shifted in each column by its value on the surface, so that it meets the air hydrostatic pressure there (`swenseIncident.C`, `waterPContinuous`).
- `air`: the air side starts from p_W on the surface (`airPContinuous`).
- pInc enters the solve only through (1 − lam_f)·G_f and the output p, so pure waves cannot change.

**Gates (Day 4 wave-only, zone active, 2101 steps):** `air` job 118312 and `water` job 118341: max|Uc| = 0, max|pc| = 0, max|alpha1 − alphaI| = 0.

## Scoreboard (L2 moored, Air2Air)

| run | job | change | steps / core-h | air max / mean of maxima (m/s) | wave at box / trough err (mm) | surge / heave (mm) | pitch mean, h1, h2 (°) |
|---|---|---|---|---|---|---|---|
| baseline | 118263 | – | 6857 / 0.278 | 2.85 / 1.54 | −0.9 % / −2.9 | 119.6 / 61.7 | +1.07, 3.29, 4.18 |
| 1 | 118289 | `convTotalLimiter` | 6987 / 0.286 | 2.50 / 1.44 | −0.9 % / −2.9 | 119.6 / 61.7 | +1.09, 3.31, 4.23 |
| 2 | 118301 | speed set (fastTables, updateTolerance 1e-10, swenseFastIncTerm, swenseLogInterval 20, psiProj 1e-8) | 6868 / 0.242 | 2.88 / 1.64 | −1.0 % / −2.9 | 119.6 / 61.7 | +1.08, 3.30, 4.18 |
| 3 | 118302 | `incidentPressureBalance` | 6445 / 0.282 | 3.30 / 2.00 | −1.6 % / −2.0 | 118.3 / 61.7 | +0.99, 3.17, 3.70 |
| 4 | 118303 | `zoneFixedPointLamPow 0.25` | 6375 / 0.261 | 3.39 / 2.40 | −1.2 % / −2.3 | 119.3 / 61.7 | +1.04, 3.16, 3.88 |
| 5 | 118310 | `incidentPressureContinuous air` | 5626 / 0.241 | **1.46** / 1.01 | −1.6 % / −1.3 | 118.3 / 60.4 | +0.90, 3.02, 3.43 |
| 6 | 118339 | `incidentPressureContinuous water` | **5611** / 0.239 | **0.99** / 0.70 | −1.4 % / −1.5 | 115.3 / 60.6 | **+0.51**, 3.32, 3.46 |
| plain geometric L2 | 115666 | – | 4586 / 0.126 | 1.70 / 1.00 | −4.1 % / −28.7 | 117.0 / 58.8 | +0.59, 2.91, 3.78 |
| plain geometric L4 | 115672 | – (8 cores) | 4718 / 0.751 | 0.88 / 0.70 | −1.3 % / −4.7 | 124.3 / 59.2 | +1.08, 4.08, 4.23 |
| experiment | | | | | | 109.1 / 54.7 | +0.37, 3.17, 1.62 |

L4 (8 cores): baseline 9664 steps (job 118264); `air` 6807 (118311); plain 4718.

**Reading.**
- Run 6 meets AIR (0.99 m/s, below plain's 1.70) and EXACT, and holds the trough. Steps fall 18 % on L2 and 30 % on L4 (`air`): the gain grows with refinement, as the 1/h law says it should.
- WAVE at the box is −1.4 % (line: 1 %). The gauge at x = −0.25 m reads the incident plus the wave scattered by the box, and the box loads changed.
- Motions move toward the experiment in every number except pitch h1, which stays at +5 %: pitch mean +1.07 → +0.51° (experiment +0.37), pitch h2 4.18 → 3.46° (1.62), surge 119.6 → 115.3 mm (109.1), heave 61.7 → 60.6 mm (54.7).
- COST: 0.239 core-h. Run 2 shows the speed set is worth 13 % at unchanged results; the combination is running (jobs 118343 L2, 118344 L4).

## Rejected this round (not to be repeated)

| candidate | test | result |
|---|---|---|
| incident inertia residual ρa·\|Δu\|²/h in the air layer (map candidate 1) | riLog, 4 runs | r_c is 3 m/s² on 33 mm cells, the same for Air2Air and zero fill |
| limiter not additive over Uc and UI | run 1 | exact, no step gain; the earlier gain with upwind (L4, −25 % against plain's −13 %) was upwind's damping |
| size of the gravity term (reference height ±0.3 m, L4, zero fill) | jobs 118249, 118250 | steps 7515 / 7528 against 7526 |
| sharper lam (power 4, 16, zero fill) | jobs 118057-118061 | +20 to +44 % steps |
| mesh motion as the cause (L4, zero fill) | jobs 117845, 117847, 118046, 118047 | not the cause; outerDistance 0.8 is a free case setting (SWENSE 9117 → 7343 steps, plain 4718 → 4391) |

## Cost per step (from the logs of the baseline and plain L2 runs)

Linear-solver iterations per time step: SWENSE 770 (pc 6 × 52, psiProj 2 × 129, pcCorr 2 × 99), plain 180 (p_rgh 6 × 28, pcorr 2 × 4.6). The flux correction after the mesh motion (`swenseCorrectPhi.H`) uses the pc settings (PCG/DIC, 1e-6 and 1e-7), where plain's pcorr uses a GAMG-preconditioned solver at 1e-5. Not changed yet.

## Final configuration of this round and where the finish line stands

Final = baseline keys + `incidentPressureContinuous water` + speed set (Air2Air `fastTables yes`, relaxationZone `updateTolerance 1e-10`, controlDict `swenseFastIncTerm true`, `swenseLogInterval 20`, psiProj tolerance 1e-8). `airFill air2air`.

| run | job | mesh, cores | steps / core-h | air max / mean of maxima (m/s) | wave at x = −2 / at box / trough err (mm) | surge / heave (mm) | pitch mean, h1, h2 (°) |
|---|---|---|---|---|---|---|---|
| final | 118343 | L2, 2 | 5543 / 0.204 | 1.06 / 0.74 | +0.1 % / −1.4 % / −1.5 | 115.1 / 60.6 | +0.43, 3.24, 3.36 |
| final, outerDistance 0.8 | 118347 | L2, 2 | 5269 / 0.195 | 1.21 / 0.87 | – / −1.3 % / −1.3 | 115.6 / 60.5 | +0.51, 3.32, 3.30 |
| plain | 115666 | L2, 2 | 4586 / 0.126 | 1.70 / 1.00 | +2.2 % / −4.1 % / −28.7 | 117.0 / 58.8 | +0.59, 2.91, 3.78 |
| plain, outerDistance 0.8 | 118348 | L2, 2 | 4315 / 0.114 | 1.49 / 0.98 | – / −4.3 % / −29.8 | 116.4 / 59.0 | +0.19, 2.71, 3.48 |
| `water` only | 118340 | L4, 8 | 5884 / 1.769 | 1.57 / 0.88 | −0.1 % / −1.6 % / −0.8 | 119.1 / 60.5 | +1.02, 3.14, 3.90 |
| final | 118344 | L4, 8 | 5875 / 1.493 | – | – | – | +1.02, 3.15, 3.91 |
| baseline | 118264 | L4, 8 | 9664 / 2.602 | 1.76 / 0.98 | −0.1 % / −0.9 % / −0.9 | 119.2 / 61.8 | +1.09, 3.30, 4.02 |
| plain | 115672 | L4, 8 | 4718 / 0.751 | 0.88 / 0.70 | −3.5 % / −1.3 % / −4.7 | 124.3 / 59.2 | +1.08, 4.08, 4.23 |
| experiment | | | | | | 109.1 / 54.7 | +0.37, 3.17, 1.62 |

Gates on the final keys (Day 4 wave-only, zone active, job 118345): 2101 steps, max|Uc| = 0, max|pc| = 0, max|alpha1 − alphaI| = 0. Tutorial gate job 118346: see jobs.txt.

Steps by interval (plain / baseline / final):

| | 0-3 s | 3-6 s | 6-13 s | 13-23 s | 13-23 s ratio final / plain |
|---|---|---|---|---|---|
| L2 | 343 / 661 / 623 | 584 / 973 / 681 | 1513 / 2117 / 1628 | 2146 / 3106 / 2611 | 1.22 |
| L4 | 197 / 725 / 535 | 551 / 1600 / 849 | 1567 / 2938 / 1780 | 2403 / 4401 / 2711 | 1.13 |

- In steady state SWENSE now takes 1.22× plain's steps on L2 and 1.13× on L4 (baseline 1.45× and 1.83×). The excess no longer grows with refinement.
- 0-6 s holds 377 of the 957 extra steps on L2 and 636 of 1157 on L4: SWENSE has the ramped wave at the box from t = 0, plain's tank is calm until the wave arrives.
- Wider mesh motion (outerDistance 0.8) removes about 5 % of the steps in both codes; the ratio stays 1.22. Plain's pitch moves with it (2.91 → 2.71°, mean +0.59 → +0.19°); SWENSE's less (3.24 → 3.32°).

Finish line on L2 (run 118343):
- EXACT: met for the final keys on Day 4 wave-only.
- COST: 0.204 core-h, under the 0.21 line of the brief. Against today's plain run (0.126) it is 1.62×.
- AIR: 1.06 m/s, met (plain 1.70).
- WAVE: trough met (−1.5 mm). At the box −1.4 %, outside the 1 % line. The incident is unchanged (+0.1 % at x = −2); plain L4 reads −1.3 % at the box gauge, which also holds the wave scattered by the box.
- MOTIONS against plain L4: heave within 5 % (+2 %); surge −7 %; pitch mean, h1, h2 not within 5 %. Against the experiment: pitch mean +0.43 against +0.37°, h1 +2 %, h2 +107 % (plain L4 +161 %).
- Open: the pitch mean is +0.51° on L2 and +1.02° on L4 with the same keys, so the motions are not yet mesh-independent.

## Longer runs: the 13-23 s window is too short for pitch (L2, 0-43 s, 2 cores)

| run | job | window | pitch mean, h1, h2 (°) | surge mean / h1 (mm) | heave h1 (mm) | steps to 23 s / 23-43 s |
|---|---|---|---|---|---|---|
| final (fix + speed set) | 118351 | 13-23 s | +0.43, 3.24, 3.36 | +5.2 / 115.1 | 60.6 | 5543 / 4865 |
| | | 23-33 s | +0.37, 2.58, 3.01 | +4.5 / 115.3 | 60.9 | |
| | | 33-43 s | +0.58, 2.65, 2.46 | +5.2 / 116.3 | 60.7 | |
| baseline | 118352 | 13-23 s | +1.07, 3.29, 4.18 | +6.5 / 119.6 | 61.7 | 6857 / 6588 |
| | | 23-33 s | +1.07, 3.36, 4.67 | +6.7 / 120.1 | 61.7 | |
| | | 33-43 s | +1.01, 3.39, 4.77 | +6.5 / 120.6 | 61.7 | |
| plain geometric | 118353 | 13-23 s | +0.59, 2.91, 3.78 | +8.2 / 117.0 | 58.8 | 4586 / 4665 |
| | | 23-33 s | +0.74, 3.72, 3.83 | +6.7 / 116.2 | 58.6 | |
| | | 33-43 s | +0.85, 3.59, 3.31 | +8.0 / 114.0 | 58.4 | |
| experiment | | | +0.37, 3.17, 1.62 | – / 109.1 | 54.7 | |

- **Steps.** From 23 to 43 s the final configuration takes 4865 steps against plain's 4665: 1.04×. The baseline takes 6588 (1.41×). Over 0-43 s: 10408 against 9251 (1.125×).
- **Surge and heave** are steady in all three codes.
- **Pitch is not steady over 10 s windows in any code.** Plain's first harmonic goes 2.91, 3.72, 3.59°. The final configuration goes 3.24, 2.58, 2.65°, the baseline 3.29, 3.36, 3.39°. Statements about pitch from the 13-23 s window alone, including the ones earlier in this round, do not hold.
- With the fix the later pitch first harmonic is 2.6° (experiment 3.17°, −17 %), where the baseline is at +7 % and plain L2 at +15 %. The second harmonic falls toward the experiment (2.46 against 1.62°; baseline 4.77°). Whether the lower first harmonic comes from the loads of the `water` shift or from the missing air jets is not separated yet: 43 s runs of the `air` variant (L2) and of final and plain on L4 are running (jobs in lev/jobs.txt).

Tested and left out: the flux correction with plain's pcorr solver settings (key in `swenseCorrectPhi.H`: an fvSolution entry matching `pcCorr` is used if present). Iterations per solve 99 → 4.5, run time unchanged (366 against 367 s), pitch 3.24 → 3.29° (job 118350).

## Pitch by mesh level, 0-43 s (pitch mean, h1, h2 in °; surge h1 and heave h1 in mm)

| run | job | 13-23 s | 23-33 s | 33-43 s | steps to 23 s / 23-43 s |
|---|---|---|---|---|---|
| final, L1 | 118370 | +0.66, 3.33, 3.65; 116.1; 60.6 | +0.73, 3.06, 3.72; 116.9; 60.7 | +0.70, 2.49, 3.25; 116.8; 60.9 | 5509 / 5132 |
| final, L2 | 118351 | +0.43, 3.24, 3.36; 115.1; 60.6 | +0.37, 2.58, 3.01; 115.3; 60.9 | +0.58, 2.65, 2.46; 116.3; 60.7 | 5543 / 4865 |
| final, L3 | 118371 | +0.63, 3.41, 3.73; 116.7; 60.7 | +0.35, 2.97, 3.32; 114.7; 60.7 | +0.49, 2.56, 2.76; 117.0; 61.0 | 5285 / 4935 |
| final, L4 | 118355 | +1.02, 3.15, 3.91; 119.1; 60.5 | +0.95, 3.36, 4.00; 120.7; 60.5 | +0.90, 3.42, 3.91; 120.6; 60.6 | 5875 / 5546 |
| `air` variant, L2 | 118354 | +0.90, 3.02, 3.43; 118.3; 60.4 | +0.70, 2.41, 3.29; 117.0; 60.5 | +0.75, 2.58, 3.19; 117.8; 60.6 | 5626 / 5050 |
| baseline, L2 | 118352 | +1.07, 3.29, 4.18; 119.6; 61.7 | +1.07, 3.36, 4.67; 120.1; 61.7 | +1.01, 3.39, 4.77; 120.6; 61.7 | 6857 / 6588 |
| baseline, L4 | 118372 | +1.09, 3.30, 4.02; 119.2; 61.8 | +1.00, 3.30, 4.23; 120.8; 61.9 | +1.02, 3.31, 4.23; 121.2; 61.9 | 9664 / 8595 |
| plain, L2 | 118353 | +0.59, 2.91, 3.78; 117.0; 58.8 | +0.74, 3.72, 3.83; 116.2; 58.6 | +0.85, 3.59, 3.31; 114.0; 58.4 | 4586 / 4665 |
| plain, L4 | 118356 | +1.08, 4.08, 4.23; 124.3; 59.2 | +1.27, 3.90, 5.39; 125.0; 59.0 | +1.05, 3.84, 4.86; 125.8; 59.4 | 4718 / 4867 |
| experiment | | +0.37, 3.17, 1.62; 109.1; 54.7 | | | |

- Steps 23-43 s against plain: final L2 1.04×, final L4 1.14×; baseline L2 1.41×, baseline L4 1.77×.
- With the fix, L1, L2 and L3 agree with each other at 33-43 s (pitch h1 2.5-2.65°, surge 116-117 mm, pitch mean 0.5-0.7°, h2 2.5-3.3°). L4 with the fix stays with the unfixed runs (3.4°, 120.6 mm, +0.9°, 3.9°).
- The `air` and `water` variants give the same pitch on L2, so the change comes from removing the pressure jump, not from the side that is shifted.
- The pitch of the fixed L1-L3 runs is still falling from window to window (L1: 3.33, 3.06, 2.49°), and that of L4 is rising (3.15, 3.36, 3.42°). 43 s does not settle it. Runs to 103 s (L2: final, baseline, plain) and 83 s (L4 final) are running.
- Open cause: why the fixed L4 run keeps the baseline pitch while its air speed, step count and first-layer residual fall like the others.

Tutorial gate on the final keys (job 118346): 8814 steps, max|Uc| = 0, max|pc| = 0, max|alpha1 − alphaI| = 0.

## Settled motions: L2 to 103 s, L4 to 83 s (output every 10 s instead of 1 s; otherwise the same cases)

L2 (2 cores), per 10 s window: pitch mean, h1, h2 (°); surge h1; heave h1 (mm).

| window | final (job 118379) | baseline (118380) | plain geometric (118381) |
|---|---|---|---|
| 13-23 s | +0.58, 3.37, 3.50; 115.5; 60.6 | +1.08, 3.30, 4.16; 119.6; 61.7 | +0.24, 2.61, 3.56; 115.5; 58.9 |
| 23-33 s | +0.41, 2.79, 3.13; 114.9; 60.8 | +1.06, 3.35, 4.61; 120.3; 61.7 | +0.43, 2.46, 3.33; 116.8; 58.9 |
| 33-43 s | +0.48, 2.52, 2.49; 116.0; 60.9 | +1.04, 3.39, 4.75; 120.7; 61.7 | +0.55, 2.37, 2.91; 117.2; 58.8 |
| 43-53 s | +0.49, 2.46, 2.57; 115.1; 60.8 | +0.98, 3.43, 4.67; 121.1; 61.8 | +0.55, 2.29, 2.82; 117.2; 58.7 |
| 53-63 s | +0.51, 2.44, 2.60; 114.9; 60.8 | +0.98, 3.54, 4.27; 122.2; 61.9 | +0.52, 2.40, 2.72; 116.6; 58.8 |
| 63-73 s | +0.52, 2.44, 2.58; 115.0; 60.7 | +1.07, 3.58, 4.11; 122.6; 62.0 | +0.47, 2.44, 2.89; 116.3; 58.7 |
| 73-83 s | +0.51, 2.42, 2.57; 115.0; 60.7 | +1.14, 3.53, 3.96; 123.2; 61.9 | +0.47, 2.46, 2.90; 116.8; 58.7 |
| 83-93 s | +0.53, 2.43, 2.60; 115.0; 60.7 | +1.16, 3.55, 3.65; 123.5; 61.9 | +0.51, 2.42, 2.84; 117.2; 58.7 |
| 93-103 s | +0.51, 2.44, 2.63; 115.0; 60.7 | +1.20, 3.38, 3.69; 123.7; 61.7 | +0.55, 2.42, 2.84; 117.7; 58.6 |
| steps 0-103 s / wall | 24869 / 1564 s | 32210 / 2251 s | 21647 / 864 s |

**Settled, same mesh (L2, 53-103 s): final against plain geometric.** Pitch mean +0.51 against +0.51°; pitch h1 2.44 against 2.42° (+1 %); pitch h2 2.60 against 2.84° (−8 %); surge 115.0 against 117.2 mm (−2 %); heave 60.7 against 58.7 mm (+3 %). The baseline (before the fix) is at +1.2°, 3.4-3.6°, 3.7°, 123.7 mm: 40 % above plain in pitch h1 and still drifting at 103 s.

**Plain is sensitive to the output interval.** With output every 1 s (job 118353) plain L2 gave pitch h1 2.91, 3.72, 3.59° in the first three windows; with output every 10 s (job 118381) 2.61, 2.46, 2.37°. The write times change the time-step sequence (adjustable time step). So this moored box has two pitch responses near each other, a low one (h1 ≈ 2.4°, h2 ≈ 2.7°, mean ≈ 0.5°, surge ≈ 116 mm) and a high one (h1 ≈ 3.3-3.6°, h2 ≈ 4°, mean ≈ 1.0°, surge ≈ 120-124 mm), and a small disturbance decides which one a run takes. Short-window pitch comparisons between codes are therefore not meaningful for this case.

L4 final to 83 s (job 118382, 8 cores, 22689 steps): pitch h1 3.13, 3.32, 3.29, 3.16, 3.16, 3.15, 3.07°; mean +1.02 → +0.72 to +0.84°; h2 3.89 → 3.1 to 3.5°; surge 119-120 mm; heave 60.6 mm. It is on the high response and slowly coming down. Plain L4 to 83 s: job 118386, running.

Experiment: +0.37°, 3.17°, 1.62°; surge 109.1 mm; heave 54.7 mm.

## L4 settled comparison (0-83 s, 8 cores, output every 10 s)

| window | final (job 118382): pitch mean, h1, h2; surge; heave | plain geometric (job 118386) |
|---|---|---|
| 13-23 s | +1.02, 3.13, 3.89; 119.1; 60.4 | +1.04, 4.17, 4.12; 124.1; 59.2 |
| 23-33 s | +0.94, 3.32, 3.99; 120.6; 60.5 | +1.30, 3.95, 5.41; 124.6; 58.9 |
| 33-43 s | +0.89, 3.29, 3.81; 120.7; 60.5 | +1.10, 3.87, 4.96; 125.6; 59.3 |
| 43-53 s | +0.81, 3.16, 3.55; 120.0; 60.6 | +1.03, 3.93, 4.37; 126.4; 59.5 |
| 53-63 s | +0.80, 3.16, 3.40; 119.7; 60.7 | +1.11, 4.06, 3.50; 127.4; 59.6 |
| 63-73 s | +0.72, 3.15, 3.09; 118.9; 60.7 | +1.12, 3.98, 3.31; 127.5; 59.5 |
| 73-83 s | +0.84, 3.07, 3.49; 119.9; 60.6 | +1.07, 3.85, 2.97; 127.3; 59.4 |
| steps / wall | 22689 / 2297 s | 19414 / 1147 s |

- Both codes are on the high pitch response on L4. From 53 s on: SWENSE pitch h1 3.07-3.16° against plain 3.85-4.06° (−21 %); surge 119-120 against 127.4 mm (−6 %); heave 60.6 against 59.5 mm (+2 %); pitch mean +0.7 to +0.8 against +1.1°; pitch h2 3.1-3.5 against 3.0-3.5°.
- Against the experiment (3.17°, 109.1 mm, 54.7 mm, +0.37°, 1.62°): SWENSE L4 pitch h1 −1 to −3 %, surge +10 %; plain L4 pitch h1 +21 to +28 %, surge +17 %.
- Steps 0-83 s: 1.17× plain. Wall time 2.0× plain.

## Where round 4 ends

| target (L2 moored, Air2Air, blend on, zone active) | result |
|---|---|
| EXACT | met: Day 4 wave-only 2101 steps and tutorial 8814 steps, all three maxima exactly 0 |
| AIR ≤ 2.04 m/s | met: 1.06 m/s (plain 1.70) |
| COST ≤ 0.21 core-h (0-23 s) | met against the brief's number: 0.204. Steps 1.21× plain over 0-23 s, 1.04× over 23-43 s, 1.15× over 0-103 s. Per step SWENSE costs 1.6-1.8× plain; the linear solvers are not the reason (flux-correction test) |
| WAVE | trough met (−1.5 mm); incident at x = −2 +0.1 %; box gauge −1.4 % (line 1 %; plain L4 −1.3 %) |
| MOTIONS, same mesh, settled | met on L2: within 3 % of plain geometric in surge, heave, pitch mean and h1, 8 % in h2 |
| MOTIONS against plain L4 | not met and not meetable together with the experiment: plain L4 pitch h1 is 21-28 % above the experiment, SWENSE L4 within 3 % of it |

Not done: where the per-step time goes (profile); why L4 takes the high pitch response and L1-L3 the low one in SWENSE; the box-gauge reading.

## Round 5: where the per-step time goes (profile)

Key `swenseTimeLog true` (controlDict, default off): wall-clock time of each part of the time step, printed as
`SWTIME <step> <part> <seconds> <percent>` (swenseTimeLoop.H; stamps in alphaStep.H, swenseIncidentStep.H, swenseUcEqn.H,
swensePcEqn.H). Plain was timed with a throwaway copy (build `tp`, source in the run tree under
speed/gravity/build/src/plaintime; plain in the repository is untouched). Final configuration, 0-23 s.
Jobs: tm_L2_a2a 118704, tp_L2 118705, tm_L4_a2a 118706, tp_L4 118707.

Time per step (ms, mean over processors):

| Part | L2 SWENSE | L2 plain | L4 SWENSE | L4 plain |
|---|---|---|---|---|
| Mesh motion (mesh.update: body, mooring, mesh) | 9.2 | 9.9 | 11.2 | 12.3 |
| Flux correction after mesh motion (pcorr) | 6.2 | 7.1 | 15.5 | 13.2 |
| Function objects and loop overhead ("other") | 10.5 | 12.1 | 14.3 | 15.9 |
| Volume-fraction advection (SWENSE: two fields) + relaxation/reset | 6.9 | 4.6 | 8.4 | 5.5 |
| Wave model at the cells (movePoints, evaluate, blend, relax.update) | 5.3 | 0 | 6.6 | 0 |
| Incident projection (psiProj solve) | 6.8 | 0 | 18.7 | 0 |
| Gravity force (two forced reconstructions) | 4.7 | 0.4 | 6.2 | 0.7 |
| Momentum matrix and incident terms | 2.5 | 0.7 | 3.3 | 1.0 |
| Pressure equation (3 correctors) | 12.4 | 9.0 | 22.5 | 15.5 |
| Courant, write, rest | 0.6 | 0.6 | 0.8 | 0.8 |
| Total | 65.1 | 44.3 | 105.5 | 65.0 |

Extra time of SWENSE per step: 20.8 ms on L2 (1.47x plain), 40.5 ms on L4 (1.62x). Split of the extra:

| Part | L2 | L4 |
|---|---|---|
| Incident projection | 6.8 | 18.7 |
| Pressure equation | 3.4 | 7.0 |
| Wave model at the cells | 5.3 | 6.6 |
| Gravity force | 4.4 | 5.5 |
| Second advection, relaxation, reset | 2.4 | 2.9 |
| Momentum terms | 1.8 | 2.4 |
| Mesh, flux correction, function objects | -3.2 | -0.7 |

- The projection solve is PCG with DIC to 1e-8, two passes: 215 iterations per step on L2, 461 on L4. Its share of the
  extra grows with refinement (33 % on L2, 46 % on L4).
- Correction of the earlier statement "the cost is not in the linear solvers": the test behind it changed the flux
  correction solve only (pcCorr), which costs the same in both codes. The projection and the pressure equation are
  linear solves and carry 10.2 of 20.8 ms on L2 and 25.7 of 40.5 ms on L4.
- About half of every step is the same in both codes: mesh motion, flux correction and function objects
  (26 ms of 44 on L2 plain, 41 of 65 on L4 plain).

### Projection solve with a multigrid preconditioner (jobs 118729, 118730): no gain

psiProj as PCG with GAMG preconditioner (the pcorr settings), tolerance 1e-8 unchanged.

| | L2 DIC | L2 GAMG | L4 DIC | L4 GAMG |
|---|---|---|---|---|
| psiProj iterations per step | 215 | 13 | 461 | 15 |
| Projection time per step (ms) | 6.8 | 9.1 | 18.7 | 17.2 |
| Steps | 5543 | 5656 | 5875 | 5905 |
| Wall (s) | 362 | 384 | 632 | 625 |

Iterations fall by a factor of 16 to 30 but the time does not: the multigrid levels are rebuilt at every solve because
the mesh moves. Rejected.

### Projection tolerance 1e-6 instead of 1e-8 (jobs 118734, 118735): small gain

| | L2 1e-8 | L2 1e-6 | L4 1e-8 | L4 1e-6 |
|---|---|---|---|---|
| psiProj iterations per step | 215 | 157 | 461 | 308 |
| Projection time per step (ms) | 6.8 | 5.2 | 18.7 | 12.9 |
| Steps | 5543 | 5547 | 5875 | 5869 |
| Wall (s) | 362 | 362 | 632 | 598 |
| Largest div(phiInc) in the run | 9.6e-7 | 1.1e-4 | 5.6e-7 | 7.1e-5 |
| Pitch 13-23 s: mean / h1 / h2 (deg) | +0.43 / 3.24 / 3.36 | +0.48 / 3.32 / 3.44 | +1.02 / 3.15 / 3.91 | +1.02 / 3.15 / 3.91 |

Wall time: none on L2, -5 % on L4. The incident flux is 100 times less divergence-free. Not adopted.

### The L2/L4 parallel runs are too small to measure general cost; serial L4 profile

L2 has 4068 cells on 2 cores and L4 18150 cells on 8 cores: about 2000 cells per core, so per-call overheads and message
passing hide the cell work. Serial L4 (18150 cells on one core), ms per step:

| Configuration | Projection | Pressure | Flux correction | Total | Ratio to plain |
|---|---|---|---|---|---|
| reference (tm1_L4_a2a, 118778) | 115 | 130 | 97 | 535 | 2.12 |
| s3: swensePcSolverPlain + psiProjFirst 1e-6 + swensePsiExtrapolate (s31_L4_a2a, 118779) | 90 | 89 | 95 | 470 | 1.86 |
| u1: s3 + fvSolution pcCorr entry = plain "pcorr.*" (118791, to 10.5 s) | 90 | 92 | 50 | 427 | 1.69 |
| u2: u1 + psiProj, psiProjFirst as PCG with GAMG preconditioner (118792) | 57 | 91 | 50 | 398 | 1.57 |
| u3: u2 + pc, pcFinal as PCG with GAMG preconditioner (118793) | 56 | 93 | 53 | 402 | 1.59 |
| plain (tp1_L4, 118780) | 0 | 83 | 52 | 253 | 1 |
| plain, p_rgh as PCG with GAMG preconditioner (gd1_L4, 118794, to 10.5 s) | 0 | 86 | 52 | 270 | |

Causes found (file:line as of 9c756ba):
- swensePcEqn.H:64-75: `pcEqn.solve()` without a dictionary takes pcFinal whenever the outer corrector is the last one;
  with nOuterCorrectors 1 every one of the six pressure solves of a step ran to the final tolerance (311 iterations per
  step on L2 against 170 in plain). Key swensePcSolverPlain selects as waveIsoFoam pEqn.H.
- swenseCorrectPhi.H: without an fvSolution entry matching pcCorr the flux correction uses the pc settings (DIC, 1e-6/1e-7)
  where plain uses "pcorr.*" (GAMG-preconditioned, 1e-5). With the entry the cost equals plain.
- swenseIncidentStep.H: both projection passes ran to the psiProj tolerance.

Rejected: cached GAMG agglomeration (cacheAgglomeration yes, updateInterval 1000000) on the parallel runs, no gain in
either code (ga/gc/gb/gd, jobs 118760-118769); GAMG preconditioner for pc; projection in one pass with extrapolated
start (psiProjNonOrthCorr 0, u4_L4 118820): diverged at 1.8 s.

Exactness gates with swensePcSolverPlain, swensePsiExtrapolate, psiProj GAMG-PCG (and psiProjFirst, psiProjNonOrthCorr 0
on the Day 4 case), build sq: Day 4 wave-only 2101 steps and tutorial 8814 steps, max|Uc| = max|pc| =
max|alpha1 - alphaI| = 0 (jobs 118821, 118822).

Remaining extra on serial L4 with u2 (145 ms of 398): projection 57, wave model at the cells 30, gravity force 28
(two forced reconstructions on top of the two at the end of the advections), second volume fraction 15, momentum
terms 11, pressure 8.

### Kept solver set and full-length checks

Kept set (all default off / case entries): controlDict `swensePcSolverPlain true`; fvSolution `pcCorr` entry equal to plain's
"pcorr.*"; `psiProj` as PCG with GAMG preconditioner (tolerance 1e-8); PIMPLE `psiProjNonOrthCorr 0` (one projection pass,
the non-orthogonal part from the last solution). swensePsiExtrapolate is NOT used: with one pass it diverged (u4_L4);
one pass without it is stable over 23 s on all three runs below, with max div(phiInc) 1.1e-6 to 1.8e-6 (two passes: 1.7e-6).

| 0-23 s, ms per step | reference | kept set | plain | ratio before | ratio now |
|---|---|---|---|---|---|
| L4 serial, 18150 cells/core (w1_L4 118857) | 535.4 | 373.9 | 252.8 | 2.12 | 1.48 |
| L4 on 8 cores (w_L4_a2a 118856) | 107.6 | 90.2 | 65.1 | 1.65 | 1.39 |
| L2 on 2 cores (w_L2_a2a 118855) | 65.3 | 61.6 | 44.3 | 1.47 | 1.39 |

Steps: L4 5899 (5875), L2 5599 (5543). Pitch 13-23 s, mean / h1 / h2: L4 +1.01 / 3.16 / 3.92 (reference +1.02 / 3.15 /
3.91); L2 +0.55 / 3.37 / 3.52 (reference +0.43 / 3.24 / 3.36; short window, settled run wX_L2_a2a 118879 to 103 s).
Largest |Uc| of the run: L4 3.76 (3.62), L2 6.17 (5.95).

Remaining extra on serial L4 (121 ms of 374): projection 37, wave model at the cells 30, gravity force 28, second volume
fraction 15, momentum terms 11, pressure 7; flux correction and mesh motion equal to plain.

**Kept one-pass set, settled motions on L2 (wX_L2_a2a, job 118879, 0-103 s, 2 cores).** Window 53-103 s, against finX_L2_a2a (same case without the speed keys): pitch mean +0.53 against +0.52°; pitch h1 2.45 against 2.44°; pitch h2 2.62 against 2.59°; surge 115.0 against 115.0 mm; heave 60.7 against 60.7 mm. Steps 24731 against 24869. Execution time 1459 against 1524 s (59.0 against 61.3 ms/step; this mesh is overhead-dominated at 2000 cells per core). The speed keys do not change the settled motions.

## Round 6: reconstruction switch and table rebuild (1 Dec 2026)

**Reconstruction switch.** fluxinator isoAdvectorTemplates.C:499 reconstructs at the end of advect(); in SWENSE the relaxation and reset then change both fractions and swenseGravityForce.H reconstructs both again, so the first reconstruction is only the start value of plicRDF's normal iteration. New: setter `skipAdvectReconstruct` on the fluxinator isoAdvector (branch allin-quick of the fluxinator worktree `fluxinator_allin`, default off), passed through waveIsoAdvectorInterface.H / waveIsoAdvectorFluxinatorVoF.C / waveIsoAdvector.H, called by SWENSE only with controlDict `swenseSkipAdvectReconstruct true` (default off). With the key the forced reconstructions run after every alpha update. The modified fluxinator libraries are built into build/libs/<name> (build_swense_fx.sh); the installed ones are untouched.

**Table rebuild (incident_movePoints, 10.7 ms on serial L4), measured with temporary timers (st1_L4, job 121079).** 14532 of 18150 cells move every step, so "moved points only" can save at most 20 %. Split: Air2Air x trig tables 4.6, distinct rows air 2.5, distinct rows eta 1.6, y/z tables 1.0, point list 0.8 ms. The trig tables were filled for all Mx = 64 modes while only the K = 8 kept modes are read (Air2AirEnhanced.C flowTables). Now filled up to the highest kept m with the same recurrence (no key; read values unchanged).

**Results (kept one-pass set as base, 0-23 s).**

| Case | job | steps | ms/step | note |
|---|---|---|---|---|
| w1_L4 serial (base, build sq) | 118857 | 5905 | 370.3 | |
| sr0_1_L4 serial, switch off (build sr) | 121071 | 5905 | 372.7 | check lines identical to base |
| su0_1_L4 serial, switch off, short tables (build su) | 121081 | (running at 22.8 s) | 362.6 | check lines identical to base |
| sr1_L4 serial, switch on | 121072 | 5844 | 350.7 | advect 31.3 -> 8.0 ms |
| su1_L4 serial, switch on, short tables | 121082 | 5844 | 349.7 | movePoints 10.6 -> 7.1 ms; identical to sr1_L4 |
| sr_L4_a2a 8 cores, switch on | 121073 | 5870 (5899) | 83.4 (87.0) | pitch +1.02/3.14/3.88 (base +1.01/3.16/3.92) |
| sr_L2_a2a 2 cores, switch on | 121074 | 5499 (5599) | 56.9 (60.5) | pitch 13-23 s +0.68/3.30/3.72 (base +0.55/3.37/3.52), short window |

Serial L4 against plain (253 ms): 1.38x (was 1.48x, originally 2.12x). Gates with the final kept set (no extrapolation) plus the switch, build sr: Day 4 wave-only 2101 steps all zero (121075), tutorial 8814 steps all zero (121076).

## Round 7: projection settings, sub-timers, level comparison (1-2 Dec 2026)

**Sub-timers (temporary build sv, sv1_L4 job 121565, serial L4, ms/step).** Projection: assembly 0.9, linear solve 34.9 (8.2 GAMG-PCG iterations), flux + UInc correction 2.0. Gravity force: reconstruct alpha1 15.8, reconstruct alphaI 9.5, two geometric models + force 5.2, sync/check 1.0. The alpha1 reconstruction is work plain also does (in its advect); the real extra is about 12 ms.

**Projection settings, serial L4, 0-23 s (base su1_L4 349.7 ms/step, projection 37.6 ms, 8.19 iterations).** No gain from any:

| Case | job | setting | ms/step | projection ms | iterations | pitch h1 |
|---|---|---|---|---|---|---|
| pu1_L4 | 121567 | laplacian(rRhoIf,psiProj) uncorrected | 348.4 | 37.1 | 8.23 | 3.13 |
| pux1_L4 | 121568 | uncorrected + swensePsiExtrapolate | 347.5 | 36.7 | 8.14 | 3.14 |
| pc1_L4 | 121569 | cacheAgglomeration yes, updateInterval 10 | 346.6 | 37.9 | 8.22 | 3.15 |

Uncorrected + extrapolation is stable (corrected one-pass + extrapolation diverged at 1.8 s), but the iteration count does not drop: each solve goes from residual about 0.3 to 1e-8 at about one decade per iteration, whatever the start value. Not adopted.

**Settled L2 with the reconstruction switch (suX_L2_a2a, job 121562, 53-103 s).** Pitch mean +0.51, h1 2.44, h2 2.58; surge 115.0; heave 60.8 mm (wX_L2_a2a without the switch: +0.53, 2.45, 2.62, 115.0, 60.7). Steps 24799, execution 1323 s (wX 1459 s).

**Meshes (measured from polyMesh points).** Cells beside the box are 8.2 x 8.3 mm on every level L0-L4; only the free-surface band away from the box changes (L1 65.8, L2 32.9, L3 16.5, L4 8.2 mm in z). Plain L4 is therefore the target for SWENSE on a coarse level.

**Level comparison, first harmonic over the last 25 periods (plX_L4 runs to 83 s, the others to 103 s).**

| Run | job | pitch mean / h1 / h2 [deg] | surge [mm] | heave [mm] | core-h |
|---|---|---|---|---|---|
| experiment | | +0.37 / 3.17 / 1.62 | 109.1 | 54.7 | |
| plain L4 (0-83 s, 8 cores) | 118386 | +1.08 / 3.92 / 3.81 | 126.9 | 59.5 | 2.42 |
| SWENSE L4, before speed keys (0-83 s) | 118382 | +0.81 / 3.16 / 3.46 | 119.8 | 60.6 | 4.96 |
| plain L2 (0-103 s, 2 cores) | 118381 | +0.51 / 2.39 / 2.85 | 116.8 | 58.8 | 0.46 |
| SWENSE L2, current set | 121562 | +0.51 / 2.44 / 2.58 | 115.0 | 60.8 | 0.73 |
| plain L1 (0-103 s, 2 cores) | 121592 | +0.45 / 2.58 / 3.64 | 109.7 | 57.0 | 0.49 |
| SWENSE L1, current set | 121593 | +0.56 / 2.46 / 2.42 | 116.6 | 60.8 | 0.60 |

SWENSE L1 and L2 give the same motions (pitch 2.45, surge 115-117, heave 60.8); against plain L4 heave agrees, surge is 8-9 % low and pitch h1 is 37 % low. SWENSE L1 costs 1.22x plain L1 (20 % fewer steps), SWENSE L2 1.6x plain L2.

**Wave gauges on L1.** Crest/trough [mm] over 30-70 s (Stokes II +73/-47): SWENSE L1 reads +101/-64 at x = -2, -1.5, -1 (66 mm cells) and +72/-47 at x = -0.5, -0.25 (refined region); SWENSE L2 and L4 read +73/-47 at all of them. The reading jumps where the cell size changes, so the x = -1 gauge is not usable on L1 (surfaceElevation, cellPointFace along a face set); not confirmed by direct column integration. Plain at x = -0.5: L1 +62/-59, L2 +67/-62, L4 +89/-45. Figures: FoamWaveTank_AR1_runs/fp/allin/fig_L2_cmp.py <swense case> <plain case> [gauge x].
