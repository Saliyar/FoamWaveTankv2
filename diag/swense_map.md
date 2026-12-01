# SWENSE map: maths, code, and where they differ (Phase 0, 30 Nov 2026)

Branch `allin-quick` at 875147f. Written before any new run. Paths: `S/` = `src/swenseWaveTank/solver/`, `I` = `src/swenseWaveTank/swenseIncident.C`, `A/` = `applications/solvers/waveIsoFoamSWENSE/`, `G` = fluxinator `src/gravityModels/geometric/geometricGravityModel.C`.

Sources read:
- **Maths:** `apps/FoamWaveTank/momentum_swense_Rev1.pdf`, all 18 pages. It holds Part I (continuous) and Part II (discrete) only. The limited closure, moving mesh and held incident pressure exist only as code comments (`S/swenseSetup.H:480-545`, `:904-955`) and in `diag/zone_fixedpoint.md`; I took them from there.
- **Code:** the files listed in section 1, plain `waveIsoFoam.C`, `gravityForce.H`, and `G`.
- **Records:** `diag/zone_fixedpoint.md`, `fwt_zonefp/diag/zone_pitch_cause.md`, `diag/allin_fix.md`.

## 1. One time step, in order (moving mesh, nOuterCorrectors 1, nCorrectors 3, momentumPredictor no)

| # | Operation | File:line |
|---|---|---|
| 1 | Courant number from phi = phiComp + phiInc − meshPhi of the previous step; new dt (same rule as plain) | `S/swenseTimeStep.H:28-93` |
| 2 | Wave models at the new time | `S/swenseTimeLoop.H:35` |
| 3 | Mesh update; gh, ghf, meshPhi, incident points, relaxation weight | `S/swenseTimeLoop.H:73-91` |
| 4 | Flux correction on the moved mesh: phiComp from Ucf, projected with rAUf of the last step so that div(phiComp) = 0 | `S/swenseCorrectPhi.H:8-98` |
| 5 | alphaI advected with phiInc − meshPhi and UInc (level n) → rhoPhiI | `A/alphaStep.H:13-61` |
| 6 | alpha1 advected with phi and U = UInc + Uc (level n), same routine and settings → rhoPhi | `A/alphaStep.H:63-75` |
| 7 | Relaxation of both fractions toward alphaH | `S/swenseAlphaRelax.H:11-12` |
| 8 | Exact reset: alphaI = exact cut aX; alpha1 = clip(aX + (alpha1 − alphaI)) in every cell | `S/swenseExactReset.H:30-43` |
| 9 | rho, rhoI, Drho | `S/swenseAlphaRelax.H:23-25` |
| 10 | Incident blend in cells: uI = (γ ρw uW + (1 − γ) ρa uA)/ρI; pInc = γ pW + (1 − γ) pA at the cell centre | `I:741-778` (u `:775`, p `:764,772`) |
| 11 | Raw face velocity with the face mass weight W_f | `I:781-814` |
| 12 | Projection: laplacian(1/ρI_f, ψ) = div(phiRaw); phiInc = phiRaw − flux; UInc −= R[flux·ρI_f]/ρI | `S/swenseIncidentStep.H:17-57` |
| 13 | Both interfaces reconstructed again (geoReconSync); gravityFc = −(ghA_f snGrad ρ − ghI_f snGrad ρI) | `A/swenseGravityForce.H:39-66`, `A/swenseGeometricGravity.H:95-125` |
| 14 | incTerm I = [ddt(ρ UI) − ddt(ρI UI)] + [div(ρφ,UI) − div(ρIφI,UI)] − [V(μ;UI) − V(μI;UI)] | `S/swenseUcEqn.H:83-99` |
| 15 | lam = min(1, ρ/ρI, ρ⁰/ρI⁰); lam_f = min(owner, neighbour) | `S/swenseUcEqn.H:129-141`, `:212` |
| 16 | incTerm += (1 − lam)·r_c, r_c = ddt(ρI UI) + div(ρIφI,UI) − V(μI;UI) | `S/swenseUcEqn.H:243-248` |
| 17 | incTerm += (lam·SI − S1)·UI (removes the reset mass sources) | `S/swenseUcEqn.H:252-275` |
| 18 | UcEqn: ddt(ρ Uc) + div(ρφ, Uc) − V(μ; Uc) = −incTerm (not solved: predictor off) | `S/swenseUcEqn.H:333-341` |
| 19 | G_f = [snGrad(pInc − ρI gh) + ghI_f snGrad ρI]·|S_f|; faceLim = (1 − lam_f)·G_f | `S/swenseUcEqn.H:369-378`, `:423` |
| 20 | Pressure: phig = gravityFc·rAUf·|S_f| − faceLim·rAUf; laplacian(rAUf, pc) = div(phiHbyA); phiComp; Uc = HbyA + rAU·R[(phig − pcFlux)/rAUf] | `S/swensePcEqn.H:30-80` |
| 21 | Total fields: phi = phiComp + phiInc − meshPhi; U = Uc + UInc; p = pInc + pc + Drho·gh | `S/swensePcEqn.H:111-126` |
| 22 | Uc ← (1 − w)·Uc in the relaxation zones; write | `S/swenseTimeLoop.H:196-203` |

Plain `waveIsoFoam.C:128-206` has the same order: mesh update, correctPhi, alpha, relaxation, gravityF, UEqn, pEqn.

## 2. Maths against code

| Maths (momentum_swense_Rev1) | Code | Same? |
|---|---|---|
| Def. 1, M1: blend ρI, mI, uI = mI/ρI | `I:775` | yes |
| M2: water only where γ > 0, air only where γ < 1 | `I:756-773` | yes |
| Step 1c: face velocity with W_f | `I:795-811` | yes |
| Step 1d, M3: projection with weight 1/ρI_f, ψ = 0 on the atmosphere | `S/swenseIncidentStep.H:30-52` | yes |
| M4: one transport routine for γ and α | `A/alphaStep.H:58,72` | yes, **plus** relaxation and exact reset (rows 7-8), which the note does not have |
| (33), M5: every incident term as a difference | `S/swenseUcEqn.H:83-99` | yes with lam = 1 |
| (32): face term −h_f ∂n(Δρ) − ∂n(pc) | `A/swenseGeometricGravity.H:124` | **differs**: two gh fields, ghA_f and ghI_f, one per interface (D1) |
| (34), M6: pressure equation on phiComp only | `S/swensePcEqn.H:56` | yes |
| M7 and Choice 3: pI is output only, and on faces it is the one-sided, area-weighted value (Section 8) | `I:764,772`; `S/swenseUcEqn.H:369`; `S/swensePcEqn.H:124` | **differs** (D2): pInc is the linear blend γ pW + (1 − γ) pA at one point. It enters the solve through G_f wherever lam_f < 1, and the body force through p |
| Theorem 3, consequence 2: incident momentum flux M_f (two-fluid, on the wet and dry face parts) | `S/swenseUcEqn.H:243-247`: div(ρIφI, UI) with the limited scheme on the cell blend | **differs** (D3): the cell blend is interpolated across the jump Δu |
| Closure S*: keep (ρ − ρI) F_I; force on the real fluid ρI F_I | lam = min(1, ρ/ρI) | **differs** (D4): S* is lam = 1 everywhere. The code keeps lam·r_I, so the force on the real fluid is lam·r_I. Same as S* where ρ ≥ ρI |
| C[F; v] with the solver's scheme, "for a linear face interpolation" | `div(rhoPhi,Uc) Gauss limitedLinearV 1` applied to Uc (implicit) and to UI (explicit) separately | **differs** (D5): the limiter is not additive. Note p. 18 lists this as not analysed |
| not in the note | exact reset of alphaI, same increment to alpha1 (row 8) | **added** (D6) |
| not in the note | moving mesh: incident flux passes through the body wall; alphaI zeroGradient on the box (`0.orig/alphaI`), Uc `swenseBodyVelocity`, pc `fixedFluxPressure` | **added** (D7) |
| not in the note | geometric gravity model: gh of each interface cell = gh at the interface centroid, spread over 2 cell layers (`G:165`, `:268`) | **added** (D1) |

## 3. Term by term: SWENSE total equation against plain

Add the solver's operator on UI to the Uc equation (zone_fixedpoint.md 1.2). With p_rgh = pInc − ρI gh + pc and L_h the plain operator (ddt, convection, viscous, R[snGrad p_rgh + gh_f snGrad ρ]):

    L_h(U, p_rgh) = lam·r_c  ⊕  lam_f·G_f  +  E_lim

- **r_c ⊕ G_f = r_I** is the residual that the plain discrete equations leave on the incident field (Theorem 7).
- **E_lim** = limited(Uc) + limited(UI) − limited(Uc + UI) in the convection term (D5).

So SWENSE is plain plus two forces. Everything SWENSE-specific on the real fluid is in them.

| Term | alpha1 = alphaI, Uc = 0 | alpha1 ≠ alphaI or Uc ≠ 0 near a body |
|---|---|---|
| Brackets of I (row 14) | 0 bit for bit | Δρ·D UI/Dt and D_f·UI_f: the real mass that is not incident mass, in the incident acceleration |
| gravityFc | 0 bit for bit | restoring force of the displaced surface; the difference of two reconstructions where the surfaces are within a cell of each other |
| lam·r_I | present, and exactly what U = UI needs. No effect on Uc | **acts on the real fluid as a body force that does not know the body** |
| (1 − lam)·r_I (dropped) | 0 (lam = 1) | the plain equation is solved there, with pInc inside p_rgh (D2) |
| E_lim | 0 (Uc = 0) | error of size \|Δu\|/2 in the face velocity where real fluid crosses the incident surface |
| Exact reset on alpha1 | same increment, keeps equality | adds or removes real water along the incident surface (D6) |

**Where r_I is not small.** Away from the incident surface r_I is the truncation error on a smooth Euler solution. At the incident surface the cell blend uI jumps by Δu = uW − uA across one cell, because W reaches 0.5 at γ = 0.0012. The note's Estimate 2 gives ρI F_I ≈ ρa·|Δu|²/h there, and says: "On real air it is an acceleration of order 20 m/s², confined to the layer."

Two consequences follow from that formula alone:
- **It grows as 1/h.** Halving the cells doubles the acceleration. This is the mesh behaviour seen in the L0-L4 and box-cell studies.
- **It grows as |Δu|².** With Air2Air the air moves against the water at the surface, |Δu| ≈ 2aω ≈ 0.7 m/s. With `airFill zero` |Δu| = |uW| ≈ 0.36 m/s, a factor 4 less. The measured peak air speed fell by a factor 2 (4.40 → 2.26 m/s), which is the square root.

| | \|Δu\| (m/s) | \|Δu\|²/h at h = 33 mm (L2 band) | at 8.3 mm (box zone, L4) | at 4.2 mm |
|---|---|---|---|---|
| Air2Air | 0.7 | 15 m/s² | 59 m/s² | 117 m/s² |
| `airFill zero` | 0.36 | 4 m/s² | 16 m/s² | 31 m/s² |

Measured today with `airFill zero` (force budget over all fast air cells near the box): net push along the velocity 11 m/s² (L2 mesh, 8.3 mm box cells) and 17 m/s² (L4). Same size as the table.

**Why it does not matter in pure waves and does near a body.** In a pure wave lam·r_I is exactly the force that makes U = UI the solution, so Uc stays 0 whatever its size. Next to the box the same force acts on real air whose flow is set by the box, not by the incident wave. Plain has no such force.

## 4. Ranked candidates (from sections 2-3 alone)

Finish-line set-up: `airFill air2air`, momentum blend on, zone active.

| Rank | Candidate | Where | Predicted size | Cheapest measurement | Kills it if |
|---|---|---|---|---|---|
| 1 | **The incident residual r_I in the air side of the incident surface layer** acts on real air near the box with weight lam = 1 | row 16, 19; D3; Estimate 2 | 15-60 m/s² on air with Air2Air at h = 33-8 mm; ∝ \|Δu\|²/h | Pure-wave case, `logIncidentResidual` on: \|r_I\|/ρI by cell layer above the surface, for Air2Air and zero, on two cell sizes. All wave phases are present along the tank, so one write is enough | \|r_I\|/ρ ≪ 10 m/s² in the air layer, or no 1/h growth |
| 2 | **Non-additive limiter** (E_lim) | `S/swenseUcEqn.H:43`, `:333-341`; fvSchemes | face velocity error ≤ \|Δu\|/2; momentum error ≈ \|u\|·\|Δu\|/2h = 9 m/s² at 8.3 mm (zero), 17 (Air2Air) | **already measured** (L4, zero): upwind in both solvers takes SWENSE steps 7526 → 5621 (−25 %), plain 3789 → 3278 (−13 %); ratio 2.0 → 1.7 | confirmed as a contributor, not the whole |
| 3 | **Exact reset moves real water near the box** | `S/swenseExactReset.H:37-42` | existing logs: max \|dA\| 0.5-3.6 % of a cell per step, always at \|x\| < 0.35 m, in the mesh-motion region | log per step: Σ\|dA\| applied to alpha1 in cells with \|alpha1 − alphaI\| > 0.01, against the advection change there | the amount is ≪ the advection change. Existing logs show the same number of trace-water air cells in SWENSE and plain (1258 vs 1265 per step at L2), so if it matters it is through the amount |
| 4 | **Linear-blend incident pressure** in G_f and on the body (D2) | `I:764,772` | water-sized where lam_f < 1: zone_fixedpoint.md 1.5 measured hyd 1150 and blend 400 N/m³ | split of the dropped face force by part on the box faces and beside it (the `fpGhyd`, `fpGblend`, `fpGdyn` fields), sampled per step, not at write times | parts small on the faces that matter. Explains why every "plain next to the box" rule raised pitch 13-15 % |
| 5 | **Mesh motion concentrates the Courant limit** | `constant/dynamicMeshDict` outerDistance | not a cause | **already measured** (L4, zero): outerDistance 0.4 → 0.8 takes steps 9117 → 7343, results unchanged; plain 4718 → 4391 | an amplifier and a free case setting |

Ruled out by measurement today (L4, `airFill zero`), not to be repeated:
- the size of the gravity term through the reference height (`hRef` ±0.3 m: steps 7515 / 7528 against 7526);
- a sharper lam (power 4, 16: +23 %, +44 % steps); a softer lam (power 0.25) gives −19 % but is a tuning number;
- the blend thickness key (no effect: the exact cut is used for alphaI, and the velocity blend is by mass weight, `I:775`);
- the dropped face force as the driver of fast air at L4 (it decelerates: −5 of +17 m/s²).

## 5. Points in the brief that do not match what I find

- **"Cost per step equals plain."** Today's L0-L4 runs give 149 against 99 core-ms per step on L2 (1.5×) and 1010 against 573 on L4 (1.76×). So equal steps would still leave SWENSE at 1.5× plain on L2. COST ≤ 1.3× then needs fewer steps than plain, or a cheaper step. I will measure where the extra time per step goes before assuming either.
- **"incidentPressureBalance has not been tried with all-in."** It was, in round 2 (`diag/allin_fix.md`, run P3: all-in + sync + airFill zero + noResetSource + balance). It has not been tried with Air2Air.
- **"Plain L4 (converged mesh)" as the motion target.** Plain pitch is not converged: 2.58, 2.71, 2.91, 3.46, 4.08° on L0-L4 (experiment 3.17°). Plain L4 has pitch mean +1.08°, h1 4.08°, h2 4.23°; SWENSE L2 has +1.05°, 3.26°, 3.9°. Surge and heave agree within 5 % (119.7 against 124.3 mm, 61.7 against 59.2 mm). Pitch h1 does not, and the experiment sits with SWENSE. I will report against both and treat the experiment as the reference for pitch unless told otherwise.
- **Plain L2 core-hours:** 0.163 in the brief (earlier run), 0.126 in today's run. The target 1.3× is 0.21 or 0.16 depending on which. I use the brief's 0.21 and report both.
