# Zone fixed point: why plainBodyZone breaks a pure incident wave, and the fix

Branch `swense-zone-fixedpoint`, from master 0da9a16, not pushed.
- **Line numbers** are master 0da9a16 unless marked "branch".
- **Runs:** in `people/sitali/FoamWaveTank_AR1_runs/fp/`.
- **Builds:** `fp/build/{fp,m0}`. `fp` is this branch; `m0` is master. `libswenseWaveTank_dyn.so` is byte-identical between them (md5 bccdc1a2), so only the solver differs.

## 1. Derivation

### 1.1 One time step (moving-mesh path, `swenseTimeLoop.H:60-178`)

1. `alphaStep.H:13-61`: alphaI is advected by `advectorI` with flux phiIRel = phiInc − meshPhi and source SpI = div(phiIRel). It returns rhoPhiI.
2. `alphaStep.H:63-75`: alpha1 is advected by `advector` (same settings) with phi = phiComp + phiInc − meshPhi and Sp = div(phi). It returns rhoPhi.
3. `swenseAlphaRelax.H:11-12`: a ← (1 − w)·a + w·alphaH, for both fractions.
   - With the exact reset (`swenseExactReset.H:30-43`): dA = aX − alphaI; alphaI = aX; alpha1 = clip(aX + (alpha1 − alphaI)).
   - Cells of `exactResetSkip` (= plainBodyZone, `swenseSetup.H:827-837`) are skipped.
   - Then rho = ρ(alpha1), rhoI = ρ(alphaI), Drho = rho − rhoI (`swenseAlphaRelax.H:23-25`).
4. `swenseIncidentStep.H`: UInc is the momentum blend, projected to div(phiInc) = 0.
5. `swenseUcEqn.H`:
   - **Lines 65-71:** incTerm = I = [ddt(ρ UI) − ddt(ρI UI)] + [div(ρφ, UI) − div(ρIφI, UI)] − [V(μ; UI) − V(μI; UI)]. Each bracket is one operator applied twice and subtracted.
   - **Lines 95-185:** lam per cell. With `limitedClosure`: lam = 0 where max(ρ, ρI)/min(ρ, ρI) > ratio (line 124-126), and lam = 0 in every plainBodyZone cell (lines 133-143). lam_f = min(lam_owner, lam_neighbour) (line 168).
   - **Lines 192-197:** incTerm += (1 − lam)·r_c, where r_c = ddt(ρI UI) + div(ρIφI, UI) − V(μI; UI).
   - **Lines 236-242:** UcEqn: ddt(ρ Uc) + div(ρφ, Uc) − V(μ; Uc) = −incTerm.
   - **Lines 268-273:** G_f = [snGrad(pInc − ρI·gh) + gh_f·snGrad(ρI)]·|S_f|.
   - **Line 318:** faceLim = (1 − lam_f)·G_f.
6. `swensePcEqn.H`:
   - **Lines 7-21:** rAU = 1/A; HbyA = rAU·H; phiHbyA = interp(HbyA)·S_f + ddtCorr.
   - **Lines 29-35:** phig = −gh_f·snGrad(Drho)·rAU_f·|S_f| − faceLim·rAU_f; phiHbyA += phig.
   - **Lines 47-77:** laplacian(rAU_f, pc) = div(phiHbyA); phiComp = phiHbyA − pcFlux; Uc = HbyA + rAU·R[(phig − pcFlux)/rAU_f].
   - The momentum predictor is off in all cases here.
7. `swenseTimeLoop.H:175-178`: Uc ← (1 − w)·Uc; U = Uc + UI; p = pInc + pc + Drho·gh.

### 1.2 Total equation solved

Adding the operator on UI to the Uc equation, with p_rgh = p − ρ·gh = (pInc − ρI·gh) + pc:

    L_h(U, p_rgh) := ddt(ρU) + div(ρφ, U) − V(μ; U) + R[snGrad(p_rgh) + gh_f·snGrad(ρ)]|S_f|
                  = r_I − D

where
- **r_I** = r_c + R[G_f] is the discrete residual of the incident fields (UI, pInc, alphaI) in the solver's own operator: same ddt, convection and viscous schemes, same snGrad, same gh and gh_f, same p_rgh-type split.
- **D** = (1 − lam)·r_c (cell) ⊕ (1 − lam_f)·G_f (face) is what the closure drops.

So:
- outside lam < 1 the solver solves L_h(U) = r_I, i.e. SWENSE: the total is forced by the incident's own residual;
- where lam = 0 it solves the plain L_h(U) = 0.

### 1.3 Fixed-point residual

Start from the pure incident state: alpha1 = alphaI, Uc = 0, phiComp = 0.

- **Steps 1-3:** phi = phiIRel, and both advectors have the same settings and the same flux. So alpha1 = alphaI and rhoPhi = rhoPhiI bit for bit. Relaxation and reset add the same increment to both, and the zone skip leaves both unchanged, so equality is kept. Hence ρ = ρI, Drho = 0, μ = μI.
- **Step 5:** every bracket of I is zero bit for bit, so incTerm = (1 − lam)·r_c and H = −(1 − lam)·r_c (the old Uc is 0).
- **Step 6:** the pressure solve gets phiHbyA = −interp(rAU·(1 − lam)·r_c)·S_f − rAU_f·(1 − lam_f)·G_f, and returns

      Uc^{n+1} = −rAU·[ (1 − lam)·r_c + R[(1 − lam_f)·G_f] + R[snGrad(pc)·|S_f|] ]

  with pc chosen so that div(phiComp) = 0.

**Fixed-point condition:** Uc^{n+1} = 0 and phiComp = 0 if and only if D is a discrete pressure gradient. There must be a φ with:
- on every face: interp(rAU·(1 − lam)·r_c)·S_f + rAU_f·(1 − lam_f)·G_f = −rAU_f·snGrad(φ)·|S_f|;
- in every cell: the same equation reconstructed.

Then pc = φ absorbs D. The later correctors (`nCorrectors 3`) start from Uc = 0 and change nothing.

**Consequences:**

1. **Outside lam < 1, D = 0.** The pure incident is a fixed point for any incident, however inaccurate (Stokes II, analytic hydrostatics, Air2Air). This is why the tutorial and the AR cases without a zone are exact.
2. **Where lam = 0 and alpha1 = alphaI**, the fixed point needs D (the zone part of the incident residual) to be a discrete gradient that vanishes outside the zone. An analytic incident is not a discrete solution. Its residual has a non-gradient part: the hydrostatic and blend jumps at the interface faces, and Stokes II truncation. So the zone breaks the fixed point by construction.
3. **The size of the break** is the part of D that pc cannot absorb, times rAU (≈ Δt/ρ, so largest in air).

### 1.4 The conditions C1-C3 against the derivation

- **C1 ("G_f equals the solver's own operator on the incident fields")** holds already. G_f is the pressure and gravity face part of L_h on the incident fields: same snGrad, gh_f, split and PISO position (phig), and r_c uses the same operators as I.
  - It does not give a fixed point, because the zone subtracts that operator rather than solving L_h(U) = L_h(UI).
  - The zone would solve L_h(U) = L_h(UI) = r_I only if nothing were dropped, i.e. lam = 1.
  - The derivation therefore replaces C1 by **C1': lam = 1 wherever the cell state equals the incident state (ρ = ρI).** Then D = 0 at the fixed point whatever the incident accuracy, on any mesh and decomposition.
- **C2 (one incident field inside and outside the zone)** is not needed for the fixed point: equality of the fractions is kept without it (section 1.3). It sets the size of D (the blend part).
  - If alphaI is reset inside the zone, alpha1 must take the same increment. Otherwise alpha1 ≠ alphaI in a pure wave, I ≠ 0, and the fixed point is broken.
  - So, unlike the task text, alpha1 is shifted in the zone as it is outside.
- **C3 (lam must not toggle on mist):**
  - The binary ratio rule gives lam = 1 at ρ = ρI, so it is harmless at the fixed point. E1b (zone off, ratio rule on) is exact.
  - Away from the fixed point it switches D on and off with the mist; a continuous lam removes the jumps.
  - "lam purely geometric" contradicts C1', because the geometric zone is exactly what breaks the fixed point.

### 1.5 Numbers: E1 after one step, switch off (`fp/gates/E1_fpoff_step1_log`, write-time fields `fpClos`, `fpFaceLim`, `fpGhyd`, `fpGblend`, `fpGdyn`, `fpLam`, `fpRAU`)

E1 is the empty refined L2 tank with analytic Stokes II, plainBodyZone, limitedClosure and the exact reset. At t = 0.00096 s:
- alpha1 = alphaI in every cell (as derived);
- lam < 1 in exactly the 2782 zone cells, of 4580.

The face parts are reconstructed to cells. "hyd" is the analytic hydrostatic incident pressure against the cell-wise ρI·g; "blend" is pInc (alphaI blend of water and air) against the side pressure of the theory surface; "dyn" is the dynamic incident pressure.

| Region | Cells | max \|(1 − lam) r_c\| (N/m³) | max \|R[(1 − lam_f) G_f]\| | of which hyd / blend / dyn | max rAU·\|D\| (m/s) | max \|Uc\| (m/s) |
|---|---|---|---|---|---|---|
| zone, all | 2782 | 135 | 1270 | 1150 / 404 / 0.27 | 1.22 | 0.478 |
| zone, interface (0 < alphaI < 1) | 88 | 95.5 | 335 | 321 / 351 / 0.19 | 7.7e-4 | 0.0027 |
| zone, water | 1710 | 135 | 1260 | 1090 / 404 / 0.27 | 1.3e-3 | 7.5e-4 |
| zone, air | 984 | 0.15 | 1270 | 1150 / 389 / 0.16 | 1.22 | 0.478 |
| outside the zone | 1798 | 0 | 0.32 (zone-edge faces) | 0.26 / 0.32 / 0.11 | 7.9e-7 | 0.0097 |
| interface cells at x = −1 | 2 | 0 | 0 | 0 / 0 / 0 | 0 | 8.8e-6 |

- **The largest |Uc|** is 0.478 m/s, in a zone air cell at x = 0.325, z = 0.012, where rAU·|D| = 0.94 m/s: about half of D is not absorbed by pc.
- **At x = −1 nothing is dropped.** The 8.8e-6 m/s there comes through the pressure from the zone. The later trough error at x = −1 is the zone's response propagating through the free surface.

## 2. Implementation (branch, one switch `zoneFixedPoint` in waveProperties, default off)

- **(a) C1' and C3, `swenseUcEqn.H` (branch lines 104-115):** with the switch on, lam_c = min(1, ρ_c/ρI_c) in every cell, and lam_f = min(owner, neighbour) as before.
  - The zone membership (lines 133-143) and the binary ratio rule are not used.
  - lam = 1 exactly where ρ = ρI. It is continuous in the state. The dropped part per unit mass is bounded by the incident's own: (1 − lam)·r/ρ ≤ r/ρI.
  - In the "air sheet" cells (alpha1 = 0, alphaI = 1) lam = 1e-3, as the ratio rule there. Where water enters incident air, lam = 1.
- **(b) C2, `swenseSetup.H` (branch, the `exactResetSkip` block):** with the switch on, the exact reset also acts in plainBodyZone cells, and alpha1 takes the same increment (section 1.4).
- **Diagnostics:** `zoneFixedPointLog` (controlDict) writes the fields of section 1.5 at write times. It writes copies only.

## 3. Gates

| Gate | Case (`fp/gates/`) | Result |
|---|---|---|
| G0 switch off = master | E1, 185 steps (`G0_E1_m0` vs `G0_E1_fpoff`) | **pass**: 0 differing log lines; alpha.water, alphaI, Uc, pc, U and p_rgh at t = 0.2 byte-identical |
| G0 | Day 4 wave-only, 164 steps (`G0_D4W_*`) | **pass**: 0 differing log lines; fields at t = 2 byte-identical |
| G1 E1, switch on | step 1 (`E1_fpon_step1_log`) | **pass**: max\|Uc\| = 0, max\|alpha1 − alphaI\| = 0 (off: 0.478 / 0) |
| G1 | 285 steps (`G1_E1_fpon_long`, t = 3.6 s) | **pass**: max\|Uc\| = 0 and max\|alpha1 − alphaI\| = 0 in every step; lam = 0 cells: 0 |
| G2 Day 4 wave-only, switch on | 239 steps (`G2_D4W_fpon`) | **pass**: 0 / 0 in every step (master: max\|Uc\| 6.57 m/s, max\|alpha1 − alphaI\| 1 within 164 steps) |
| G2 tutorial `waveIsoFoamSWENSE_coarse`, switch on | 200 steps (`TUT_fpon_200` vs `TUT_m0_200`) | **pass**: 0 / 0; final fields byte-identical to master; the log differs only in the Grid2Grid wall-clock lines "External step" |
| G3 E1, 0-23 s, switch on | batch | pending |

**Status after step 3:** G0, G1 and G2 pass, with exact zeros in place of the ≤ 1e-10 target. G3 and the moored proof are next.
