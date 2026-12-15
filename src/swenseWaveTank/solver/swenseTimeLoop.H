// SWENSE time loop, momentum blend (momentum_swense_Rev1, Part II).
// Order per time step:
//   wave models at the new time, relaxation target alphaH
//   1a  alphaI with the incident flux and incident velocity of level n
//   2   alpha1 with the total flux and total velocity of level n
//       relaxation of both fractions, densities, Drho
//   1b-1d  incident blend, raw face flux, projection (new level)
//   3   momentum (Uc) and pressure (pc)
//   4   total fields
// The solver provides alphaStep.H (steps 1a and 2).

// Per-bin budget logging switch (default off)
const bool budgetLog =
    runTime.controlDict().lookupOrDefault<bool>("budgetLog", false);

// Per-cell Uc term log (swenseUcCellLog.H), default off
const bool ucCellLog =
    runTime.controlDict().lookupOrDefault<bool>("ucCellLog", false);

// swenseTimeLog (controlDict, default off): wall-clock time of each part of the time step, summed over the run and
// printed every 500 steps and at the end as "SWTIME <part> <seconds> <percent>". Timing only; no field is touched.
const bool swTimeLog = runTime.controlDict().lookupOrDefault<bool>("swenseTimeLog", false);
const wordList swTn
({
    "courant_deltaT", "externalWave_step", "mesh_update", "gh_meshPhi", "incident_movePoints", "relax_update",
    "correctPhi", "incident_evaluate_alphaH", "alphaI_advect", "alpha1_advect", "alpha_relax_reset_rho",
    "incident_blend", "incident_projection", "reset_in_zone", "gravity_force", "Uc_incident_term",
    "Uc_closure_sources", "Uc_matrix", "Uc_face_term", "Uc_solve", "pc_HbyA_fluxes", "pc_solve", "pc_after",
    "logs_checks", "tail_totals", "write", "other"
});
scalarList swT(swTn.size(), 0.0);
clockValue swT0(clockValue::now());

// Solver-cost keys (controlDict, default off): see swensePcEqn.H and swenseIncidentStep.H
const bool swensePcSolverPlain = runTime.controlDict().lookupOrDefault<bool>("swensePcSolverPlain", false);
const bool swensePsiExtrapolate = runTime.controlDict().lookupOrDefault<bool>("swensePsiExtrapolate", false);
scalarField psiPrev;
scalar psiPrevDt = -1;
#define SWT(i) if (swTimeLog) { const clockValue swT1(clockValue::now()); swT[i] += double(swT1 - swT0); swT0 = swT1; }
#define SWTPRINT \
    if (swTimeLog) \
    { \
        scalarList swG(swT); scalar swS = 0; \
        forAll(swG, i) { reduce(swG[i], sumOp<scalar>()); swS += swG[i]; } \
        forAll(swG, i) \
        { \
            Info<< "SWTIME " << runTime.timeIndex() << ' ' << swTn[i] << ' ' << swG[i]/Pstream::nProcs() \
                << ' ' << 100*swG[i]/(swS + VSMALL) << nl; \
        } \
        Info<< endl; \
    }

while (runTime.run())
{
    SWT(26)
    // Courant numbers (logged) and, with adjustTimeStep yes, the new step
    #include "swenseTimeStep.H"
    SWT(0)

    runTime++;

    Info<< "Time = " << runTime.timeName() << nl << endl;

    swenseLogNow =
        runTime.timeIndex() % swenseLogInterval == 0 || runTime.writeTime();
    incident.setLog(swenseLogNow);

    // Grid2Grid record update for this time step (as waveFoam does), then
    // the water and air wave models and the relaxation target
    if (!incident.tableOn()) { externalWave->step(); }
    SWT(1)

    // Static mesh: the incident level is set once per time step, before the
    // PIMPLE loop (unchanged order)
    if (!mesh.dynamic())
    {
        incident.evaluate(runTime.value());

        alphaH.primitiveFieldRef() =
            incident.targetAlpha(runTime.value())().primitiveField();
        #include "swenseAlphaHLog.H"
        SWT(7)

        // Steps 1a and 2: both fractions by the same routine, with the fluxes
        // and velocities of the previous level
        #include "alphaStep.H"

        // Relaxation toward alphaH, densities, Drho
        #include "swenseAlphaRelax.H"
        SWT(10)

        // Steps 1b to 1d: incident field of the new level
        #include "swenseIncidentStep.H"

        if (incidentResetInZone)
        {
            #include "swenseResetInZone.H"
        }
        SWT(13)
    }

    // Step 3: momentum (Uc) and pressure (pc)
    while (pimple.loop())
    {
        // Moving mesh (dyn port): mesh update at the first outer corrector,
        // and at each one when moveMeshOuterCorrectors is on (as waveIsoFoam).
        // The incident level follows the mesh: geometry, then the flux
        // correction on the new mesh, then the incident steps of the new
        // level (the order of waveIsoFoam.C:152-174).
        if (mesh.dynamic() && (pimple.firstIter() || moveMeshOuterCorrectors))
        {
            SWT(26)
            mesh.update();
            SWT(2)

            if (mesh.changing())
            {
                gh = (g & mesh.C()) - ghRef;
                ghf = (g & mesh.Cf()) - ghRef;

                if (mesh.moving())
                {
                    // Swept mesh flux, incident points and relaxation weight
                    meshPhi = mesh.phi();
                    SWT(3)
                    incident.movePoints();
                    SWT(4)
                    // Switch e: weight frozen at its step-0 value
                    if (!swenseNoWeightUpdate)
                    {
                        relax.update();
                    }
                    SWT(5)
                }
            }

            // Order as waveIsoFoam.C:152-174: flux correction on the new mesh
            // first (with the incident flux of level n), then both fractions
            // moved with fluxes relative to the new mesh motion.
            if (mesh.changing() && correctPhi && !swenseNoCorrectPhi)
            {
                SWT(3)
                #include "swenseCorrectPhi.H"
                SWT(6)
            }
            phi = phiComp + phiInc - meshPhi;
            phiIRel = phiInc - meshPhi;

            incident.evaluate(runTime.value());

            alphaH.primitiveFieldRef() =
                incident.targetAlpha(runTime.value())().primitiveField();
            #include "swenseAlphaHLog.H"
            SWT(7)

            #include "alphaStep.H"
            #include "swenseAlphaRelax.H"
            SWT(10)
            #include "swenseIncidentStep.H"

            if (incidentResetInZone)
            {
                #include "swenseResetInZone.H"
            }
            SWT(13)

            // Relative total flux with the incident flux of the new level
            // (as the last line of swenseCorrectPhi.H does)
            phi = phiComp + phiInc - meshPhi;
        }

        // Built with fluxinator: the complementary gravity term of the
        // selected model (waveIsoFoamSWENSE/swenseGravityForce.H)
        #ifdef FLUXINATOR_GRAVITY
        SWT(26)
        #include "swenseGravityForce.H"
        SWT(14)
        #endif

        #include "swenseUcEqn.H"

        while (pimple.correct())
        {
            #include "swensePcEqn.H"
            SWT(22)
        }

        if (pimple.turbCorr())
        {
            turbulence->correct();
        }

        // Logging only: per-cell terms of the Uc equation (controlDict
        // ucCellLog, default off), on the final fields of the step
        if (ucCellLog && pimple.finalIter())
        {
            #include "swenseUcCellLog.H"
        }
        if (pimple.finalIter())
        {
            #include "swensePgLog.H"
            #include "swenseRiLog.H"
        }
        SWT(23)
    }

    // Logging only: theorem residuals (switch theoremLog)
    if (theoremOn)
    {
        #include "swenseTheorem.H"
    }

    // Logging only: term budget of the Uc equation (switch budgetTerms)
    if (budgetOn)
    {
        #include "swenseBudget.H"
    }

    // Discrete invariance (Theorem 6) and incident divergence (G1, G2)
    if (swenseLogNow)
    {
    Info<< "SWENSE check: max|alpha1 - alphaI| = "
        << max(mag(alpha1 - alphaI)).value()
        << "  max|Uc| = " << max(mag(Uc)).value()
        << "  max|pc| = " << max(mag(pc)).value()
        << "  max|phiComp| = " << max(mag(phiComp)).value()
        << "  max|div(phiI)| = "
        << max(mag(fvc::div(phiInc))).value()
        << "  alpha1 [" << min(alpha1).value() << ", "
        << max(alpha1).value() << "]"
        << "  alphaI [" << min(alphaI).value() << ", "
        << max(alphaI).value() << "]" << endl;

    }

    // Level of alphaI against the wave-model elevation (G3), log only
    if (swenseLogNow)
    {
        #include "swenseLevelLog.H"
    }

    // Logging only: per-bin alphaI budget (no effect on the solution).
    // Off unless budgetLog true is set in controlDict.
    if (budgetLog)
    {
        #include "swenseBudgetLog.H"
    }

    SWT(23)
    // Relaxation of the complementary velocity in the zone
    Uc *= (1.0 - w);
    Uc.correctBoundaryConditions();

    U == Uc + incident.UInc();
    p == (hydroDiscrete ? pIncD : incident.pInc()) + pc + Drho*gh;
    p_rgh == p - rho*gh;

    SWT(24)
    runTime.write();
    SWT(25)
    if (runTime.timeIndex() % 500 == 0 || !runTime.run()) { SWTPRINT }

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;
}
