// Switches and wall-clock timers of the SWENSE time loop (cut from swenseTimeLoop.H, same statements).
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
