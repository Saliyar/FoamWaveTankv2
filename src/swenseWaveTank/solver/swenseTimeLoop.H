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
#include "swenseLoopControls.H"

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

    #include "swenseFluidStep.H"

    #include "swenseCheckLog.H"

    SWT(23)
    #include "swenseTotals.H"

    SWT(24)
    runTime.write();
    SWT(25)
    if (runTime.timeIndex() % 500 == 0 || !runTime.run()) { SWTPRINT }

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;
}
