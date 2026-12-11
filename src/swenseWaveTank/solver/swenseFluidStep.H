// One SWENSE fluid step: alpha, incident level, Uc and pc (cut from swenseTimeLoop.H, same statements, same order).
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
