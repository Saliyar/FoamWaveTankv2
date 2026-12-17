/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2023 Johan Roenby, STROMNING (FloatStepper)
-------------------------------------------------------------------------------
License
    This file is derived from FloatStepper (applications/floatStepper/
    floatStepper.C, https://github.com/FloatStepper/FloatStepper, commit
    70bc473), by Johan Roenby. FloatStepper is free software: you can
    redistribute it and/or modify it under the terms of the GNU General Public
    License as published by the Free Software Foundation, either version 3 of
    the License, or (at your option) any later version.

    It is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.

Application
    floatStepperSWENSE

Description
    SWENSE wave solver (waveIsoFoamSWENSE) with the body
    moved by the FloatStepper algorithm of Johan Roenby (credit: FloatStepper):
    added mass, a zero-acceleration fluid pass giving F0 and tau0, reset, the
    body acceleration from (Mbody + Madd) a = F0, then the real fluid pass.
    The fluid pass is the waveIsoFoamSWENSE step (swenseFluidStep.H) unchanged; the mesh
    follows floaterMeshMotionSolver through mesh.update().

    Spec: doc/swense_floatstepper/01_spec.md.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "isoAdvection.H"
#ifdef FLUXINATOR_GRAVITY
    #include "waveIsoAdvector.H"
    #include "swenseGeometricGravity.H"
#endif
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"
#include "immiscibleIncompressibleTwoPhaseMixture.H"
#include "incompressibleInterPhaseTransportModel.H"
#include "pimpleControl.H"
#include "adjustPhi.H"
#include "constrainHbyA.H"
#include "constrainPressure.H"
#include "fixedGradientFvPatchFields.H"
#include "totalPressureFvPatchScalarField.H"
#include "pressureInletOutletVelocityFvPatchVectorField.H"
#include "swenseIncident.H"
#include "swenseRelaxation.H"
#include "swenseVoFAdvection.H"
#include "swenseIncidentAlphaFvPatchScalarField.H"
#include "swenseSurface.H"
#include "externalWaveForcing.H"
#include "swenseHeightRampForcing.H"
#include "swenseRamp.H"
#include "floaterMeshMotionSolver.H"
#include "bitSet.H"
#include "fsSnapshot.H"
#include "fsPlicRDFAccess.H"
#include "pairGAMGAgglomeration.H"
#include "forceContributions.H"
#include "swenseBodyVelocityFvPatchVectorField.H"
#include "HashSet.H"

// OpenFOAM's pair agglomeration of the GAMG solver and preconditioner keeps a program-wide flag (static
// pairGAMGAgglomeration::forward_, flipped at every agglomeration) that sets the direction in which cells are
// paired. The coarse levels, and with them the converged result within the solver tolerance, therefore depend on
// how many agglomerations were built before. The flag is part of the level-n state: it is saved with the snapshot
// and set back before each fluid pass, so that both passes, and waveIsoFoamSWENSE on the same case, build the same
// coarse levels.
// The flag is a private static member: reached with the explicit-instantiation idiom ([temp.spec.general]/6), as in
// fsPlicRDFAccess.H. No OpenFOAM file changes.
namespace Foam
{
struct fsGamgTag
{
    typedef bool* type;
    friend type get(fsGamgTag);
};
template<class Tag, typename Tag::type M>
struct fsGamgRob
{
    friend typename Tag::type get(Tag)
    {
        return M;
    }
};
template struct fsGamgRob<fsGamgTag, &pairGAMGAgglomeration::forward_>;

struct fsGamgFlag
{
    static bool& flag()
    {
        return *get(fsGamgTag());
    }
};
}

// The two advectors: with fluxinator they are waveIsoAdvector (the isoAdvection of OpenFOAM or the isoAdvector of
// fluxinatorVoF, chosen by interfaceForces.gravity in fvSchemes), otherwise isoAdvection itself
#ifdef FLUXINATOR_GRAVITY
    #define FS_STOCK(a) (a).stock()
    #define FS_ADV_SAVE advector.saveState(); advectorI.saveState();
    #define FS_ADV_RESTORE advector.restoreState(); advectorI.restoreState();
#else
    #define FS_STOCK(a) (a)
    #define FS_ADV_SAVE
    #define FS_ADV_RESTORE
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"

    pimpleControl pimple(mesh);

    #include "swenseSetup.H"
    #include "initContinuityErrs.H"
    #include "createSolverFields.H"
    #ifdef FLUXINATOR_GRAVITY
    const bool fsFluxinatorAdvector = useGravityModel;
    #else
    const bool fsFluxinatorAdvector = false;
    #endif
    #include "swenseLoopControls.H"
    #include "createFloaterFields.H"

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        // Courant numbers and, with adjustTimeStep, the step: once per step,
        // before the zero-acceleration pass (FloatStepper floatStepper.C:104-106)
        #include "swenseTimeStep.H"

        runTime++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        const scalar deltaT = runTime.deltaTValue();

        swenseLogNow =
            runTime.timeIndex() % swenseLogInterval == 0 || runTime.writeTime();
        incident.setLog(swenseLogNow);

        // Grid2Grid record update (once per step)
        if (!incident.tableOn()) { externalWave->step(); }

        // Snapshot of the level-n state (spec item 2)
        #include "fsTakeSnapshot.H"

        // Body: added mass and zero-acceleration state
        // (FloatStepper floatStepper.C:114-160)
        List<floaterMotionState> oldBodyStates(bodySolvers.size());

        forAll(bodySolvers, bsi)
        {
            floaterMeshMotionSolver& bodySolver = bodySolvers[bsi];

            oldBodyStates[bsi] = bodySolver.motion().state();

            const labelList DoFs = bodySolver.DoFs();

            if (bodySolver.motion().MaddUpdateTime())
            {
                // pisoAddedMass copies U and sets the old time of the copy
                // to zero (the probe starts from rest). The zero only stays
                // if U has an old-time field: without one, the copy makes
                // its old-time field on the first oldTime() call without
                // updating its time index, and the next oldTime() call (in
                // fvm::ddt) stores the current U over the zero. The probe
                // force then holds the body velocity (added-mass error
                // v_body/v_probe). Plain floatStepper has U.oldTime() from
                // its momentum equation; here the total U has none.
                U.oldTime();

                mesh.moving(false);
                bodySolver.motion().calcAddedMass(mesh, DoFs);
                mesh.moving(true);
            }

            const scalarField noAcceleration(6, 0);
            bodySolver.motion().setAcceleration(Zero);
            bodySolver.motion().setAngularAcceleration(Zero);
            bodySolver.motion().updateFloaterState(noAcceleration, deltaT);
        }
        fsPublishBody();

        // The added-mass solves are not part of the fluid step: pass 0 starts with the flag of the snapshot
        fsGamgFlag::flag() = snapGamgForward;

        vectorList F0List(bodySolvers.size(), Zero);
        vectorList tau0List(bodySolvers.size(), Zero);

        for (label pass = 0; pass < 2; ++pass)
        {
            fsPass = pass;

            if (pass == 0 && fsRestoreBeforePass0)
            {
                snapVS.restore();
                snapVV.restore();
                snapSS.restore();
                snapSV.restore();
            }

            if (pass == 1)
            {
                // Reset fluid, mesh and body to level n (spec item 2)
                #include "fsReset.H"

                // Acceleration and real body state
                // (FloatStepper floatStepper.C:188-206)
                forAll(bodySolvers, bsi)
                {
                    floaterMeshMotionSolver& bodySolver = bodySolvers[bsi];
                    const labelList DoFs = bodySolver.DoFs();

                    scalarField dvwdt =
                        bodySolver.motion().calcAcceleration
                        (
                            F0List[bsi], tau0List[bsi], DoFs
                        );
                    bodySolver.motion().updateFloaterState(dvwdt, deltaT);

                    Info<< "Body state after real time step:" << endl;
                    bodySolver.motion().status();
                    Info<< "Centre of mass      : "
                        << bodySolver.motion().centreOfMass() << endl;
                }
                fsPublishBody();

                Info<< "Taking actual time step for fluid..." << endl;
            }
            else
            {
                Info<< "Taking zero-acceleration time step for fluid..."
                    << endl;
            }

            // One Rev1 fluid pass and the totals
            #include "swenseFluidStep.H"
            #include "swenseTotals.H"

            // Water volume after this pass. With a rigid body in a closed
            // tank sum(V) is constant, so a change of sum(alpha1 V) between
            // the steps (pass 1) or between the passes is water made or
            // lost by the alpha step on the moving mesh
            if (fsCouplingOn)
            {
                Info<< "FS water: pass " << pass << " sum(alpha1 V) = "
                    << gSum(alpha1.primitiveField()*mesh.V().field())
                    << " sum(V) = " << gSum(mesh.V().field()) << endl;
            }

            // No point of a cell outside plainBodyZone may move (spec item 6)
            #include "fsZoneMotionCheck.H"

            if (pass == 0)
            {
                // F0, tau0 of the zero-acceleration pass, with the Rev1 totals
                // (FloatStepper floatStepper.C:175-182)
                forAll(bodySolvers, bsi)
                {
                    floaterMeshMotionSolver& bodySolver = bodySolvers[bsi];
                    vector F0(Zero), tau0(Zero);
                    bodySolver.motion().calcForceAndTorque
                    (
                        rho, p, U, F0, tau0
                    );
                    F0List[bsi] = F0;
                    tau0List[bsi] = tau0;
                    Info<< "F0 = " << F0 << ", tau0 = " << tau0 << endl;
                }

                if (fsCouplingOn)
                {
                    fsFluidForce
                    (
                        bodySolvers[0].motion().centreOfRotation(), fsFfl0, fsMfl0
                    );
                }

                if (checkReset)
                {
                    pass0Alpha1 = alpha1.primitiveField();
                    pass0AlphaI = alphaI.primitiveField();
                    pass0Pc = pc.primitiveField();
                    pass0P = p.primitiveField();
                    pass0Uc = Uc.primitiveField();
                    pass0U = U.primitiveField();

                    endVS.take();
                    endVV.take();
                    endSS.take();
                    endSV.take();
                }
            }
        }

        // Coupling residual of the step (createFloaterFields.H, fsCouplingLog)
        if (fsCouplingOn)
        {
            #include "fsCouplingLog.H"
        }

        if (checkReset)
        {
            #include "fsRepeatLog.H"
        }

        #include "swenseCheckLog.H"

        if (plainBodyZoneID >= 0)
        {
            Info<< "FS zone motion: max |x - x0| of points outside the zone, "
                << "run so far " << fsZoneMoveMax << endl;
        }

        runTime.write();
        if (runTime.timeIndex() % 500 == 0 || !runTime.run()) { SWTPRINT }

        // Exact restart state (fsR_<name>), the state the next step starts
        // from
        if (runTime.writeTime())
        {
            snapVS.writeRestart();
            snapVV.writeRestart();
            snapSS.writeRestart();
            snapSV.writeRestart();
        }

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
