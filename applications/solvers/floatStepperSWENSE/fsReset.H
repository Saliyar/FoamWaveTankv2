/*---------------------------------------------------------------------------*\
    floatStepperSWENSE: reset after the zero-acceleration pass.

    Body state and mesh as FloatStepper applications/floatStepper/reset.H:2-13
    (FloatStepper, Johan Roenby, STROMNING 2023, GPL v3, commit 70bc473);
    the fluid fields from the explicit snapshot instead of oldTime (spec
    item 2).
\*---------------------------------------------------------------------------*/

// Body state (FloatStepper reset.H:2-9)
forAll(bodySolvers, bsi)
{
    bodySolvers[bsi].motion().setState(oldBodyStates[bsi]);
}

// Mesh points and swept face volumes (FloatStepper reset.H:12-13)
if (mesh.dynamic() && mesh.moving())
{
    mesh.movePoints(mesh.oldPoints());
    mesh.setPhi().ref() = mesh.phi().oldTime();
}

// Fluid state of level n
snapVS.restore();
snapVV.restore();
snapSS.restore();
snapSV.restore();

cumulativeContErr = snapContErr;
fsGamgFlag::flag() = snapGamgForward;
psiPrev = snapPsiPrev;
psiPrevDt = snapPsiPrevDt;
exactResetTotal = snapResetTotal;
exactResetClipTotal = snapResetClipTotal;

FS_ADV_RESTORE

if (checkReset)
{
    word bad;

    if (mesh.points() != snapPoints)
    {
        bad = "mesh points";
    }
    else if (mesh.V().field() != snapV)
    {
        bad = "mesh V";
    }
    else if
    (
        snapHasMeshPhi
     && mesh.phi().primitiveField() != snapMeshPhi
    )
    {
        bad = "mesh phi";
    }
    else
    {
        bad = snapVS.firstDiff();
        if (bad.empty()) bad = snapVV.firstDiff();
        if (bad.empty()) bad = snapSS.firstDiff();
        if (bad.empty()) bad = snapSV.firstDiff();
    }

    if (returnReduce(label(bad.empty() ? 0 : 1), sumOp<label>()))
    {
        FatalErrorInFunction
            << "checkReset: " << bad << " differs from the snapshot after "
            << "the reset at time " << runTime.timeName() << exit(FatalError);
    }

    Info<< "checkReset: mesh and " << snapVS.size() + snapVV.size()
        + snapSS.size() + snapSV.size() << " fields equal to the snapshot"
        << endl;
}
