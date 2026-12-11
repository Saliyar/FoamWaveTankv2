/*---------------------------------------------------------------------------*\
    floatStepperSWENSE: floaters, snapshot sets and start-up checks.

    The floater handle list follows FloatStepper applications/floatStepper/
    createFields.H:141-146 (FloatStepper, Johan Roenby, STROMNING 2023,
    GPL v3; https://github.com/FloatStepper/FloatStepper, commit 70bc473).
\*---------------------------------------------------------------------------*/

// Handle to all floaters (FloatStepper createFields.H:141-146)
UPtrList<floaterMeshMotionSolver> bodySolvers;
for (auto& solver : mesh.lookupClass<floaterMeshMotionSolver>())
{
    bodySolvers.append(solver);
}
Info<< "floatStepperSWENSE: " << bodySolvers.size() << " floater(s)" << endl;

// Published body state for the Uc wall condition swenseBodyVelocity with
// bodyState <name>: <name>_v, <name>_omega, <name>_CoR of each floater
// (<name> = the floater solver name, as floaterVelocity bodyName). Set by
// fsPublishBody() after every change of the body state, so the wall
// velocity is the one FloatStepper's floaterVelocity reads at that point
// (FloatStepper floaterVelocityFvPatchVectorField.C:193-212, Johan Roenby,
// GPL v3, commit 70bc473).
PtrList<uniformDimensionedVectorField> fsBodyV(bodySolvers.size());
PtrList<uniformDimensionedVectorField> fsBodyOmega(bodySolvers.size());
PtrList<uniformDimensionedVectorField> fsBodyCoR(bodySolvers.size());
forAll(bodySolvers, bsi)
{
    const word nm(bodySolvers[bsi].name());
    auto mk = [&](const word& suffix, const dimensionSet& dims)
    {
        return new uniformDimensionedVectorField
        (
            IOobject(nm + suffix, runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE),
            dimensionedVector(dims, Zero)
        );
    };
    fsBodyV.set(bsi, mk("_v", dimVelocity));
    fsBodyOmega.set(bsi, mk("_omega", dimless/dimTime));
    fsBodyCoR.set(bsi, mk("_CoR", dimLength));
}

auto fsPublishBody = [&]()
{
    forAll(bodySolvers, bsi)
    {
        const floaterMotionState& s = bodySolvers[bsi].motion().state();
        fsBodyV[bsi].value() = s.v();
        fsBodyOmega[bsi].value() = s.omega();
        fsBodyCoR[bsi].value() = s.centreOfRotation();
    }
};
fsPublishBody();

// The wall velocity of each floater must be the FloatStepper one,
// v(n+1) + omega^(Cf - CoR) of the published state (Uc swenseBodyVelocity
// with bodyState <floater name>). FloatStepper solves (M + Madd) a = F0 for
// a fluid that answers the body acceleration with -Madd a. With the mean
// wall velocity of the step (swenseBodyVelocity without bodyState) the
// fluid sees half the velocity change and answers with half of that, so
// the body equation and the fluid step do not agree.
{
    wordHashSet fsStateNames;

    forAll(Uc.boundaryField(), patchi)
    {
        const auto* bvp =
            isA<swenseBodyVelocityFvPatchVectorField>
            (
                Uc.boundaryField()[patchi]
            );

        if (!bvp)
        {
            continue;
        }

        bool known = false;
        forAll(bodySolvers, bsi)
        {
            known = known || (bvp->bodyState() == bodySolvers[bsi].name());
        }

        if (!known)
        {
            FatalErrorIn("floatStepperSWENSE")
                << "Uc on patch " << mesh.boundary()[patchi].name()
                << " is swenseBodyVelocity with bodyState '"
                << bvp->bodyState() << "'." << nl
                << "    floatStepperSWENSE needs bodyState <floater name>"
                << " there (the wall velocity of FloatStepper); the"
                << " floaters are";
            forAll(bodySolvers, bsi)
            {
                FatalError<< ' ' << bodySolvers[bsi].name();
            }
            FatalError<< exit(FatalError);
        }

        fsStateNames.insert(bvp->bodyState());
    }

    forAll(bodySolvers, bsi)
    {
        if (!fsStateNames.found(bodySolvers[bsi].name()))
        {
            FatalErrorIn("floatStepperSWENSE")
                << "No Uc patch is swenseBodyVelocity with bodyState "
                << bodySolvers[bsi].name() << ": floater "
                << bodySolvers[bsi].name()
                << " has no wall velocity from its body state"
                << exit(FatalError);
        }
    }
}

const bool checkReset =
    runTime.controlDict().getOrDefault<bool>("checkReset", false);
Info<< "floatStepperSWENSE: checkReset " << checkReset << endl;

// fsStrictZone (controlDict, default off): the Rev1 zone rules as errors (limitedClosure with plainBodyZone, zone
// 5 rows below the atmosphere, no point outside the zone moves). Off: they are logged, because with zoneFixedPoint
// the closure no longer depends on the zone.
const bool fsStrictZone = runTime.controlDict().getOrDefault<bool>("fsStrictZone", false);
Info<< "floatStepperSWENSE: fsStrictZone " << fsStrictZone << endl;

// ---- Start-up checks (spec items 1 and 6) --------------------------------

if (moveMeshOuterCorrectors)
{
    FatalErrorInFunction
        << "moveMeshOuterCorrectors must be off in floatStepperSWENSE"
        << exit(FatalError);
}

if (incidentPressureBalance)
{
    FatalErrorInFunction
        << "incidentPressureBalance is not supported by floatStepperSWENSE "
        << "(deltaHeld is not part of the reset)" << exit(FatalError);
}

if (bodySolvers.size() && fsStrictZone)
{
    if (!limitedClosure || plainBodyZoneID < 0)
    {
        FatalErrorInFunction
            << "a floater needs limitedClosure on and a plainBodyZone"
            << exit(FatalError);
    }
    if (levelCorrection || limitedClosureContinuous)
    {
        FatalErrorInFunction
            << "levelCorrection and limitedClosureContinuous must be off "
            << "with a floater" << exit(FatalError);
    }
}

// Points that must never move: every point of a cell outside plainBodyZone
labelList fixedPoints;
const scalar fsZoneMotionTol =
    runTime.controlDict().getOrDefault<scalar>("fsZoneMotionTol", 1e-9);
scalar fsZoneMoveMax = 0;
Info<< "floatStepperSWENSE: fsZoneMotionTol " << fsZoneMotionTol << endl;
const pointField fsPoints0(mesh.points());

if (plainBodyZoneID >= 0)
{
    const labelList& zoneCells = mesh.cellZones()[plainBodyZoneID];

    boolList inZone(mesh.nCells(), false);
    for (const label c : zoneCells)
    {
        inZone[c] = true;
    }

    // No zone cell inside a relaxation zone
    label nRelax = 0;
    for (const label c : zoneCells)
    {
        if (w[c] > 0)
        {
            ++nRelax;
        }
    }
    reduce(nRelax, sumOp<label>());
    if (nRelax)
    {
        FatalErrorInFunction
            << nRelax << " cells of plainBodyZone have relaxation weight > 0"
            << exit(FatalError);
    }

    bitSet fixedPt(mesh.nPoints());
    forAll(inZone, c)
    {
        if (!inZone[c])
        {
            fixedPt.set(mesh.cellPoints()[c]);
        }
    }
    fixedPoints = fixedPt.toc();

    // MESH RULE on the structured column levels: z levels of the points,
    // from the top (atmosphere); every point of a zone cell lies at or below
    // level top-5
    List<scalarList> allZ(Pstream::nProcs());
    {
        scalarList z(mesh.points().component(vector::Z));
        Foam::sort(z);
        DynamicList<scalar> u;
        for (const scalar zi : z)
        {
            if (u.empty() || zi - u.last() > 1e-9)
            {
                u.append(zi);
            }
        }
        allZ[Pstream::myProcNo()] = u;
    }
    Pstream::allGatherList(allZ);

    DynamicList<scalar> levels;
    {
        DynamicList<scalar> all;
        for (const scalarList& zl : allZ)
        {
            all.append(zl);
        }
        Foam::sort(all);
        for (const scalar zi : all)
        {
            if (levels.empty() || zi - levels.last() > 1e-9)
            {
                levels.append(zi);
            }
        }
    }

    const label nL = levels.size();
    if (nL < 7)
    {
        FatalErrorInFunction
            << "fewer than 7 point levels in z" << exit(FatalError);
    }
    const scalar zTop5 = levels[nL - 1 - 5];

    scalar zZoneMax = -GREAT, xMin = GREAT, xMax = -GREAT, zMin = GREAT;
    for (const label c : zoneCells)
    {
        for (const label pi : mesh.cellPoints()[c])
        {
            const point& pt = mesh.points()[pi];
            zZoneMax = max(zZoneMax, pt.z());
            zMin = min(zMin, pt.z());
            xMin = min(xMin, pt.x());
            xMax = max(xMax, pt.x());
        }
    }
    reduce(zZoneMax, maxOp<scalar>());
    reduce(zMin, minOp<scalar>());
    reduce(xMin, minOp<scalar>());
    reduce(xMax, maxOp<scalar>());

    Info<< "floatStepperSWENSE zone: "
        << returnReduce(zoneCells.size(), sumOp<label>()) << " cells, x "
        << xMin << " .. " << xMax << ", z " << zMin << " .. " << zZoneMax
        << "; atmosphere level " << levels[nL - 1]
        << ", 5 rows below it " << zTop5
        << "; fixed points " << returnReduce(fixedPoints.size(), sumOp<label>())
        << endl;

    if (fsStrictZone && bodySolvers.size() && zZoneMax > zTop5 + 1e-9)
    {
        FatalErrorInFunction
            << "MESH RULE: plainBodyZone reaches z " << zZoneMax
            << ", above the level 5 rows below the atmosphere (" << zTop5
            << ")" << exit(FatalError);
    }
}
else if (bodySolvers.size() && fsStrictZone)
{
    FatalErrorInFunction
        << "a floater needs a plainBodyZone" << exit(FatalError);
}

// ---- Snapshot sets (spec item 2; Map g) -----------------------------------
// Every registered vol and surface field (scalar, vector), except old-time
// copies and the mesh geometry, plus the RDF fields of both plicRDF
// advectors (fsPlicRDFAccess.H). The same set is the restart state.

fsSnapSet<scalar, fvPatchField, volMesh> snapVS;
fsSnapSet<vector, fvPatchField, volMesh> snapVV;
fsSnapSet<scalar, fvsPatchField, surfaceMesh> snapSS;
fsSnapSet<vector, fvsPatchField, surfaceMesh> snapSV;

{
    // Mesh geometry and per-object caches of the interpolation, recomputed
    // by the mesh itself; RDF and cellDistLevel: see below (duplicate names)
    wordHashSet skip
    ({
        "C", "Cf", "Sf", "magSf", "weights", "deltaCoeffs",
        "nonOrthDeltaCoeffs", "nonOrthCorrectionVectors", "RDF",
        "cellDistLevel"
    });

    snapVS.addAll(mesh, skip);
    snapVV.addAll(mesh, skip);
    snapSS.addAll(mesh, skip);
    snapSV.addAll(mesh, skip);

    // RDF of each plicRDF advector (both register as "RDF")
    // (stock isoAdvection only; the fluxinatorVoF advector saves its own reconstruction state, fsAdvectorState.H)
    if (!fsFluxinatorAdvector)
    {
        volScalarField* rdf = fsAccess::rdfOf(FS_STOCK(advector).surf());
        if (rdf)
        {
            snapVS.add(*rdf, "RDF_" + alpha1.name(), false);
        }
        volScalarField* rdfI = fsAccess::rdfOf(FS_STOCK(advectorI).surf());
        if (rdfI)
        {
            snapVS.add(*rdfI, "RDF_" + alphaI.name(), false);
        }
    }

    // The fields of Map g must be in the set
    const wordList needVS
    ({
        alpha1.name(), alpha2.name(), "alphaI", "pc", "pInc", "rho", "rhoI",
        "Drho", "alphaH", "p", "p_rgh", "gh", "psiProj"
    });
    DynamicList<word> needVV({"Uc", "U", "UInc"});
    if (!fsFluxinatorAdvector)
    {
        needVV.append(FS_STOCK(advector).surf().normal().name());
        needVV.append(FS_STOCK(advector).surf().centre().name());
        needVV.append(FS_STOCK(advectorI).surf().normal().name());
        needVV.append(FS_STOCK(advectorI).surf().centre().name());
    }
    const wordList needSS
    ({
        "phiComp", "rAUfPrev", "phiInc", "phiIRel", "phi", "phiAbsTot",
        "meshPhi", "rhoPhi", "rhoPhiI", "ghf"
    });
    const wordList needSV({"Ucf", "UfInc"});

    DynamicList<word> missing;
    for (const word& n : needVS) if (!snapVS.has(n)) missing.append(n);
    for (const word& n : needVV) if (!snapVV.has(n)) missing.append(n);
    for (const word& n : needSS) if (!snapSS.has(n)) missing.append(n);
    for (const word& n : needSV) if (!snapSV.has(n)) missing.append(n);

    if (missing.size())
    {
        FatalErrorInFunction
            << "snapshot misses registered fields " << missing
            << exit(FatalError);
    }
}

Info<< "floatStepperSWENSE snapshot: " << snapVS.size() << " vol scalar "
    << snapVS.names() << nl << "  " << snapVV.size() << " vol vector "
    << snapVV.names() << nl << "  " << snapSS.size() << " surface scalar "
    << snapSS.names() << nl << "  " << snapSV.size() << " surface vector "
    << snapSV.names() << endl;

// Exact restart: the state written as fsR_<name> at the last write time
{
    const label nRead =
        snapVS.readRestart() + snapVV.readRestart()
      + snapSS.readRestart() + snapSV.readRestart();
    const label nAll =
        snapVS.size() + snapVV.size() + snapSS.size() + snapSV.size();

    Info<< "floatStepperSWENSE restart state: " << nRead << " of " << nAll
        << " fields read from time " << runTime.timeName() << endl;

    if (nRead && nRead != nAll)
    {
        FatalErrorInFunction
            << "restart state incomplete: " << nRead << " of " << nAll
            << " fsR_ fields in time " << runTime.timeName()
            << exit(FatalError);
    }
}

// Scalars and mesh state of the snapshot
scalar snapContErr = 0;
pointField snapPoints;
scalarField snapV;
scalarField snapMeshPhi;
bool snapHasMeshPhi = false;

// Pass-to-pass compare (checkReset)
scalarField pass0Alpha1, pass0AlphaI, pass0Pc, pass0P;
vectorField pass0Uc, pass0U;

// checkReset: every snapshot field at the end of pass 0 (current values),
// compared with the end of pass 1
fsSnapSet<scalar, fvPatchField, volMesh> endVS;
fsSnapSet<vector, fvPatchField, volMesh> endVV;
fsSnapSet<scalar, fvsPatchField, surfaceMesh> endSS;
fsSnapSet<vector, fvsPatchField, surfaceMesh> endSV;
if (checkReset)
{
    snapVS.copyLayout(endVS);
    snapVV.copyLayout(endVV);
    snapSS.copyLayout(endSS);
    snapSV.copyLayout(endSV);
}
label nPassDiffReports = 0;

label fsPass = 0;

// Debug control: restore the snapshot before pass 0 as well (default off)
const bool fsRestoreBeforePass0 =
    runTime.controlDict().getOrDefault<bool>("fsRestoreBeforePass0", false);
Info<< "floatStepperSWENSE: fsRestoreBeforePass0 " << fsRestoreBeforePass0
    << endl;


// State outside the registry: start value history of the incident projection (swensePsiExtrapolate) and the running
// totals of the exact reset (log only). Saved with the snapshot so that pass 1 starts as pass 0 did.
scalarField snapPsiPrev;
scalar snapPsiPrevDt = -1;
scalar snapResetTotal = 0, snapResetClipTotal = 0;
bool snapGamgForward = true;

// ---- Coupling residual log (controlDict fsCouplingLog, default on; one floater only) ---------------------------
// FloatStepper takes the fluid force on the body as linear in the body acceleration over one step,
//     F(a) = F(0) - Madd a,
// with F(0) from the zero-acceleration pass and Madd from the added-mass model. The body velocity of the real pass
// differs from that of the zero-acceleration pass by dt a_prev (a_prev: the acceleration of the previous step, which
// FloatStepper's body update applies; floaterMotion.C updateFloaterState). The log compares, per step,
//     the fluid force of the real pass                       F_real
//     with the value the algorithm assumes                   F(0) - Madd a_prev
// and prints the acceleration lag Madd (a_new - a_prev), the part of Newton's law that is satisfied one step late.
// Forces are pressure plus viscous on the body patches (as calcForceAndTorque, without weight and restraints),
// moments about the centre of rotation of each pass. Logging only.
const bool fsCouplingOn =
    runTime.controlDict().getOrDefault<bool>("fsCouplingLog", true) && bodySolvers.size() == 1;
Info<< "floatStepperSWENSE: fsCouplingLog " << fsCouplingOn << endl;

wordRes fsBodyPatchNames(bodyPatches.size());
forAll(bodyPatches, i)
{
    fsBodyPatchNames[i] = mesh.boundary()[bodyPatches[i]].name();
}

auto fsFluidForce = [&](const point& CoR, vector& F, vector& M)
{
    dictionary d;
    d.add("type", functionObjects::forces::typeName);
    d.add("patches", fsBodyPatchNames);
    d.add("rhoInf", 1.0);
    d.add("rho", rho.name());
    d.add("p", p.name());
    d.add("U", U.name());
    d.add("CofR", CoR);
    d.add("log", false);

    functionObjects::forceContributions f("fsCouplingForces", runTime, d);
    f.calcForcesMoments();
    F = f.forceEff();
    M = f.momentEff();
};

vector fsFfl0(Zero), fsMfl0(Zero);
