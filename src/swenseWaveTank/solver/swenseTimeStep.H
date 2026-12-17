// Courant numbers and adaptive time step (as waveIsoFoam: CourantNo.H,
// alphaCourantNo.H and VoF/setDeltaT.H), called before runTime++.
//
// The Courant numbers use the total flux relative to the mesh,
// phi = phiComp + phiInc - meshPhi (the flux that advects alpha1), of the
// previous step, and are always logged in the format of the plain solvers:
//   Courant Number mean: ... max: ...
//   Interface Courant Number mean: ... max: ...
// controlDict (read every step):
//   adjustTimeStep  default no: the time step stays as set (unchanged runs)
//   maxCo           default 1
//   maxAlphaCo      default maxCo
//   maxDeltaT       default GREAT
// With adjustTimeStep yes the step follows setDeltaT.H of the VoF solvers:
// reduction immediate, increase damped (at most 1.2 per step).
{
    const dictionary& cd = runTime.controlDict();
    const bool adjustTimeStepOn = cd.getOrDefault<bool>("adjustTimeStep", false);
    const scalar maxCoS = cd.getOrDefault<scalar>("maxCo", 1);
    const scalar maxAlphaCoS = cd.getOrDefault<scalar>("maxAlphaCo", maxCoS);
    const scalar maxDeltaTS = cd.getOrDefault<scalar>("maxDeltaT", GREAT);

    scalar CoNumS = 0;
    scalar meanCoNumS = 0;
    scalar alphaCoNumS = 0;
    scalar meanAlphaCoNumS = 0;

    if (mesh.nInternalFaces())
    {
        const scalarField sumPhi
        (
            fvc::surfaceSum(mag(phi))().primitiveField()
        );
        const scalarField sumPhiI
        (
            mixture.nearInterface()().primitiveField()*sumPhi
        );
        const scalar dt = runTime.deltaTValue();

        CoNumS = 0.5*gMax(sumPhi/mesh.V().field())*dt;

        // coCellLog (controlDict, default off): the cell that sets the step
        if (cd.getOrDefault<bool>("coCellLog", false))
        {
            const scalarField rate(0.5*dt*sumPhi/mesh.V().field());
            const label c = findMax(rate);
            if (rate[c] >= CoNumS)
            {
                Pout<< "COCELL t " << runTime.value() << " Co " << rate[c] << " x " << mesh.C()[c].x() << " y "
                    << mesh.C()[c].y() << " z " << mesh.C()[c].z() << " a1 " << alpha1[c] << " aI " << alphaI[c]
                    << " U " << mag(U[c]) << " Uc " << mag(Uc[c]) << " V " << mesh.V()[c] << endl;
            }
        }

        if (ucCellLogCo)
        {
            const scalarField rate(sumPhi/mesh.V().field());
            coMaxCell = findMax(rate);
            const label c = coMaxCell;
            const cell& faces = mesh.cells()[c];
            label fMax = -1; scalar pMax = -1;
            for (const label f : faces)
            {
                if (f < mesh.nInternalFaces() && mag(phi[f]) > pMax) { pMax = mag(phi[f]); fMax = f; }
            }
            Info<< "COLOG t " << runTime.value() << " Co " << 0.5*rate[c]*dt << " cell " << c
                << " x " << mesh.C()[c].x() << " z " << mesh.C()[c].z()
                << " a1 " << alpha1[c] << " aI " << alphaI[c]
                << " U " << mag(U[c]) << " Uc " << mag(Uc[c]) << " UI " << mag(incident.UInc()[c]);
            if (fMax >= 0)
            {
                const scalar A = mesh.magSf()[fMax];
                Info<< " face phi/A " << phi[fMax]/A << " phiComp/A " << phiComp[fMax]/A
                    << " phiInc/A " << phiInc[fMax]/A << " meshPhi/A " << meshPhi[fMax]/A;
            }
            Info<< endl;
        }
        meanCoNumS = 0.5*(gSum(sumPhi)/gSum(mesh.V().field()))*dt;
        alphaCoNumS = 0.5*gMax(sumPhiI/mesh.V().field())*dt;
        meanAlphaCoNumS = 0.5*(gSum(sumPhiI)/gSum(mesh.V().field()))*dt;
    }

    Info<< "Courant Number mean: " << meanCoNumS
        << " max: " << CoNumS << endl;
    Info<< "Interface Courant Number mean: " << meanAlphaCoNumS
        << " max: " << alphaCoNumS << endl;

    if (adjustTimeStepOn)
    {
        const scalar maxDeltaTFact =
            Foam::min
            (
                maxCoS/(CoNumS + SMALL),
                maxAlphaCoS/(alphaCoNumS + SMALL)
            );

        const scalar deltaTFact =
            Foam::min(Foam::min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);

        runTime.setDeltaT
        (
            Foam::min(deltaTFact*runTime.deltaTValue(), maxDeltaTS)
        );

        Info<< "deltaT = " << runTime.deltaTValue() << endl;
    }
}
