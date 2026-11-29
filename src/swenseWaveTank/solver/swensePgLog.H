// Logging only (controlDict pgLog, default off): pressure and gravity cell accelerations on Uc of the Courant-limiting
// cell (PGCELL) and of the trace-water air cells (PGSTAT), as plainPgLog.H of the diagnostic plain build.
// aP = -reconstruct(snGrad(pc)|Sf|)/rho, aG = reconstruct(gravityFc|Sf|)/rho, aX = (-reconstruct(faceLim) - incTerm)/rho.
if (runTime.controlDict().lookupOrDefault<bool>("pgLog", false))
{
    const volVectorField PGA(-fvc::reconstruct(fvc::snGrad(pc)*mesh.magSf())/rho);
    const volVectorField PGB(fvc::reconstruct(gravityFc*mesh.magSf())/rho);
    const volVectorField PGX((-fvc::reconstruct(faceLim) - incTerm)/rho);
    const volVectorField PGU(Uc + incident.UInc());
    // PGA = aP, PGB = aG (m/s2, cell values), PGU = velocity logged, PGX = extra acceleration (SWENSE: face + incident terms)
    const scalarField pgRate(fvc::surfaceSum(mag(phi))().primitiveField()/mesh.V().field());
    const scalar pgLoc = pgRate.size() ? max(pgRate) : -1;
    const scalar pgGlob = returnReduce(pgLoc, maxOp<scalar>());
    if (pgRate.size() && pgLoc == pgGlob)
    {
        const label c = findMax(pgRate);
        Pout<< "PGCELL t " << runTime.value() << " dt " << runTime.deltaTValue()
            << " Co " << 0.5*pgRate[c]*runTime.deltaTValue()
            << " x " << mesh.C()[c].x() << " z " << mesh.C()[c].z()
            << " a1 " << alpha1[c] << " aI " << alphaI[c] << " lam " << lam[c] << " rho " << rho[c]
            << " Ux " << PGU[c].x() << " Uz " << PGU[c].z()
            << " aPx " << PGA[c].x() << " aPz " << PGA[c].z()
            << " aGx " << PGB[c].x() << " aGz " << PGB[c].z()
            << " aXx " << PGX[c].x() << " aXz " << PGX[c].z() << endl;
    }
    // trace-water air cells (1e-8 < alpha1 < 0.01), near (|x| < 0.5) and far: n, sum|aP + aG|, max|aP + aG|, sum|aP|, sum|U|, max|U|
    scalarList st(12, Zero);
    forAll(alpha1, c)
    {
        if (alpha1[c] > 1e-8 && alpha1[c] < 0.01 && mag(mesh.C()[c].z()) < 0.3)
        {
            const label o = mag(mesh.C()[c].x()) < 0.5 ? 0 : 6;
            const scalar net = mag(PGA[c] + PGB[c] + PGX[c]);
            st[o] += 1; st[o + 1] += net; st[o + 2] = max(st[o + 2], net);
            st[o + 3] += mag(PGA[c]); st[o + 4] += mag(PGU[c]); st[o + 5] = max(st[o + 5], mag(PGU[c]));
        }
    }
    for (label i = 0; i < 12; ++i)
    {
        if (i % 6 == 2 || i % 6 == 5) { reduce(st[i], maxOp<scalar>()); } else { reduce(st[i], sumOp<scalar>()); }
    }
    // near-box trace cells by interface mismatch d = |alpha1 - alphaI|: classes d < 1e-6, 1e-6..1e-3, > 1e-3
    {
        scalarList sm(18, Zero);
        forAll(alpha1, c)
        {
            if (alpha1[c] > 1e-8 && alpha1[c] < 0.01 && mag(mesh.C()[c].z()) < 0.3 && mag(mesh.C()[c].x()) < 0.5)
            {
                const scalar d = mag(alpha1[c] - alphaI[c]);
                const label o = d < 1e-6 ? 0 : (d < 1e-3 ? 6 : 12);
                const scalar net = mag(PGA[c] + PGB[c] + PGX[c]);
                sm[o] += 1; sm[o + 1] += net; sm[o + 2] = max(sm[o + 2], net);
                sm[o + 3] += mag(PGA[c]); sm[o + 4] += mag(PGU[c]); sm[o + 5] = max(sm[o + 5], mag(PGU[c]));
            }
        }
        for (label i = 0; i < 18; ++i)
        {
            if (i % 6 == 2 || i % 6 == 5) { reduce(sm[i], maxOp<scalar>()); } else { reduce(sm[i], sumOp<scalar>()); }
        }
        Info<< "PGMIS t " << runTime.value();
        for (label i = 0; i < 18; ++i) { Info<< ' ' << sm[i]; }
        Info<< endl;
    }
    Info<< "PGSTAT t " << runTime.value();
    for (label i = 0; i < 12; ++i) { Info<< ' ' << st[i]; }
    Info<< endl;
}
