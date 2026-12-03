// Logging only (controlDict pgLog, default off): pressure and gravity cell accelerations on Uc of the Courant-limiting
// cell (PGCELL) and of the trace-water air cells (PGSTAT), as plainPgLog.H of the diagnostic plain build.
// aP = -reconstruct(snGrad(pc)|Sf|)/rho, aG = reconstruct(gravityFc|Sf|)/rho, aX = (-reconstruct(faceLim) - incTerm)/rho.
if (runTime.controlDict().lookupOrDefault<bool>("pgLog", false))
{
    const volVectorField PGA(-fvc::reconstruct(fvc::snGrad(pc)*mesh.magSf())/rho);
    // Built without fluxinator: the standard gravity term and gh_f
#ifdef FLUXINATOR_GRAVITY
    const surfaceScalarField& pgGravF = gravityFc;
    const surfaceScalarField& pgGhfInc = ghfInc;
#else
    const surfaceScalarField pgGravF("pgGravF", -ghf*fvc::snGrad(Drho));
    const surfaceScalarField& pgGhfInc = ghf;
#endif
    const volVectorField PGB(fvc::reconstruct(pgGravF*mesh.magSf())/rho);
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
    // Trace cells by the local distance between the real and the incident surface: m = max of |alpha1 - alphaI| over
    // the cell and 3 rings of face neighbours (about delta/dz where the surfaces are delta apart). Classes m < 0.01,
    // 0.01..0.1, 0.1..0.5, > 0.5; groups near (|x| < 0.5) and far. Per class: n, sum|net|, max|net|, sum|aP|, sum|U|,
    // max|U|, number of cells with |U| > 1.
    {
        volScalarField pgM("pgM", mag(alpha1 - alphaI));
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        for (label pass = 0; pass < 3; ++pass)
        {
            pgM.correctBoundaryConditions();
            scalarField mNew(pgM.primitiveField());
            forAll(nei, f)
            {
                mNew[own[f]] = max(mNew[own[f]], pgM[nei[f]]);
                mNew[nei[f]] = max(mNew[nei[f]], pgM[own[f]]);
            }
            forAll(pgM.boundaryField(), pi)
            {
                if (pgM.boundaryField()[pi].coupled())
                {
                    const scalarField pn(pgM.boundaryField()[pi].patchNeighbourField());
                    const labelUList& fc = mesh.boundary()[pi].faceCells();
                    forAll(fc, i) { mNew[fc[i]] = max(mNew[fc[i]], pn[i]); }
                }
            }
            pgM.primitiveFieldRef() = mNew;
        }
        if (pgRate.size() && pgLoc == pgGlob)
        {
            Pout<< "PGM t " << runTime.value() << " m " << pgM[findMax(pgRate)] << endl;
        }
        scalarList sm(56, Zero);
        forAll(alpha1, c)
        {
            if (alpha1[c] > 1e-8 && alpha1[c] < 0.01 && mag(mesh.C()[c].z()) < 0.3)
            {
                const scalar m = pgM[c];
                const label k = m < 0.01 ? 0 : (m < 0.1 ? 1 : (m < 0.5 ? 2 : 3));
                const label o = 7*k + (mag(mesh.C()[c].x()) < 0.5 ? 0 : 28);
                const scalar net = mag(PGA[c] + PGB[c] + PGX[c]);
                const scalar u = mag(PGU[c]);
                sm[o] += 1; sm[o + 1] += net; sm[o + 2] = max(sm[o + 2], net);
                sm[o + 3] += mag(PGA[c]); sm[o + 4] += u; sm[o + 5] = max(sm[o + 5], u);
                if (u > 1) { sm[o + 6] += 1; }
            }
        }
        for (label i = 0; i < 56; ++i)
        {
            if (i % 7 == 2 || i % 7 == 5) { reduce(sm[i], maxOp<scalar>()); } else { reduce(sm[i], sumOp<scalar>()); }
        }
        Info<< "PGMIS t " << runTime.value();
        for (label i = 0; i < 56; ++i) { Info<< ' ' << sm[i]; }
        Info<< endl;
    }
    // PGPOW: force budget of the near (|x| < 0.5) trace cells. Parts of the acceleration: aP, aG, and the dropped
    // incident face force split as zoneFixedPointLog (hydrostatic mismatch, dynamic, blend) and the cell term -incTerm.
    // Classes: fast (|U| > 1) with lam < 0.99, fast with lam >= 0.99, all with lam < 0.99. Per class: n, then the sums
    // of the components along U of aP, aG, aHyd, aDyn, aBlend, aInc, then the sums of |aP + aG|, |aHyd|, |aDyn|,
    // |aBlend|, |aInc|.
    {
        volScalarField pgH("pgH", pHydA);
        volScalarField pgD("pgD", pDynD);
        incident.sidePressure(pgH, pgD);
        const surfaceScalarField pgW(1.0 - lamf);
        const surfaceScalarField pgGdyn(fvc::snGrad(pgD)*mesh.magSf());
        const surfaceScalarField pgGbl(fvc::snGrad(pIncUse - pgH - pgD)*mesh.magSf());
        const volVectorField aDyn(-fvc::reconstruct(pgW*pgGdyn)/rho);
        const volVectorField aBl(-fvc::reconstruct(pgW*pgGbl)/rho);
        const volVectorField aHyd(-fvc::reconstruct(pgW*(faceG - pgGdyn - pgGbl))/rho);
        const volVectorField aInc(-incTerm/rho);
        // incident part of the gravity term, ghfInc snGrad(rhoI); the real-surface part is aG minus this
        const volVectorField aGI(fvc::reconstruct(pgGhfInc*fvc::snGrad(rhoI)*mesh.magSf())/rho);
        scalarList sp(36, Zero);
        scalarList sq(6, Zero);
        forAll(alpha1, c)
        {
            if (alpha1[c] > 1e-8 && alpha1[c] < 0.01 && mag(mesh.C()[c].z()) < 0.3 && mag(mesh.C()[c].x()) < 0.5)
            {
                const scalar u = mag(PGU[c]);
                const vector e = PGU[c]/(u + VSMALL);
                for (label k = 0; k < 3; ++k)
                {
                    const bool in = k == 0 ? (u > 1 && lam[c] < 0.99) : (k == 1 ? (u > 1 && lam[c] >= 0.99) : lam[c] < 0.99);
                    if (!in) { continue; }
                    const label o = 12*k;
                    sp[o] += 1;
                    sp[o + 1] += PGA[c] & e; sp[o + 2] += PGB[c] & e; sp[o + 3] += aHyd[c] & e;
                    sp[o + 4] += aDyn[c] & e; sp[o + 5] += aBl[c] & e; sp[o + 6] += aInc[c] & e;
                    sp[o + 7] += mag(PGA[c] + PGB[c]); sp[o + 8] += mag(aHyd[c]); sp[o + 9] += mag(aDyn[c]);
                    sp[o + 10] += mag(aBl[c]); sp[o + 11] += mag(aInc[c]);
                    sq[2*k] += aGI[c] & e; sq[2*k + 1] += mag(aGI[c]);
                }
            }
        }
        Info<< "PGPOW t " << runTime.value();
        for (label i = 0; i < 36; ++i) { reduce(sp[i], sumOp<scalar>()); Info<< ' ' << sp[i]; }
        for (label i = 0; i < 6; ++i) { reduce(sq[i], sumOp<scalar>()); Info<< ' ' << sq[i]; }
        Info<< endl;
    }
    Info<< "PGSTAT t " << runTime.value();
    for (label i = 0; i < 12; ++i) { Info<< ' ' << st[i]; }
    Info<< endl;
}
