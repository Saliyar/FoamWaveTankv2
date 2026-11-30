// Logging only (controlDict riLog, default off). The total fields satisfy the plain discrete equations plus the force
// lam r_c (cells) and lam_f G_f (faces), r_I = r_c + R[G_f] being the plain operator's residual on the incident field
// (diag/swense_map.md section 3). Two lines per step:
// RIFAR: incident residual per unit incident mass, |r_I|/rhoI, by cell layer from the incident surface, in the cells
//        with |x| > 0.7 and relaxation weight 0. Layers: 0 cut cells (0 < alphaI < 1); 1, 2, 3 dry layers above;
//        4, 5 wet layers below. Per layer: n, sum|r_c|/rhoI, sum|R[G_f]|/rhoI, sum|r_I|/rhoI, max|r_I|/rhoI.
// RINEAR: SWENSE-specific acceleration of the real fluid a_S = (lam r_c + R[lam_f G_f])/rho in the air cells
//        (alpha1 < 0.01) with |x| < 0.5, |z| < 0.3, and the plain-form accelerations a_P = -R[snGrad(p_rgh)]/rho,
//        a_G = -R[ghA_f snGrad(rho)]/rho. Classes: all, fast (|U| > 1). Per class: n, sum|a_S|, max|a_S|,
//        sum a_S.u, sum (a_P + a_G).u, sum|a_P + a_G|, with u the unit velocity.
if (runTime.controlDict().lookupOrDefault<bool>("riLog", false))
{
    const volVectorField riC(fvc::ddt(rhoI, UI) + fvc::div(rhoPhiI, UI, convScheme) - viscUI(muOf(alphaI)()));
    const volVectorField riF(fvc::reconstruct(faceG));

    volScalarField riLay("riLay", alphaI*0 - 1);
    forAll(riLay, c)
    {
        if (alphaI[c] > 1e-6 && alphaI[c] < 1 - 1e-6) { riLay[c] = 0; }
    }
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    // layer k from layer k - 1 (dry: 1, 2, 3 from 0; wet: 4 from 0, 5 from 4)
    for (label k = 1; k <= 5; ++k)
    {
        const scalar from = (k == 4) ? 0 : k - 1;
        const bool dry = k <= 3;
        riLay.correctBoundaryConditions();
        scalarField hit(mesh.nCells(), 0);
        forAll(nei, f)
        {
            if (riLay[nei[f]] == from) { hit[own[f]] = 1; }
            if (riLay[own[f]] == from) { hit[nei[f]] = 1; }
        }
        forAll(riLay.boundaryField(), pi)
        {
            if (riLay.boundaryField()[pi].coupled())
            {
                const scalarField pn(riLay.boundaryField()[pi].patchNeighbourField());
                const labelUList& fc = mesh.boundary()[pi].faceCells();
                forAll(fc, i) { if (pn[i] == from) { hit[fc[i]] = 1; } }
            }
        }
        forAll(riLay, c)
        {
            if (riLay[c] < 0 && hit[c] > 0 && (dry ? alphaI[c] <= 1e-6 : alphaI[c] >= 1 - 1e-6)) { riLay[c] = k; }
        }
    }

    scalarList sf(30, Zero);
    forAll(riLay, c)
    {
        if (riLay[c] >= 0 && mag(mesh.C()[c].x()) > 0.7 && w[c] == 0)
        {
            const label o = 5*label(riLay[c] + 0.5);
            const scalar a = mag(riC[c] + riF[c])/rhoI[c];
            sf[o] += 1; sf[o + 1] += mag(riC[c])/rhoI[c]; sf[o + 2] += mag(riF[c])/rhoI[c]; sf[o + 3] += a;
            sf[o + 4] = max(sf[o + 4], a);
        }
    }
    Info<< "RIFAR t " << runTime.value();
    for (label i = 0; i < 30; ++i)
    {
        if (i % 5 == 4) { reduce(sf[i], maxOp<scalar>()); } else { reduce(sf[i], sumOp<scalar>()); }
        Info<< ' ' << sf[i];
    }
    Info<< endl;

    const volVectorField riS((lam*riC + fvc::reconstruct(lamf*faceG))/rho);
    const volVectorField riP(-fvc::reconstruct(fvc::snGrad(p_rgh)*mesh.magSf())/rho);
    volVectorField riG(riP*0);
    #ifdef FLUXINATOR_GRAVITY
    if (geoGravity)
    {
        riG = -fvc::reconstruct(geoGravity->ghfA()*fvc::snGrad(rho)*mesh.magSf())/rho;
    }
    else
    #endif
    {
        riG = -fvc::reconstruct(ghf*fvc::snGrad(rho)*mesh.magSf())/rho;
    }
    const volVectorField riU(Uc + incident.UInc());
    scalarList sn(12, Zero);
    forAll(alpha1, c)
    {
        if (alpha1[c] < 0.01 && mag(mesh.C()[c].x()) < 0.5 && mag(mesh.C()[c].z()) < 0.3)
        {
            const scalar u = mag(riU[c]);
            const vector e = riU[c]/(u + VSMALL);
            for (label k = 0; k < 2; ++k)
            {
                if (k == 1 && u <= 1) { continue; }
                const label o = 6*k;
                sn[o] += 1; sn[o + 1] += mag(riS[c]); sn[o + 2] = max(sn[o + 2], mag(riS[c]));
                sn[o + 3] += riS[c] & e; sn[o + 4] += (riP[c] + riG[c]) & e; sn[o + 5] += mag(riP[c] + riG[c]);
            }
        }
    }
    Info<< "RINEAR t " << runTime.value();
    for (label i = 0; i < 12; ++i)
    {
        if (i % 6 == 2) { reduce(sn[i], maxOp<scalar>()); } else { reduce(sn[i], sumOp<scalar>()); }
        Info<< ' ' << sn[i];
    }
    Info<< endl;
}
