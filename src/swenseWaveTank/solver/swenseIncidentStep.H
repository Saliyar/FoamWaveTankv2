// Incident field of the new time level (momentum_swense_Rev1, Section 12.1,
// steps 1b to 1d), for the wave models of the last incident.evaluate() and
// the current alphaI. Included once at set-up (level 0) and once per time
// step, after the transport and relaxation of alphaI.
{
    // 1b, 1c: momentum blend in the cells, raw face velocity on the faces
    incident.blend(alphaI);
#ifdef SWT
    SWT(11)
#endif

    // Logging only: |grad UInc| of the raw blend, before the projection
    if (budgetOn)
    {
        budgetRawGradMag = mag(fvc::grad(incident.UInc()))().primitiveField();
    }

    // 1/rhoI_f with rhoI_f = a_f rho_w + (1 - a_f) rho_a, a_f the linear face
    // value of alphaI (rhoI is linear in alphaI)
    const surfaceScalarField rRhoIf("rRhoIf", 1.0/linearInterpolate(rhoI));

    // Raw incident flux (step 1c)
    surfaceScalarField phiRaw("phiRaw", incident.UfInc() & mesh.Sf());

    // 1d: density-weighted projection, eq. (31):
    //   sum_f (1/rhoI_f) snGrad(psi)_f |Sf| = sum_f phiRaw_f,
    // psi = 0 on the atmosphere patch, zero gradient elsewhere. Target
    // divergence zero. Solver settings: psiProj in fvSolution.
    label psiIters = 0;

    // psiProjFirst (fvSolution, optional): solver settings of the passes before the last one; absent: psiProj for all.
    const bool psiFirstDict = mesh.solution().subDict("solvers").found("psiProjFirst");

    // swensePsiExtrapolate (controlDict, default off): start value of psi extrapolated in time from the last two
    // solutions, psi + (dt/dt0)(psi - psi0). Only the start of the iteration changes; the converged psi is the same
    // to the solver tolerance.
    #ifdef SWT
    if (swensePsiExtrapolate)
    {
        const scalarField psiNow(psiProj.primitiveField());
        if (psiPrev.size() == psiNow.size() && psiPrevDt > 0)
        {
            psiProj.primitiveFieldRef() += (runTime.deltaTValue()/psiPrevDt)*(psiNow - psiPrev);
            psiProj.correctBoundaryConditions();
        }
        psiPrev = psiNow;
    }
    #endif

    // psiProjNonOrthCorr (fvSolution PIMPLE, default: nNonOrthogonalCorrectors): number of extra projection passes.
    // 0: one solve per step; the non-orthogonal part of the flux is then taken from the start value of psi (the
    // last solution, or its time extrapolation), as a PISO corrector does for the pressure.
    const label psiNonOrth = pimple.dict().lookupOrDefault<label>("psiProjNonOrthCorr", pimple.nNonOrthCorr());

    // streamFlux (waveProperties, default off): divergence-free flux from the stream function instead of the Poisson
    // equation; the cell velocity takes the same correction as after the projection
    if (incident.streamFlux())
    {
        incident.streamFlux(phiInc, alphaI);
        if (incident.streamFluxFast())
        {
            phiRaw = phiInc;    // no raw face velocity; the cell velocity stays the blend
        }
        else
        {
        const surfaceScalarField dPhiI("dPhiI", phiRaw - phiInc);
        // streamFluxU (controlDict, test switch): 0 density-weighted as after the projection, 1 unweighted, 2 none (default)
        const label sfU = runTime.controlDict().lookupOrDefault<label>("streamFluxU", 2);
        if (swenseLogNow)
        {
            const volVectorField dU0("dU0", fvc::reconstruct(dPhiI/rRhoIf)/rhoI), dU1("dU1", fvc::reconstruct(dPhiI));
            Info<< "SFU max|UInc raw| " << gMax(mag(incident.UInc().primitiveField())()) << "  max|dU weighted| "
                << gMax(mag(dU0.primitiveField())()) << "  max|dU unweighted| " << gMax(mag(dU1.primitiveField())()) << endl;
        }
        if (sfU == 0) incident.UIncRW() -= fvc::reconstruct(dPhiI/rRhoIf)/rhoI;
        else if (sfU == 1) incident.UIncRW() -= fvc::reconstruct(dPhiI);
        }
    }
    else
    for (label nonOrth = 0; nonOrth <= psiNonOrth; ++nonOrth)
    {
        fvScalarMatrix psiEqn
        (
            fvm::laplacian(rRhoIf, psiProj) == fvc::div(phiRaw)
        );

        psiIters += psiEqn.solve
        (
            mesh.solverDict((psiFirstDict && nonOrth < psiNonOrth) ? "psiProjFirst" : "psiProj")
        ).nIterations();

        if (nonOrth == psiNonOrth)
        {
            // Flux correction (1/rhoI_f) snGrad(psi) |Sf|
            const surfaceScalarField dPhiI("dPhiI", psiEqn.flux());

            // Switch c: on a moved mesh the projection is skipped
            if (swenseNoProjMesh && mesh.moving())
            {
                phiInc = phiRaw;
            }
            else
            {
                phiInc = phiRaw - dPhiI;

                // Cell velocity: uI - (1/rhoI) R[snGrad(psi) |Sf|]
                incident.UIncRW() -= fvc::reconstruct(dPhiI/rRhoIf)/rhoI;
            }
        }
    }

    phiIRel = phiInc - meshPhi;
#ifdef SWT
    if (swensePsiExtrapolate) { psiPrevDt = runTime.deltaTValue(); }
    SWT(12)
#endif

    // Log: iterations and the size of the flux correction per unit area,
    // split by the face fraction a_f (internal faces)
    if (swenseLogNow)
    {
        const surfaceScalarField afLog
        (
            linearInterpolate(min(max(alphaI, scalar(0)), scalar(1)))
        );
        const surfaceScalarField dUf(mag(phiRaw - phiInc)/mesh.magSf());

        scalar dWet = 0.0, dMid = 0.0, dDry = 0.0;

        forAll(dUf, facei)
        {
            if (afLog[facei] > 0.1)
            {
                dWet = max(dWet, dUf[facei]);
            }
            else if (afLog[facei] < 0.01)
            {
                dDry = max(dDry, dUf[facei]);
            }
            else
            {
                dMid = max(dMid, dUf[facei]);
            }
        }

        reduce(dWet, maxOp<scalar>());
        reduce(dMid, maxOp<scalar>());
        reduce(dDry, maxOp<scalar>());

        Info<< "SWENSE proj: psi iterations = " << psiIters
            << "  max|phiRaw - phiInc|/|Sf|: a_f > 0.1: " << dWet
            << "  0.01 <= a_f <= 0.1: " << dMid
            << "  a_f < 0.01: " << dDry
            << "  max|div(phiRaw)| = " << max(mag(fvc::div(phiRaw))).value()
            << "  max|div(phiInc)| = " << max(mag(fvc::div(phiInc))).value()
            << endl;
    }
}
