// Exact incident reset (controlDict alphaIExactReset, default off; set-up and
// checks in swenseSetup.H). Called in swenseAlphaRelax.H after the relaxation,
// in place of the level correction, before the densities and
// swenseIncidentStep.H. In every cell outside plainBodyZone:
//   aX = swenseIncident::exactAlpha(t)  (the same call as targetAlpha, the
//        relaxation target with waveProperties alphaHExact on)
//   dA = aX - alphaI;  alphaI = aX;  alpha1 = alpha1 + dA
// alpha1 + dA is written as aX + (alpha1 - alphaI), so alpha1 = aX exactly
// where alpha1 = alphaI. alpha1 is clipped to [0, 1]; the volume removed by
// the clip is logged as "incident correction not taken by alpha1": the part
// of the alphaI correction that alpha1 cannot follow where it carries the
// scattered wave (alpha1 != alphaI). Log per step: net and abs reset volume
// (sum dA V, sum |dA| V), max|dA| with its position, split into free zone
// (w = 0) and relaxation zones (w > 0), and running totals.
// In plainBodyZone cells the alpha1 part follows controlDict exactResetAlpha1InZone (swenseSetup.H).
{
    const volScalarField alphaX(incident.exactAlpha(runTime.value()));
    const scalarField& aX = alphaX.primitiveField();

    const scalarField& V = mesh.V();
    const scalarField& wC = w.primitiveField();
    const vectorField& Cc = mesh.C().primitiveField();
    scalarField& aI = alphaI.primitiveFieldRef();
    scalarField& a1 = alpha1.primitiveFieldRef();

    scalar netV = 0, absV = 0, clipV = 0;
    scalar freeNet = 0, freeAbs = 0, relaxNet = 0, relaxAbs = 0;
    scalar dMax = -1;
    label nNoA1 = 0;
    vector xMax(Zero);

    forAll(aI, c)
    {
        if (exactResetSkip.size() && exactResetSkip[c])
        {
            continue;
        }

        const scalar dA = aX[c] - aI[c];
        // zone cells only (exactResetAlpha1InZone): mode 1 never resets alpha1; mode 2 not where alpha1 is all
        // air or all water and differs from alphaI
        const bool noA1 =
            exactResetNoA1.size() && exactResetNoA1[c]
         && (
                exactResetA1Mode == 1
             || (
                    (a1[c] <= exactResetAlpha1Eps || a1[c] >= 1 - exactResetAlpha1Eps)
                 && mag(a1[c] - aI[c]) > 1e-10
                )
            );
        if (noA1)
        {
            nNoA1++;
        }
        const scalar a1n = noA1 ? a1[c] : aX[c] + (a1[c] - aI[c]);
        const scalar a1c = noA1 ? a1[c] : min(max(a1n, scalar(0)), scalar(1));

        if (exactResetSumField)
        {
            resetA1Sum.primitiveFieldRef()[c] += a1c - a1[c];
        }

        aI[c] = aX[c];
        a1[c] = a1c;

        const scalar dV = dA*V[c];
        clipV += mag(a1n - a1c)*V[c];
        netV += dV;
        absV += mag(dV);
        if (wC[c] > 0)
        {
            relaxNet += dV;
            relaxAbs += mag(dV);
        }
        else
        {
            freeNet += dV;
            freeAbs += mag(dV);
        }
        if (mag(dA) > dMax)
        {
            dMax = mag(dA);
            xMax = Cc[c];
        }
    }

    reduce(netV, sumOp<scalar>());
    reduce(absV, sumOp<scalar>());
    reduce(clipV, sumOp<scalar>());
    reduce(nNoA1, sumOp<label>());
    reduce(freeNet, sumOp<scalar>());
    reduce(freeAbs, sumOp<scalar>());
    reduce(relaxNet, sumOp<scalar>());
    reduce(relaxAbs, sumOp<scalar>());
    const scalar dLoc = dMax;
    reduce(dMax, maxOp<scalar>());
    scalar xM = (dLoc == dMax) ? xMax.x() : -GREAT;
    scalar zM = (dLoc == dMax) ? xMax.z() : -GREAT;
    reduce(xM, maxOp<scalar>());
    reduce(zM, maxOp<scalar>());

    exactResetTotal += absV;
    exactResetClipTotal += clipV;

    alphaI.correctBoundaryConditions();
    alpha1.correctBoundaryConditions();

    Info<< "SWENSE alphaIExactReset: net = " << netV
        << " m3, abs = " << absV
        << " m3, max|dA| = " << dMax << " at x = " << xM << " z = " << zM
        << ", incident correction not taken by alpha1 = " << clipV
        << " m3; totals abs " << exactResetTotal
        << " not taken " << exactResetClipTotal << " m3" << nl
        << "SWENSE alphaIExactReset zones: free (w = 0) net = " << freeNet
        << " abs = " << freeAbs << " m3, relax (w > 0) net = " << relaxNet
        << " abs = " << relaxAbs << " m3, zone cells without alpha1 reset = " << nNoA1 << endl;
}
