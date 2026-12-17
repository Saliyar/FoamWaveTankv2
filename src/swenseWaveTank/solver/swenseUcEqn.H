// Complementary momentum equation (momentum_swense_Rev1, eq. 32 and 33):
//
//   ddt(rho Uc) + C[F; Uc] - V[mu(alpha); Uc]
//       = -I + R[(-gh_f snGrad(Drho) - snGrad(pc)) |Sf|]
//
// with F = rhoPhi (mass flux of the alpha1 transport) and the explicit
// incident term
//
//   I = [ddt(rho UI) - ddt(rhoI UI)]
//     + [C[F; UI] - C[FI; UI]]
//     - [V[mu(alpha); UI] - V[mu(alphaI); UI]]
//
// UI is the corrected incident velocity (step 1d), FI = rhoPhiI. Every
// bracket is one operator applied twice and subtracted (M5): it is zero bit
// for bit when alpha1 = alphaI and rhoPhi = rhoPhiI. No incident term stands
// on its own. The incident pressure does not appear.

    const volVectorField& UI = incident.UInc();

    // Molecular viscosity of a volume fraction, one function for both
    auto muOf = [&](const volScalarField& s) -> tmp<volScalarField>
    {
        const volScalarField lim(min(max(s, scalar(0)), scalar(1)));

        return
            lim*rho1*mixture.nuModel1().nu()
          + (scalar(1) - lim)*rho2*mixture.nuModel2().nu();
    };

    // Explicit viscous operator on UI for a viscosity field (the form of the
    // solver's laminar stress: laplacian plus the transpose part)
    const volTensorField gradUI("gradUI", fvc::grad(UI));

    auto viscUI = [&](const volScalarField& mu) -> tmp<volVectorField>
    {
        return
            fvc::laplacian(mu, UI, "laplacian(mu,UInc)")
          + fvc::div(mu*dev2(T(gradUI)), "div(mu*dev2(T(grad(UInc))))");
    };

    // Convection of UI with the scheme of Uc, for the total and the incident
    // mass flux
    const word convScheme("div(rhoPhi,Uc)");

    // Switch b: incident time derivative as a plain Euler difference of the
    // cell content, without the moving-mesh volume factor V0/V
    auto ddtTerm = [&]() -> tmp<volVectorField>
    {
        if (!swenseNoMeshDdtUc)
        {
            return fvc::ddt(rho, UI) - fvc::ddt(rhoI, UI);
        }

        return tmp<volVectorField>
        (
            new volVectorField
            (
                "ddtPlain",
                ((rho - rhoI)*UI - (rho.oldTime() - rhoI.oldTime())*UI.oldTime())
               /mesh.time().deltaT()
            )
        );
    };

    // swenseFastIncTerm (controlDict, default off), with limitedClosure and
    // the mesh ddt: the incident terms D_I = ddt(rhoI UI) + div(rhoPhiI UI)
    // - visc(muI) are built once. The source is then
    //   ddt(rho UI) + div(rhoPhi UI) - visc(mu) - lam D_I,
    // the same sum as below with each incident term evaluated once.
    const bool fastIncTerm =
        limitedClosure && !swenseNoMeshDdtUc
     && runTime.controlDict().getOrDefault<bool>("swenseFastIncTerm", false);

    // swenseIncTermLean: the same term in one pass over the faces (swenseIncTermLean.H), for the settings it covers
    const bool leanIncTerm =
        fastIncTerm && incidentNoResetSource
     && !mesh.thisDb().lookupObject<IOdictionary>("waveProperties").lookupOrDefault<Switch>("convTotalLimiter", false)
     && runTime.controlDict().getOrDefault<bool>("swenseIncTermLean", false);

    tmp<volVectorField> tIncI;

    if (fastIncTerm && !leanIncTerm)
    {
        tIncI =
            fvc::ddt(rhoI, UI) + fvc::div(rhoPhiI, UI, convScheme)
          - viscUI(muOf(alphaI)());
    }

    // convTotalLimiter (waveProperties, default off): the convection scheme of Uc is a limited one, and a limiter is not
    // additive: limited(Uc) + limited(UI) is not limited(Uc + UI) where real fluid crosses the incident surface, UI
    // jumping by uW - uA across one cell and Uc by the opposite (momentum_swense_Rev1 p. 18, "not analysed";
    // diag/swense_map.md D5). On: the convection of UI by the total mass flux is taken as
    //   C[F; Uc + UI] - C[F; Uc]   (both explicit, scheme of Uc),
    // so that with the implicit C[F; Uc] of the matrix the total is the limited scheme applied once to U = Uc + UI.
    // With Uc = 0 the first term is C[F; UI] bit for bit and the second is zero: the fixed point is unchanged.
    const bool convTotalLimiter =
        mesh.thisDb().lookupObject<IOdictionary>("waveProperties").lookupOrDefault<Switch>("convTotalLimiter", false);
    tmp<volVectorField> UcPlusUI;
    if (convTotalLimiter)
    {
        UcPlusUI = tmp<volVectorField>(new volVectorField("UcPlusUI", Uc + UI));
    }

    volVectorField incTerm
    (
        "incTerm",
        leanIncTerm
      ? tmp<volVectorField>(new volVectorField(IOobject("incTerm0", runTime.timeName(), mesh), mesh,
            dimensionedVector(dimForce/dimVolume, Zero)))
      : fastIncTerm
      ? (
            fvc::ddt(rho, UI) + fvc::div(rhoPhi, UI, convScheme)
          - viscUI(muOf(alpha1)())
        )
      : (
            ddtTerm()
          + (
                (
                    convTotalLimiter
                  ? (fvc::div(rhoPhi, UcPlusUI(), convScheme) - fvc::div(rhoPhi, Uc, convScheme))
                  : fvc::div(rhoPhi, UI, convScheme)
                )
              - fvc::div(rhoPhiI, UI, convScheme)
            )
          - (viscUI(muOf(alpha1)()) - viscUI(muOf(alphaI)()))
        )
    );

    SWT(15)
    // Limited closure (waveProperties limitedClosure, default off).
    // lam = 0 in cells where max(rho,rhoI)/min(rho,rhoI) > 2, else 1;
    // lamf = min of owner and neighbour (boundary: lam of the owner cell).
    // With lam = 0 the incident residual is removed from the incident term
    // and from the face flux, so U = UI + Uc obeys the plain momentum
    // equation (p_rgh = pInc + pc - rhoI gh) with the operator of UI.
    volScalarField lam
    (
        IOobject("lam", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("lam", dimless, 1.0)
    );

    surfaceScalarField lamf
    (
        IOobject("lamf", runTime.timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("lamf", dimless, 1.0)
    );

    if (limitedClosure)
    {
        label nZero = 0;

        forAll(lam, c)
        {
            const scalar rA = rho[c];
            const scalar rB = rhoI[c];

            if (zoneFixedPoint)
            {
                // (a): lam = min(1, rho/rhoI); 1 wherever rho = rhoI
                lam[c] = min(scalar(1), rA/rB);
                if (zfpLamOld)
                {
                    lam[c] = min(lam[c], rho.oldTime()[c]/rhoI.oldTime()[c]);
                }
                // zoneFixedPointLamPow n (default 1 = unchanged): lam^n, still 1 at rho = rhoI
                if (zfpLamPow != 1)
                {
                    lam[c] = std::pow(double(max(lam[c], scalar(0))), double(zfpLamPow));
                }

                if (lam[c] < 0.5)
                {
                    ++nZero;
                }
            }
            else if (limitedClosureContinuous)
            {
                // Continuous closure, linear in the mismatched mass:
                // 1 - lam = |rho - rhoI|/(rho1 - rho2) = |alpha1 - alphaI|.
                // nZero counts the cells with lam < 0.5
                lam[c] = 1.0 - min
                (
                    mag
                    (
                        min(max(alpha1[c], scalar(0)), scalar(1))
                      - min(max(alphaI[c], scalar(0)), scalar(1))
                    ),
                    scalar(1)
                );

                if (lam[c] < 0.5)
                {
                    ++nZero;
                }
            }
            else if (max(rA, rB)/min(rA, rB) > limitedClosureRatio)
            {
                lam[c] = 0.0;
                ++nZero;
            }
        }

        // Plain closure in the body zone (plainBodyZone): lam = 0 in every
        // zone cell; lam_f = 0 follows from the min below
        if (plainBodyZoneID >= 0 && !zoneFixedPoint)
        {
            for (const label c : mesh.cellZones()[plainBodyZoneID])
            {
                // nZero counts cells with lam < 0.5 (both closure modes)
                if (lam[c] >= 0.5)
                {
                    ++nZero;
                }

                lam[c] = 0.0;
            }

            // Ramp outside the zone (plainBodyZoneEdge ramp)
            if (plainBodyZoneEdge == "ramp")
            {
                const scalar N1 = scalar(plainBodyZoneRampCells + 1);

                forAll(lam, c)
                {
                    const label k = zoneLayer[c];

                    if (k > 0 && k <= plainBodyZoneRampCells)
                    {
                        lam[c] = min(lam[c], scalar(k)/N1);
                    }
                }
            }
        }

        for (label f = 0; f < mesh.nInternalFaces(); ++f)
        {
            const label o = mesh.owner()[f];
            const label n = mesh.neighbour()[f];

            lamf[f] = min(lam[o], lam[n]);

            // Zone-edge face (one side in the zone, one outside):
            // plainBodyZoneEdge max keeps lam_f = max there
            if
            (
                !zoneFixedPoint
             && plainBodyZoneEdge == "max"
             && (zoneLayer[o] == 0) != (zoneLayer[n] == 0)
            )
            {
                lamf[f] = max(lam[o], lam[n]);
            }
        }

        // Boundary lam_f = lam of the owner cell (the patch value of lam is
        // never set and stayed 1)
        forAll(lamf.boundaryField(), patchi)
        {
            lamf.boundaryFieldRef()[patchi] =
                lam.boundaryField()[patchi].patchInternalField();
        }

        Info<< "SWENSE limitedClosure: lam = 0 cells " << nZero << endl;

        if (leanIncTerm)
        {
            #include "swenseIncTermLean.H"
        }
        else if (fastIncTerm)
        {
            incTerm -= lam*tIncI();
        }
        else
        {
            incTerm += (1.0 - lam)*
            (
                fvc::ddt(rhoI, UI) + fvc::div(rhoPhiI, UI, convScheme)
              - viscUI(muOf(alphaI)())
            );
        }
    }

    // incidentNoResetSource: remove the reset mass sources from the inertia terms of UI (swenseSetup.H)
    if (incidentNoResetSource && !leanIncTerm)
    {
        const volScalarField S1(fvc::ddt(rho) + fvc::div(rhoPhi));
        const volScalarField SI(fvc::ddt(rhoI) + fvc::div(rhoPhiI));

        if (pimple.finalIter() && runTime.timeIndex() % 200 == 0)
        {
            scalar aMax = 0, aSum = 0; label n = 0;
            forAll(lam, c)
            {
                if (alpha1[c] < 0.01 && lam[c] < 1)
                {
                    const scalar a = mag(UI[c])*mag(SI[c])/rhoI[c];
                    aMax = max(aMax, a); aSum += a; ++n;
                }
            }
            reduce(aMax, maxOp<scalar>()); reduce(aSum, sumOp<scalar>()); reduce(n, sumOp<label>());
            Info<< "SWENSE incidentNoResetSource: air cells with lam < 1: " << n
                << "  |UI SI|/rhoI max " << aMax << " mean " << (n ? aSum/n : 0) << " m/s2"
                << "  max|S1 - SI| " << gMax(mag(S1.primitiveField() - SI.primitiveField())) << endl;
        }

        incTerm += (lam*SI - S1)*UI;
    }

    // Discrete incident hydrostatics (incidentHydrostatic discrete): pIncD
    if (hydroDiscrete)
    {
        #ifdef FLUXINATOR_GRAVITY
        const surfaceScalarField& ghfHydro = ghfInc;
        #endif
        #include "swenseHydroDiscrete.H"
    }

    const volScalarField& pIncUse = hydroDiscrete ? pIncD : incident.pInc();

    // Logging only (not used by any solve): residual of the incident momentum
    //   rI = [ddt(rhoI UI) + div(rhoPhiI UI)]
    //      + R[(snGrad(pInc - rhoI gh) + ghf snGrad(rhoI)) |Sf|]
    // Computed and written only when waveProperties logIncidentResidual is on
    // (default off), and only at normal write times.
    if (logIncidentResidual && runTime.writeTime())
    {
        const volVectorField rI
        (
            IOobject
            (
                "rI",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            (fvc::ddt(rhoI, UI) + fvc::div(rhoPhiI, UI, convScheme))
          + fvc::reconstruct
            (
                (fvc::snGrad(pIncUse - rhoI*gh) + ghf*fvc::snGrad(rhoI))
               *mesh.magSf()
            )
        );

        rI.write();
    }

    // ucAirDampTau (waveProperties, default 0 = off): implicit drag -rho wAir Uc/tau on Uc in air cells,
    // wAir = 1 - min(1, max(alpha1, alphaI)/ucAirDampAlpha). Zero where Uc = 0, so the pure-wave fixed point is unchanged.
    volScalarField ucAirDrag
    (
        IOobject("ucAirDrag", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero)
    );
    if (ucAirDampTau > 0)
    {
        forAll(ucAirDrag, c)
        {
            ucAirDrag[c] =
                rho[c]*(1 - min(scalar(1), max(alpha1[c], alphaI[c])/ucAirDampAlpha))/ucAirDampTau;
        }
    }

    SWT(16)
    fvVectorMatrix UcEqn
    (
        fvm::ddt(rho, Uc)
      + fvm::div(rhoPhi, Uc)
      + turbulence->divDevRhoReff(rho, Uc)
      + fvm::Sp(ucAirDrag, Uc)
     ==
      - incTerm
    );

    UcEqn.relax();
    SWT(17)

    // Face term of the limited closure; exactly zero when limitedClosure is
    // off, because lamf = 1 then. V4 of the incident pressure balance
    // (incidentPressureBalance on): r_I is built with the held incident
    // pressure pIncHeld = pInc - deltaHeld, deltaHeld of the previous step
    // (zero before the first balance). Off: pInc itself, unchanged.
    tmp<volScalarField> tpIncClosure(pIncUse);

    if (incidentPressureBalance)
    {
        tpIncClosure = pIncUse - deltaHeld;
    }

    // With incidentHydrostatic discrete (and no balance) pIncD - rhoI gh is
    // formed as pHydI_rgh + pDyn, without the round-off of adding and
    // removing rhoI gh
    tmp<volScalarField> tpIncRgh
    (
        (hydroDiscrete && !incidentPressureBalance)
      ? pHrgh + pDynD
      : tpIncClosure() - rhoI*gh
    );

    // Built with fluxinator: ghfInc is gh_f of the alphaI interface with
    // the geometric model, ghf otherwise (swenseGravityForce.H)
    surfaceScalarField faceG
    (
        "faceG",
    #ifdef FLUXINATOR_GRAVITY
        (geoGravity ? fvc::snGrad(tpIncRgh()) - geoGravity->forceI() : fvc::snGrad(tpIncRgh()) + ghfInc*fvc::snGrad(rhoI))
    #else
        (fvc::snGrad(tpIncRgh()) + ghf*fvc::snGrad(rhoI))
    #endif
       *mesh.magSf()
    );

    // plainBodyZoneFace solenoidal: remove the gradient part of the face
    // residual before the zone weight. phiG solves lap(phiG) = div(G) over
    // the internal faces (zero-gradient walls, reference cell 0); a gradient
    // force only shifts pressure, but cut at the zone edge it would act as a
    // horizontal force. Boundary faces keep G.
    if (plainBodyZoneID >= 0 && plainBodyZoneFace == "solenoidal")
    {
        surfaceScalarField Gint("Gint", faceG);
        forAll(Gint.boundaryField(), patchi)
        {
            Gint.boundaryFieldRef()[patchi] = 0;
        }

        wordList phiGTypes(pc.boundaryField().size());
        forAll(phiGTypes, patchi)
        {
            const word& t = mesh.boundary()[patchi].type();
            phiGTypes[patchi] =
                polyPatch::constraintType(t)
              ? t : word(zeroGradientFvPatchScalarField::typeName);
        }

        volScalarField phiG
        (
            IOobject("phiG", runTime.timeName(), mesh,
                IOobject::NO_READ, IOobject::NO_WRITE),
            mesh,
            dimensionedScalar(pc.dimensions(), Zero),
            phiGTypes
        );

        mesh.setFluxRequired(phiG.name());

        fvScalarMatrix phiGEqn
        (
            fvm::laplacian(phiG) == fvc::div(Gint)
        );
        phiGEqn.setReference(0, 0.0);
        phiGEqn.solve(mesh.solution().solverDict("pc"));

        faceG -= phiGEqn.flux();
    }

    const surfaceScalarField faceLim((1.0 - lamf)*faceG);

    // zoneFixedPointLog (default off): at write times, the dropped incident residual
    // split as written in diag/zone_fixedpoint.md. Copies only; nothing here is read by a solve.
    if (zoneFixedPointLog && runTime.writeTime() && pimple.finalIter())
    {
        volScalarField pH("fpPHydA", pHydA);
        volScalarField pD("fpPDyn", pDynD);
        incident.sidePressure(pH, pD);
        const surfaceScalarField Gdyn(fvc::snGrad(pD)*mesh.magSf());
        const surfaceScalarField Gblend(fvc::snGrad(pIncUse - pH - pD)*mesh.magSf());
        const surfaceScalarField Ghyd(faceG - Gdyn - Gblend);
        auto wr = [&](const word& n, const surfaceScalarField& sf)
        {
            volVectorField v
            (
                IOobject(n, runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
                fvc::reconstruct((1.0 - lamf)*sf)
            );
            v.write();
        };
        wr("fpFaceLim", faceG);
        wr("fpGhyd", Ghyd);
        wr("fpGblend", Gblend);
        wr("fpGdyn", Gdyn);
        volVectorField fpClos
        (
            IOobject("fpClos", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            (1.0 - lam)*(fvc::ddt(rhoI, UI) + fvc::div(rhoPhiI, UI, convScheme) - viscUI(muOf(alphaI)()))
        );
        fpClos.write();
        volScalarField fpLam("fpLam", lam);
        fpLam.write();
        volScalarField fpRAU("fpRAU", 1.0/UcEqn.A());
        fpRAU.write();
    }

    // Log of the still-water gate (incidentHydrostatic discrete): largest
    // |G_f| (N/m3) over all internal faces and with the zone weight, the
    // largest cell closure |(1-lam) rI_c|, |Uc| and |pc|
    if (hydroDiscrete && pimple.firstIter())
    {
        const scalarField Gm
        (
            mag(faceG.primitiveField())/mesh.magSf().primitiveField()
        );
        const scalarField Gz
        (
            mag(faceLim.primitiveField())/mesh.magSf().primitiveField()
        );
        const volVectorField hdCell
        (
            (1.0 - lam)
           *(
                fvc::ddt(rhoI, UI) + fvc::div(rhoPhiI, UI, convScheme)
              - viscUI(muOf(alphaI)())
            )
        );

        // Split of max|G_f|: vertical and horizontal faces
        scalar gV = 0, gH = 0;
        forAll(Gm, f)
        {
            if (mag(mesh.Sf()[f].z())/mesh.magSf()[f] > 0.999)
            {
                gV = max(gV, Gm[f]);
            }
            else
            {
                gH = max(gH, Gm[f]);
            }
        }

        Info<< "SWENSE hydroDiscrete: t " << runTime.value()
            << " maxG vert " << gV << " horiz " << gH
            << " maxGzone " << gMax(Gz)
            << " maxCell " << gMax(mag(hdCell.primitiveField())())
            << " maxUc " << gMax(mag(Uc.primitiveField())())
            << " maxPc " << gMax(mag(pc.primitiveField())())
            << " maxPDyn " << gMax(mag(pDynD.primitiveField())())
            << endl;
    }

    if (logZoneEdge && plainBodyZoneID >= 0 && pimple.firstIter())
    {
        #include "swenseZoneEdgeLog.H"
    }

    if (logZoneSource && plainBodyZoneID >= 0 && pimple.firstIter())
    {
        #include "swenseZoneSourceLog.H"
    }

    SWT(18)
    if (pimple.momentumPredictor())
    {
        solve
        (
            UcEqn
         ==
            fvc::reconstruct
            (
            #ifdef FLUXINATOR_GRAVITY
                (gravityFc - fvc::snGrad(pc))*mesh.magSf()
            #else
                (-ghf*fvc::snGrad(Drho) - fvc::snGrad(pc))*mesh.magSf()
            #endif
              - faceLim
            )
        );
    }
    SWT(19)
