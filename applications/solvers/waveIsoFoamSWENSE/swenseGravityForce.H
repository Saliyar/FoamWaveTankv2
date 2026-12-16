// Complementary gravity face term (built with FLUXINATOR_GRAVITY), once per
// outer corrector before swenseUcEqn.H; read by swenseUcEqn.H and
// swensePcEqn.H in place of -ghf*fvc::snGrad(Drho). Without a geometric
// model it is that expression, evaluated in the same order.

// The isoAdvector of fluxinatorVoF reconstructs at the end of advect() and
// starts the next advect() from that reconstruction (the isoAdvection of
// OpenFOAM reconstructs at the start). After the advection SWENSE still
// changes both fractions (relaxation of alpha1, reset of alphaI), so both are
// reconstructed again from their final values, once per alpha update: the
// next advection and the gh fields then see the alpha1, alphaI of rho, rhoI.
// geoReconSync (controlDict, default off): the forced reconstruction runs after swenseIncidentStep.H, so the alphaI
// reconstruction (built on incident.UInc()) traces its previous normals back with the incident velocity of the new
// level, while the alpha1 reconstruction (built on U) still has U = UInc(level n) + Uc from alphaStep.H. plicRDF with
// interpolateNormal (plicRDF.C interpolateNormal: p = C - U dt) then starts the two normal iterations from different
// points, and the two reconstructions differ at round-off although alpha1 = alphaI. With the switch U is set to
// Uc + UInc of the current level for the two forced reconstructions only, and restored afterwards.
const bool geoReconSync = runTime.controlDict().lookupOrDefault<bool>("geoReconSync", false);
const bool geoExactLog = runTime.controlDict().lookupOrDefault<bool>("geoExactLog", false);
// swenseSkipAdvectReconstruct (controlDict, default off): the reconstruction at the end of advect() is left out
// for both fractions (isoAdvectorTemplates.C of fluxinatorVoF). It is of the fractions before the relaxation and
// the reset and is overwritten by the two forced reconstructions below; its only other effect is that plicRDF
// starts its normal iteration from it. With the switch the forced reconstructions start from those of the
// previous step and run after every alpha update (every outer corrector).
const bool swenseSkipAdvRecon =
    useGravityModel && runTime.controlDict().lookupOrDefault<bool>("swenseSkipAdvectReconstruct", false);
if (swenseSkipAdvRecon && pimple.firstIter())
{
    advector.skipAdvectReconstruct(true);
    advectorI.skipAdvectReconstruct(true);
}
if
(
    useGravityModel
 && (swenseSkipAdvRecon || pimple.firstIter() || (mesh.dynamic() && moveMeshOuterCorrectors))
)
{
    scalar dUpre = -1, dNpre = -1, dCpre = -1;
    // reconstruction fields by their registered names (alpha1 group "water"; alphaI has no group)
    auto recDiff = [&](const word& n) -> scalar
    {
        const volVectorField* a = mesh.findObject<volVectorField>(IOobject::groupName(n, alpha1.group()));
        const volVectorField* b = mesh.findObject<volVectorField>(IOobject::groupName(n, alphaI.group()));
        return (a && b && a != b) ? gMax(mag(a->primitiveField() - b->primitiveField())) : scalar(-1);
    };
    if (geoExactLog)
    {
        dUpre = gMax(mag(U.primitiveField() - (Uc.primitiveField() + incident.UInc().primitiveField())));
        dNpre = recDiff("interfaceNormal");
        dCpre = recDiff("interfaceCentre");
    }
    autoPtr<volVectorField> Usave;
    if (geoReconSync)
    {
        Usave.reset(new volVectorField("Usave", U));
        U == Uc + incident.UInc();
    }
    advector.surf().reconstruct(true);
    advectorI.surf().reconstruct(true);
    if (geoReconSync)
    {
        U == Usave();
    }
    if (geoExactLog)
    {
        Info<< "SWENSE geoExact: before forced reconstruct max|U - (Uc + UInc)| = " << dUpre
            << "  max|nA - nI| = " << dNpre << "  max|cA - cI| = " << dCpre
            << "; after: max|nA - nI| = "
            << recDiff("interfaceNormal") << "  max|cA - cI| = " << recDiff("interfaceCentre")
            << endl;
    }
}
const surfaceScalarField gravityFc
(
    "gravityFc",
    geoGravity
  ? geoGravity->force(rho, rhoI)
  : -ghf*fvc::snGrad(Drho)
);

// gh_f of the incident terms (faceG of swenseUcEqn.H, swenseHydroDiscrete.H,
// swenseBalanceFlux.H): of the alphaI interface with the geometric model, so
// that where the closure adds the incident face term back (limitedClosure,
// plainBodyZone) the sum is the geometric total -ghA_f snGrad(rho); ghf
// otherwise
const surfaceScalarField& ghfInc = geoGravity ? geoGravity->ghfI() : ghf;

if (geoGravity && pimple.firstIter() && swenseLogNow)
{
    // Exactness check: alpha1 = alphaI must give 0
    const scalar dA = gMax(mag(alpha1.primitiveField() - alphaI.primitiveField()));
    const scalar dGh =
        gMax(mag(geoGravity->ghfA().primitiveField() - geoGravity->ghfI().primitiveField()));
    const scalar fMax = gMax(mag(gravityFc.primitiveField()));
    const scalar fStd = gMax(mag((ghf*fvc::snGrad(Drho))().primitiveField()));

    Info<< "SWENSE gravity geometric: max|alpha1 - alphaI| = " << dA
        << "  max|ghfA - ghfI| = " << dGh
        << "  max|F| = " << fMax
        << "  max|F_basic| = " << fStd << endl;
}
