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
if
(
    useGravityModel
 && (pimple.firstIter() || (mesh.dynamic() && moveMeshOuterCorrectors))
)
{
    advector.surf().reconstruct(true);
    advectorI.surf().reconstruct(true);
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

if (geoGravity && pimple.firstIter())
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
