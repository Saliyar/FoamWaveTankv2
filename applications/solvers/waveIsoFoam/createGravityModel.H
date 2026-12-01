// Gravity model of fluxinator (built with FLUXINATOR_GRAVITY, see Make/options).
//
// interfaceForces.gravity in system/fvSchemes selects the model, as in
// fluxinator and interIsoGoam:
//
//     interfaceForces
//     {
//         gravity
//         {
//             model       geometric;  // basic | geometric | constantHeight
//             nLayers     2;          // geometric: rings around the interface
//         }
//     }
//
// With the entry, the gravity force is the model's and the interface is
// advected by the isoAdvector of fluxinatorVoF, whose reconstruction the
// geometric model reads ("model basic" gives the standard force with that
// advector). Without it, waveIsoFoam is unchanged: the force -ghf*snGrad(rho)
// and the isoAdvection of OpenFOAM.

const bool useGravityModel =
    static_cast<const fvSchemes&>(mesh)
        .subOrEmptyDict("interfaceForces").found("gravity");

waveIsoAdvector advector(alpha1, phi, U, useGravityModel);

autoPtr<gravityModel> gravity;

if (useGravityModel)
{
    // The models take gh = g & x - ghRef, with ghRef from constant/hRef
    // (default 0); waveIsoFoam takes gh = g & (x - referencePoint), with
    // referencePoint at the sea level of waveProperties. p_rgh is defined
    // with the latter, so the two must agree.
    const uniformDimensionedScalarField hRef
    (
        IOobject
        (
            "hRef",
            runTime.constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        dimensionedScalar(dimLength, Zero)
    );

    const scalar ghRefModel = Foam::ghRef(g.value(), hRef.value());
    const scalar ghRefSolver = (g & referencePoint).value();

    if (mag(ghRefModel - ghRefSolver) > 1e-12*max(scalar(1), mag(ghRefSolver)))
    {
        FatalErrorInFunction
            << "The gravity model takes the reference height from"
            << " constant/hRef (" << hRef.value() << " m), waveIsoFoam from"
            << " seaLevel in constant/waveProperties: ghRef "
            << ghRefModel << " vs " << ghRefSolver
            << ". Set hRef to the sea level." << exit(FatalError);
    }

    gravity = gravityModel::New(mesh, "basic");
}
