// Gravity model of fluxinator for waveIsoFoamSWENSE (built with
// FLUXINATOR_GRAVITY, see Make/options). In system/fvSchemes:
//
//     interfaceForces
//     {
//         gravity
//         {
//             model       geometric;  // basic | geometric
//             nLayers     2;          // geometric: rings around the interface
//         }
//     }
//
// With the entry both volume fractions are advected by the isoAdvector of
// fluxinatorVoF. basic: the complementary gravity term is the standard
// -ghf snGrad(Drho). geometric: -(ghA_f snGrad(rho) - ghI_f snGrad(rhoI))
// (swenseGeometricGravity.H). pc and p keep the cell-centre gh.

autoPtr<swenseGeometricGravity> geoGravity;

if (useGravityModel)
{
    // The model takes ghRef from constant/hRef, as the solver
    const scalar ghRefModel = Foam::ghRef(g.value(), hRef.value());

    if (mag(ghRefModel - ghRef.value()) > 1e-12*max(scalar(1), mag(ghRef.value())))
    {
        FatalErrorInFunction
            << "ghRef of the gravity model " << ghRefModel
            << " differs from that of the solver " << ghRef.value()
            << exit(FatalError);
    }

    autoPtr<gravityModel> modelA(gravityModel::New(mesh, "basic"));

    if (isA<geometricGravityModel>(modelA()))
    {
        geoGravity.reset
        (
            new swenseGeometricGravity
            (
                mesh,
                advector.reconstruction(),
                advectorI.reconstruction(),
                std::move(modelA)
            )
        );
        Info<< "SWENSE gravity: geometric, -(ghA_f snGrad(rho)"
            << " - ghI_f snGrad(rhoI))" << endl;
    }
    else if (modelA->type() == "basic")
    {
        Info<< "SWENSE gravity: basic, -ghf snGrad(Drho)" << endl;
    }
    else
    {
        FatalErrorInFunction
            << "waveIsoFoamSWENSE supports the gravity models basic and"
            << " geometric, not " << modelA->type() << exit(FatalError);
    }
}
