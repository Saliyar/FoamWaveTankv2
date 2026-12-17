/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of FoamWaveTank, built on OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

Class
    Foam::swenseGeometricGravity

Description
    The geometric gravity model of fluxinator for the complementary
    equations of waveIsoFoamSWENSE (Rev1). The standard face term

        -gh_f snGrad(Drho),   Drho = rho(alpha1) - rhoI(alphaI),

    becomes

        -(ghA_f snGrad(rho) - ghI_f snGrad(rhoI)),

    with ghA_f from the reconstructed alpha1 interface and ghI_f from the
    reconstructed alphaI interface, each by one instance of the geometric
    model. When alpha1 = alphaI bit for bit the two reconstructions, the two
    gh fields and the two products are identical and the term is exactly 0.

    The model looks up its inputs by fixed names: the reconstruction
    "reconstructionScheme" (registered by the alpha1 advector) and the density
    "rho". For the alphaI instance the registry is swapped around the call:
    the alphaI reconstruction takes the name, and rhoI is renamed "rho"; both
    are restored afterwards. No source of fluxinator is copied.

\*---------------------------------------------------------------------------*/

#ifndef swenseGeometricGravity_H
#define swenseGeometricGravity_H

#include "geometricGravityModel.H"
#include "fvc.H"

namespace Foam
{

class swenseGeometricGravity
{
    const fvMesh& mesh_;

    regIOobject& recA_;
    regIOobject& recI_;

    autoPtr<gravityModel> modelA_;
    autoPtr<gravityModel> modelI_;

    //- gh_f of the last call, alpha1 and alphaI interface
    autoPtr<surfaceScalarField> ghfA_;
    autoPtr<surfaceScalarField> ghfI_;

    //- -ghI_f snGrad(rhoI) of the last call
    autoPtr<surfaceScalarField> FI_;

    static const geometricGravityModel& geo(const autoPtr<gravityModel>& m)
    {
        return refCast<const geometricGravityModel>(m());
    }

public:

    swenseGeometricGravity
    (
        const fvMesh& mesh,
        regIOobject& recA,
        regIOobject& recI,
        autoPtr<gravityModel>&& modelA
    )
    :
        mesh_(mesh),
        recA_(recA),
        recI_(recI),
        modelA_(std::move(modelA)),
        modelI_(gravityModel::New(mesh, "basic"))
    {
        if (mesh.findObject<regIOobject>("reconstructionScheme") != &recA_)
        {
            FatalErrorInFunction
                << "The registered reconstructionScheme is not that of alpha1"
                << exit(FatalError);
        }
    }

    //- The face force -(ghA_f snGrad(rho) - ghI_f snGrad(rhoI))
    tmp<surfaceScalarField> force(volScalarField& rho, volScalarField& rhoI)
    {
        const word rhoName(rho.name());
        const word rhoIName(rhoI.name());

        // alpha1: the registry as it is (alpha1 reconstruction, rho)
        tmp<surfaceScalarField> tFA(modelA_->force());
        ghfA_.reset(new surfaceScalarField("ghfA", geo(modelA_).ghf()));

        // alphaI: its reconstruction and rhoI under the looked-up names
        recA_.checkOut();
        if (!recI_.checkIn())
        {
            FatalErrorInFunction
                << "Could not register the alphaI reconstruction"
                << exit(FatalError);
        }
        rho.rename(rhoName + "_swenseGeoA");
        rhoI.rename(rhoName);

        FI_.reset(new surfaceScalarField("ghForceI", modelI_->force()));
        ghfI_.reset(new surfaceScalarField("ghfI", geo(modelI_).ghf()));

        rhoI.rename(rhoIName);
        rho.rename(rhoName);
        recI_.checkOut();
        recA_.checkIn();

        return tFA - FI_();
    }

    const surfaceScalarField& ghfA() const { return ghfA_(); }
    const surfaceScalarField& ghfI() const { return ghfI_(); }
    const surfaceScalarField& forceI() const { return FI_(); }
};

} // End namespace Foam

#endif
