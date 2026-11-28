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
    Foam::waveIsoAdvectorInterface

Description
    The isoAdvector of fluxinatorVoF as waveIsoAdvector (waveIsoAdvector.H)
    sees it. No header of geometricVoF or fluxinatorVoF is included here, so
    both waveIsoFoam.C (geometricVoF) and waveIsoAdvectorFluxinatorVoF.C
    (fluxinatorVoF) can include it.

\*---------------------------------------------------------------------------*/

#ifndef waveIsoAdvectorInterface_H
#define waveIsoAdvectorInterface_H

#include "volFields.H"
#include "surfaceFields.H"
#include "autoPtr.H"

namespace Foam
{

class waveIsoAdvectorInterface
{
public:

    virtual ~waveIsoAdvectorInterface() = default;

    //- Advect alpha with Sp = Su = 0
    virtual void advect() = 0;

    virtual tmp<surfaceScalarField> getRhoPhi
    (
        const dimensionedScalar& rho1,
        const dimensionedScalar& rho2
    ) const = 0;

    virtual void reconstruct(bool forceUpdate) = 0;

    virtual void mapAlphaField() = 0;

    //- Construct the isoAdvector of fluxinatorVoF
    //  (waveIsoAdvectorFluxinatorVoF.C)
    static autoPtr<waveIsoAdvectorInterface> NewFluxinatorVoF
    (
        volScalarField& alpha1,
        const surfaceScalarField& phi,
        const volVectorField& U
    );
};

} // End namespace Foam

#endif
