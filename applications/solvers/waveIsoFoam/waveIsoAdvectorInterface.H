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
    (fluxinatorVoF) can include it. waveIsoFoamSWENSE compiles the same
    waveIsoAdvectorFluxinatorVoF.C for its two advectors (alpha1, alphaI).

\*---------------------------------------------------------------------------*/

#ifndef waveIsoAdvectorInterface_H
#define waveIsoAdvectorInterface_H

#include "volFields.H"
#include "surfaceFields.H"
#include "autoPtr.H"
#include "regIOobject.H"

namespace Foam
{

class waveIsoAdvectorInterface
{
public:

    virtual ~waveIsoAdvectorInterface() = default;

    //- Advect alpha with Sp = Su = 0
    virtual void advect() = 0;

    //- Advect alpha with the source Sp and Su = 0 (waveIsoFoamSWENSE)
    virtual void advect(const volScalarField& Sp) = 0;

    virtual tmp<surfaceScalarField> getRhoPhi
    (
        const dimensionedScalar& rho1,
        const dimensionedScalar& rho2
    ) const = 0;

    virtual void reconstruct(bool forceUpdate) = 0;

    //- Leave out the reconstruction at the end of advect() (off unless
    //  called; waveIsoFoamSWENSE, which reconstructs after its alpha updates)
    virtual void skipAdvectReconstruct(bool) {}

    virtual void mapAlphaField() = 0;

    //- Save and restore the whole reconstruction state (interface cells, normals, centres, distance function), for a
    //  solver that repeats a time step from the same state (floatStepperSWENSE). Not called by the wave solvers.
    virtual void saveState() {}
    virtual void restoreState() {}

    //- The interface reconstruction (an IOdictionary named
    //  "reconstructionScheme", which the geometric gravity model looks up)
    virtual regIOobject& reconstruction() = 0;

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
