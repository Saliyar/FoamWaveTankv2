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

Description
    The isoAdvector of fluxinatorVoF behind waveIsoAdvectorInterface
    (waveIsoAdvector.H). Only the headers of fluxinatorVoF are included here:
    those of geometricVoF have the same names and include guards. Empty
    unless waveIsoFoam is built with fluxinator (FLUXINATOR_GRAVITY).

\*---------------------------------------------------------------------------*/

#ifdef FLUXINATOR_GRAVITY

#include "fvCFD.H"
#include "isoAdvector.H"     // fluxinatorVoF/lnInclude: only fluxinatorVoF has it
#include "waveIsoAdvectorInterface.H"

namespace Foam
{

namespace
{

// isoAdvector::skipAdvectReconstruct exists only in a fluxinator that has
// the setter; with another fluxinator the request is an error, and nothing
// changes unless it is asked for
template<class Advector>
auto setSkip(Advector& a, bool skip, int)
 -> decltype(a.skipAdvectReconstruct(skip), void())
{
    a.skipAdvectReconstruct(skip);
}

template<class Advector>
void setSkip(Advector&, bool skip, long)
{
    if (skip)
    {
        FatalErrorInFunction
            << "This fluxinator has no isoAdvector::skipAdvectReconstruct;"
            << " remove swenseSkipAdvectReconstruct or build with a"
            << " fluxinator that has it" << exit(FatalError);
    }
}

class fluxinatorVoFAdvector
:
    public waveIsoAdvectorInterface
{
    fluxinatorVoF::isoAdvector advector_;

public:

    fluxinatorVoFAdvector
    (
        volScalarField& alpha1,
        const surfaceScalarField& phi,
        const volVectorField& U
    )
    :
        advector_(alpha1, phi, U)
    {}

    void advect() override
    {
        const zeroField Sp;
        const zeroField Su;
        advector_.advect(Sp, Su);
    }

    void advect(const volScalarField& Sp) override
    {
        const zeroField Su;
        advector_.advect(Sp, Su);
    }

    tmp<surfaceScalarField> getRhoPhi
    (
        const dimensionedScalar& rho1,
        const dimensionedScalar& rho2
    ) const override
    {
        return advector_.getRhoPhi(rho1, rho2);
    }

    void reconstruct(bool forceUpdate) override
    {
        advector_.surf().reconstruct(forceUpdate);
    }

    void skipAdvectReconstruct(bool skip) override
    {
        setSkip(advector_, skip, 0);
    }

    void mapAlphaField() override
    {
        advector_.surf().mapAlphaField();
    }

    regIOobject& reconstruction() override
    {
        return advector_.surf();
    }
};

} // End anonymous namespace

} // End namespace Foam


Foam::autoPtr<Foam::waveIsoAdvectorInterface>
Foam::waveIsoAdvectorInterface::NewFluxinatorVoF
(
    volScalarField& alpha1,
    const surfaceScalarField& phi,
    const volVectorField& U
)
{
    return autoPtr<waveIsoAdvectorInterface>
    (
        new fluxinatorVoFAdvector(alpha1, phi, U)
    );
}

#endif
