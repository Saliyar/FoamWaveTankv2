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
    Foam::waveIsoAdvector

Description
    The interface advection of waveIsoFoam when it is built with the gravity
    models of fluxinator (FLUXINATOR_GRAVITY, see Make/options): either the
    isoAdvection of OpenFOAM (geometricVoF) or the isoAdvector of fluxinator
    (fluxinatorVoF), whose interface reconstruction the geometric gravity
    model reads. The solver's calls (advect, getRhoPhi, surf().reconstruct(),
    surf().mapAlphaField()) go to the selected one. waveIsoFoamSWENSE uses
    it for alpha1 and alphaI (advect with Sp, reconstruction()).

    The two libraries have headers of the same names and include guards, so
    they cannot be included in one source file: the fluxinatorVoF advector is
    in waveIsoAdvectorFluxinatorVoF.C, behind waveIsoAdvectorInterface.H.

SourceFiles
    waveIsoAdvectorFluxinatorVoF.C

\*---------------------------------------------------------------------------*/

#ifndef waveIsoAdvector_H
#define waveIsoAdvector_H

#include "isoAdvection.H"
#include "zeroField.H"
#include "waveIsoAdvectorInterface.H"

namespace Foam
{

class waveIsoAdvector
{
    autoPtr<isoAdvection> stock_;
    autoPtr<waveIsoAdvectorInterface> fluxinator_;

public:

    waveIsoAdvector
    (
        volScalarField& alpha1,
        const surfaceScalarField& phi,
        const volVectorField& U,
        const bool useFluxinatorVoF
    )
    {
        if (useFluxinatorVoF)
        {
            Info<< "Interface advection: isoAdvector of fluxinatorVoF" << endl;
            fluxinator_ =
                waveIsoAdvectorInterface::NewFluxinatorVoF(alpha1, phi, U);
        }
        else
        {
            stock_.reset(new isoAdvection(alpha1, phi, U));
        }
    }

    void advect(const zeroField& Sp, const zeroField& Su)
    {
        if (fluxinator_)
        {
            fluxinator_->advect();
        }
        else
        {
            stock_->advect(Sp, Su);
        }
    }

    //- With the source Sp (waveIsoFoamSWENSE: Sp = div(flux))
    void advect(const volScalarField& Sp, const zeroField& Su)
    {
        if (fluxinator_)
        {
            fluxinator_->advect(Sp);
        }
        else
        {
            stock_->advect(Sp, Su);
        }
    }

    //- The reconstruction of the fluxinatorVoF advector (the geometric
    //  gravity model of waveIsoFoamSWENSE swaps it in the registry)
    regIOobject& reconstruction()
    {
        if (!fluxinator_)
        {
            FatalErrorInFunction
                << "Only the isoAdvector of fluxinatorVoF has a reconstruction"
                << " for the gravity models" << exit(FatalError);
        }
        return fluxinator_->reconstruction();
    }

    tmp<surfaceScalarField> getRhoPhi
    (
        const dimensionedScalar& rho1,
        const dimensionedScalar& rho2
    ) const
    {
        return
            fluxinator_
          ? fluxinator_->getRhoPhi(rho1, rho2)
          : stock_->getRhoPhi(rho1, rho2);
    }

    //- Leave out the reconstruction at the end of advect() of the
    //  fluxinatorVoF advector (waveIsoFoamSWENSE, swenseSkipAdvectReconstruct)
    void skipAdvectReconstruct(bool skip)
    {
        if (fluxinator_)
        {
            fluxinator_->skipAdvectReconstruct(skip);
        }
    }

    //- For advector.surf().reconstruct() and advector.surf().mapAlphaField()
    waveIsoAdvector& surf() noexcept
    {
        return *this;
    }

    void reconstruct(bool forceUpdate = true)
    {
        if (fluxinator_)
        {
            fluxinator_->reconstruct(forceUpdate);
        }
        else
        {
            stock_->surf().reconstruct(forceUpdate);
        }
    }

    //- Reconstruction state of the fluxinatorVoF advector (waveIsoAdvectorInterface); nothing for the isoAdvection
    //  of OpenFOAM, whose state the caller reaches through stock()
    void saveState()
    {
        if (fluxinator_)
        {
            fluxinator_->saveState();
        }
    }

    void restoreState()
    {
        if (fluxinator_)
        {
            fluxinator_->restoreState();
        }
    }

    bool isFluxinatorVoF() const noexcept
    {
        return bool(fluxinator_);
    }

    isoAdvection& stock()
    {
        return stock_();
    }

    void mapAlphaField()
    {
        if (fluxinator_)
        {
            fluxinator_->mapAlphaField();
        }
        else
        {
            stock_->surf().mapAlphaField();
        }
    }
};

} // End namespace Foam

#endif
