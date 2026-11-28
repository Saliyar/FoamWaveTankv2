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
    The isoAdvector of fluxinatorVoF for waveIsoFoamSWENSE: the source of
    waveIsoFoam (../waveIsoFoam/waveIsoAdvectorFluxinatorVoF.C), compiled here
    in its own translation unit. Empty unless built with fluxinator
    (FLUXINATOR_GRAVITY, see Make/options).

\*---------------------------------------------------------------------------*/

#ifdef FLUXINATOR_GRAVITY
#include "waveIsoAdvectorFluxinatorVoF.C"
#endif
