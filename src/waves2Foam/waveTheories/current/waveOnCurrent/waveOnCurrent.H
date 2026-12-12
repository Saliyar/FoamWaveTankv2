/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    Foam::waveTheories::waveOnCurrent

Description
    A wave riding on a uniform current.

    The wave named by waveName is defined in the frame that moves with the
    current. In the fixed frame

        eta(x, t) = etaWave(x - d(t), t)
        U(x, t)   = UWave(x - d(t), t) + Uc(t)
        p(x, t)   = pWave(x - d(t), t)

    with d(t) the distance the current has travelled since frameReferenceTime
    (the integral of the ramped current). For a uniform current this is an
    exact solution of the flow equations whenever the wave is one. Adding a
    current to a wave that was computed without it (combinedWaves with a
    potentialCurrent) is not: the phase speed is then wrong by the current
    speed.

    The period of the wave dictionary is the period seen in the moving frame.
    A fixed observer sees the angular frequency omega = sigma + k & Uc. To get
    a wanted period at a fixed point, solve
    (omega - k Uc)^2 = g k tanh(k h) for k and give the wave the period
    2 pi/(omega - k Uc) (see bin/waveOnCurrentPeriod.py).

    inletCoeffs
    {
        waveType            waveOnCurrent;
        waveName            wave;        // waveCoeffs holds the wave
        U                   (0.15 0 0);  // uniform current
        Tsoft               2;           // ramp time of the current
        frameReferenceTime  0;           // d = 0 at this time (optional)
    }

SourceFiles
    waveOnCurrent.C

\*---------------------------------------------------------------------------*/

#ifndef waveOnCurrent_H
#define waveOnCurrent_H

#include "waveTheory.H"

namespace Foam
{
namespace waveTheories
{

class waveOnCurrent
:
    public waveTheory
{
    // Private data

        //- Name of the wave (its coefficients are in <waveName>Coeffs)
        word waveName_;

        //- The wave, defined in the frame moving with the current
        autoPtr<waveTheory> wavePtr_;

        //- Current velocity
        vector U_;

        //- Ramp time of the current
        scalar Tsoft_;

        //- Time at which the moving and the fixed frame coincide
        scalar tRef_;

    // Private member functions

        //- Ramp factor of the current
        scalar factor(const scalar&) const;

        //- Integral of the ramp factor from 0 to time
        scalar factorIntegral(const scalar&) const;

        //- Position in the moving frame
        point movingPoint(const point&, const scalar&) const;

public:

    //- Runtime type information
    TypeName("waveOnCurrent");

    // Constructors

        waveOnCurrent(const word&, const fvMesh& mesh_);

    //- Destructor
    virtual ~waveOnCurrent() = default;

    // Member Functions

        virtual Switch conflictTSoftInitialise() const
        {
            return false;
        }

        void printCoeffs();

        virtual scalar eta(const point&, const scalar&) const;

        virtual scalar pExcess(const point&, const scalar&) const;

        virtual vector U(const point&, const scalar&) const;
};

} // End namespace waveTheories
} // End namespace Foam

#endif

// ************************************************************************* //
