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

\*---------------------------------------------------------------------------*/

#include "waveOnCurrent.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace waveTheories
{

defineTypeNameAndDebug(waveOnCurrent, 0);
addToRunTimeSelectionTable(waveTheory, waveOnCurrent, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

waveOnCurrent::waveOnCurrent
(
    const word& subDictName,
    const fvMesh& mesh_
)
:
    waveTheory(subDictName, mesh_),
    waveName_(coeffDict_.lookup("waveName")),
    wavePtr_(waveTheories::waveTheory::New(waveName_, mesh_)),
    U_(vector(coeffDict_.lookup("U"))),
    Tsoft_(readScalar(coeffDict_.lookup("Tsoft"))),
    tRef_(coeffDict_.lookupOrDefault<scalar>("frameReferenceTime", 0.0))
{
    if (Foam::mag(U_ & direction_) > SMALL)
    {
        FatalErrorInFunction
            << "The current " << U_ << " must be horizontal."
            << exit(FatalError);
    }
}


void waveOnCurrent::printCoeffs()
{
    Info<< "Loading wave theory: " << typeName << nl
        << "  Wave (moving frame) : " << waveName_ << nl
        << "  Current             : " << U_ << nl
        << "  Tsoft (current)     : " << Tsoft_ << nl
        << "  frameReferenceTime  : " << tRef_ << nl << endl;
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

scalar waveOnCurrent::factor(const scalar& time) const
{
    if (Tsoft_ > 0.0)
    {
        return Foam::sin(PI_/2.0/Tsoft_*Foam::max(Foam::min(Tsoft_, time), 0.0));
    }

    return 1.0;
}


scalar waveOnCurrent::factorIntegral(const scalar& time) const
{
    if (Tsoft_ > 0.0)
    {
        const scalar t(Foam::max(Foam::min(Tsoft_, time), 0.0));

        return 2.0*Tsoft_/PI_*(1.0 - Foam::cos(PI_/2.0/Tsoft_*t))
          + Foam::max(time - Tsoft_, 0.0);
    }

    return time;
}


point waveOnCurrent::movingPoint(const point& x, const scalar& time) const
{
    return x - U_*(factorIntegral(time) - factorIntegral(tRef_));
}


scalar waveOnCurrent::eta(const point& x, const scalar& time) const
{
    return wavePtr_->eta(movingPoint(x, time), time);
}


scalar waveOnCurrent::pExcess(const point& x, const scalar& time) const
{
    return wavePtr_->pExcess(movingPoint(x, time), time);
}


vector waveOnCurrent::U(const point& x, const scalar& time) const
{
    return wavePtr_->U(movingPoint(x, time), time) + U_*factor(time);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace waveTheories
} // End namespace Foam

// ************************************************************************* //
