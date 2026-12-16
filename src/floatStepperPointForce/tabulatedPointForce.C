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

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "tabulatedPointForce.H"
#include "addToRunTimeSelectionTable.H"
#include "floaterMotion.H"
#include "Time.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace floaterMotionRestraints
{
    defineTypeNameAndDebug(tabulatedPointForce, 0);

    addToRunTimeSelectionTable
    (
        floaterMotionRestraint,
        tabulatedPointForce,
        dictionary
    );
}
}


const Foam::Enum
<
    Foam::floaterMotionRestraints::tabulatedPointForce::frameType
>
Foam::floaterMotionRestraints::tabulatedPointForce::frameTypeNames
({
    { frameType::GLOBAL, "global" },
    { frameType::BODY, "body" },
});


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::floaterMotionRestraints::tabulatedPointForce::tabulatedPointForce
(
    const word& name,
    const dictionary& rBMRDict
)
:
    floaterMotionRestraint(name, rBMRDict),
    refAttachmentPt_(Zero),
    frame_(frameType::GLOBAL),
    force_(nullptr),
    report_(true)
{
    read(rBMRDict);
}


Foam::floaterMotionRestraints::tabulatedPointForce::tabulatedPointForce
(
    const tabulatedPointForce& rhs
)
:
    floaterMotionRestraint(rhs),
    refAttachmentPt_(rhs.refAttachmentPt_),
    frame_(rhs.frame_),
    force_(rhs.force_.clone()),
    report_(rhs.report_)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::floaterMotionRestraints::tabulatedPointForce::restrain
(
    const floaterMotion& motion,
    vector& restraintPosition,
    vector& restraintForce,
    vector& restraintMoment
) const
{
    const scalar t = motion.time().value();

    // Current position of the point: follows body translation and rotation
    restraintPosition = motion.transform(refAttachmentPt_);

    restraintForce = force_->value(t);

    if (frame_ == frameType::BODY)
    {
        // Same rotation as applied to the point (relative to the initial
        // orientation of the body)
        restraintForce =
            motion.orientation() & (motion.initialQ().T() & restraintForce);
    }

    // The moment of the force about the centre of rotation is added by
    // floaterMotion::applyRestraints()
    restraintMoment = Zero;

    if (report_)
    {
        Info<< "tabulatedPointForce " << name_
            << " time " << t
            << " point " << restraintPosition
            << " force " << restraintForce
            << " moment "
            << ((restraintPosition - motion.centreOfRotation())
              ^ restraintForce)
            << endl;
    }
}


bool Foam::floaterMotionRestraints::tabulatedPointForce::read
(
    const dictionary& rBMRDict
)
{
    floaterMotionRestraint::read(rBMRDict);

    rBMRCoeffs_.readEntry("refAttachmentPt", refAttachmentPt_);

    frame_ = frameTypeNames.getOrDefault
    (
        "forceFrame",
        rBMRCoeffs_,
        frameType::GLOBAL
    );

    // Read here, not at the first time step, so that a missing or wrong
    // force file stops the run at start-up
    force_ = Function1<vector>::New("force", rBMRCoeffs_);

    report_ = rBMRCoeffs_.getOrDefault<bool>("report", true);

    return true;
}


void Foam::floaterMotionRestraints::tabulatedPointForce::write
(
    Ostream& os
) const
{
    os.writeEntry("refAttachmentPt", refAttachmentPt_);
    os.writeEntry("forceFrame", frameTypeNames[frame_]);
    force_->writeData(os);
    os.writeEntry("report", report_);
}


// ************************************************************************* //
