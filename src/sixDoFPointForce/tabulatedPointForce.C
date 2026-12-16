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
#include "sixDoFRigidBodyMotion.H"
#include "Time.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace sixDoFRigidBodyMotionRestraints
{
    defineTypeNameAndDebug(tabulatedPointForce, 0);

    addToRunTimeSelectionTable
    (
        sixDoFRigidBodyMotionRestraint,
        tabulatedPointForce,
        dictionary
    );
}
}


const Foam::Enum
<
    Foam::sixDoFRigidBodyMotionRestraints::tabulatedPointForce::frameType
>
Foam::sixDoFRigidBodyMotionRestraints::tabulatedPointForce::frameTypeNames
({
    { frameType::GLOBAL, "global" },
    { frameType::BODY, "body" },
});


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sixDoFRigidBodyMotionRestraints::tabulatedPointForce::tabulatedPointForce
(
    const word& name,
    const dictionary& sDoFRBMRDict
)
:
    sixDoFRigidBodyMotionRestraint(name, sDoFRBMRDict),
    refAttachmentPt_(Zero),
    frame_(frameType::GLOBAL),
    force_(nullptr)
{
    read(sDoFRBMRDict);
}


Foam::sixDoFRigidBodyMotionRestraints::tabulatedPointForce::tabulatedPointForce
(
    const tabulatedPointForce& rhs
)
:
    sixDoFRigidBodyMotionRestraint(rhs),
    refAttachmentPt_(rhs.refAttachmentPt_),
    frame_(rhs.frame_),
    force_(rhs.force_.clone())
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::sixDoFRigidBodyMotionRestraints::tabulatedPointForce::restrain
(
    const sixDoFRigidBodyMotion& motion,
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
            motion.transform(point(restraintForce))
          - motion.transform(point(Zero));
    }

    // The moment of the force about the centre of rotation is added by
    // sixDoFRigidBodyMotion::applyRestraints()
    restraintMoment = Zero;

    if (motion.report())
    {
        Info<< "time " << t
            << " point " << restraintPosition
            << " force " << restraintForce
            << " moment "
            << ((restraintPosition - motion.centreOfRotation())
              ^ restraintForce)
            << endl;
    }
}


bool Foam::sixDoFRigidBodyMotionRestraints::tabulatedPointForce::read
(
    const dictionary& sDoFRBMRDict
)
{
    sixDoFRigidBodyMotionRestraint::read(sDoFRBMRDict);

    sDoFRBMRCoeffs_.readEntry("refAttachmentPt", refAttachmentPt_);

    frame_ = frameTypeNames.getOrDefault
    (
        "forceFrame",
        sDoFRBMRCoeffs_,
        frameType::GLOBAL
    );

    // Read here, not at the first time step, so that a missing or wrong
    // force file stops the run at start-up
    force_ = Function1<vector>::New("force", sDoFRBMRCoeffs_);

    return true;
}


void Foam::sixDoFRigidBodyMotionRestraints::tabulatedPointForce::write
(
    Ostream& os
) const
{
    os.writeEntry("refAttachmentPt", refAttachmentPt_);
    os.writeEntry("forceFrame", frameTypeNames[frame_]);
    force_->writeData(os);
}


// ************************************************************************* //
