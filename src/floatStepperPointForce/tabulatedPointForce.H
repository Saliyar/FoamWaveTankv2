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

Class
    Foam::floaterMotionRestraints::tabulatedPointForce

Description
    Time-dependent force applied at a point fixed to the moving body, for
    example a rotor thrust at hub height.

    The force is a Function1<vector>, so it can be a constant, an inline
    table, a tableFile or a csvFile. Tables are interpolated linearly to the
    flow time. Outside the table the first/last value is held, unless
    outOfBounds is set in the Function1 coefficients.

    The point follows the translation and rotation of the body. The moment
    (point - centreOfRotation) ^ force is added by floaterMotion.

    FloatStepper evaluates the restraints once per time step, at the new time
    and at the body position of its zero-acceleration step. The same class for
    sixDoFRigidBodyMotion (waveFoam, waveIsoFoam) is in src/sixDoFPointForce.

Usage
    \verbatim
    hubThrust
    {
        floaterMotionRestraint tabulatedPointForce;

        // Point at the initial (reference) position of the body [m]
        refAttachmentPt (0 0 0.5);

        // global : force components in fixed global axes (default)
        // body   : force components rotate with the body
        forceFrame      global;

        force           csvFile;
        forceCoeffs
        {
            file             "<case>/constant/hubForce.csv";
            nHeaderLine      1;
            refColumn        0;
            componentColumns (1 2 3);
            separator        ",";
            mergeSeparators  no;
        }

        // Print time, point, force and moment at every step (default yes)
        report          yes;
    }
    \endverbatim

SourceFiles
    tabulatedPointForce.C

\*---------------------------------------------------------------------------*/

#ifndef tabulatedPointForce_H
#define tabulatedPointForce_H

#include "floaterMotionRestraint.H"
#include "point.H"
#include "Function1.H"
#include "Enum.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace floaterMotionRestraints
{

/*---------------------------------------------------------------------------*\
                     Class tabulatedPointForce Declaration
\*---------------------------------------------------------------------------*/

class tabulatedPointForce
:
    public floaterMotionRestraint
{
public:

    //- Axes in which the force components are given
    enum class frameType { GLOBAL, BODY };

    static const Enum<frameType> frameTypeNames;


private:

    // Private Data

        //- Point of application at the reference position of the body
        point refAttachmentPt_;

        //- Axes of the force components
        frameType frame_;

        //- Force as function of time [N]
        autoPtr<Function1<vector>> force_;

        //- Print time, point, force and moment at every step
        bool report_;


public:

    //- Runtime type information
    TypeName("tabulatedPointForce");


    // Constructors

        //- Construct from components
        tabulatedPointForce
        (
            const word& name,
            const dictionary& rBMRDict
        );

        //- Copy construct
        tabulatedPointForce(const tabulatedPointForce& rhs);

        //- Construct and return a clone
        virtual autoPtr<floaterMotionRestraint> clone() const
        {
            return autoPtr<floaterMotionRestraint>
            (
                new tabulatedPointForce(*this)
            );
        }


    //- Destructor
    virtual ~tabulatedPointForce() = default;


    // Member Functions

        //- Calculate the restraint position, force and moment.
        //  Global reference frame vectors.
        virtual void restrain
        (
            const floaterMotion& motion,
            vector& restraintPosition,
            vector& restraintForce,
            vector& restraintMoment
        ) const;

        //- Update properties from given dictionary
        virtual bool read(const dictionary& rBMRDict);

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace floaterMotionRestraints
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
