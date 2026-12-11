/*---------------------------------------------------------------------------*\
Class
    Foam::swenseBodyVelocityFvPatchVectorField
Description
    Velocity boundary condition for a body in the SWENSE solver (fixed value).
    Uc = Uwall - UInc on the patch, with Uwall the wall velocity as
    movingWallVelocity builds it (zero on a static mesh), so that the total
    velocity U = Uc + UInc is the wall velocity. UInc is the registered
    incident velocity field of the SWENSE solver, evaluated on the patch.

    Optional entry exactWallFlux (default off). When on, the normal part of
    Uc is replaced by (meshPhi - phiInc)/|Sf| with the registered incident
    flux phiInc, so that phiComp + phiInc = meshPhi on the patch exactly (no
    flux through the body relative to its motion). The tangential part is
    unchanged. Off, the relative wall flux is (UfInc - UInc).Sf, the normal
    part of the incident projection correction of the wall cell.

    Optional entry bodyState (word, default empty: off). When set, the wall
    velocity is the rigid-body velocity of the body state published by the
    solver as the registered uniformDimensionedVectorFields <bodyState>_v,
    <bodyState>_omega and <bodyState>_CoR: Uwall = v + omega^(Cf - CoR),
    normal and tangential, and Uc = Uwall - UInc. This is the wall velocity
    of FloatStepper's floaterVelocity with slip off (FloatStepper
    floaterVelocityFvPatchVectorField.C:179-229, Johan Roenby, GPL v3,
    commit 70bc473), so that U = Uc + UInc is that wall velocity. It takes
    precedence over exactWallFlux.

SourceFiles
    swenseBodyVelocityFvPatchVectorField.C
\*---------------------------------------------------------------------------*/

#ifndef swenseBodyVelocityFvPatchVectorField_H
#define swenseBodyVelocityFvPatchVectorField_H

#include "fixedValueFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
          Class swenseBodyVelocityFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class swenseBodyVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{
    // Private data

        //- Normal part from meshPhi - phiInc (default off)
        Switch exactWallFlux_;

        //- Name of the published body state (default empty: off)
        word bodyState_;


public:

    //- Runtime type information
    TypeName("swenseBodyVelocity");


    // Access

        //- Name of the published body state (empty: option off)
        const word& bodyState() const noexcept
        {
            return bodyState_;
        }


    // Constructors

        //- Construct from patch and internal field
        swenseBodyVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        swenseBodyVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping the given patch field onto a new patch
        swenseBodyVelocityFvPatchVectorField
        (
            const swenseBodyVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        swenseBodyVelocityFvPatchVectorField
        (
            const swenseBodyVelocityFvPatchVectorField&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchVectorField> clone() const
        {
            return tmp<fvPatchVectorField>
            (
                new swenseBodyVelocityFvPatchVectorField(*this)
            );
        }

        //- Construct as copy setting internal field reference
        swenseBodyVelocityFvPatchVectorField
        (
            const swenseBodyVelocityFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new swenseBodyVelocityFvPatchVectorField(*this, iF)
            );
        }


    // Member functions

        //- Update the coefficients: value = Uwall - UInc on the patch
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
