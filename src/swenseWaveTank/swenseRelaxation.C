/*---------------------------------------------------------------------------*\
\*---------------------------------------------------------------------------*/

#include "swenseRelaxation.H"
#include "patchWave.H"
#include "polyPatchID.H"

// * * * * * * * * * * * * * * * * * * * * * * * * Constructors * * * * * * * * //

Foam::swenseRelaxation::swenseRelaxation
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    w_
    (
        IOobject("swenseWeight", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("swenseWeight", dimless, 0.0)
    ),
    dict_(dict),
    updateTol_(dict.lookupOrDefault<scalar>("updateTolerance", -1))
{
    update();
}


// * * * * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * //

void Foam::swenseRelaxation::update()
{
    const wordList patchNames(dict_.lookup("farfieldPatchNames"));
    const scalarList farDist(dict_.lookup("farfieldDistances"));
    const scalarList blendDist(dict_.lookup("blendingDistances"));
    const scalar spatialExp
    (
        dict_.lookupOrDefault<scalar>("spatialExponent", 3.5)
    );

    if (patchNames.size() != farDist.size() || farDist.size() != blendDist.size())
    {
        FatalErrorInFunction
            << "farfieldPatchNames, farfieldDistances and blendingDistances "
            << "must have the same size" << exit(FatalError);
    }

    const vectorField& C = mesh_.C().primitiveField();

    if (updateTol_ > 0 && Cprev_.size() == C.size())
    {
        const scalar margin = 0.05;
        bool keep = true;

        forAll(C, celli)
        {
            const scalar dC = mag(C[celli] - Cprev_[celli]);

            if (dC > margin || (edgeDist_[celli] < margin && dC > updateTol_))
            {
                keep = false;
                break;
            }
        }

        if (returnReduceAnd(keep))
        {
            return;
        }
    }

    scalarField s(mesh_.nCells(), 0.0);
    scalarField edge(mesh_.nCells(), GREAT);

    forAll(patchNames, patchI)
    {
        const label patchID =
            mesh_.boundaryMesh().findPatchID(patchNames[patchI]);

        if (patchID < 0)
        {
            FatalErrorInFunction
                << "Cannot find patch " << patchNames[patchI] << nl
                << "Available patch names: " << mesh_.boundaryMesh().names()
                << exit(FatalError);
        }

        labelHashSet patchIDs;
        patchIDs.insert(patchID);

        // Distance of each cell from this patch (not corrected at walls),
        // on the current mesh: the zones follow the cells when the mesh moves
        patchWave waveDistance(mesh_, patchIDs, false);
        const scalarField& d = waveDistance.distance();

        const scalar Dff = farDist[patchI];
        const scalar b = blendDist[patchI];

        forAll(s, celli)
        {
            edge[celli] = min(edge[celli], d[celli] - Dff);

            // main: 1 in the farfield away from the blend band
            const scalar main = pos((Dff - b) - d[celli]);

            // blend: 1 in the band, then linear
            const scalar blend = pos(Dff - d[celli])*(1.0 - main);

            const scalar scaled =
                blend*(1.0 - (blend*d[celli] - (Dff - b))/b);

            s[celli] = max(s[celli], main + scaled);
        }
    }

    forAll(s, celli)
    {
        w_[celli] =
            (Foam::exp(Foam::pow(s[celli], spatialExp)) - 1.0)
           /(Foam::exp(1.0) - 1.0);
    }

    if (updateTol_ > 0)
    {
        Cprev_ = C;
        edgeDist_ = edge;
    }
}

// ************************************************************************* //
