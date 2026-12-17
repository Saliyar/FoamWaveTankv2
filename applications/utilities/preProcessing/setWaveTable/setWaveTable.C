/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Part of FoamWaveTankv2
     \\/     M anipulation  |
-------------------------------------------------------------------------------
Application
    setWaveTable

Description
    Builds the stored wave table of a case before the solver starts, or
    reports that a matching table is already there. Run it after
    setWaveParameters (and after decomposePar for a parallel run, with the
    same number of processors or any other number).

    The tables are built by the wave objects themselves when they are
    created, so this tool loads the mesh as the solver does (a moving mesh
    when constant/dynamicMeshDict is there), creates the same wave objects
    and stops:

      - SWENSE, direct flux method (waveProperties: streamFlux,
        streamFluxFast and streamFluxTable true): swenseIncident builds or
        reuses case/waveTable.
      - Conventional (externalForcing Grid2GridTable): the Grid2GridTable
        forcing builds or reuses case/waveTable.

    A table matches when its key (wave grid, mesh x-range, reference,
    record step, size of constant/modes_HOS_SWENSE.dat) is the same and it
    holds the records up to endTime. Otherwise it is built again. A
    symbolic link waveTable to the table of another case is used when its
    key matches.

    Usage
        setWaveTable
        mpirun -np N setWaveTable -parallel

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "OSspecific.H"
#include <fstream>
#include <string>
#include "externalWaveForcing.H"
#include "swenseHeightRampForcing.H"
#include "swenseIncident.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Build the wave table of the direct flux method (SWENSE) or of"
        " Grid2GridTable (conventional), or reuse a matching one"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "readGravitationalAcceleration.H"
    #include "readWaveProperties.H"

    const fileName dir(runTime.globalPath()/"waveTable");
    const bool swense =
        waveProperties.getOrDefault<bool>("streamFlux", false)
     && waveProperties.getOrDefault<bool>("streamFluxFast", false)
     && waveProperties.getOrDefault<bool>("streamFluxTable", false);
    const word forcing =
        waveProperties.getOrDefault<word>("externalForcing", word::null);

    Info<< nl << "setWaveTable: case " << runTime.globalPath() << nl
        << "    mesh " << (mesh.dynamic() ? "moving" : "static")
        << ", start time " << runTime.timeName()
        << ", end time " << runTime.endTime().value() << nl;
    if (Foam::type(dir, false) == fileName::SYMLINK)
    {
        Info<< "    waveTable is a link to " << readLink(dir) << nl;
    }
    Info<< endl;

    if (swense)
    {
        Info<< "setWaveTable: SWENSE direct flux table" << endl;

        IOdictionary transportProperties
        (
            IOobject
            (
                "transportProperties", runTime.constant(), mesh,
                IOobject::MUST_READ, IOobject::NO_WRITE, false
            )
        );
        const wordList phases(transportProperties.get<wordList>("phases"));
        const dimensionedScalar rho1
        (
            "rho", dimDensity, transportProperties.subDict(phases[0])
        );
        const dimensionedScalar rho2
        (
            "rho", dimDensity, transportProperties.subDict(phases[1])
        );

        autoPtr<waveTheories::externalWaveForcing> externalWave
        (
            swenseHeightRampForcing::newForcing(runTime, mesh)
        );
        swenseIncident incident(mesh, externalWave(), rho1, rho2);

        if (!incident.tableOn())
        {
            FatalErrorInFunction
                << "the incident wave did not set up a table" << exit(FatalError);
        }
    }
    else if (forcing == "Grid2GridTable")
    {
        Info<< "setWaveTable: conventional Grid2GridTable" << endl;

        autoPtr<waveTheories::externalWaveForcing> externalWave
        (
            waveTheories::externalWaveForcing::New
            (
                IOobject
                (
                    "externalWaveForcing", runTime.constant(), mesh,
                    IOobject::NO_READ, IOobject::NO_WRITE
                ),
                runTime,
                mesh
            )
        );
    }
    else
    {
        Info<< "setWaveTable: this case uses no wave table (externalForcing "
            << forcing << ", streamFluxTable off). Nothing to do." << endl;
        Info<< "End" << endl;
        return 0;
    }

    // Records of the table
    if (Pstream::master())
    {
        label n = 0;
        std::ifstream is(dir/"header");
        std::string l;
        if (is.good() && std::getline(is, l)) is >> n;
        Info<< nl << "setWaveTable: " << dir << " holds " << n
            << " records" << endl;
    }

    Info<< "End" << endl;
    return 0;
}
