/*---------------------------------------------------------------------------*\
Class
    Foam::waveTheories::Grid2GridTable

Description
    Grid2Grid (HOS) wave with the wave table of waveIsoFoamSWENSE
    (streamFluxTable), for the conventional solver. eta, U and the excess
    pressure are stored once at the start on an x-z grid for every HOS record
    (<case>/waveTable) and read back with the cubic B-spline in time of
    Grid2Grid (six records) and 4x4 Lagrange interpolation in space. Grid2Grid
    then no longer rebuilds its splines over the whole HOS tank at each record.

    constant/waveProperties:  externalForcing Grid2GridTable;
    the settings are read from Grid2GridCoeffs; optional there: tableDx,
    tableDz (0.05 m), tableBand (0.5 m, height of the grid above the sea level).
    Long-crested waves without ramp (Tsoft 0) only.
\*---------------------------------------------------------------------------*/
#ifndef Grid2GridTable_H
#define Grid2GridTable_H

#include "Grid2Grid.H"
#include <fstream>
#include <memory>

namespace Foam
{
namespace waveTheories
{

class Grid2GridTable
:
    public Grid2Grid
{
    scalar dx_, dz_, band_, zb_, dt_;
    label i0_, nx_, nz_, tabI0_, tabNx_, tabN_, nRec_, per_;

    mutable scalar tNow_;
    mutable scalarField eta_, ux_, uz_, p_;
    mutable labelList idx_;
    mutable List<scalarList> val_;
    mutable label part_;
    mutable std::unique_ptr<std::ifstream> in_;

    void readHeader();
    void build();
    const scalarList& record(const label r) const;
    void update(const scalar t) const;
    void weights(const point& x, label& ix, label& iz, scalar* wx, scalar* wz) const;

public:

    TypeName("Grid2GridTable");

    Grid2GridTable(IOobject io, Time& rT, const fvMesh& mesh);

    virtual void step() {}
    virtual scalar eta(const point&, const scalar&) const;
    virtual vector U(const point&, const scalar&) const;
    virtual scalar pExcess(const point&, const scalar&) const;
};

}
}
#endif
