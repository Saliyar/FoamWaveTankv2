/*---------------------------------------------------------------------------*\
Class
    Foam::swenseIncident

Description
    Blended incident (wave) fields for the SWENSE solver.

    Momentum blend of the water and air incident fields with the incident
    volume fraction alphaI (momentum_swense_Rev1, Definition 1 and Section
    12.1), gamma = alphaI limited to [0, 1]:

        rhoI = gamma rhoW + (1 - gamma) rhoA
        mI   = gamma rhoW UW + (1 - gamma) rhoA UA
        UInc = mI/rhoI
        pInc = gamma pW + (1 - gamma) pA              [output only]

    Faces: a_f = linear face value of gamma, W_f = a_f rhoW/rhoI_f,
        UfInc = W_f UW + (1 - W_f) UA                 [raw, not projected]

    alphaI is advected by the solver. blendWeight() gives its initial value,
    the relaxation target and the farfield boundary value:
        clamp(0.5 - (z - eta)/delta, 0, 1)

    Water (alphaI = 1 region), Grid2Grid, in the wave frame:
        UW = U_grid2grid(x, t)
        pW = rho_w (pExcess(x, t) - g_mag z_w)        [hydrostatic included]
    Air (alphaI = 0 region), Air2Air:
        UA = R^T U_air(x_w, y_w, z - seaLevel)
        pA = p_air(x_w, y_w, z - seaLevel) - rho_a g z_w   [hydrostatic]

    Wave frame (Grid2Grid convention, from Grid2GridCoeffs):
        x_w = R(theta) (x - referencePosition),  R(theta) = [c -s; s c]
    The Air2Air time is the Grid2Grid time t + referenceTime.

    The water value is evaluated only where gamma > 0 (a_f > 0 on faces) and
    the air value only where gamma < 1 (a_f < 1).

    Blending thickness delta is read from waveProperties (blendThickness,
    default 0.024 m).

SourceFiles
    swenseIncident.C

\*---------------------------------------------------------------------------*/

#ifndef swenseIncident_H
#define swenseIncident_H

#include <vector>
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "autoPtr.H"
#include "externalWaveForcing.H"
#include "Air2AirWrapper.H"
#include "surfaceInterpolate.H"
#include "fvc.H"
#include "Grid2Grid.H"
#include "swenseRamp.H"
#include "swenseHeightRampForcing.H"
#include "PtrList.H"
#include <fstream>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class swenseIncident Declaration
\*---------------------------------------------------------------------------*/

class swenseIncident
{
    // Private data

        const fvMesh& mesh_;

        //- Grid2Grid external wave forcing (registered in the mesh database)
        const waveTheories::externalWaveForcing& ext_;

        //- Air2Air solver (optional, required for air values)
        autoPtr<Air2AirWrapper> air_;

        //- Wave frame from Grid2GridCoeffs (same frame as the Grid2Grid solver)
        const vector refPos_;
        const scalar theta_;
        const scalar refTime_;

        //- cos and sin of theta_ (toWave, toMesh)
        const scalar cth_, sth_;

        //- Mean water level and water density
        const scalar seaLevel_;
        const scalar rhoWater_;

        //- Start-up ramp time (rampTsoft, 0 = none) and the simulation time
        //  of the last update (the Air2Air time is shifted by referenceTime)
        const scalar Tsoft_;
        scalar tNow_;

        //- Start-up ramp factor f(t) of all incident values
        scalar ramp(const scalar t) const;

        //- Last ramp(t) argument and value (one evaluation per time)
        mutable scalar rampT_{-1e300}, rampF_{0};

        //- Diagnostics of blend() (drift and gap lines) on or off
        mutable bool log_{true};

        //- Blending thickness delta (m)
        const scalar delta_;

        //- Air velocity handed to the blend (airFill in waveProperties):
        //  air2air (default, unchanged), water, or layer (smoothstep between
        //  the water and Air2Air velocity over zeta = z - eta in
        //  [matchStart, matchEnd] m)
        const word airFill_;

        //- incidentPressureContinuous (waveProperties: off (default), air, water; true = air). air: the air-side
        //  incident pressure starts from the water-side pressure at the incident surface,
        //  p_A = p_W(x, eta) - rho_a g (z - eta). water: see waterPContinuous. Either way pInc has no
        //  jump [p] = p_W - p_A on the surface (momentum_swense_Rev1 Section 8: the pressure residual of the blend
        //  is the pressure jump of the wave model). pInc enters the solve only where lam_f < 1 and the output p.
        const word pContinuous_;

        //- Air-side pressure of the switch above at point ip (raw value returned when the switch is off)
        scalar airPContinuous(const label ip, const scalar pRaw) const;

        //- Water-side pressure at point ip. incidentPressureContinuous water: the water-side pressure is shifted in
        //  each column by the jump at the surface, p_W - [p_W(x, eta) + rho_a g eta], so that it meets the air
        //  hydrostatic pressure on the surface; the air side is unchanged.
        scalar waterPContinuous(const label ip, const scalar t) const;
        const scalar matchStart_;
        const scalar matchEnd_;

        //- Guard distance d_g = max(delta, 3 dz), dz = cell height at the
        //  interface (document Rev4, 16.3 rule 5)
        scalar guard_;

        // Point tables (see buildPointTables)
        pointField pts_;
        label offCb_, offCf_, offCfb_;
        labelList etaIdx_;          // per flat point: row of its distinct (x, y)
        pointField etaPts_;         // per row: (x, y, 0)
        scalarField etaVal_;        // per row: eta at time etaTime_
        scalar etaTime_;
        labelList airIx_, airIy_, airIz_;   // per flat point: Air2Air table rows

        //- [option A] Grid2Grid wrapper (null unless the external forcing is Grid2Grid)
        const waveTheories::Grid2Grid* g2g_;

        //- [option A] Grid2Grid values at all flat points for the current step
        bool fastEval_;
        scalarField etaPt_;
        mutable scalarField pExPt_;
        //- One flat point per distinct (x, y) row, to read eta of the row
        labelList rowPt_;
        mutable vectorField UPt_;

        //- Air density (Air2Air pressure is linear in it; hydrostatic -rho_a g z)
        const scalar rhoAir_;

        //- Gravity magnitude
        const scalar magG_;

        //- Blended incident fields
        volVectorField UInc_;
        volScalarField pInc_;
        surfaceVectorField UfInc_;

        //- [rampMode height] the height-ramped forcing (null otherwise).
        //  Air2Air (source theory) per level of the forcing: a level is
        //  built from its theory when it becomes active and freed when it is
        //  no longer one of the two neighbours; air values are interpolated
        //  with the weights of the water side (levels airI0_, airI1_, weights
        //  airW0_, airW1_ of the last evaluate(); index < 0: weight 0)
        const swenseHeightRampForcing* hr_;

        // Incident flux from the stream function (waveProperties streamFlux, default off; swenseStreamFlux.C).
        // Water: psi = int u dz from the bottom on a small x-z grid in the wave frame, whose points are appended
        // to pts_; air: psi of the Air2Air modes, joined to the water value at the surface z = eta(x, t)
        bool streamFlux_;
        scalar sfDx_, sfDz_, sfBand_;       // grid spacing; half height of the overlap band about the sea level
        label offPsi_;
        label sfI0_, sfNx_, sfNzW_, sfNzA_;
        scalar sfZb_, sfZa_;
        labelList sfIx_, sfIzW_, sfIzA_;    // per mesh point: first stencil node in x, z (water), z (air)
        scalarList sfWx_, sfWzW_, sfWzA_;   // per mesh point: 4 Lagrange weights each
        labelList sfFacePt_, sfFaceStart_;  // per face: its points and the weights of psi in the flux
        scalarList sfFaceW_;
        mutable scalarList sfPsiA_;

        // streamFluxFast (waveProperties, default off): the wave models are evaluated at the nodes of the x-z grid
        // only; the values at the cell and boundary face centres are 4 x 4 Lagrange interpolations of them. No face
        // velocity UfInc (the flux comes from psi).
        bool sfFast_;
        pointField sfPts_;                  // water nodes
        labelList sfAirIx_, sfAirIy_, sfAirIz_;     // Air2Air table rows of the air nodes
        scalarField sfEtaG_, sfPExG_;       // Grid2Grid values at the water nodes
        vectorField sfUG_;
        labelList sfPIx_;                   // per flat point: first x node and weights
        scalarList sfPWx_;
        mutable scalarField pAPt_;
        mutable boolList sfHaveW_, sfHaveA_;  // point values of this time found (pointWater, pointAir)
        vectorField sfUA_;                  // Air2Air velocity and pressure at the air nodes
        scalarField sfPA_;
        scalarField pExSPt_;         // per flat point: pExcess on the surface, Air2Air pressure
        mutable vectorField UAPt_;                  // per flat point: Air2Air velocity, wave frame

        // streamFluxTable (waveProperties, default off): the Grid2Grid values of the grid nodes at every HOS record up to
        // endTime are computed once at the start, shared over the processors, and written to waveTable/part_<rank>.
        // Each step reads the six records of the Grid2Grid time window and applies its time spline; Grid2Grid itself
        // is not updated any more.
        bool sfTable_{false};
        label tabI0_, tabNx_, tabN_, tabPer_;   // first x node, x nodes, records, records per processor
        scalar tabDt_;
        autoPtr<std::ifstream> tabIn_;
        label tabPart_{-1};
        labelList tabIdx_;                  // record held in each of the six slots
        List<scalarList> tabVal_;
        void buildTable();
        const scalarList& tableRecord(const label r);

        // eta of the last evaluate() at any point, from the grid columns
        scalar etaGrid(const point& p) const;

        void setupFast();
        void pointWater(const label ip) const;
        void pointAir(const label ip) const;
        void evaluateFast(const scalar t);

        // Last result of exactAlpha() and its time (static mesh only)
        mutable autoPtr<volScalarField> exactA_;
        mutable scalar exactT_{-1e300};

        void buildStreamGrid(std::vector<point>& pts);

        //- Interpolation of the mesh points and edge weights of the faces (streamPoints), of the cell and boundary face
        //  centres (streamCentres) on the x-z grid, for the current mesh
        void streamPoints();
        void streamCentres();
        dictionary a2aDict_;
        PtrList<Air2AirWrapper> airLev_;
        label airI0_, airI1_;
        scalar airW0_, airW1_;

    // Private member functions

        //- [rampMode height] build the Air2Air of level i from its theory
        //  and its tables for the current points
        void makeAirLevel(const label i);

        //- Air2Air tables of one wrapper for the current points
        void airTables(Air2AirWrapper& a);

        //- Rotation from the mesh frame to the wave frame (about z)
        vector toWave(const vector& x) const;

        //- Rotation from the wave frame back to the mesh frame (about z)
        vector toMesh(const vector& u) const;

        //- Water velocity and pressure (mesh frame)
        vector waterU(const point& x, const scalar t) const;
        scalar waterP(const point& x, const scalar t) const;

        //- Air velocity (mesh frame) and pressure at flat point ip, from the
        //  Air2Air tables (one evaluation for both)
        vector airUP(const label ip, scalar& p) const;

        //- Air velocity handed to the blend at flat point ip, from the Air2Air
        //  velocity UAir of airUP (returned unchanged for airFill air2air)
        vector airVelocity
        (
            const label ip,
            const scalar t,
            const vector& UAir
        ) const;

        //- Water velocity and absolute water pressure at flat point ip (the
        //  per-step Grid2Grid values when they are current)
        vector waterUAt(const label ip, const scalar t) const;
        scalar waterPAt(const label ip, const scalar t) const;

        //- Log only: count a water value used above eta + d_g or an air
        //  value used below eta - d_g
        void countDrift
        (
            const label ip,
            const scalar t,
            const bool useWater,
            const bool useAir
        ) const;

        //- Momentum blend at a cell-value point ip for the water fraction
        //  gamma (spec step 1b): u = mI/rhoI. p is the output pressure
        //  gamma pW + (1 - gamma) pA. Water only where gamma > 0, air only
        //  where gamma < 1
        void blendCell
        (
            const label ip,
            const scalar t,
            const scalar gamma,
            vector& u,
            scalar& p
        ) const;

        //- Raw face velocity at a face point ip for the face fraction af
        //  (spec step 1c): W_f uW + (1 - W_f) uA
        vector blendFace
        (
            const label ip,
            const scalar t,
            const scalar af
        ) const;

        //- Grid2Grid eta at flat point ip: the per-step value when it is
        //  current for time t, otherwise evaluated here
        scalar etaAt(const label ip, const scalar t) const;

        //- Point tables of the mesh: flat order cells, boundary cells, faces,
        //  boundary faces (the order of the update loops), distinct (x, y) for
        //  eta and distinct x, y, z for the Air2Air tables
        void buildPointTables();

        //- True if a cell or face centre differs from the stored point list
        bool centresMoved() const;

        //- Disallow default bitwise copy
        swenseIncident(const swenseIncident&);
        void operator=(const swenseIncident&);


public:

    // Static Member Functions

        //- Blend weight of the water incident field for a height zRel above
        //  the free surface (zRel = z - eta): 1 deep in water, 0 in air
        static scalar blendWeight(const scalar zRel, const scalar delta);

        //- Blending thickness from waveProperties (default 0.024 m)
        static scalar blendThickness(const objectRegistry& db);

        //- Cell height at the interface: largest spacing of the cell-centre
        //  z levels with |z| < 0.1 m
        static scalar interfaceCellHeight(const fvMesh& mesh);


    // Constructors

        //- Construct from mesh, the registered external wave forcing, and the
        //  water and air densities. Reads Grid2GridCoeffs and the optional
        //  Air2Air block of farfieldCoeffs from waveProperties. The Air2Air
        //  rhoAir must equal the air density.
        swenseIncident
        (
            const fvMesh& mesh,
            const waveTheories::externalWaveForcing& ext,
            const dimensionedScalar& rhoWater,
            const dimensionedScalar& rhoAir
        );


    // Member Functions

        //- HOS target alphaH = clamp(0.5 - (z - eta)/delta, 0, 1) at cell
        //  centres for time t (relaxation target, initial alphaI)
        volScalarField blendAlpha(const scalar t) const;

        //- Evaluate the water and air wave models for time t (no blending).
        //  Call once per time step before blendAlpha() and blend()
        void evaluate(const scalar t);

        bool streamFlux() const { return streamFlux_; }

        bool streamFluxFast() const { return sfFast_; }

        // True if Grid2Grid needs no update per step
        bool tableOn() const { return sfTable_; }

        // Volume flux of the incident field at the time of evaluate(), divergence-free to round-off in every cell
        // alphaI: the points of wet cells take the water value (see swenseStreamFlux.C)
        void streamFlux(surfaceScalarField& phiI, const volScalarField& alphaI) const;

        //- Momentum blend of the incident fields at the time of the last
        //  evaluate(), with the incident volume fraction alphaI (spec steps
        //  1b and 1c): UInc = mI/rhoI in the cells, the raw face velocity
        //  UfInc with the linear face value of alphaI, and pInc for output
        void blend(const volScalarField& alphaI);

        //- Exact wetted volume fraction below the ramped incident surface at
        //  time t: cells cut on their current points (swenseSurface, the
        //  routine of incidentResetInZone), boundary faces by the wetted face
        //  area. Cells whose points are all below (above) the surface are
        //  1 (0) without a cut.
        tmp<volScalarField> exactAlpha(const scalar t) const;

        //- Relaxation and initial target: exactAlpha(t) with waveProperties
        //  alphaHExact on, otherwise blendAlpha(t)
        tmp<volScalarField> targetAlpha(const scalar t) const;

        //- waveProperties alphaHExact (default off)
        static bool alphaHExact(const objectRegistry& db);

        //- Cell blend of the listed cells for the fractions gamma (clipped to
        //  [0, 1] here), at the time of the last evaluate(): u = mI/rhoI and
        //  p = gamma pW + (1 - gamma) pA, as blend() gives in those cells.
        //  Nothing is stored (incidentResetInZone).
        void blendCells
        (
            const labelUList& cells,
            const scalarField& gamma,
            vectorField& u,
            scalarField& p
        ) const;

        //- Rebuild the evaluation points from the current cell and face
        //  centres after a mesh motion (call when mesh.moving()). Only the
        //  point lists and their Grid2Grid basis change; the Grid2Grid and
        //  Air2Air objects are not modified.
        void movePoints();

        //- Drift and gap diagnostics of blend() on or off (default on)
        void setLog(const bool on) const { log_ = on; }

        //- Accessors
        const volVectorField& UInc() const { return UInc_; }
        //  Non-const access for the isoAdvector of alphaI, which holds a
        //  reference to UInc: only to make UInc relative to the mesh around
        //  its advection step, and restore it after
        volVectorField& UIncRW() { return UInc_; }
        volScalarField& pIncRW() { return pInc_; }
        const volScalarField& pInc() const { return pInc_; }
        const surfaceVectorField& UfInc() const { return UfInc_; }

        //- Side pressure split (incidentHydrostatic discrete), at the time
        //  of the last evaluate(), cells and boundary faces. Side: water
        //  where z_w < eta, air above (eta of the local HOS surface):
        //    pHyd = rho_side g (eta - z_w)            (analytic hydrostatic)
        //    pDyn = p_side - pHyd                     (p_side = waterP or the
        //                                              Air2Air pressure)
        void sidePressure(volScalarField& pHyd, volScalarField& pDyn) const;

        //- Surface rows (x, y, 0) and Grid2Grid eta of row r at time t
        const pointField& etaPts() const { return etaPts_; }
        scalar etaRow(const label r, const scalar t) const { return etaAt(rowPt_[r], t); }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
