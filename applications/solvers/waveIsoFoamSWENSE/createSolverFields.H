// isoAdvector-specific fields and controls for the alpha step
#include "alphaControls.H"

#ifdef FLUXINATOR_GRAVITY

// Built with fluxinator: interfaceForces.gravity in system/fvSchemes switches
// both advectors to the isoAdvector of fluxinatorVoF and selects the gravity
// model (swenseCreateGravity.H). Without the entry: the isoAdvection of
// OpenFOAM, as below.
const bool useGravityModel =
    static_cast<const fvSchemes&>(mesh)
        .subOrEmptyDict("interfaceForces").found("gravity");

// alpha1 first: its reconstruction is the one registered as
// "reconstructionScheme" (that of alphaI fails to register, as with two
// isoAdvections)
waveIsoAdvector advector
(
    alpha1, swenseNoRelFlux ? phiAbsTot : phi, U, useGravityModel
);

waveIsoAdvector advectorI
(
    alphaI, swenseNoRelFlux ? phiInc : phiIRel, incident.UInc(),
    useGravityModel
);

#include "swenseCreateGravity.H"

#else

isoAdvection advector(alpha1, swenseNoRelFlux ? phiAbsTot : phi, U);

// isoAdvector for alphaI with the incident flux (same settings as alpha1).
// phiIRel equals the projected incident flux phiInc on the static mesh
isoAdvection advectorI(alphaI, swenseNoRelFlux ? phiInc : phiIRel, incident.UInc());

#endif
