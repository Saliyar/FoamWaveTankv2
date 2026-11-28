// The gravity force -gh_f snGrad(rho) at the faces (built with
// FLUXINATOR_GRAVITY): that of the selected gravity model, or the standard
// one of waveIsoFoam without interfaceForces.gravity (createGravityModel.H).
const surfaceScalarField gravityF
(
    "gravityF",
    gravity ? gravity->force() : -ghf*fvc::snGrad(rho)
);
