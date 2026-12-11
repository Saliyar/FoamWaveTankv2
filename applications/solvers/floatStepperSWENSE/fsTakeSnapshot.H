// Snapshot of the level-n state, before any field, mesh or body change of
// the step (spec item 2). Fields with an old-time level store it now.
snapVS.take();
snapVV.take();
snapSS.take();
snapSV.take();

snapContErr = cumulativeContErr;
snapGamgForward = fsGamgFlag::flag();
snapPsiPrev = psiPrev;
snapPsiPrevDt = psiPrevDt;
snapResetTotal = exactResetTotal;
snapResetClipTotal = exactResetClipTotal;

// Reconstruction state of the fluxinatorVoF advectors (interface cells, normals, RDF)
FS_ADV_SAVE

snapPoints = mesh.points();
snapV = mesh.V().field();

// Mesh flux for checkReset: the first access of mesh.phi() in a new time
// index sets the current mesh flux to zero and stores the level-n flux as
// its old-time value (OpenFOAM fvMeshGeometry.C:428-431; waveIsoFoamSWENSE
// stores the same old-time value at the first mesh.update). The reset sets
// mesh.phi() to that old-time value (FloatStepper reset.H:13), so the check
// compares with it.
snapHasMeshPhi = mesh.dynamic() && mesh.moving();
if (snapHasMeshPhi)
{
    snapMeshPhi = mesh.phi().oldTime().primitiveField();
}
