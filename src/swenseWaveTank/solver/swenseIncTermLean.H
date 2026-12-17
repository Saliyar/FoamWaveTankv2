// swenseIncTermLean (controlDict, default off): the incident term of swenseUcEqn.H,
//   I = [ddt(rho UI) + div(F UI) - visc(mu)] - lam [ddt(rhoI UI) + div(FI UI) - visc(muI)] + (lam SI - S1) UI,
//   S1 = ddt(rho) + div(F), SI = ddt(rhoI) + div(FI),
// in one pass over the faces. With S1 and SI inserted, the time part is (rho0 - lam rhoI0) V0/V (UI - UI0)/dt and the
// convection sum_f F (UI_f - UI). Same schemes: UI_f of div(rhoPhi,Uc), the surface-normal gradient of UI and the linear
// face value of mu dev2(T(grad UI)). With alpha1 = alphaI and F = FI (lam = 1) every contribution is zero bit for bit.
{
    const volVectorField& UIold = UI.oldTime();
    const volScalarField mu1(muOf(alpha1));
    const volScalarField muI(muOf(alphaI));
    const volTensorField TU("TU", dev2(T(gradUI)));
    const surfaceVectorField snUI(fvc::snGrad(UI)*mesh.magSf());
    const surfaceVectorField UIf1
    (
        fv::convectionScheme<vector>::New(mesh, rhoPhi, mesh.divScheme(convScheme))().interpolate(rhoPhi, UI)
    );
    const surfaceVectorField UIfI
    (
        fv::convectionScheme<vector>::New(mesh, rhoPhiI, mesh.divScheme(convScheme))().interpolate(rhoPhiI, UI)
    );

    vectorField& I = incTerm.primitiveFieldRef();
    I = Zero;
    const scalarField& lamC = lam.primitiveField();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const surfaceScalarField& wf = mesh.weights();
    const surfaceVectorField& Sf = mesh.Sf();

    forAll(nei, f)
    {
        const label P = own[f], N = nei[f];
        const scalar a = wf[f], b = 1 - a;
        const vector tP = Sf[f] & TU[P], tN = Sf[f] & TU[N];
        const vector v1 = (a*mu1[P] + b*mu1[N])*snUI[f] + (a*mu1[P])*tP + (b*mu1[N])*tN;
        const vector vI = (a*muI[P] + b*muI[N])*snUI[f] + (a*muI[P])*tP + (b*muI[N])*tN;
        I[P] += (rhoPhi[f]*(UIf1[f] - UI[P]) - v1) - lamC[P]*(rhoPhiI[f]*(UIfI[f] - UI[P]) - vI);
        I[N] -= (rhoPhi[f]*(UIf1[f] - UI[N]) - v1) - lamC[N]*(rhoPhiI[f]*(UIfI[f] - UI[N]) - vI);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        const labelUList& fc = pp.faceCells();
        const bool cpl = pp.coupled();
        const scalarField& wb = wf.boundaryField()[patchi];
        const vectorField& Sb = Sf.boundaryField()[patchi];
        const scalarField& m1 = mu1.boundaryField()[patchi];
        const scalarField& mI = muI.boundaryField()[patchi];
        const tensorField& Tb = TU.boundaryField()[patchi];
        const vectorField& sn = snUI.boundaryField()[patchi];
        const vectorField& u1 = UIf1.boundaryField()[patchi];
        const vectorField& uI = UIfI.boundaryField()[patchi];
        const scalarField& F1 = rhoPhi.boundaryField()[patchi];
        const scalarField& FI = rhoPhiI.boundaryField()[patchi];
        forAll(fc, i)
        {
            const label P = fc[i];
            const scalar a = cpl ? wb[i] : 0, b = 1 - a;
            const vector tP = Sb[i] & TU[P], tB = Sb[i] & Tb[i];
            const vector v1 = (a*mu1[P] + b*m1[i])*sn[i] + (a*mu1[P])*tP + (b*m1[i])*tB;
            const vector vI = (a*muI[P] + b*mI[i])*sn[i] + (a*muI[P])*tP + (b*mI[i])*tB;
            I[P] += (F1[i]*(u1[i] - UI[P]) - v1) - lamC[P]*(FI[i]*(uI[i] - UI[P]) - vI);
        }
    }
    const scalar rdt = 1/runTime.deltaTValue();
    const scalarField& V = mesh.V();
    const scalarField& r0 = rho.oldTime().primitiveField();
    const scalarField& rI0 = rhoI.oldTime().primitiveField();
    if (mesh.moving())
    {
        const scalarField V0(mesh.V0());
        forAll(I, c) I[c] = I[c]/V[c] + (rdt*V0[c]/V[c]*(r0[c] - lamC[c]*rI0[c]))*(UI[c] - UIold[c]);
    }
    else
    {
        forAll(I, c) I[c] = I[c]/V[c] + (rdt*(r0[c] - lamC[c]*rI0[c]))*(UI[c] - UIold[c]);
    }
}
