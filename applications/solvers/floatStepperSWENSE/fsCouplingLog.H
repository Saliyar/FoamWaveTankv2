// Coupling residual of the step (see createFloaterFields.H). After the real pass and the totals.
{
    floaterMotion& bm = bodySolvers[0].motion();

    vector F1(Zero), M1(Zero);
    fsFluidForce(bm.centreOfRotation(), F1, M1);

    // Added mass in the lab frame, as calcAcceleration uses it (orientation of level n)
    const scalarSquareMatrix MaddLab(bm.changeFrame(bm.Madd(), oldBodyStates[0].Q().T()));

    const vector aP(oldBodyStates[0].a()), wP(oldBodyStates[0].domegadt());
    const vector aN(bm.state().a()), wN(bm.state().domegadt());

    vector FA(Zero), MA(Zero), FL(Zero), ML(Zero);
    for (direction i = 0; i < 3; ++i)
    {
        for (direction j = 0; j < 3; ++j)
        {
            FA[i] += MaddLab(i, j)*aP[j] + MaddLab(i, j + 3)*wP[j];
            MA[i] += MaddLab(i + 3, j)*aP[j] + MaddLab(i + 3, j + 3)*wP[j];
            FL[i] += MaddLab(i, j)*(aN[j] - aP[j]) + MaddLab(i, j + 3)*(wN[j] - wP[j]);
            ML[i] += MaddLab(i + 3, j)*(aN[j] - aP[j]) + MaddLab(i + 3, j + 3)*(wN[j] - wP[j]);
        }
    }

    const vector Fpred(fsFfl0 - FA), Mpred(fsMfl0 - MA);

    Info<< "FS coupling: F_real " << F1 << " F_assumed " << Fpred
        << " |diff| " << mag(F1 - Fpred) << " |Madd a_prev| " << mag(FA)
        << " lag |Madd (a_new - a_prev)| " << mag(FL) << " |F_real| " << mag(F1) << nl
        << "FS coupling: M_real " << M1 << " M_assumed " << Mpred
        << " |diff| " << mag(M1 - Mpred) << " |Madd a_prev| " << mag(MA)
        << " lag |Madd (a_new - a_prev)| " << mag(ML) << " |M_real| " << mag(M1) << endl;
}
