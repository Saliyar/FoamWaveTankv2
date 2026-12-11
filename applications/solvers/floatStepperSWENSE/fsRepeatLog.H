// checkReset: max |pass 1 - pass 0| after the totals. With no body motion
// the two passes have the same inputs and the difference must be exactly 0.
{
    const scalar dA = gMax(mag(alpha1.primitiveField() - pass0Alpha1)());
    const scalar dAI = gMax(mag(alphaI.primitiveField() - pass0AlphaI)());
    const scalar dUc = gMax(mag(Uc.primitiveField() - pass0Uc)());
    const scalar dPc = gMax(mag(pc.primitiveField() - pass0Pc)());
    const scalar dU = gMax(mag(U.primitiveField() - pass0U)());
    const scalar dP = gMax(mag(p.primitiveField() - pass0P)());

    Info<< "FS repeat: max|pass1 - pass0| alpha1 " << dA
        << " alphaI " << dAI << " Uc " << dUc << " pc " << dPc
        << " U " << dU << " p " << dP << endl;

    // Every snapshot field that differs at the end of the two passes
    // (first 5 steps with a difference)
    if (nPassDiffReports < 5)
    {
        DynamicList<word> d;
        d.append(endVS.diffNames());
        d.append(endVV.diffNames());
        d.append(endSS.diffNames());
        d.append(endSV.diffNames());
        if (d.size())
        {
            ++nPassDiffReports;
            Info<< "FS repeat fields differing: " << d << endl;
        }
    }
}
