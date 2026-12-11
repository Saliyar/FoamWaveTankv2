// Logging after the fluid step (cut from swenseTimeLoop.H, same statements).
    // Logging only: theorem residuals (switch theoremLog)
    if (theoremOn)
    {
        #include "swenseTheorem.H"
    }

    // Logging only: term budget of the Uc equation (switch budgetTerms)
    if (budgetOn)
    {
        #include "swenseBudget.H"
    }

    // Discrete invariance (Theorem 6) and incident divergence (G1, G2)
    if (swenseLogNow)
    {
    Info<< "SWENSE check: max|alpha1 - alphaI| = "
        << max(mag(alpha1 - alphaI)).value()
        << "  max|Uc| = " << max(mag(Uc)).value()
        << "  max|pc| = " << max(mag(pc)).value()
        << "  max|phiComp| = " << max(mag(phiComp)).value()
        << "  max|div(phiI)| = "
        << max(mag(fvc::div(phiInc))).value()
        << "  alpha1 [" << min(alpha1).value() << ", "
        << max(alpha1).value() << "]"
        << "  alphaI [" << min(alphaI).value() << ", "
        << max(alphaI).value() << "]" << endl;

    }

    // Level of alphaI against the wave-model elevation (G3), log only
    if (swenseLogNow)
    {
        #include "swenseLevelLog.H"
    }

    // Logging only: per-bin alphaI budget (no effect on the solution).
    // Off unless budgetLog true is set in controlDict.
    if (budgetLog)
    {
        #include "swenseBudgetLog.H"
    }
