// Uc relaxation in the zones and the total fields U, p, p_rgh (cut from swenseTimeLoop.H, same statements).
    // Relaxation of the complementary velocity in the zone
    Uc *= (1.0 - w);
    Uc.correctBoundaryConditions();

    U == Uc + incident.UInc();
    p == (hydroDiscrete ? pIncD : incident.pInc()) + pc + Drho*gh;
    p_rgh == p - rho*gh;
