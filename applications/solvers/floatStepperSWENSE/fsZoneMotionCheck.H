// No point of a cell outside plainBodyZone may move (spec item 6). Checked
// after every fluid pass, when the mesh is at the position of that pass.
// Tolerance controlDict fsZoneMotionTol (default 1e-9 m): with zero body
// motion the mesh motion solver moves points with a non-zero scale by
// round-off only (Pass 2 attempt 1: 6.7e-16 m); a real step moves them by
// about dt*v (1e-4 m and more).
if (fixedPoints.size() || (plainBodyZoneID >= 0))
{
    scalar dMax = 0;
    const pointField& pts = mesh.points();
    for (const label pi : fixedPoints)
    {
        dMax = max(dMax, mag(pts[pi] - fsPoints0[pi]));
    }
    reduce(dMax, maxOp<scalar>());

    fsZoneMoveMax = max(fsZoneMoveMax, dMax);

    if (fsStrictZone && dMax > fsZoneMotionTol)
    {
        FatalErrorInFunction
            << "a point of a cell outside plainBodyZone moved by " << dMax
            << " m > fsZoneMotionTol " << fsZoneMotionTol << " (pass "
            << pass << ", time " << runTime.timeName() << ")"
            << exit(FatalError);
    }
}
