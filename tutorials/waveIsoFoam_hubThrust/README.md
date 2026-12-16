# Moored box with a thrust time series at hub height

A box moored with MoorDyn v2 in regular waves (Stokes II, H = 0.1195 m, T = 1.993 s), solved with
`waveIsoFoam` and `sixDoFRigidBodyMotion`. A horizontal thrust is read from a CSV file and applied at a
hub 0.5 m above still water. The case runs twice, with and without the thrust.

```bash
./Allrun                 # 23 s, about 6 min on two cores
./Allrun -endTime 10     # shorter run
./Allclean               # removes the two run folders and the plot
```

`Allrun` copies `case/` to `waveOnly/` and `waveThrust/`, runs both at the same time and, when they have
ended, calls `scripts/plotHubThrust.py`. The script writes `hubThrust.png` (wave, thrust, surge, heave,
pitch) and prints the mean motions. It needs Python 3 with numpy and matplotlib.

## Use it in your own case

1. `system/controlDict`: add `sixDoFPointForce` to `libs`.
2. `constant/dynamicMeshDict`: add the restraint next to the mooring.

```
restraints
{
    hubThrust
    {
        sixDoFRigidBodyMotionRestraint tabulatedPointForce;
        refAttachmentPt (0 0 0.5);      // hub at the initial position of the body [m]
        forceFrame      global;         // or body
        force           csvFile;
        forceCoeffs
        {
            file             "<case>/constant/hubForce.csv";
            nHeaderLine      1;
            refColumn        0;         // time [s]
            componentColumns (1 2 3);   // Fx Fy Fz [N]
            separator        ",";
            mergeSeparators  no;
        }
    }
}
```

3. `constant/hubForce.csv`: your time series, `time,Fx,Fy,Fz`.

| Keyword | Meaning |
|---|---|
| `refAttachmentPt` | point of application at the initial position of the body; it follows the translation and rotation of the body |
| `forceFrame` | `global` (default): force components in fixed axes; `body`: they rotate with the body |
| `force` | any OpenFOAM `Function1` of type vector: `csvFile`, `tableFile`, an inline `table ((0 (0 0 0)) (2 (0.1 0 0)));` or a constant |

- The table is interpolated linearly to the flow time, so its time step is independent of the CFD time step.
  After the last time the last force is kept.
- Start the table at zero force and ramp it up. A force that is non-zero at t = 0 is a sudden load.
- The moment of the force about the centre of rotation is added by the solver; do not add it yourself.
- With `report on;` the log shows the time, point, force and moment at every step.
- The hub position is that of the previous time step when `nOuterCorrectors` is 1, as for the other restraints.
- Only the force is applied. Include the mass and inertia of the tower and rotor in `mass`, `centreOfMass` and
  `momentOfInertia` of the body.
- This restraint is for `waveFoam` and `waveIsoFoam`. For FloatStepper add `floatStepperPointForce` to `libs` and, in
  the `restraints` of `floaterMeshMotionSolverCoeffs`, write `floaterMotionRestraint tabulatedPointForce;` in place of
  `sixDoFRigidBodyMotionRestraint tabulatedPointForce;`. The other keywords are the same. `report no;` in the
  restraint itself switches off the log line.

## Expected result

The thrust of this tutorial is a synthetic series (0.1 s samples, 2 s ramp, mean 0.12 N), not measured data.

| Mean over the last 5 wave periods | Surge [mm] | Pitch [deg] |
|---|---|---|
| wave only | 6.9 | 0.62 |
| wave + thrust | 9.5 | 4.92 |

The thrust acts high above the box, so it mainly tilts it; the surge is still dominated by the wave.
`validation/hubThrust.png` is the plot of this run.

Checks made with this case: the applied force equals the interpolated table, and the point and moment equal those
computed from the body motion, all to round-off. In still water a constant 0.04 N gives the same motion as the
OpenFOAM `linearSpring` with a 10 km long spring (surge and heave within 1e-6 m over the first 3 s, mean pitch
1.31 deg with both).
