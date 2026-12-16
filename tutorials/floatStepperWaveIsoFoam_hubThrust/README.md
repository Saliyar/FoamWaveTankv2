# Moored box with a thrust time series at hub height, FloatStepper

The case of `tutorials/waveIsoFoam_hubThrust` with FloatStepper body motion: a box moored with MoorDyn v2 in
regular waves (Stokes II, H = 0.1195 m, T = 1.993 s), solved with `floatStepperWaveIsoFoam`. A horizontal thrust
is read from a CSV file and applied at a hub 0.5 m above still water. The case runs twice, with and without the
thrust. Mesh, waves, mooring, body and thrust are the same as in the `waveIsoFoam` tutorial.

```bash
./Allrun                 # 23 s, about 15 min on two cores
./Allrun -endTime 10     # shorter run
./Allclean               # removes the two run folders and the plot
```

`Allrun` copies `case/` to `waveOnly/` and `waveThrust/`, runs both at the same time and, when they have
ended, calls `scripts/plotHubThrust.py`. The script writes `hubThrust.png` (wave, thrust, surge, heave,
pitch) and prints the mean motions (`nan` if the run is shorter than 16 s). It needs Python 3 with numpy and
matplotlib.

## Use it in your own case

1. `system/controlDict`: add `floatStepperPointForce` to `libs`.
2. `constant/dynamicMeshDict`: add the restraint next to the mooring, in `floaterMeshMotionSolverCoeffs`.

```
restraints
{
    hubThrust
    {
        floaterMotionRestraint tabulatedPointForce;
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
        report          yes;
    }
}
```

3. `constant/hubForce.csv`: your time series, `time,Fx,Fy,Fz`.

| Keyword | Meaning |
|---|---|
| `refAttachmentPt` | point of application at the initial position of the body; it follows the translation and rotation of the body |
| `forceFrame` | `global` (default): force components in fixed axes; `body`: they rotate with the body |
| `force` | any OpenFOAM `Function1` of type vector: `csvFile`, `tableFile`, an inline `table ((0 (0 0 0)) (2 (0.1 0 0)));` or a constant |
| `report` | `yes` (default): time, point, force and moment in the log at every step |

- The table is interpolated linearly to the flow time, so its time step is independent of the CFD time step.
  After the last time the last force is kept.
- Start the table at zero force and ramp it up. A force that is non-zero at t = 0 is a sudden load.
- The moment of the force about the centre of rotation is added by FloatStepper; do not add it yourself.
- FloatStepper evaluates the restraints once per time step, at the new time and at the body position of its
  zero-acceleration step.
- Only the force is applied. Include the mass and inertia of the tower and rotor in `mass`, `centreOfMass` and
  `momentOfInertia` of the body (`0.orig/uniform/floaters`).
- The same library works with `floatStepper` and `floatStepperSWENSE`.

## Expected result

The thrust of this tutorial is a synthetic series (0.1 s samples, 2 s ramp, mean 0.12 N), not measured data.

| Mean over the last 5 wave periods | Surge [mm] | Pitch [deg] | `waveIsoFoam_hubThrust`: surge | pitch |
|---|---|---|---|---|
| wave only | 6.6 | 0.72 | 6.9 | 0.62 |
| wave + thrust | 8.5 | 5.06 | 9.5 | 4.92 |

The thrust acts high above the box, so it mainly tilts it; the surge is still dominated by the wave.
`validation/hubThrust.png` is the plot of this run.

Checks made with this case: the applied force equals the interpolated table, and the point and moment equal those
computed from the body motion, all to round-off. In still water a constant 0.04 N gives the same motion as the
FloatStepper `linearSpring` with a 10 km long spring (surge and heave within 1e-6 m over the first 3 s, mean pitch
1.28 deg with both).
