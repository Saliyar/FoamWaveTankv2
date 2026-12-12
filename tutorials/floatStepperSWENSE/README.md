# floatStepperSWENSE: moored box in regular waves

A two-dimensional box (0.2 m x 0.2 m, draft 0.0786 m, 3.148 kg) moored with four MoorDyn v2 lines in a
Stokes II wave (height 0.1195 m, period 1.993 s, depth 0.5 m). Surge, heave and pitch are free.

`floatStepperSWENSE` solves the fluid as `waveIsoFoamSWENSE` does: the incident wave is given by the wave
theory and only the disturbance by the box is solved, so the free surface away from the box can be coarse
(here 33 mm cells, 8 mm at the box, 4068 cells). The body is moved by FloatStepper: each time step has an
added-mass estimate, a pass with zero body acceleration, a reset of the fluid, and the real pass. No outer
iterations and no relaxation of the body acceleration are needed.

## Run

```bash
./Allrun        # about 15 min on one core, 20 s of waves
./Allclean
```

`Allrun` makes the mesh (blockMesh and four refineMesh steps), the cell zone around the box, runs the
solver and writes `motion.dat` and `motion.png` (surge, heave, pitch against time) with `plotMotion.py`.
The forces on the box are in `postProcessing/box_forces*`, the wave gauges in
`postProcessing/surfaceElevation`, the mooring line tensions in `Mooring/`.

## Needs

- FoamWaveTankv2 built by `./Allwmake` with FloatStepper and with fluxinator (the default; not
  `FLUXINATOR=no`): `system/fvSchemes` selects the geometric gravity model.
- python3 with numpy for `plotMotion.py` (matplotlib for the figure).

## What to keep when you change the case

- `0.orig/Uc`, patch of the body: `type swenseBodyVelocity;` with `bodyState <floater name>;`. The solver
  stops at start-up without it.
- `constant/waveProperties`, `system/controlDict`: the SWENSE keys are the set tested for
  `waveIsoFoamSWENSE` and `floatStepperSWENSE` (`airFill air2air`, `incidentPressureContinuous water`,
  `zoneFixedPoint`, `alphaHExact`, `limitedClosure`, `plainBodyZone`, `alphaIExactReset`,
  `exactResetAlpha1InZone interface`, `geoReconSync`).
- `system/topoSetDict.bodyZone`: the zone named by `plainBodyZone` must enclose the body and the mesh that
  moves with it.
- `swenseSkipAdvectReconstruct true;` in `system/controlDict` is a few percent faster with the same
  results, but needs the fluxinator branch named in the main README.

## Note on the pitch

Over 20 s the pitch has not settled. In 63 s runs of this case the pitch ends in one of two nearby
responses (first harmonic about 2.4 deg or 2.6 deg), in `floatStepperSWENSE` and in `waveIsoFoamSWENSE`
alike, depending on small numerical settings such as the Courant number. Surge and heave are not affected
(within 1 %). Compare pitch only on long runs.
