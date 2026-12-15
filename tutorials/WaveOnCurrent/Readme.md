A regular wave riding on a uniform current (wave theory `waveOnCurrent`), run with waveIsoFoam.

The wave in `waveCoeffs` is defined in the frame moving with the current. Its `period` is the
period in that frame; get it from the period you want at a fixed point with

    bin/waveOnCurrentPeriod.py <period at a fixed point> <depth> <current>

No HOS file is needed. See doc/manual, Chapter "HOS coupling and currents".
