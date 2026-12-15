#!/usr/bin/env python3
"""waveOnCurrentPeriod.py <period at a fixed point> <depth> <current along the wave> [g]

Period to give the wave of a waveOnCurrent dictionary (the period in the frame
moving with the current), so that a fixed observer sees the wanted period.
Solves (omega - k U)^2 = g k tanh(k h) (linear dispersion).
Prints: moving-frame period, wave number, wave length with and without current.
"""
import sys
from math import pi, tanh, sqrt


def wavenumber(omega, h, U=0.0, g=9.81):
    k = omega**2/g
    for _ in range(200):
        s = omega - k*U
        if s <= 0:
            raise SystemExit("The wave cannot travel against this current.")
        kn = s*s/(g*tanh(k*h))
        if abs(kn - k) < 1e-14*k:
            break
        k = 0.5*(k + kn)
    return k


if __name__ == "__main__":
    T, h, U = (float(a) for a in sys.argv[1:4])
    g = float(sys.argv[4]) if len(sys.argv) > 4 else 9.81
    om = 2*pi/T
    k0 = wavenumber(om, h, 0.0, g)
    k = wavenumber(om, h, U, g)
    Ti = 2*pi/(om - k*U)
    print("period in the moving frame  %.6f s" % Ti)
    print("wave number                 %.6f 1/m (no current %.6f)" % (k, k0))
    print("wave length                 %.4f m (no current %.4f)" % (2*pi/k, 2*pi/k0))
