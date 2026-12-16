#!/usr/bin/env python3
"""Compare waveOnly/ and waveThrust/, and check the applied force.

Run from the tutorial folder after ./Allrun. Writes hubThrust.png.
Needs numpy and matplotlib.
"""
import glob
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PERIOD = 1.993      # wave period [s]
SURGE, HEAVE, PITCH = 1, 2, 3   # columns returned by read_state


def read_table(pattern):
    """Read a postProcessing file, ignoring comments and brackets."""
    rows = []
    with open(sorted(glob.glob(pattern))[0]) as f:
        for line in f:
            if line.startswith(("#", "Time")):
                continue
            rows.append([float(x) for x in re.sub(r"[()]", " ", line).split()])
    return np.array(rows)


def read_state(folder):
    """Time, surge [m], heave [m], pitch [deg] from floaterStateWriter.dat."""
    vec = re.compile(r"\(([^)]*)\)")
    rows = []
    path = folder + "/postProcessing/floaterMotion/*/floaterStateWriter.dat"
    with open(sorted(glob.glob(path))[0]) as f:
        for line in f:
            if line.startswith("Time ="):
                time = float(line.split("=")[1])
            elif line.startswith("Centre of rotation"):
                x = [float(v) for v in vec.search(line)[1].split()]
            elif line.startswith("Orientation"):
                # rotation about y: Q = (c 0 s  0 1 0  -s 0 c)
                q = [float(v) for v in vec.search(line)[1].split()]
                rows.append([time, x[0], x[2],
                             np.degrees(np.arctan2(q[2], q[0]))])
    return np.array(rows)


def applied_force(log):
    """Time and force printed by tabulatedPointForce (report on)."""
    pattern = re.compile(
        r"tabulatedPointForce hubThrust time (\S+) point \(.*?\) force \(([^)]*)\)")
    with open(log) as f:
        found = [pattern.search(line) for line in f]
    return np.array([[float(m[1])] + [float(x) for x in m[2].split()]
                     for m in found if m])


def time_mean(s, col):
    """Mean over the last 5 whole wave periods. Time weighted: the time step
    changes, so a mean over the rows of the file would be wrong."""
    end = s[-1, 0]
    if end < 8 * PERIOD:
        return float("nan")
    t = np.arange(end - 5 * PERIOD, end, 1e-3)
    return np.interp(t, s[:, 0], s[:, col]).mean()


table = np.genfromtxt("waveThrust/constant/hubForce.csv", delimiter=",",
                      skip_header=1)
force = applied_force("waveThrust/log.floatStepperWaveIsoFoam")
exact = np.array([np.interp(force[:, 0], table[:, 0], table[:, i])
                  for i in (1, 2, 3)]).T
print("Applied force - interpolated table, largest difference: %.1e N"
      % np.abs(force[:, 1:] - exact).max())

gauge = read_table("waveOnly/postProcessing/surfaceElevation/*/*.dat")
gauge = gauge[gauge[:, 0] >= 0]     # the first rows hold the gauge positions
runs = [("wave only", "0.35", "waveOnly"), ("wave + thrust", "C3", "waveThrust")]

fig, ax = plt.subplots(5, 1, figsize=(11, 13), sharex=True)
ax[0].plot(gauge[:, 0], 1e3 * gauge[:, 1])
ax[0].set_title("Wave elevation at x = -2 m, wave only", loc="left")
ax[0].set_ylabel("[mm]")
ax[1].plot(table[:, 0], table[:, 1], "k.", ms=4, label="table")
ax[1].plot(force[:, 0], force[:, 1], "C3", lw=1, label="applied")
ax[1].set_title("Thrust at the hub, 0.5 m above still water", loc="left")
ax[1].set_ylabel("[N]")
ax[1].legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=2, frameon=False)

print("Mean over the last 5 wave periods")
for label, colour, folder in runs:
    s = read_state(folder)
    for a, col, scale in ((ax[2], SURGE, 1e3), (ax[3], HEAVE, 1e3),
                          (ax[4], PITCH, 1.0)):
        a.plot(s[:, 0], scale * (s[:, col] - s[0, col]), c=colour, label=label)
    print("  %-14s surge %6.1f mm   pitch %5.2f deg"
          % (label, 1e3 * time_mean(s, SURGE), time_mean(s, PITCH)))
for a, name, unit in zip(ax[2:], ("Surge", "Heave", "Pitch"),
                         ("[mm]", "[mm]", "[deg]")):
    a.set_title(name, loc="left")
    a.set_ylabel(unit)
    a.legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=2, frameon=False)
for a in ax:
    a.grid(alpha=0.3)
ax[0].set_xlim(0, gauge[-1, 0])
ax[-1].set_xlabel("Time [s]")
fig.tight_layout()
fig.savefig("hubThrust.png", dpi=120)
print("Wrote hubThrust.png")
