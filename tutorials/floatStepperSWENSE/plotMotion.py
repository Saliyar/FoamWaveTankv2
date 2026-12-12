#!/usr/bin/env python3
"""Surge, heave and pitch of the box from log.floatStepperSWENSE.

Writes motion.dat (time, surge m, heave m, pitch deg; change from rest) and,
when matplotlib is available, motion.png. The log holds the body state of both
passes of a step; the last one of a time step (the real pass) is kept."""
import math, re
import numpy as np

t, d = None, {}
for line in open('log.floatStepperSWENSE'):
    if line.startswith('Time = '):
        t = float(line.split()[2])
        continue
    if t is None:
        continue
    m = re.match(r'Centre of mass\s*:\s*\(([^)]*)\)', line)
    if m:
        x = [float(v) for v in m.group(1).split()]
        d.setdefault(t, {})['x'] = (x[0], x[2])
    m = re.match(r'Orientation\s*:\s*\(([^)]*)\)', line)
    if m:
        q = [float(v) for v in m.group(1).split()]
        d.setdefault(t, {})['p'] = math.degrees(math.atan2(q[2], q[0]))

ts = np.array(sorted(k for k in d if 'x' in d[k] and 'p' in d[k]))
surge = np.array([d[k]['x'][0] for k in ts])
heave = np.array([d[k]['x'][1] for k in ts])
pitch = np.array([d[k]['p'] for k in ts])
surge -= surge[0]; heave -= heave[0]; pitch -= pitch[0]
np.savetxt('motion.dat', np.c_[ts, surge, heave, pitch],
           header='time (s)  surge (m)  heave (m)  pitch (deg)')
print('motion.dat: %d steps, t = %g to %g s' % (len(ts), ts[0], ts[-1]))
print('range  surge %.4f m  heave %.4f m  pitch %.3f deg'
      % (np.ptp(surge), np.ptp(heave), np.ptp(pitch)))

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
except ImportError:
    raise SystemExit('matplotlib not found: no motion.png')
fig, ax = plt.subplots(3, 1, figsize=(9, 7), sharex=True)
for a, y, lab in zip(ax, (surge, heave, pitch), ('surge (m)', 'heave (m)', 'pitch (deg)')):
    a.plot(ts, y, lw=1); a.set_ylabel(lab); a.grid(alpha=0.3)
ax[-1].set_xlabel('time (s)')
fig.tight_layout(); fig.savefig('motion.png', dpi=150)
print('motion.png')
