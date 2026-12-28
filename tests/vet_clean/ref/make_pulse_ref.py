#!/usr/bin/env python3
"""make_pulse_ref.py: ref/advect_pulse.npz, advect_pulse's pulse at rest at 1.2e-6 s from an own
1-D solver (breakout_ref.cpp, prob=apulse; Lagrangian gas, implicit, nothing of the code under
test): 2048 shells on x = 0 .. 256 cm, 2000 steps, 15 s on 4 cores.  y: rho and rho T (T = P/rho)
as means over 1024 cells of 0.25 cm; error: L1 of T, 1024 against 2048 shells.
Check: the pulse of amplitude 1e-4 against the exact solution of the linear equations (gas and
light at one temperature, diffusion, pressure work, sound: three waves a wave number).
No closed form exists for the full pulse: its temperature doubles, the diffusion is nonlinear."""
import os
import subprocess

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = '-O3 -march=native -fno-math-errno -fno-trapping-math -fopenmp'.split()
C, A, T0, R0 = 2.99792458e10, 4.8032223745536764e-45, 3.5426608899723244e14, 1.2
END, L, W, KAP = 1.2e-6, 256.0, 24.0, 100.0


def cubic(x, y, g):
    """y at g through the four nearest points"""
    i = np.clip(np.searchsorted(x, g) - 2, 0, len(x) - 4)
    o = 0.0
    for a in range(4):
        w = 1.0
        for b in range(4):
            if a != b:
                w = w*(g - x[i+b])/(x[i+a] - x[i+b])
        o = o + w*y[i+a]
    return o


def pulse(n, amp):
    """rho, rho T of the solver on 1024 equal cells (from the sums, so mass and heat are kept)"""
    subprocess.run(['./breakout_ref', 'prob=apulse', 'n=%d' % n, 'steps=2000', 'amp=%r' % amp,
                    'out=p', 'dump=%r' % (END*C)], check=True, stdout=subprocess.DEVNULL)
    z = np.loadtxt('p_p0.txt')
    xf, m, T = np.append(0.0, z[:, 10]), z[:, 11], z[:, 6]*C*C
    g = np.arange(1025)*L/1024
    return np.array([np.diff(cubic(xf, np.append(0.0, np.cumsum(q)), g))/(L/1024) for q in (m, m*T)])


def linear(x, t, n=4096):
    """the exact small pulse, T/T0 - 1 for unit amplitude, period 2 L"""
    e, p = A*T0**4, R0*T0
    X = 2*L*np.arange(n)/n
    X = np.where(X > L, X - 2*L, X)
    th = np.fft.fft(np.exp(-0.5*X*X/W/W))
    a, cv, D = p + 4*e/3, 1.5*p + 4*e, C/(3*KAP*R0)
    o = 0.0
    for q, h in zip(np.pi/L*np.fft.fftfreq(n, 1.0/n), th):
        # y = (rho1/rho0, v, T1/T0); uniform total pressure at the start
        M = np.array([[0, -1j*q, 0], [-1j*q*p/R0, 0, -1j*q*a/R0], [0, -1j*q*a/cv, -4*e*D*q*q/cv]])
        w, S = np.linalg.eig(M*t)
        o = o + (S[2]*np.exp(w))@np.linalg.solve(S, np.array([-a/p*h, 0, h]))*np.exp(1j*q*x)/n
    return np.real(o)


if __name__ == '__main__':
    subprocess.run(['g++'] + FLAGS + ['-o', 'breakout_ref', os.path.join(HERE, 'breakout_ref.cpp')], check=True)
    y, h = pulse(2048, 1.0), pulse(1024, 1.0)
    T, Th = y[1]/y[0], h[1]/h[0]
    err = np.abs(T - Th).sum()/(T - T0).sum()
    s = pulse(2048, 1e-4)
    x = (np.arange(1024) + 0.5)*L/1024
    s, ex = (s[1]/s[0]/T0 - 1)/1e-4, linear(x, END)
    print('1024 | 2048 shells: L1 %.1e; small pulse against the exact one: L1 %.1e' %
          (err, np.abs(s - ex).sum()/np.abs(ex).sum()))
    np.savez(os.path.join(HERE, 'advect_pulse.npz'), y=y, error=err)
