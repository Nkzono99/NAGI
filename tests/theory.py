"""Linear theory of electrostatic waves in unmagnetized Maxwellian plasmas."""

import numpy as np
from scipy.optimize import root
from scipy.special import wofz


def dielectric(omega, k, beams):
    """beams: (density, drift, thermal speed) of electrons in units of the plasma frequency."""
    total = 1.0 + 0j
    for n, u, vt in beams:
        zeta = (omega - k * u) / (np.sqrt(2) * k * vt)
        total += n / (k * vt) ** 2 * (1 + zeta * 1j * np.sqrt(np.pi) * wofz(zeta))
    return total


def mode(k, beams, guess):
    def f(x):
        d = dielectric(x[0] + 1j * x[1], k, beams)
        return [d.real, d.imag]

    s = root(f, [guess.real, guess.imag], tol=1e-13)
    assert s.success
    return s.x[0] + 1j * s.x[1]


def damped_oscillation(t, w, t0, t1):
    """Damping rate and frequency of a field from the peaks of its energy w."""
    y = np.log(w)
    i = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] > y[2:]) & (t[1:-1] > t0) & (t[1:-1] < t1)) + 1
    d = (y[i - 1] - y[i + 1]) / (2 * (y[i - 1] - 2 * y[i] + y[i + 1]))
    tp = t[i] + d * (t[1] - t[0])
    yp = y[i] - 0.25 * (y[i - 1] - y[i + 1]) * d
    return np.polyfit(tp, yp, 1)[0] / 2, np.pi * (len(tp) - 1) / (tp[-1] - tp[0])
