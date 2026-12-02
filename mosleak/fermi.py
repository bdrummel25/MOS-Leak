"""Normalized Fermi-Dirac integrals of order 1/2 and -1/2.

F_{1/2}(eta) = (2/sqrt(pi)) int_0^inf sqrt(e) / (1 + exp(e - eta)) de, written with e = t^2 as
(4/sqrt(pi)) int_0^inf t^2 s(eta - t^2) dt, where s is the logistic function. The integrand is even in t,
so the trapezoidal rule on [0, t_max] converges spectrally. F_{-1/2} = dF_{1/2}/d eta.
"""
import numpy as np
from scipy.special import expit

_NT = 1201


def _grid(eta):
    tmax = np.sqrt(max(float(np.max(eta)), 0.0) + 60.0)
    t = np.linspace(0.0, tmax, _NT)
    wt = np.full(_NT, t[1] - t[0])
    wt[0] = wt[-1] = 0.5 * (t[1] - t[0])
    return t, wt


def fd_half(eta):
    eta = np.asarray(eta, float)
    t, wt = _grid(eta)
    s = expit(eta[..., None] - t ** 2)
    return 4 / np.sqrt(np.pi) * (s * t ** 2) @ wt


def fd_mhalf(eta):
    eta = np.asarray(eta, float)
    t, wt = _grid(eta)
    s = expit(eta[..., None] - t ** 2)
    return 4 / np.sqrt(np.pi) * (s * (1 - s) * t ** 2) @ wt
