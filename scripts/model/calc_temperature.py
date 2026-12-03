"""Temperature dependence of the calculated Fowler-Nordheim current (Stage 1 model), eps_ox = 8.02.

Only the temperature in the Fermi functions changes. Band gaps, band offsets, masses and permittivities are kept at
their 300 K values. Writes figures/data/calc_temperature.csv (F_ox in MV/cm, J in A/cm2 at each temperature) and prints
the ratio J(T)/J(300 K) and the apparent activation energy between 300 and 400 K at selected fields.
Usage:  python3 scripts/model/calc_temperature.py
"""
import os
import sys
from dataclasses import replace

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))        # scripts/ (pubstyle)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))  # repository root (mosleak)
from mosleak import Params  # noqa: E402
from mosleak.sweep import sweep  # noqa: E402

TEMPS = (300, 350, 400)
FIELDS = (2.4, 2.6, 2.8, 3.0, 3.3, 3.6)       # MV/cm
K_B = 8.617333e-5                               # eV/K


def main():
    curves = {}
    for T in TEMPS:
        r = sweep(replace(Params(eps_ox=8.02), T=T), d_psi=0.02, F_stop=3.8e8, J_stop=1e3)
        curves[T] = (np.asarray(r['F_ox']) / 1e8, np.asarray(r['J']) / 1e4)
    grid = np.linspace(2.2, 3.7, 151)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures', 'data', 'calc_temperature.csv')
    cols = [grid] + [np.exp(np.interp(grid, F, np.log(np.clip(J, 1e-300, None)))) for F, J in curves.values()]
    np.savetxt(out, np.column_stack(cols), delimiter=',', fmt='%.5e',
               header='F_ox_MVcm,' + ','.join(f'J_{T}K_Acm2' for T in TEMPS), comments='')
    for F0 in FIELDS:
        J = {T: np.exp(np.interp(F0, *[curves[T][0], np.log(np.clip(curves[T][1], 1e-300, None))])) for T in TEMPS}
        Ea = np.log(J[400] / J[300]) / (1 / (K_B * 300) - 1 / (K_B * 400))
        print(f'F {F0:.1f} MV/cm: J(300 K) {J[300]:.2e} A/cm2, J(350)/J(300) {J[350] / J[300]:.2f}, '
              f'J(400)/J(300) {J[400] / J[300]:.2f}, apparent activation energy {Ea * 1e3:.0f} meV')


if __name__ == '__main__':
    main()
