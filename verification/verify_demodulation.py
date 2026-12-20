"""Accuracy of the default demodulation (15 heights + rational fit in log H) against a converged sum.

For each case: s_n = sigma_n(sample) / sigma_n(Si), n = 2, 3, 4, from
  new  the default demodulate (alpha at 15 graded heights, rational fit, dense sum),
  old  the 0.2 default (direct sum on 25.6*sqrt(A/H0) points per period, at least 64),
  ref  a direct sum on 8x that many points (at least 1024).
Error: worst |s_n / s_n,ref - 1| over wavenumbers where |s_n,ref| is at least 1 % of its maximum.
Run:  python verification/verify_demodulation.py   (about 15 minutes)
"""

from __future__ import annotations

import time
import warnings

import numpy as np

from spheroid_snom import Layer, Sample, Tip, demodulate, drude, lorentz, phonon
from spheroid_snom.core import _default_n_tapping

warnings.filterwarnings("ignore")
SI = Sample(11.7)
SIC = lambda nu: phonon(nu, 6.6, 797, 973, 6)
SIC_LOW_LOSS = lambda nu: phonon(nu, 6.56, 797, 971, 3.3)
GOLD = lambda nu: drude(nu, 72500, 216)
HBN = (lambda nu: phonon(nu, 4.9, 1366.2, 1610, 7), lambda nu: phonon(nu, 2.95, 760, 825, 2))
PMMA = lambda nu: 2.2 + lorentz(nu, 186, 1730, 20)          # C=O band, peak Im eps ~ 1
HYPO = lambda nu: drude(nu, 500, 150, 5) + lorentz(nu, 1200, 1000, 60) + lorentz(nu, 500, 1800, 30)


def tip(R=25, L=600, A=50, h0=2):
    return Tip(radius=R, length=L, amplitude=A, h0=h0)


r = np.arange
CASES = [
    ("bulk SiC", tip(), Sample(SIC), r(850, 1000.1, 2)),
    ("bulk SiC, gamma 3.3", tip(), Sample(SIC_LOW_LOSS), r(880, 990.1, 2)),
    ("bulk gold", tip(), Sample(GOLD), r(900, 1100.1, 25)),
    ("bulk hBN (uniaxial)", tip(), Sample(HBN), r(1360, 1620.1, 4)),
    ("bulk PMMA-like", tip(), Sample(PMMA), r(1680, 1780.1, 2)),
    ("bulk ESM hypothetical", tip(), Sample(HYPO), r(400, 2000.1, 20)),
    ("30 nm SiC on Si", tip(), Sample(11.7, [Layer(SIC, 30)]), r(800, 1000.1, 4)),
    ("20 nm hBN on Si", tip(), Sample(11.7, [Layer(HBN, 20)]), r(1360, 1620.1, 4)),
    ("50 nm PMMA-like on Si", tip(), Sample(11.7, [Layer(PMMA, 50)]), r(1680, 1780.1, 4)),
    ("20 nm hypothetical on 12", tip(), Sample(12.0, [Layer(HYPO, 20)]), r(400, 2000.1, 40)),
]
CASES += [(f"bulk SiC, H0 {h0}, A {A}", tip(A=A, h0=h0), Sample(SIC), r(850, 1000.1, 3))
          for h0, A in ((1, 50), (5, 50), (2, 25), (2, 100), (1, 100), (0.5, 100), (10, 100))]
CASES += [(f"30 nm SiC on Si, H0 {h0}, A {A}", tip(A=A, h0=h0), Sample(11.7, [Layer(SIC, 30)]), r(800, 1000.1, 5))
          for h0, A in ((1, 50), (1, 100), (5, 50))]
CASES += [(f"bulk SiC, R {R}, L {L}", tip(R=R, L=L), Sample(SIC), r(850, 1000.1, 3))
          for R, L in ((10, 600), (50, 600), (25, 2000))]


def error(s, ref):
    big = np.abs(ref) >= 0.01 * np.abs(ref).max(1, keepdims=True)
    return np.where(big, np.abs(s / ref - 1), 0).max()


def timed(f):
    t = time.perf_counter()
    out = f()
    return out, time.perf_counter() - t


if __name__ == "__main__":
    print(f"| case | A/H0 | new: error | 0.2 default: error | new / 0.2 run time |")
    print(f"|---|---|---|---|---|")
    worst = 0.0
    for label, t, sample, nu in CASES:
        n_ref = max(1024, 8 * _default_n_tapping(t))
        one = nu[:1]                                        # Si: constant eps, same at every wavenumber
        ref = demodulate(t, sample, nu, n_tapping=n_ref) / demodulate(t, SI, one, n_tapping=n_ref)
        new, t_new = timed(lambda: demodulate(t, sample, nu) / demodulate(t, SI, one))
        old, t_old = timed(lambda: demodulate(t, sample, nu, n_heights=None) / demodulate(t, SI, one, n_heights=None))
        e_new, e_old = error(new, ref), error(old, ref)
        worst = max(worst, e_new)
        print(f"| {label} | {t.amplitude / t.h0:g} | {100 * e_new:.2g} % | {100 * e_old:.2g} % | {t_new / t_old:.2f} |",
              flush=True)
    print(f"\nworst error of the default: {100 * worst:.2g} %")
