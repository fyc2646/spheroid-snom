"""Exact quasi-electrostatic prolate-spheroid model of s-SNOM.

Implements the exact spheroid model (ESM) of Voronin, Herrero León, Hillenbrand & Nikitin
(Adv. Opt. Mater. 2025, arXiv:2508.16365) and its multilayer extension (MESM) of Voronin,
Vicentini, Mester, Hillenbrand & Nikitin (arXiv:2611.01057):

  * the spheroid surface charge is expanded in Legendre multipoles; the sample acts through
    the coupling integrals J_nm (Eq. 8 / S76) and the linear system M theta = C (Eqs. 5-7);
  * layered samples enter by replacing beta*J_nm with the Fourier integral over the
    electrostatic reflection coefficient r_e(k) (FIM, Eq. 17 / S66), or with a fitted series
    of image charges (GICM, Eqs. 14-16);
  * the signal is demodulated over H(t) = H0 + A(1 - cos(Omega t)).

Units: lengths in nm, wavenumbers in cm^-1, polarizability in nm^3 (p = 4*pi*eps0*alpha*E).
The physical sign is used: a metal spheroid far from the sample has alpha > 0.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np
from scipy.interpolate import AAA
from scipy.special import eval_legendre, gammaln, ive, roots_legendre

from .materials import Permittivity, Sample, _eval, _effective, check_stack, electrostatic_reflection, fresnel_rp


@dataclass(frozen=True)
class Tip:
    """Prolate-spheroid tip.

    radius: apex radius of curvature R = b^2/a (nm); length: L = 2a (nm);
    amplitude: tapping amplitude A (nm); h0: minimum tip-sample gap (nm);
    eps: tip permittivity (number, array over wavenumbers, or callable); None = perfect conductor.
    """

    radius: float = 25.0
    length: float = 600.0
    amplitude: float = 50.0
    h0: float = 2.0
    eps: Permittivity | None = None

    def __post_init__(self):
        if not self.length > 2 * self.radius > 0:
            raise ValueError("need length > 2*radius > 0 (a prolate spheroid)")

    @property
    def a(self):
        return self.length / 2

    @property
    def b(self):
        return np.sqrt(self.radius * self.a)

    @property
    def c(self):
        return np.sqrt(self.a**2 - self.b**2)

    @property
    def xi0(self):
        return self.a / self.c


# ---------------------------------------------------------------- special functions
def _quiet_matmul():
    """NumPy 2.2 sets spurious divide/overflow flags in complex matmul with tiny operands (1 @ 1e-300
    already warns); operands and results here are finite, so the flags are noise."""
    return np.errstate(divide="ignore", over="ignore", invalid="ignore")


def legendre_pq(nmax, x):
    """P_n(x), Q_n(x) for n = 0..nmax and real x > 1.

    Q_n decays with n for x > 1, so it is built by Miller's backward recurrence and
    normalized to Q_0(x) = artanh(1/x).
    """
    P = eval_legendre(np.arange(nmax + 1), x)
    start = nmax + 30 + int(60 / np.arccosh(x))
    Q = np.zeros(nmax + 1)
    q_up, q = 0.0, 1e-280
    for k in range(start, 0, -1):  # (q_up, q) = (Q_{k+1}, Q_k)  ->  Q_{k-1}
        q_up, q = q, ((2 * k + 1) * x * q - (k + 1) * q_up) / k
        if k - 1 <= nmax:
            Q[k - 1] = q
    return P, Q * (np.arctanh(1 / x) / Q[0])


@lru_cache(maxsize=None)
def _t_rule(n_multipoles, refine=1):
    """Gauss-Legendre panels for t = k*s, s = 2(a + H - c): graded near 0, uniform to 2N+60.

    refine splits every panel into `refine` equal sub-panels.
    """
    edges = np.concatenate(([0.0], 2.0 ** np.arange(-7, 4), np.arange(12.0, 2 * n_multipoles + 64, 4.0)))
    if refine > 1:
        frac = np.arange(refine) / refine
        edges = np.append((edges[:-1, None] + np.diff(edges)[:, None] * frac).ravel(), edges[-1])
    x, w = roots_legendre(10)
    lo, hi = edges[:-1, None], edges[1:, None]
    return ((hi - lo) * (x + 1) / 2 + lo).ravel(), ((hi - lo) * w / 2).ravel()


class _Spheroid:
    """Tip-only quantities: Legendre values, coupling kernels, and the linear-system solve."""

    def __init__(self, tip: Tip, n_multipoles: int):
        self.tip, self.N = tip, n_multipoles
        self.P, self.Q = legendre_pq(n_multipoles, tip.xi0)
        self.n = np.arange(1, n_multipoles + 1)

    def tip_factors(self, nu):
        """g_m = (eps-1)/(P_m D_m) for m = 1..N and h = (eps-1)/F (Eqs. 6-7); PEC limits if eps is None."""
        P, Q, x, m = self.P, self.Q, self.tip.xi0, self.n
        if self.tip.eps is None:
            return np.broadcast_to(1 / Q[m], (len(nu), self.N)), np.full(len(nu), 1 / Q[1])
        e = _eval(self.tip.eps, nu)[:, None]
        dlog = (x * Q[m] - Q[m - 1]) / (x * P[m] - P[m - 1])  # Q_m'/P_m'
        g = (e - 1) / (e * Q[m] - P[m] * dlog)
        F = e[:, 0] * Q[1] - x * Q[0] + x**2 / (x**2 - 1)
        return g, (e[:, 0] - 1) / F

    def kernel(self, H, theta=0.0, refine=1):
        """Quadrature nodes k_q (1/nm) and weighted kernel W_q K_nm(k_q, H), shape (Nq, N, N).

        K_nm(k) = (pi/k) P_n(xi0) I_{n+1/2}(kc) I_{m+1/2}(kc) exp(-2k(a+H)) (Eq. S67, without
        its minus sign) on the ray k = |k| exp(-i theta) (theta > 0: below the real axis).
        """
        t, w = _t_rule(self.N, refine)
        a, c = self.tip.a, self.tip.c
        s = 2 * (a + H - c)
        rot = np.exp(-1j * theta)
        k = t / s * rot
        I = ive(self.n[None, :] + 0.5, (k * c)[:, None])  # I_nu(z) exp(-Re z)
        pref = (w / s * rot) * np.pi / k * np.exp(-2 * k * (a + H) + 2 * k.real * c)
        K = pref[:, None, None] * (self.P[self.n][None, :, None] * I[:, :, None]) * I[:, None, :]
        return (k if theta else k.real), (K if theta else K.real)

    def coupling(self, H):
        """Bulk coupling integrals J_nm(H) (Eq. 8 written as Eq. S76), shape (N, N)."""
        return self.kernel(H)[1].sum(0)

    def solve(self, g, h, J):
        """Polarizability alpha(H) for coupling terms J[f, n, m] (= beta*J_nm in the bulk)."""
        tip, n = self.tip, self.n
        M = np.eye(self.N) - 0.5 * g[:, :, None] * (2 * n + 1)[None, None, :] * np.swapaxes(J, 1, 2)
        C = -0.25 * tip.c * h[:, None] * g * J[:, 0, :]
        theta1 = np.linalg.solve(M, C[..., None])[:, 0, 0]
        alpha_paper = 2 * tip.a * tip.c * theta1 - tip.c**3 * tip.xi0 * h / 3  # Eq. 4 / S32
        return -alpha_paper


# ---------------------------------------------------------------- public API
def polarizability(tip: Tip, sample: Sample, wavenumbers, heights, *, n_multipoles=40,
                   method="fim", n_images=12, theta=0.3):
    """Vertical polarizability alpha_z(H) in nm^3, shape (len(wavenumbers), len(heights)).

    method: "fim" (Fourier integral, exact; default) or "gicm" (fitted image charges, isotropic
    layers only). Bulk samples use the exact single-image solution either way.
    sample may also be an rpstack.Stack (rpstack 0.3 or later) that is isotropic in the plane, for graphene and other
    2D materials. n_images: GICM expansion order K. theta: FIM contour rotation (radians); the side (above or
    below the real axis) is chosen per frequency to avoid poles. theta=0 integrates on the real axis.
    """
    nu = np.atleast_1d(np.asarray(wavenumbers, float))
    H = np.atleast_1d(np.asarray(heights, float))
    check_stack(sample, nu)
    sph = _Spheroid(tip, n_multipoles)
    g, h = sph.tip_factors(nu)
    out = np.empty((len(nu), len(H)), complex)

    if not sample.layers:
        beta = -electrostatic_reflection(sample, nu, np.zeros(()))
        for j, Hj in enumerate(H):
            out[:, j] = sph.solve(g, h, beta[:, None, None] * sph.coupling(Hj)[None])
        return out

    if method == "gicm":
        if not isinstance(sample, Sample):
            raise ValueError("GICM needs a Sample; use method='fim' with an rpstack.Stack")
        beta1, C, d_eff = _gicm_coefficients(sample, nu, n_images)
        for j, Hj in enumerate(H):
            J = beta1[:, None, None] * sph.coupling(Hj)[None]
            for i in range(n_images):
                J = J + C[:, i, None, None] * sph.coupling(Hj + (i + 1) * d_eff)[None]
            out[:, j] = sph.solve(g, h, J)
        return out
    if method != "fim":
        raise ValueError("method must be 'fim' or 'gicm'")

    # FIM: per frequency, rotate below or above the real axis (whichever avoids the poles of r_e),
    # else fall back to a refined real-axis rule; see _choose_contour.
    theta = abs(theta)
    contours = [(theta, 1), (-theta, 1), (0.0, 1), (0.0, 4)] if theta else [(0.0, 1), (0.0, 4)]
    s_range = 2 * (np.array([H.min(), H.max()]) + tip.a - tip.c)
    choice = _choose_contour(sample, nu, n_multipoles, s_range, contours)
    for j, Hj in enumerate(H):
        J = np.empty((len(nu), sph.N, sph.N), complex)
        for c, (th, refine) in enumerate(contours):
            idx = np.flatnonzero(choice == c)
            if idx.size:
                k, K = sph.kernel(Hj, th, refine)
                r = electrostatic_reflection(sample, nu[idx], k)
                with _quiet_matmul():
                    J[idx] = -(r @ K.reshape(len(k), -1)).reshape(len(idx), sph.N, sph.N)
        out[:, j] = sph.solve(g, h, J)
    return out


def _choose_contour(sample: Sample, nu, n_multipoles, s_range, contours):
    """Pick, per frequency, the contour whose quadrature best reproduces exact test integrals.

    Guided modes put poles of r_e(k) just above the real axis (forward waves) or just below it
    (backward waves, e.g. -1 < eps < 0 films or the hBN type-I band). A rotated contour must not
    enclose them, and must not pass so close that the quadrature fails. Test integrals
    int r_e(k) (ks)^p e^{-ks} dk / p! are computed on a very fine real-axis grid (reference) and
    with each candidate contour's own rule, at the smallest and largest s = 2(a + H - c).
    """
    p = np.array([0, 1, 2, 4, 8, 16])  # t^p e^-t is negligible beyond the rules' upper limit
    norm = np.exp(-gammaln(p + 1))

    def tests(s, th, rule):
        t, w = rule
        z = t * np.exp(-1j * th)
        r = electrostatic_reflection(sample, nu, z / s)
        with _quiet_matmul():
            return (r * (w * np.exp(-1j * th))) @ (z[:, None] ** p * np.exp(-z)[:, None] * norm)

    fine = _t_rule(0, refine=40)
    err = np.zeros((len(contours), len(nu)))
    for s in s_range:
        ref = tests(s, 0.0, fine)
        for c, (th, refine) in enumerate(contours):
            err[c] = np.maximum(err[c], np.abs(tests(s, th, _t_rule(n_multipoles, refine)) - ref).max(1))
    return err.argmin(0)


def _gicm_coefficients(sample: Sample, nu, K):
    """Fit r_e(k) = -beta1 - sum_n C_n x^n, x = exp(-2 k d_eff) on x in [0, 1] (Eqs. 14, S49)."""
    for layer in sample.layers:
        if isinstance(layer.eps, tuple):
            raise ValueError("GICM supports isotropic layers only; use method='fim'")
    d = [layer.thickness for layer in sample.layers]
    d_eff = d[0] if len(d) == 1 else min(d) / 2  # image spacing 2*d_eff (paper's choice)
    x = 0.5 * (1 - np.cos(np.linspace(0, np.pi, 8 * K + 40)[1:]))  # Chebyshev-like, x in (0, 1]
    r = electrostatic_reflection(sample, nu, -np.log(x) / (2 * d_eff))  # (F, X)
    beta1 = -electrostatic_reflection(Sample(sample.layers[0].eps, superstrate=sample.superstrate),
                                      nu, np.zeros(()))
    V = x[:, None] ** np.arange(1, K + 1)[None, :]
    C = np.linalg.lstsq(V, -(r + beta1[:, None]).T, rcond=None)[0].T  # (F, K)
    return beta1, C, d_eff


GRADING = 0.9  # phase-grid grading toward contact: phi = u - GRADING*sin(u), u uniform
N_HEIGHTS = 15  # heights at which demodulate computes alpha by default; a rational fit fills in the rest


def _default_n_tapping(tip: Tip):
    return max(64, 2 * int(np.ceil(12.8 * np.sqrt(tip.amplitude / max(tip.h0, 0.1)))))


def tapping_heights(tip: Tip, n_tapping=None):
    """Half a tapping period on a phase grid graded toward contact.

    Returns phase phi, heights H0 + A(1 - cos phi) and weights w (the 1/n_tapping is included) such
    that sum(w * f(phi)) approximates (1/2pi) times the integral of an even, 2pi-periodic f over one
    period. alpha(H) changes on the scale of H0 near contact, so the points are clustered
    there (periodic map, so the trapezoid rule keeps its exponential convergence).
    n_tapping points per period give n_tapping/2 + 1 heights. n_tapping=None picks 25.6*sqrt(A/H0)
    points (at least 64): about 1e-4 relative error for A/H0 = 25 and 1e-2 for A/H0 = 200.
    """
    if n_tapping is None:
        n_tapping = _default_n_tapping(tip)
    if n_tapping % 2:
        raise ValueError("n_tapping must be even")
    u = 2 * np.pi * np.arange(n_tapping // 2 + 1) / n_tapping
    phi = u - GRADING * np.sin(u)
    w = np.full(len(u), 2.0)
    w[0] = w[-1] = 1.0  # f(phi(u)) is even in u, so the full-period sum folds onto half a period
    return phi, tip.h0 + tip.amplitude * (1 - np.cos(phi)), w * (1 - GRADING * np.cos(u)) / n_tapping


def _rational_fit(H, alpha, Hd):
    """alpha[nu, height] known at heights H -> values at heights Hd, by an AAA rational fit in log H.

    Near a tip-sample resonance alpha(H) has a sharp peak in H, which a rational function captures
    from few points (a cubic spline needs about 3x more for the same accuracy). The tolerance is
    tight because s_3 and s_4 are small differences on top of alpha. Also returns a mask of the
    wavenumbers whose fit has a pole on the tapping range (an unreliable fit).
    """
    x, xd = np.log(H), np.log(Hd)
    out = np.empty((len(alpha), len(Hd)), complex)
    bad = np.zeros(len(alpha), bool)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # AAA reports the spurious poles it removes
        for i, a in enumerate(alpha):
            r = AAA(x, a, rtol=1e-10, clean_up_tol=1e-6)
            p = r.poles()
            bad[i] = np.any((p.real > x[0]) & (p.real < x[-1]) & (np.abs(p.imag) < 1e-3))
            out[i] = r(xd)
    return out, bad


def demodulate(tip: Tip, sample: Sample, wavenumbers, harmonics=(2, 3, 4), *, n_heights=N_HEIGHTS,
               n_tapping=None, **kw):
    """Demodulated polarizability alpha_n (Eq. 3), shape (len(harmonics), len(wavenumbers)).

    Default: alpha is computed at n_heights heights of the graded tapping grid, fitted at each
    wavenumber with a rational function of log H, and the fit is summed over a dense graded grid
    (4x the tapping_heights default). Wavenumbers whose fit looks unreliable fall back to the
    direct sum. verification/verify_demodulation.py checks the default against converged sums.
    n_tapping=int: direct sum of the exact alpha over that many points per period, no fit;
    n_heights=None: the same with the tapping_heights default (the 0.2 behaviour).
    """
    nu = np.atleast_1d(np.asarray(wavenumbers, float))
    harmonics = np.atleast_1d(harmonics)

    def fourier(phi, w, alpha):
        return np.array([(alpha * (w * np.cos(n * phi))).sum(-1) for n in harmonics])

    if n_tapping is not None or n_heights is None or tip.h0 <= 0:      # log H needs H0 > 0
        phi, H, w = tapping_heights(tip, n_tapping)
        return fourier(phi, w, polarizability(tip, sample, nu, H, **kw))
    if n_heights < 5:
        raise ValueError("n_heights must be at least 5")
    H = tapping_heights(tip, 2 * (n_heights - 1))[1]
    phi, Hd, w = tapping_heights(tip, 4 * _default_n_tapping(tip))
    alpha, bad = _rational_fit(H, polarizability(tip, sample, nu, H, **kw), Hd)
    s = fourier(phi, w, alpha)
    if bad.any():
        s[:, bad] = demodulate(tip, sample, nu[bad], harmonics, n_heights=None, **kw)
    return s


def nearfield_spectrum(tip: Tip, sample: Sample, wavenumbers, harmonics=(2, 3, 4), *,
                       reference: Sample | None = None, reference_h0: float | None = None,
                       far_field_angle: float | None = None, **kw):
    """Complex near-field signal sigma_n (Eq. 3 of the layered paper), shape (len(harmonics), F).

    reference: normalize to this sample (e.g. Sample(11.7) for Si); reference_h0: its own minimum
    gap if different. far_field_angle: include (1 + r_p)^2 at this angle of incidence (degrees,
    from the surface normal); None leaves it out (pure near-field polarizability ratio).
    Extra keywords go to `polarizability` (n_multipoles, method, n_images, theta) and
    `demodulate` (n_heights, n_tapping).
    """
    nu = np.atleast_1d(np.asarray(wavenumbers, float))
    s = demodulate(tip, sample, nu, harmonics, **kw)
    if far_field_angle is not None:
        s = s * (1 + fresnel_rp(sample, nu, far_field_angle)) ** 2
    if reference is not None:
        rtip = tip if reference_h0 is None else replace(tip, h0=reference_h0)
        ref = demodulate(rtip, reference, nu, harmonics, **kw)
        if far_field_angle is not None:
            ref = ref * (1 + fresnel_rp(reference, nu, far_field_angle)) ** 2
        s = s / ref
    return s


EPS0 = 8.8541878128e-12


def dipole_moment(alpha_nm3, field=1.0):
    """Convert alpha (nm^3) to the dipole moment p_z = 4*pi*eps0*alpha*E in C*m (E in V/m)."""
    return 4 * np.pi * EPS0 * np.asarray(alpha_nm3) * 1e-27 * field
