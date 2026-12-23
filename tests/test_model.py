"""Fast checks of the math; the figure-level comparison with the papers is verification/verify_paper.py."""

import mpmath as mp
import numpy as np
import pytest

from spheroid_snom import Layer, Sample, Tip, dipole_moment, legendre_pq, nearfield_spectrum, phonon, polarizability
from spheroid_snom.core import _Spheroid

TIP = Tip(radius=25, length=600, amplitude=50, h0=2)


def test_legendre_q_matches_mpmath():
    _, Q = legendre_pq(60, TIP.xi0)
    for n in (0, 1, 7, 30, 60):
        assert Q[n] == pytest.approx(float(mp.legenq(n, 0, TIP.xi0, type=3).real), rel=1e-12)


@pytest.mark.parametrize("H", [0.5, 3.0, 100.0])
def test_coupling_integral_matches_closed_form(H):
    """J_nm by quadrature == the 4F3 closed form (layered paper Eq. S77)."""
    J = _Spheroid(TIP, 40).coupling(H)
    c, D = mp.mpf(TIP.c), mp.mpf(TIP.a + H)
    for n, m in [(1, 1), (3, 8), (20, 25), (40, 40)]:
        s = mp.mpf(n + m) / 2
        ref = (mp.pi * mp.legendre(n, TIP.xi0) * (c / (4 * D)) ** (n + m + 1) * mp.gamma(n + m + 1)
               / (mp.gamma(n + 1.5) * mp.gamma(m + 1.5))
               * mp.hyper([s + 1, s + 1.5, s + 0.5, s + 1], [n + m + 2, n + 1.5, m + 1.5], (c / D) ** 2))
        assert J[n - 1, m - 1] == pytest.approx(float(ref), rel=1e-11)


def test_far_from_sample_gives_free_spheroid():
    e = TIP.c / TIP.a
    alpha = polarizability(TIP, Sample(-1e4 + 1e3j), [1000.0], [1e7])[0, 0]
    assert alpha == pytest.approx(TIP.c**3 / (3 * (np.arctanh(e) - e)), rel=1e-9)  # PEC prolate spheroid


def test_large_tip_permittivity_approaches_pec():
    pec = polarizability(TIP, Sample(4.0), [1000.0], [2.0])
    metal = polarizability(Tip(25, 600, eps=-1e8 + 1e6j), Sample(4.0), [1000.0], [2.0])
    assert metal == pytest.approx(pec, rel=1e-6)


def test_layer_of_substrate_material_equals_bulk():
    nu = np.array([900.0, 1000.0])
    eps = lambda w: 3 + 0.5j + 0 * w
    bulk = nearfield_spectrum(TIP, Sample(eps), nu)
    layered = nearfield_spectrum(TIP, Sample(eps, [Layer(eps, 15)]), nu)
    assert np.allclose(layered, bulk, rtol=1e-8)


def test_uniaxial_bulk_uses_geometric_mean():
    nu = np.array([1000.0])
    a = nearfield_spectrum(TIP, Sample((4.0, 9.0)), nu)
    b = nearfield_spectrum(TIP, Sample(6.0), nu)
    assert np.allclose(a, b, rtol=1e-12)


def test_fim_gicm_and_classic_image_series_agree():
    """Three routes to a weakly resonant layer: FIM, fitted GICM, and the exact image series (S41)."""
    nu = np.array([1000.0])
    eps_l, eps_s, d = 2.2 + 0.4j, 11.7, 20.0
    sample = Sample(eps_s, [Layer(eps_l, d)])
    fim = polarizability(TIP, sample, nu, [2.0, 20.0])
    gicm = polarizability(TIP, sample, nu, [2.0, 20.0], method="gicm", n_images=12)
    sph = _Spheroid(TIP, 40)
    g, h = sph.tip_factors(nu)
    b1, b2 = (eps_l - 1) / (eps_l + 1), (eps_s - eps_l) / (eps_s + eps_l)
    series = []
    for H in (2.0, 20.0):
        J = b1 * sph.coupling(H)
        for n in range(1, 80):
            J = J + b2 * (1 - b1**2) * (-b1 * b2) ** (n - 1) * sph.coupling(H + n * d)
        series.append(sph.solve(g, h, J[None])[0])
    assert np.allclose(fim[0], series, rtol=1e-9)
    assert np.allclose(gicm[0], series, rtol=1e-6)


def test_backward_and_forward_wave_poles_are_handled():
    """SiC film: -1 < eps < 0 (backward-wave poles below the axis) and eps < -1 (above)."""
    tip = Tip(radius=30, length=600, amplitude=50, h0=3)
    sample = Sample(12.0, [Layer(lambda nu: phonon(nu, 6.6, 797, 973, 6), 30)])
    nu = np.array([830.0, 960.0])
    fim = nearfield_spectrum(tip, sample, nu, (2,), reference=Sample(12.0))
    real_axis = nearfield_spectrum(tip, sample, nu, (2,), reference=Sample(12.0), theta=0.0)
    gicm = nearfield_spectrum(tip, sample, nu, (2,), reference=Sample(12.0), method="gicm", n_images=20)
    assert np.allclose(fim, real_axis, rtol=2e-3)
    assert np.allclose(fim, gicm, rtol=2e-3)


def test_published_sic_dipole_moment():
    """Bulk paper (ESM) Fig. S3c: |p| for E0 = 1 V/m over SiC at 940 cm-1 peaks at H = 12.6 nm."""
    sic = lambda nu: phonon(nu, 6.56, 797, 971, 3.3) - 6.56 * 275**2 / (nu**2 + 450j * nu)
    H = np.linspace(10, 15, 51)
    p = np.abs(dipole_moment(polarizability(Tip(25, 600), Sample(sic), [940.0], H, n_multipoles=60)[0])) / 1e-30
    assert 12.0 < H[p.argmax()] < 13.5 and p.max() == pytest.approx(2.13, abs=0.03)


def test_demodulation_converged():
    """Default (15 heights + rational fit) and the 0.2 direct sum vs a 1024-point sum, strong SiC resonance at 2 nm."""
    sic = lambda nu: phonon(nu, 6.6, 797, 973, 6)
    tip, nu = Tip(radius=25, length=600, amplitude=50, h0=2), np.array([915.0, 919.0, 925.0, 941.0])
    s = nearfield_spectrum(tip, Sample(sic), nu, (2, 3, 4), reference=Sample(11.7))
    ref = nearfield_spectrum(tip, Sample(sic), nu, (2, 3, 4), reference=Sample(11.7), n_tapping=1024)
    direct = nearfield_spectrum(tip, Sample(sic), nu, (2, 3, 4), reference=Sample(11.7), n_heights=None)
    np.testing.assert_allclose(s, ref, rtol=1e-3)
    np.testing.assert_allclose(direct, ref, rtol=1e-3)


# ---------------------------------------------------------------- rpstack stacks as samples
def test_rpstack_stack_equals_sample():
    rpstack = pytest.importorskip("rpstack", minversion=None)
    nu = np.linspace(740, 1620, 23)
    hbn = (lambda v: rpstack.hbn(v)[0], lambda v: rpstack.hbn(v)[1])
    ours = Sample(11.7, [Layer(hbn, 20), Layer(rpstack.sio2, 40)])
    theirs = rpstack.Stack([rpstack.Layer(rpstack.hbn, 20), rpstack.Layer(rpstack.sio2, 40)], 11.7)
    tip = Tip(radius=25, length=600, amplitude=50, h0=2)
    kw = dict(harmonics=(2, 3), far_field_angle=60.0, reference=Sample(11.7))
    a, b = nearfield_spectrum(tip, ours, nu, **kw), nearfield_spectrum(tip, theirs, nu, **kw)
    assert np.allclose(a, b, rtol=1e-7)
    assert np.allclose(polarizability(tip, Sample(rpstack.sio2), nu, [2, 20]), polarizability(tip, rpstack.Stack([], rpstack.sio2), nu, [2, 20]), rtol=1e-10)


def test_graphene_sheet_is_the_limit_of_a_thin_slab():
    rpstack = pytest.importorskip("rpstack")
    nu, H = np.array([800.0, 1000.0, 1150.0, 1400.0]), [2.0, 10.0, 50.0]
    tip = Tip(radius=25, length=600, amplitude=50, h0=2)
    sheet = rpstack.graphene(EF=0.3, gamma=40)
    exact = polarizability(tip, rpstack.Stack([sheet], rpstack.sio2), nu, H)

    def slab(t):  # same sheet conductivity spread over a thickness t; eps_z -> infinity removes the out-of-plane response
        eps = lambda v: 1 + 1j * 376.730313668 * sheet.sigma(v, 0.0) / (2 * np.pi * v * 1e-7 * t)
        return polarizability(tip, Sample(rpstack.sio2, [Layer((eps, 1e7), t)]), nu, H)

    e1, e2 = (np.abs(slab(t) / exact - 1).max() for t in (0.04, 0.02))
    assert e2 < 5e-3 and e2 == pytest.approx(e1 / 2, rel=0.1)


def test_plasmon_poles_do_not_spoil_the_contour():
    """Low-loss graphene: rotated and unrotated contours enclose no pole between them and agree."""
    rpstack = pytest.importorskip("rpstack")
    tip = Tip(radius=25, length=600, amplitude=50, h0=2)
    stack = rpstack.Stack([rpstack.graphene(EF=0.4, gamma=20), rpstack.Layer(rpstack.hbn, 10)], 2.1)
    nu = np.linspace(750, 1600, 18)
    a, b = polarizability(tip, stack, nu, [2, 40]), polarizability(tip, stack, nu, [2, 40], theta=0.15)
    assert np.allclose(a, b, rtol=2e-4)
    for local in (True, False):
        s = polarizability(tip, rpstack.Stack([rpstack.graphene(0.2, local=local)], 2.1), [900.0], [5.0])
        assert np.isfinite(s).all() and s.imag > 0


def test_rejects_unsuitable_samples():
    rpstack = pytest.importorskip("rpstack")
    tip = Tip(radius=25, length=600, amplitude=50, h0=2)
    with pytest.raises(ValueError, match="isotropic in the plane"):
        polarizability(tip, rpstack.Stack([rpstack.Layer(rpstack.moo3, 50)], 2.1), [900.0], [5.0])
    with pytest.raises(ValueError, match="GICM"):
        polarizability(tip, rpstack.Stack([rpstack.Layer(4.0, 50)], 2.1), [900.0], [5.0], method="gicm")
    with pytest.raises(TypeError, match="rpstack"):
        polarizability(tip, 11.7, [900.0], [5.0])
