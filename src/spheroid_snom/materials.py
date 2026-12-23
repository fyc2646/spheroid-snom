"""Permittivity models and planar samples (bulk or layered).

Conventions: time dependence exp(-i*omega*t), so absorbing media have Im(eps) > 0.
Frequencies are wavenumbers in cm^-1, lengths in nm.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Sequence, Union

import numpy as np

# A permittivity is a number, an array matching the wavenumber grid, or a callable
# eps(wavenumbers). A uniaxial medium (optic axis normal to the surface) is a tuple
# (eps_in_plane, eps_out_of_plane) of such values.
Permittivity = Union[complex, np.ndarray, Callable[[np.ndarray], np.ndarray]]


# ---------------------------------------------------------------- dielectric models
def drude(nu, nu_p, gamma, eps_inf=1.0):
    """eps_inf * (1 - nu_p^2 / (nu^2 + i*gamma*nu))."""
    nu = np.asarray(nu, float)
    return eps_inf * (1 - nu_p**2 / (nu**2 + 1j * gamma * nu))


def lorentz(nu, strength, nu0, gamma):
    """Additive Lorentz term strength^2 / (nu0^2 - nu^2 - i*gamma*nu)."""
    nu = np.asarray(nu, float)
    return strength**2 / (nu0**2 - nu**2 - 1j * gamma * nu)


def phonon(nu, eps_inf, nu_to, nu_lo, gamma):
    """Polar-crystal TO/LO model eps_inf * (1 + (LO^2 - TO^2) / (TO^2 - nu^2 - i*gamma*nu))."""
    nu = np.asarray(nu, float)
    return eps_inf * (1 + (nu_lo**2 - nu_to**2) / (nu_to**2 - nu**2 - 1j * gamma * nu))


# ---------------------------------------------------------------- samples
@dataclass(frozen=True)
class Layer:
    """A finite layer. `eps` is isotropic or a uniaxial tuple (in-plane, out-of-plane)."""

    eps: Permittivity | tuple
    thickness: float  # nm


@dataclass(frozen=True)
class Sample:
    """Planar sample: `layers` listed from the top (tip side) down, on a semi-infinite substrate.

    Sample(11.7)                                   # bulk Si
    Sample(11.7, [Layer(eps_pmma, 40)])            # 40 nm PMMA on Si
    Sample(11.7, [Layer((eps_x, eps_z), 10)])      # uniaxial (hBN-like) layer
    """

    substrate: Permittivity | tuple
    layers: Sequence[Layer] = field(default_factory=tuple)
    superstrate: complex = 1.0


def check_stack(sample, nu):
    """Reject what cannot stand in for a Sample: anything but an rpstack.Stack that is isotropic in the plane."""
    if isinstance(sample, Sample):
        return
    if not (hasattr(sample, "rp") and hasattr(sample, "layers")):
        raise TypeError(f"expected a Sample or an rpstack.Stack, got {type(sample).__name__}")
    r = sample.rp(np.atleast_1d(np.asarray(nu, float))[:, None], 0.02, np.array([0.0, 45.0, 90.0]), retarded=False)
    if np.any(np.abs(r - r[:, :1]) > 1e-9 * (1 + np.abs(r))):
        raise ValueError("the spheroid model needs a sample that is isotropic in the plane")


def _eval(eps, nu):
    if callable(eps):
        return np.asarray(eps(nu), complex)
    return np.broadcast_to(np.asarray(eps, complex), np.shape(nu)).copy()


def _uniaxial(eps, nu):
    """(eps_in_plane, eps_out_of_plane) arrays over the wavenumber grid."""
    if isinstance(eps, tuple):
        return _eval(eps[0], nu), _eval(eps[1], nu)
    e = _eval(eps, nu)
    return e, e


def _effective(eps, nu):
    """Electrostatic effective permittivity eps_z*kappa and thickness factor kappa = sqrt(eps_x/eps_z).

    Re(kappa) >= 0 makes potentials decay into a semi-infinite medium; finite layers are
    invariant under kappa -> -kappa, so the branch only matters for the substrate.
    """
    ex, ez = _uniaxial(eps, nu)
    kappa = np.sqrt(ex / ez)
    return ez * kappa, kappa


def _stack(r, R, x):
    """(r + R x) / (1 + r R x), rewritten for |x| > 1 so it stays finite."""
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        big = np.abs(x) > 1
        y = 1 / np.where(big, x, 1)
        return np.where(big, (r * y + R) / (y + r * R), (r + R * x) / (1 + r * R * x))


def electrostatic_reflection(sample: Sample, nu, k):
    """Electrostatic reflection coefficient r_e(k) (paper convention: bulk r_e = (1-eps)/(1+eps)).

    nu: wavenumbers, shape (F,); k: in-plane momenta in 1/nm (real or complex), any shape.
    Returns shape (F, *k.shape).
    """
    nu = np.atleast_1d(np.asarray(nu, float))
    k = np.asarray(k)
    if not isinstance(sample, Sample):  # an rpstack.Stack
        return -sample.rp(nu.reshape(-1, *(1,) * k.ndim), k, retarded=False)
    ex = (slice(None),) + (None,) * k.ndim
    eps = [np.full(nu.shape, sample.superstrate, complex)]
    kap = [None]
    for layer in sample.layers:
        e, kp = _effective(layer.eps, nu)
        eps.append(e)
        kap.append(kp)
    eps.append(_effective(sample.substrate, nu)[0])
    R = np.broadcast_to(((eps[-2] - eps[-1]) / (eps[-2] + eps[-1]))[ex], nu.shape + k.shape)
    for j in range(len(sample.layers), 0, -1):
        x = np.exp(-2 * k[None] * (kap[j] * sample.layers[j - 1].thickness)[ex])
        r = ((eps[j - 1] - eps[j]) / (eps[j - 1] + eps[j]))[ex]
        R = _stack(r, R, x)
    return R


def fresnel_rp(sample: Sample, nu, angle_deg):
    """Far-field Fresnel coefficient r_p (transfer matrix) for the far-field factor (1 + r_p)^2.

    Convention: r_p -> +1 for a perfect conductor, so (1 + r_p) is the enhancement of the
    vertical field at the surface. Uniaxial media use eps_in_plane/kz with
    kz = sqrt(eps_x k0^2 - (eps_x/eps_z) kx^2).
    """
    nu = np.atleast_1d(np.asarray(nu, float))
    k0 = 2 * np.pi * nu * 1e-7  # 1/nm
    kx = k0 * np.sqrt(sample.superstrate) * np.sin(np.radians(angle_deg))
    if not isinstance(sample, Sample):
        return sample.rp(nu, kx)

    def admittance(eps):
        ex, ez = _uniaxial(eps, nu)
        kz = np.sqrt(ex * k0**2 - ex / ez * kx**2 + 0j)
        kz = np.where(kz.imag < 0, -kz, kz)
        return ex / kz, kz

    media = [sample.superstrate, *[layer.eps for layer in sample.layers], sample.substrate]
    Y, KZ = zip(*(admittance(e) for e in media))
    R = (Y[-1] - Y[-2]) / (Y[-1] + Y[-2])
    for j in range(len(sample.layers), 0, -1):
        x = np.exp(2j * KZ[j] * sample.layers[j - 1].thickness)
        r = (Y[j] - Y[j - 1]) / (Y[j] + Y[j - 1])
        R = (r + R * x) / (1 + r * R * x)
    return R
