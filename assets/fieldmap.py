"""Near-field map around the spheroid tip above a bulk sample, for the README graphics.

Independent of the package's multipole solver: a charge-simulation method with ring charges on
a confocal inner spheroid, collocated on the tip surface (perfect conductor, neutral), plus the
sample's image (-beta) or transmitted (1 - beta) field. Its dipole moment is checked against
spheroid_snom.polarizability in __main__.
"""
import numpy as np
from scipy.special import ellipk


def ring_potential(rho, z, r0, z0):
    """Potential of a unit-charge ring (radius r0, height z0) at (rho, z), Gaussian units."""
    d2 = (rho + r0) ** 2 + (z - z0) ** 2
    return 2 / np.pi * ellipk(4 * rho * r0 / d2) / np.sqrt(d2)


def solve_tip(tip, eps, H, n=500, inset=0.35):
    """Ring charges q (for E0 = 1) on an inner confocal spheroid; apex at height H above z = 0."""
    a, b, c = tip.a, tip.b, tip.c
    beta = (eps - 1) / (eps + 1)
    eta = np.cos(np.pi * (np.arange(n) + 0.5) / n)
    zc = H + a
    a_s = a - inset * tip.radius
    b_s = np.sqrt(a_s**2 - c**2)
    src = (b_s * np.sqrt(1 - eta**2), zc + a_s * eta)
    col = (b * np.sqrt(1 - eta**2), zc + a * eta)
    G = ring_potential(col[0][:, None], col[1][:, None], src[0][None], src[1][None])
    G = G - beta * ring_potential(col[0][:, None], col[1][:, None], src[0][None], -src[1][None])
    A = np.zeros((n + 1, n + 1), complex)
    A[:n, :n], A[:n, n], A[n, :n] = G, -1, 1
    rhs = np.append(col[1].astype(complex), 0)  # phi_q - V0 = E0 z on the surface
    q = np.linalg.solve(A, rhs)[:n]
    return src, q, beta


def potential(rho, z, src, q, beta, eps):
    """Total potential (E0 = 1) on a grid; above the sample includes the image, below the transmitted part."""
    rho, z = np.broadcast_arrays(rho, z)
    phi = np.zeros(rho.shape, complex)
    up = z >= 0
    for r0, z0, qj in zip(*src, q):
        phi[up] += qj * (ring_potential(rho[up], z[up], r0, z0) - beta * ring_potential(rho[up], z[up], r0, -z0))
        phi[~up] += qj * (1 - beta) * ring_potential(rho[~up], z[~up], r0, z0)
    return phi - np.where(up, z, z / eps)


if __name__ == "__main__":
    from spheroid_snom import Tip, Sample, polarizability
    tip = Tip(radius=25, length=600)
    for eps, H in [(1.0, 1e6), (11.7, 2), (-1e6, 2), (-2.5 + 0.3j, 2), (-1.2 + 0.1j, 2)]:
        src, q, beta = solve_tip(tip, eps, H)
        a_csm = (q * src[1]).sum()
        a_pkg = polarizability(tip, Sample(eps), [1000.0], [H], n_multipoles=60).ravel()[0]
        print(f"eps={eps!s:>12} H={H:g}: CSM {a_csm:.5g}  package {a_pkg:.5g}  rel diff {abs(a_csm/a_pkg-1):.1e}")
