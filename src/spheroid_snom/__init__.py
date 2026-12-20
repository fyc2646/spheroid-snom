"""Exact prolate-spheroid model of s-SNOM for bulk and layered samples (Voronin et al.)."""

from .core import Tip, demodulate, dipole_moment, legendre_pq, nearfield_spectrum, polarizability, tapping_heights
from .materials import Layer, Sample, drude, electrostatic_reflection, fresnel_rp, lorentz, phonon

__all__ = [
    "Tip", "Sample", "Layer", "nearfield_spectrum", "demodulate", "polarizability",
    "tapping_heights", "dipole_moment", "drude", "lorentz", "phonon",
    "electrostatic_reflection", "fresnel_rp", "legendre_pq",
]
__version__ = "0.2.1"
