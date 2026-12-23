<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo-dark.svg">
    <img src="assets/logo-light.svg" alt="spheroid-snom" width="440">
  </picture>
</p>

<p align="center"><strong>Unofficial Python implementation of the Voronin–Hillenbrand–Nikitin spheroid model of s-SNOM spectra</strong></p>

<p align="center">
  <a href="https://github.com/fyc2646/spheroid-snom/actions/workflows/tests.yml"><img src="https://github.com/fyc2646/spheroid-snom/actions/workflows/tests.yml/badge.svg" alt="tests"></a>
  <img src="https://img.shields.io/badge/python-3.10%2B-3776ab" alt="Python 3.10+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-97ca00" alt="MIT license"></a>
  <a href="https://arxiv.org/abs/2508.16365"><img src="https://img.shields.io/badge/arXiv-2508.16365-b31b1b" alt="arXiv 2508.16365"></a>
  <a href="https://arxiv.org/abs/2611.01057"><img src="https://img.shields.io/badge/arXiv-2611.01057-b31b1b" alt="arXiv 2611.01057"></a>
</p>

<p align="center">
  <a href="#install">Install</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#how-it-works">How it works</a> ·
  <a href="#verification">Verification</a>
</p>

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/showcase-dark.png">
    <img src="assets/showcase-light.png" alt="Near field under the tip and near-field spectra of SiC films" width="100%">
  </picture>
</p>

<p align="center"><em>Left: field under the tip at the near-field resonance of SiC (909 cm⁻¹). Right: third-harmonic spectra of bulk SiC and of SiC films on Si, normalized to Si. Both are computed with this repository.</em></p>

> [!NOTE]
> **I am not an author of these papers, and this repository is not affiliated with their authors.**
> The model is entirely their work. This is an independent implementation written from the
> equations in the papers. Please cite the papers, not this repository, when you use the model.
> The authors' own tools are listed under [Related tools](#related-tools).

`spheroid-snom` computes scattering-type near-field (s-SNOM) spectra with the exact
quasi-electrostatic prolate-spheroid model developed by K. V. Voronin, R. Hillenbrand,
A. Y. Nikitin and co-authors:

- **Bulk samples:** K. V. Voronin, I. Herrero León, R. Hillenbrand, A. Y. Nikitin,
  *Quantitative Analytical Spheroid Model for Scattering-Type Scanning Near-Field Optical
  Spectroscopy*, Adv. Opt. Mater. (2025), [arXiv:2508.16365](https://arxiv.org/abs/2508.16365).
- **Layered samples:** K. V. Voronin, E. Vicentini, L. Mester, R. Hillenbrand, A. Y. Nikitin,
  *… of Layered Samples*, [arXiv:2611.01057](https://arxiv.org/abs/2611.01057).

What it gives you:

- **No fitted parameters.** The inputs are the tip geometry (apex radius R, length L), the
  tapping amplitude A, the minimum gap H0 and the permittivities.
- **Bulk and layered samples,** with any number of layers, including uniaxial ones such as hBN.
- **A plain Python API** that returns numpy arrays: all harmonics in one call, or the
  polarizability against height.
- **Checked against the papers:** it reproduces five published figures to within the printed
  line width. See [Verification](#verification).

## Install

```bash
pip install git+https://github.com/fyc2646/spheroid-snom
```

For development, clone the repository and run:

```bash
uv venv && uv pip install -e ".[test,verify]"   # or: pip install -e ".[test,verify]"
```

Requires numpy and scipy only.

## Quick start

```python
import numpy as np
from spheroid_snom import Tip, Sample, Layer, nearfield_spectrum, phonon, drude, lorentz

tip = Tip(radius=30, length=600, amplitude=50, h0=2)          # nm; perfect-conductor tip
sic = lambda nu: phonon(nu, eps_inf=6.6, nu_to=797, nu_lo=973, gamma=6)
nu  = np.arange(750, 1050, 1.0)                               # cm^-1

# bulk sample, normalized to Si: complex sigma_n, shape (harmonics, wavenumbers)
s = nearfield_spectrum(tip, Sample(sic), nu, harmonics=(2, 3, 4), reference=Sample(11.7))
amplitude, phase = np.abs(s), np.unwrap(np.angle(s))

# 20 nm film on Si; layers are listed top-down and can be stacked
film = Sample(11.7, [Layer(sic, 20)])
s = nearfield_spectrum(tip, film, nu, reference=Sample(11.7))
```

[examples/quickstart.py](examples/quickstart.py) plots both:

<p align="center"><img src="examples/quickstart.png" alt="Bulk SiC and a 20 nm SiC film on Si" width="560"></p>

### Graphene and other 2D materials

A stack from [rpstack](https://github.com/fyc2646/rpstack) (0.3 or later) works as the sample. That adds graphene, other
conductive sheets, and its material library:

```python
from rpstack import Stack, graphene, sio2

stack = Stack([graphene(EF=0.4)], substrate=sio2)
s = nearfield_spectrum(tip, stack, nu, reference=Sample(11.7))
```

The stack must be isotropic in the plane, so no α-MoO₃, and needs the default `method="fim"`.

### Options

| Option | Meaning |
|---|---|
| `Sample(substrate, layers=[Layer(eps, d), ...])` | `eps` is a number, an array over `nu`, or a function `eps(nu)` |
| uniaxial medium | `(eps_in_plane, eps_out_of_plane)` tuple, optic axis normal to the surface (hBN) |
| `Tip(..., eps=...)` | tip permittivity (number, array or function); default `None` = perfect conductor |
| `reference=`, `reference_h0=` | normalize to a reference sample, optionally at its own minimum gap |
| `far_field_angle=` | include the far-field factor (1 + r_p)^2 at this angle of incidence (degrees); off by default |
| `method="fim"` / `"gicm"` | layered samples: exact Fourier integral (default) or the paper's fitted image charges (`n_images`) |
| `n_multipoles=40` | multipole truncation order N |
| `n_heights=15` | gap heights at which α is computed, graded toward contact; a rational fit in log H fills in the rest of the tapping cycle |
| `n_tapping=` | instead, sum the exact α directly over this many points per tapping period (no fit) |

Lower-level functions:
- `polarizability(tip, sample, nu, heights)` returns α_z(H) in nm³.
- `demodulate(...)` returns α_n.
- `dipole_moment(alpha, field)` converts α to p_z in C·m.
- `electrostatic_reflection(sample, nu, k)` returns r_e(k).
- `fresnel_rp(sample, nu, angle)` returns the far-field Fresnel coefficient.

Material helpers `drude`, `lorentz` and `phonon` add up into dielectric functions.

Conventions: lengths in nm, frequencies in cm⁻¹, time dependence exp(−iωt), so lossy media have
Im ε > 0 and absorption gives a positive near-field phase.

To reproduce the paper's experimental comparisons, average spectra over a range of H0
(`np.mean([nearfield_spectrum(replace(tip, h0=h), ...) for h in hs], 0)`) and convolve with the
interferometer line shape. Both are ordinary post-processing steps and are not built in.

## How it works

The tip is a prolate spheroid (apex radius R, length L) that taps at amplitude A with minimum gap
H0. Its surface charge is expanded in Legendre multipoles and solved exactly against the sample's
electrostatic response. That response is a single image charge for a bulk sample, and a Fourier
integral over the reflection coefficient r_e(k) for a layered stack. The response depends strongly
and nonlinearly on the gap, so tapping puts signal at the harmonics of the tapping frequency.
Demodulating at harmonic n gives the near-field signal s_n.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/tapping-dark.gif">
    <img src="assets/tapping-light.gif" alt="One tapping cycle: field under the tip, tip response in time, and its harmonics" width="820">
  </picture>
</p>

In detail:

1. **Geometry and multipoles.** These come from the bulk paper's supplement (Eqs. S27–S32).
   The coupling integrals J_nm are evaluated through their Fourier–Bessel form (layered paper
   Eq. S76) by Gauss–Legendre quadrature. They match the closed-form ₄F₃ expression (Eq. S77)
   and the direct integral over the spheroid surface (Eq. S21) to about 1e-14.
2. **Layered samples (FIM, Eq. S66).** The coupling is β·J → −∫ r_e(k) K_nm(k) dk, with r_e
   from the usual layer recursion. Uniaxial layers use ε̄ = ε_z·√(ε_x/ε_z) and an effective
   thickness d·√(ε_x/ε_z).
3. **Contour choice.** The integration contour is rotated into the complex k plane, as the
   paper does. Guided modes put poles of r_e just *above* the real axis for forward waves
   (ε < −1 films, hBN type II) and just *below* it for backward waves (−1 < ε < 0 films, hBN
   type I). A fixed rotation direction therefore silently gives wrong spectra in one of the
   two regimes. The code picks the side per frequency by checking scalar test integrals
   against a fine real-axis reference. If neither side is clean, it falls back to a refined
   real-axis rule.
4. **GICM (Eqs. 14–16).** Also available. It fits r_e as a polynomial in e^{−2k d_eff} and
   reuses the bulk coupling integrals at shifted heights.

## Verification

`tests/` runs in about a minute. It checks the special functions against mpmath and J_nm against
the ₄F₃ closed form. It also checks the free-spheroid and perfect-conductor limits and that a
uniaxial bulk sample matches its geometric-mean permittivity. For layers it checks FIM against
GICM and against the exact image-charge series of Eq. S41, to 1e-9.

`verification/verify_paper.py` recomputes published figures with the parameters stated in the
papers. It digitizes the papers' curves by color and reports the distance from every digitized
pixel to our curve. See [verification/REPORT.md](verification/REPORT.md). The figures are not
redistributed here (the papers are CC BY-NC-ND 4.0), so download them from arXiv first; this
needs `pdftoppm` from poppler:

```bash
python verification/fetch_figures.py   # writes verification/paper_figs/
python verification/verify_paper.py    # about 3 min; overlays go to verification/out/
```

The FEM-validated figures reproduced are bulk Figs. 2b, S3c and S3e, and layered Figs. 1e and S4b.
Median deviations are 0.4–2.4 px, inside the printed line width. The hBN-multilayer peak values
stated in the layered paper's text (1.8–2.6 at 801–806 cm⁻¹ and 1.4–1.7 at ≈1376 cm⁻¹) come out
as 1.85/2.20/2.62 and 1.43/1.56/1.69.

![verification](verification/out/summary.png)

## Limits

These are inherited from the model:
- quasi-electrostatic (no retardation or antenna effects of the tip);
- vertical polarization only;
- laterally homogeneous samples.

L is an effective parameter, and H0 is usually a fitting parameter (see the papers).

## Related tools

This is an independent implementation written from the papers' equations; it does not use the
authors' code. The authors publish their own tools: a MATLAB app, a notebook and a browser
calculator at [Voronin-Kirill/s-SNOM_spectra](https://github.com/Voronin-Kirill/s-SNOM_spectra),
and the hosted s-SNOM Spectrum Calculator (https://snomcalculator.streamlit.app/) described in the
layered paper. Please cite the papers when you use the model.

The graphics on this page are regenerated by `python assets/make_assets.py`. The field maps come
from a separate charge-simulation solver, [assets/fieldmap.py](assets/fieldmap.py), whose
polarizability agrees with the package's.

## License

MIT. See [LICENSE](LICENSE).
