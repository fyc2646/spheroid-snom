# Verification against the published results

Run `python verification/fetch_figures.py`, then `python verification/verify_paper.py` (about 3 min).
It writes `out/summary.md`, the overlays `out/<figure>.png` (our curves as black dashes on the
paper's figure) and `out/summary.png`. Only `summary.md` and `summary.png` are committed.

![summary](out/summary.png)

## Method

Each case uses the tip, material and normalization parameters stated in the paper. A perfect
conductor is used for the tip, as in the papers' FEM comparisons, and gold is a Drude model.

The published curves are digitized from the figure images by color. For every digitized
pixel we report its distance to our curve in image pixels, then convert to data units on the
vertical axis. The plotted lines and FEM markers are 3–8 px wide. A median distance of 1–2 px
therefore means our curve runs inside the printed line.

## Results

| Published figure | Compared curves | Median distance | 95th percentile |
|---|---|---|---|
| Bulk paper (ESM) Fig. 2b: hypothetical Drude+Lorentz bulk / gold, n = 2, 4, amplitude and phase (theory and FEM) | 4 | 1.2–2.4 px (0.009–0.027) | 4.6–6.8 px |
| ESM Fig. S3c: absolute \|p\| vs gap over SiC and gold at 940 cm⁻¹ (FEM) | 2 | 0.45–0.69 px (0.003–0.005 × 10⁻³⁰ C·m) | 2.1–2.3 px |
| ESM Fig. S3e: absolute \|p\| spectra over SiC, H = 1, 2.5, 6.7, 31 nm (FEM) | 4 | 0.44–1.03 px (0.005–0.011 × 10⁻³⁰ C·m) | 1.3–3.8 px |
| Layered paper (MESM) Fig. 1e: 20 nm hypothetical layer on Si / Si, n = 2–4, amplitude and phase (FEM) | 6 | 0.41–0.89 px (0.003–0.007) | 1.6–2.6 px |
| MESM Fig. S4b: SiC films 5, 15, 30, 60, 100 nm on Si, n = 2, amplitude and phase (FEM) | 10 | 0.39–1.48 px (0.010–0.028) | 2.1–3.0 px |

The hBN multilayer (MESM S9, hBN 10 nm / Si 20 nm / hBN 10 nm / Si) is solved with the Fourier
integral method, as in the paper. It is compared with the values stated in the text:

| Band | Paper | This package |
|---|---|---|
| type I | maxima 1.8–2.6 at 801–806 cm⁻¹ | n = 2: 1.85 at 806.5; n = 3: 2.20 at 803.2; n = 4: 2.62 at 801.2 |
| type II | maxima 1.4–1.7 at ≈1376 cm⁻¹ | n = 2: 1.43 at 1375.8; n = 3: 1.56 at 1376.2; n = 4: 1.69 at 1376.2 |

Full per-curve numbers are in [out/summary.md](out/summary.md).

## Findings along the way

- **Figure S4 does not state H0.** H0 = 2 nm reproduces the FEM curves: median distance 0.4–0.9 px for the amplitude. H0 = 3 nm, the value used for the neighboring Fig. S3, does not (0.9–1.6 px, with the 100 nm peak 18 % too high). 2 nm is also the value used for Figs. S5 and S6.
- **The S4b legends disagree.** The "Simulation" legend labels purple as 30 nm and blue as 100 nm, while the "Analytic" legend labels purple 100 nm. The curves follow the Analytic legend.
- **The contour direction must be chosen per frequency.** The paper rotates the Fourier-integral contour into the complex plane. For backward-wave modes (films with −1 < ε < 0, the hBN type-I band) the poles of r_e lie *below* the real axis. For forward waves (ε < −1, hBN type II) they lie *above* it. A fixed downward rotation gave a 15 % error at 960 cm⁻¹ for 30 nm SiC and a spurious 4× spike in the hBN type-I band. The package chooses the side per frequency (see the README).
- **The tapping cycle needs a graded grid.** Near contact α(H) changes on the scale of H0, so a uniform phase grid under-samples it for low-loss resonances. With 64 uniform points, harmonics 2–4 of bulk SiC (A = 50 nm, H0 = 2 nm) were off by up to 9 %, visible as ripples. The package grades the grid toward contact and scales the point count with √(A/H0); the default then agrees with a 2048-point grid to about 1e-4. The figure comparisons above use lossier materials or were already converged, and did not change.
- **Sign convention.** The papers write the potential of the incident field as +E0·z, so their α has the opposite sign to the physical polarizability. The package returns the physical sign. Normalized spectra are unaffected.

## Internal checks (`tests/`, about 1 min)

- Legendre Q_n against mpmath: about 1e-15.
- Coupling integrals J_nm (quadrature of Eq. S76) against the ₄F₃ closed form (Eq. S77): about 1e-14. The direct integral over the spheroid surface (Eq. S21) agrees to the same precision.
- A spheroid far from the sample reproduces the analytic polarizability of a free, perfectly conducting prolate spheroid to 1e-9.
- A tip with ε = −10⁸ reproduces the perfect-conductor limit, and a uniaxial bulk sample equals the isotropic one with ε̄ = √(ε_x ε_z).
- For layers, the Fourier integral method agrees with the exact image-charge series (Eq. S41) to 1e-9, and GICM (12 images) to 1e-6.
- A "layer" made of the substrate material reproduces the bulk result.
- The default tapping grid agrees with a 1024-point grid to 1e-3 at a strong SiC resonance.
- An independent charge-simulation solver (`assets/fieldmap.py`, ring charges collocated on the tip surface) gives the same polarizability to between 1e-8 and 5e-3.

## Not verified

The papers' comparisons with **measured** spectra are not reproduced here: PMMA and quartz (bulk paper Fig. 3), PMMA films and SiC/InAs (layered paper Figs. 2, 3). They need:
- the measured data;
- the far-field factor at the experimental angle of incidence, which is not stated;
- the H0 averaging and interferometer smoothing described in the papers.

The model pieces are all available: `far_field_angle`, `reference_h0`, and averaging over `replace(tip, h0=...)`.

## Sources

`fetch_figures.py` downloads the figure images used for digitization into `paper_figs/`: two
HTML figures of arXiv:2611.01057v2 and pages 6 and 23 of arXiv:2508.16365v2 rendered at 300 dpi.
Both papers are CC BY-NC-ND 4.0, so the images and the overlays drawn on them are not
redistributed with this package.
