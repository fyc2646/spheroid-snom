"""Reproduce published results of the exact spheroid model and measure the agreement.

Bulk model  (ESM):  Voronin et al., Adv. Opt. Mater. 2025 / arXiv:2508.16365
Layered model (MESM): Voronin et al., arXiv:2611.01057v2

Each case recomputes a published figure with the parameters stated in the paper, digitizes
the paper's curves from the figure image by color, and reports the distance (in image
pixels) between every digitized curve pixel and our curve. Overlays are written to out/.
Run:  python verification/verify_paper.py
"""

from __future__ import annotations

import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree

from spheroid_snom import (Layer, Sample, Tip, dipole_moment, drude, lorentz, nearfield_spectrum,
                           phonon, polarizability)

HERE = Path(__file__).parent
FIGS, OUT = HERE / "paper_figs", HERE / "out"
OUT.mkdir(exist_ok=True)

# ------------------------------------------------------------------ materials from the papers
def hypothetical(nu):  # ESM Fig. 2a / MESM Fig. 1d
    return drude(nu, 500, 150, 5) + lorentz(nu, 1200, 1000, 60) + lorentz(nu, 500, 1800, 30)


def sic_esm(nu):  # ESM Eq. S58: eps_inf (1 + (LO^2-TO^2)/(TO^2-w^2-i g w) - wp^2/(w^2+i gp w))
    return phonon(nu, 6.56, 797, 971, 3.3) - 6.56 * 275**2 / (nu**2 + 450j * nu)


def sic_mesm(nu):  # MESM Eq. S81
    return phonon(nu, 6.6, 797, 973, 6)


GOLD = lambda nu: drude(nu, 72500, 216)  # Ordal-type Drude gold; |eps| ~ 1e4, i.e. nearly PEC
HBN = (lambda nu: phonon(nu, 4.9, 1366.2, 1610, 7), lambda nu: phonon(nu, 2.95, 760, 825, 2))  # S80


# ------------------------------------------------------------------ digitizer
def lin(p0, v0, p1, v1):
    """Pixel <-> value maps from two reference ticks."""
    return (lambda v: p0 + (np.asarray(v) - v0) * (p1 - p0) / (v1 - v0),
            lambda p: v0 + (np.asarray(p) - p0) * (v1 - v0) / (p1 - p0))


def digitize(img, box, color, masks=(), max_run=14):
    """Pixel centers of a colored curve: per column, the centers of short runs of matching pixels."""
    x0, x1, y0, y1 = box
    sub = img[y0:y1, x0:x1]
    hit = color(sub[..., 0], sub[..., 1], sub[..., 2])
    for mx0, mx1, my0, my1 in masks:
        hit[max(my0 - y0, 0):max(my1 - y0, 0), max(mx0 - x0, 0):max(mx1 - x0, 0)] = False
    pts = []
    for j in range(hit.shape[1]):
        rows = np.flatnonzero(hit[:, j])
        if rows.size == 0:
            continue
        for run in np.split(rows, np.flatnonzero(np.diff(rows) > 2) + 1):
            if len(run) <= max_run:
                pts.append((x0 + j, y0 + run.mean()))
    return np.array(pts).reshape(-1, 2)


def distances(pts, curve_px):
    """Distance from each digitized pixel to our curve (densified polyline, pixel units)."""
    c = np.asarray(curve_px)
    seg = np.hypot(*np.diff(c, axis=0).T)
    n = np.maximum(np.ceil(seg / 0.25).astype(int), 1)
    dense = np.concatenate([np.linspace(c[i], c[i + 1], n[i], endpoint=False) for i in range(len(seg))] + [c[-1:]])
    return cKDTree(dense).query(pts)[0]


RESULTS = []


def compare(fig, img, panels, title):
    """panels: list of dicts(box, xmap, ymap, curves=[(label, color_fn, x, y)], masks)."""
    fig_ax = plt.figure(figsize=(img.shape[1] / 150, img.shape[0] / 150), dpi=150)
    ax = fig_ax.add_axes([0, 0, 1, 1])
    ax.imshow(img)
    ax.axis("off")
    for p in panels:
        xpx, _ = p["xmap"]
        ypx, _ = p["ymap"]
        for label, color, x, y in p["curves"]:
            cpx = np.column_stack([xpx(x), ypx(y)])
            inside = (cpx[:, 0] >= p["box"][0]) & (cpx[:, 0] <= p["box"][1])
            cpx = cpx[inside]
            ax.plot(cpx[:, 0], cpx[:, 1], "k--", lw=0.8, dashes=(3, 2))
            pts = digitize(img, p["box"], color, p.get("masks", ()))
            d = distances(pts, cpx)
            vscale = abs(p["ymap"][1](0) - p["ymap"][1](1))  # data units per pixel
            RESULTS.append(dict(figure=title, panel=p["name"], curve=label, n=len(d),
                                median_px=np.median(d), p95_px=np.percentile(d, 95),
                                median_data=np.median(d) * vscale, p95_data=np.percentile(d, 95) * vscale,
                                key=f"{fig}:{p['name']}", x=x, y=y,
                                xd=p["xmap"][1](pts[:, 0]), yd=p["ymap"][1](pts[:, 1])))
    fig_ax.savefig(OUT / f"{fig}.png", dpi=150)
    plt.close(fig_ax)


def load(name):
    return np.asarray(Image.open(FIGS / name).convert("RGB")).astype(int)


def unwrap(z):
    return np.unwrap(np.angle(z))


# color predicates
BLUE = lambda r, g, b: (b > 90) & (r < 70) & (g < 70)
RED = lambda r, g, b: (r > 120) & (g < 70) & (b < 70)
GREEN = lambda r, g, b: (g > 80) & (r < 70) & (b < 70)
YELLOW = lambda r, g, b: (r > 180) & (g > 140) & (b < 110)
ORANGE = lambda r, g, b: (r > 180) & (g > 80) & (g < 175) & (b < 70)
PURPLE = lambda r, g, b: (r > 100) & (b > 130) & (g < 70)


# ------------------------------------------------------------------ cases
def esm_fig2():
    """ESM Fig. 2b: bulk hypothetical material / gold, n = 2, 4, PEC tip, R=25, L=600, A=50, H0=2."""
    tip = Tip(radius=25, length=600, amplitude=50, h0=2)
    nu = np.arange(100, 2001, 2.0)
    s = nearfield_spectrum(tip, Sample(hypothetical), nu, (2, 4), reference=Sample(GOLD))
    img = load("esm_page6_fig2.png")
    x = lin(1224, 800, 2051, 2000)
    legend = lambda top: [(1570, 1815, top + 15, top + 160)]
    panels = [
        dict(name="|a2/a2Au|", box=(744, 2049, 1250, 1607), xmap=x, ymap=lin(1609.5, 0, 1341.5, 2),
             curves=[("n=2", BLUE, nu, np.abs(s[0]))], masks=legend(1247)),
        dict(name="arg(a2/a2Au)", box=(744, 2049, 1618, 1963), xmap=x, ymap=lin(1965.5, 0, 1790, 2),
             curves=[("n=2", BLUE, nu, unwrap(s[0]))], masks=legend(1610)),
        dict(name="|a4/a4Au|", box=(744, 2049, 1975, 2330), xmap=x, ymap=lin(2332.5, 0, 2064, 2),
             curves=[("n=4", BLUE, nu, np.abs(s[1]))], masks=legend(1966)),
        dict(name="arg(a4/a4Au)", box=(744, 2049, 2342, 2686), xmap=x, ymap=lin(2689, 0, 2513, 2),
             curves=[("n=4", BLUE, nu, unwrap(s[1]))], masks=legend(2333)),
    ]
    compare("esm_fig2b", img, panels, "ESM Fig. 2b (bulk, vs FEM)")


def esm_figS3():
    """ESM Fig. S3c,e: absolute dipole moment for E0 = 1 V/m, PEC tip, R=25, L=600."""
    tip = Tip(radius=25, length=600)
    img = load("esm_page23_figS3.png")
    H = np.geomspace(1, 62, 600)
    p = lambda eps, nu, h: np.abs(dipole_moment(polarizability(tip, Sample(eps), nu, h, n_multipoles=60))) / 1e-30
    c_panel = dict(name="c: |p| vs H at 940 cm-1", box=(985, 1429, 1627, 1985),
                   xmap=(lambda v: 982 + 252 * np.log10(v), lambda q: 10 ** ((q - 982) / 252)),
                   ymap=lin(1987, 0, 1842, 1), masks=[(984, 1200, 1626, 1790)],
                   curves=[("SiC", RED, H, p(sic_esm, [940.0], H)[0]), ("Au", BLUE, H, p(GOLD, [940.0], H)[0])])
    nu = np.arange(890, 960.01, 0.1)
    e_curves = [(f"H={h} nm", col, nu, p(sic_esm, nu, [h])[:, 0])
                for h, col in ((1.0, BLUE), (2.5, GREEN), (6.7, YELLOW), (31, RED))]
    e_panel = dict(name="e: |p| vs frequency", box=(1522, 1967, 1627, 1985), xmap=lin(1583.6, 900, 1969, 960),
                   ymap=lin(1987, 0, 1715, 3), masks=[(1795, 1968, 1626, 1776)], curves=e_curves)
    compare("esm_figS3", img, [c_panel, e_panel], "ESM Fig. S3 (bulk, absolute, vs FEM)")


def mesm_fig1():
    """MESM Fig. 1e: 20 nm hypothetical layer on Si / bulk Si, n = 2-4, R=30, L=600, A=50, H0=3."""
    tip = Tip(radius=30, length=600, amplitude=50, h0=3)
    nu = np.arange(100, 2001, 3.0)
    s = nearfield_spectrum(tip, Sample(12.0, [Layer(hypothetical, 20)]), nu, (2, 3, 4), reference=Sample(12.0))
    img = load("mesm_fig1.png")
    x = lin(1181.5, 400, 1801, 1600)
    cols = (BLUE, RED, GREEN)
    panels = [
        dict(name="amplitude", box=(1030, 2006, 619, 870), xmap=x, ymap=lin(873, 0, 744.5, 1),
             curves=[(f"n={n}", cols[i], nu, np.abs(s[i])) for i, n in enumerate((2, 3, 4))]),
        dict(name="phase", box=(1030, 2006, 876, 1127), xmap=x, ymap=lin(1129.5, 0, 1001, 1),
             masks=[(1600, 2006, 876, 1065)],
             curves=[(f"n={n}", cols[i], nu, unwrap(s[i])) for i, n in enumerate((2, 3, 4))]),
    ]
    compare("mesm_fig1e", img, panels, "MESM Fig. 1e (20 nm layer, vs FEM)")


def mesm_figS4():
    """MESM Fig. S4b: SiC layers (5-100 nm) on Si / bulk Si, n = 2, R=30, L=600, A=50.

    The paper does not state H0 for this figure; H0 = 2 nm (as in its Figs. S5, S6) fits the FEM
    curves best (scan of 1.5-3 nm: median distance 0.5-0.9 px at 2 nm vs 0.9-1.6 px at 3 nm).
    """
    tip = Tip(radius=30, length=600, amplitude=50, h0=2)
    nu = np.arange(700, 1100.01, 1.0)
    img = load("mesm_figS4.png")
    x = lin(649, 800, 832.5, 1000)
    amp, ph = [], []
    for d, col in ((5, RED), (15, ORANGE), (30, GREEN), (60, BLUE), (100, PURPLE)):
        s = nearfield_spectrum(tip, Sample(12.0, [Layer(sic_mesm, d)]), nu, (2,), reference=Sample(12.0),
                               n_multipoles=50)[0]
        amp.append((f"{d} nm", col, nu, np.abs(s)))
        ph.append((f"{d} nm", col, nu, unwrap(s)))
    panels = [dict(name="amplitude", box=(559, 922, 48, 340), xmap=x, ymap=lin(341.5, 0, 144.5, 6),
                   masks=[(559, 730, 48, 240)], curves=amp),
              dict(name="phase", box=(559, 922, 348, 636), xmap=x, ymap=lin(637.5, 0, 415.5, 3),
                   masks=[(559, 760, 405, 565)], curves=ph)]
    compare("mesm_figS4b", img, panels, "MESM Fig. S4b (SiC layers, vs FEM)")


def mesm_hbn():
    """MESM Section S9 text: hBN/Si/hBN/Si peak amplitudes and positions."""
    tip = Tip(radius=30, length=600, amplitude=50, h0=2)
    s = Sample(12.0, [Layer(HBN, 10), Layer(12.0, 20), Layer(HBN, 10)])
    lines = []
    for band, (lo, hi), stated in (("type I", (760, 840), "1.8-2.6 at 801-806 cm-1"),
                                   ("type II", (1340, 1420), "1.4-1.7 at ~1376 cm-1")):
        nu = np.arange(lo, hi + 0.01, 0.25)
        a = np.abs(nearfield_spectrum(tip, s, nu, (2, 3, 4), reference=Sample(12.0), n_multipoles=60, n_tapping=80))
        got = ", ".join(f"n={n}: {a[i].max():.2f} at {nu[a[i].argmax()]:.1f}" for i, n in enumerate((2, 3, 4)))
        lines.append(f"| hBN {band} band | paper: {stated} | ours: {got} |")
    return lines


def summary_figure():
    """Our curves (lines) over the digitized published curves (gray dots), one panel per figure."""
    picks = [("esm_fig2b:|a4/a4Au|", "Bulk, ESM Fig. 2b: |a4/a4,Au| (FEM-validated)", "wavenumber (cm$^{-1}$)"),
             ("esm_figS3:e: |p| vs frequency", "Bulk, ESM Fig. S3e: |p| (10$^{-30}$ C m), H = 1-31 nm", "wavenumber (cm$^{-1}$)"),
             ("mesm_fig1e:amplitude", "20 nm layer, MESM Fig. 1e: |a_n/a_n,Si|, n = 2-4", "wavenumber (cm$^{-1}$)"),
             ("mesm_figS4b:amplitude", "SiC films 5-100 nm, MESM Fig. S4b: |a2/a2,Si|", "wavenumber (cm$^{-1}$)")]
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    for ax, (key, title, xlabel) in zip(axes.ravel(), picks):
        rows = [r for r in RESULTS if r["key"] == key]
        for i, r in enumerate(rows):
            ax.plot(r["xd"], r["yd"], ".", color="0.6", ms=2.5, label="paper (digitized)" if i == 0 else None)
        for i, r in enumerate(rows):
            ax.plot(r["x"], r["y"], lw=1.1, color=f"C{i}", label=f"this package, {r['curve']}")
        lo, hi = min(r["xd"].min() for r in rows), max(r["xd"].max() for r in rows)
        ax.set_xlim(lo, hi)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(xlabel, fontsize=8)
        ax.legend(fontsize=6.5, frameon=False)
        ax.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "summary.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    t0 = time.time()
    for case in (esm_fig2, esm_figS3, mesm_fig1, mesm_figS4):
        t = time.time()
        case()
        print(f"{case.__name__}: {time.time() - t:.1f} s")
    summary_figure()
    hbn = mesm_hbn()
    rows = ["| figure | panel | curve | pixels | median dist (px) | 95% (px) | median (data) | 95% (data) |",
            "|---|---|---|---|---|---|---|---|"]
    rows += [f"| {r['figure']} | {r['panel']} | {r['curve']} | {r['n']} | {r['median_px']:.2f} | {r['p95_px']:.2f} "
             f"| {r['median_data']:.3g} | {r['p95_data']:.3g} |" for r in RESULTS]
    report = "\n".join(rows + ["", "| hBN multilayer (MESM S9) | | |", "|---|---|---|"] + hbn)
    (OUT / "summary.md").write_text(report + "\n")
    print(report)
    print(f"total {time.time() - t0:.0f} s")
