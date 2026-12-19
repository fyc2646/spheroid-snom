"""Regenerate the README graphics: logo, showcase figure and tapping animation.

    python assets/make_assets.py            # everything (about 6 min the first time)
    python assets/make_assets.py logo figure animation

Everything shown is computed: spectra with spheroid_snom, field maps with assets/fieldmap.py.
Results are cached in assets/.cache/. Needs matplotlib and pillow; the logo also needs the
open-licensed Mukta Mahee font (ships with macOS), which is converted to outlines.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Arc, Circle, Ellipse, FancyBboxPatch, PathPatch, Rectangle
from matplotlib.textpath import TextPath

from fieldmap import potential, solve_tip
from spheroid_snom import Layer, Sample, Tip, demodulate, nearfield_spectrum, phonon, polarizability

HERE = Path(__file__).resolve().parent
CACHE = HERE / ".cache"
PLUM, ORANGE, PINK, GOLD, CREAM = "#2a1b4d", "#f0603f", "#b5367a", "#fbb040", "#fff6ea"
THEMES = {  # background, text, muted text, tip fill
    "light": ("#ffffff", PLUM, "#77738a", "#efecf6"),
    "dark": ("#0d1117", "#e6e3f0", "#8b8aa0", "#1b1f2a"),
}
TIP = Tip(radius=25, length=600, amplitude=50, h0=2)
THICKNESSES = (5, 10, 20, 50, 100)  # nm, SiC films on Si


def sic(nu):
    return phonon(nu, eps_inf=6.6, nu_to=797, nu_lo=973, gamma=6)


def cached(name, compute):
    f = CACHE / f"{name}.npz"
    if not f.exists():
        CACHE.mkdir(exist_ok=True)
        np.savez(f, **compute())
    return np.load(f)


def field(height, x, z, eps):
    """|E|/E0 on the grid for the tip apex at `height` above bulk permittivity eps (nan inside the tip)."""
    src, q, beta = solve_tip(TIP, eps, height, n=600)
    X, Z = np.meshgrid(x, z)
    Ez, Ex = np.gradient(potential(np.abs(X), Z, src, q, beta, eps), z, x)
    E = np.hypot(np.abs(Ex), np.abs(Ez))
    E[(X / TIP.b) ** 2 + ((Z - height - TIP.a) / TIP.a) ** 2 < 1] = np.nan
    return E


def spectra_data():
    nu = np.linspace(850, 1000, 301)
    si = Sample(11.7)
    bulk = nearfield_spectrum(TIP, Sample(sic), nu, harmonics=(3,), reference=si)[0]
    films = [nearfield_spectrum(TIP, Sample(11.7, [Layer(sic, d)]), nu, harmonics=(3,), reference=si)[0] for d in THICKNESSES]
    return dict(nu=nu, bulk=bulk, films=np.array(films), nu_peak=nu[np.abs(bulk).argmax()])


def static_field_data():
    nu_peak = float(cached("spectra", spectra_data)["nu_peak"])
    x, z = np.linspace(-170, 170, 681), np.linspace(-60, 190, 501)
    return dict(x=x, z=z, E=field(TIP.h0, x, z, complex(sic(np.array([nu_peak]))[0])))


def animation_data(n_frames=40):
    nu_peak = float(cached("spectra", spectra_data)["nu_peak"])
    eps = complex(sic(np.array([nu_peak]))[0])
    phase = 2 * np.pi * np.arange(n_frames) / n_frames
    half = phase[: n_frames // 2 + 1]  # the second half of the cycle mirrors the first
    heights = TIP.h0 + TIP.amplitude * (1 - np.cos(half))
    x, z = np.linspace(-170, 170, 454), np.linspace(-50, 250, 401)
    fine = np.linspace(0, 2 * np.pi, 721)
    alpha = polarizability(TIP, Sample(sic), [nu_peak], TIP.h0 + TIP.amplitude * (1 - np.cos(fine)))[0]
    harmonics = demodulate(TIP, Sample(sic), [nu_peak], harmonics=(1, 2, 3, 4, 5))[:, 0]
    return dict(x=x, z=z, E=np.array([field(h, x, z, eps) for h in heights]), heights=heights, fine=fine,
                alpha=np.abs(alpha), harmonics=np.abs(harmonics))


# ------------------------------------------------------------------ logo

def logo(theme):
    """Round badge (tip over a glowing sample) and a two-tone wordmark, as an SVG with outlined text."""
    dark = theme == "dark"
    fig = plt.figure()
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")
    ax.set_aspect("equal")
    badge = Circle((0, 20), 34, fc="#3a2a66" if dark else PLUM, ec="none")
    ax.add_patch(badge)
    sample = Rectangle((-40, -20), 80, 24, fc=ORANGE, ec="none")
    tip = Ellipse((0, 60), 26, 104, fc=CREAM, ec="none")
    rings = [Arc((0, 4), 2 * r, 2 * r, theta1=180, theta2=360, color=CREAM, lw=2.6, alpha=a, capstyle="round")
             for r, a in ((9, 0.95), (17, 0.6), (25, 0.3))]
    for patch in (sample, *rings, tip):
        ax.add_patch(patch)
        patch.set_clip_path(badge)
    font = fm.FontProperties(family="MuktaMahee SemiBold")
    first = TextPath((50, 0), "spheroid", size=56, prop=font)
    second = TextPath((first.get_extents().x1 + 2.5, 0), "snom", size=56, prop=font)
    ax.add_patch(PathPatch(first, fc="#ece9f5" if dark else PLUM, ec="none"))
    ax.add_patch(PathPatch(second, fc=ORANGE, ec="none"))
    x1 = second.get_extents().x1
    ax.set_xlim(-40, x1 + 6)
    ax.set_ylim(-24, 64)
    fig.set_size_inches((x1 + 46) / 60, 88 / 60)
    fig.savefig(HERE / f"logo-{theme}.svg", transparent=True, metadata={"Date": None})
    plt.close(fig)


# ------------------------------------------------------------------ shared drawing

def style(theme):
    bg, fg, mute, _ = THEMES[theme]
    plt.rcParams.update({"font.family": ["MuktaMahee Regular", "DejaVu Sans"], "font.size": 12, "mathtext.default": "regular",
                         "axes.edgecolor": mute, "xtick.color": mute, "ytick.color": mute, "text.color": fg,
                         "axes.labelcolor": fg, "axes.facecolor": bg, "figure.facecolor": bg})


def field_cmap(theme):
    bg = THEMES[theme][0]
    stops = [bg, "#fde3b0", GOLD, ORANGE, PINK, PLUM] if theme == "light" else [bg, "#3a2a66", PINK, ORANGE, GOLD, CREAM]
    return LinearSegmentedColormap.from_list("near_field", stops)


def film_colors(theme):
    end = "#5b2a86" if theme == "light" else "#b79bf0"
    return LinearSegmentedColormap.from_list("films", [GOLD, ORANGE, PINK, end])(np.linspace(0, 1, len(THICKNESSES)))


def draw_field(ax, theme, x, z, E, height, zmax):
    """Field map with the tip, the sample surface and rounded corners; returns the image."""
    _, fg, _, tip_fill = THEMES[theme]
    im = ax.imshow(np.log10(E), extent=(x[0], x[-1], z[0], z[-1]), origin="lower", cmap=field_cmap(theme), vmin=0.45, vmax=2.6,
                   interpolation="bilinear", aspect="equal")
    frame = FancyBboxPatch((x[0], z[0]), x[-1] - x[0], zmax - z[0], boxstyle="round,pad=0,rounding_size=10", fc="none", ec="none")
    tip = Ellipse((0, height + TIP.a), 2 * TIP.b, 2 * TIP.a, fc=tip_fill, ec=fg, lw=1.3)
    ax.add_patch(frame)
    ax.add_patch(tip)
    im.set_clip_path(frame)
    tip.set_clip_path(frame)
    ax.plot([x[0], x[-1]], [0, 0], color=fg, lw=1.1)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(z[0], zmax)
    ax.axis("off")
    ax.text(x[0] + 8, z[0] + 8, "SiC", ha="left", va="bottom", fontsize=13)
    ax.plot([x[0] + 15, x[0] + 65], [zmax - 26, zmax - 26], color=fg, lw=1.6)
    ax.text(x[0] + 40, zmax - 22, "50 nm", ha="center", va="bottom", fontsize=10)
    return im


def colorbar(fig, im, rect, fg):
    cb = fig.colorbar(im, cax=fig.add_axes(rect), orientation="horizontal", ticks=[1, 2])
    cb.outline.set_visible(False)
    cb.ax.set_xticklabels(["10", "100"], fontsize=9)
    cb.ax.tick_params(length=2, pad=1)
    cb.ax.set_title("|E| / E$_0$", fontsize=10, pad=3, color=fg)


# ------------------------------------------------------------------ showcase figure

def figure(theme):
    """Near field under the tip at the bulk-SiC resonance, next to bulk and film spectra."""
    S, F = cached("spectra", spectra_data), cached("field", static_field_data)
    bg, fg, _, _ = THEMES[theme]
    style(theme)
    fig = plt.figure(figsize=(12, 4.3))
    ax = fig.add_axes([0.035, 0.06, 0.40, 0.88])
    im = draw_field(ax, theme, F["x"], F["z"], F["E"], TIP.h0, 185)
    ax.text(0, 120, "tip", ha="center", va="center", fontsize=13)
    ax.annotate("", (112, 3), (112, 55), arrowprops=dict(arrowstyle="<|-|>", color=fg, lw=1.1, mutation_scale=9))
    ax.text(119, 29, "tapping", va="center", fontsize=11)
    colorbar(fig, im, [0.335, 0.80, 0.085, 0.022], fg)
    sx = fig.add_axes([0.515, 0.17, 0.455, 0.74])
    sx.plot(S["nu"], np.abs(S["bulk"]), color=fg, lw=1.6, ls=(0, (4, 2.5)), label="bulk SiC")
    for color, s, d in zip(film_colors(theme), S["films"], THICKNESSES):
        sx.plot(S["nu"], np.abs(s), color=color, lw=2.2, label=f"{d} nm film on Si")
    for side in ("top", "right"):
        sx.spines[side].set_visible(False)
    sx.set_xlim(850, 1000)
    sx.set_ylim(0, None)
    sx.set_xlabel("wavenumber (cm$^{-1}$)")
    sx.set_ylabel("near-field amplitude $s_3$")
    sx.legend(frameon=False, fontsize=10.5, loc="upper right", labelcolor=fg, handlelength=1.6)
    fig.savefig(HERE / f"showcase-{theme}.png", dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------ tapping animation

def animation(theme):
    """One tapping cycle: the field under the moving tip, the tip response in time, and its harmonics."""
    from PIL import Image

    A = cached("animation", animation_data)
    bg, fg, mute, _ = THEMES[theme]
    style(theme)
    n_half = len(A["heights"])
    n_frames = 2 * (n_half - 1)
    t, alpha = A["fine"] / (2 * np.pi), A["alpha"] / A["alpha"].max()
    frames = []
    for k in range(n_frames):
        j = k if k < n_half else n_frames - k
        fig = plt.figure(figsize=(9, 3.9))
        ax = fig.add_axes([0.03, 0.05, 0.40, 0.90])
        im = draw_field(ax, theme, A["x"], A["z"], A["E"][j], A["heights"][j], 250)
        colorbar(fig, im, [0.348, 0.84, 0.068, 0.024], fg)
        tx = fig.add_axes([0.53, 0.65, 0.44, 0.22])
        tx.plot(np.r_[t, 1 + t], np.r_[alpha, alpha], color=ORANGE, lw=2.2)
        tx.plot([k / n_frames], [np.interp(k / n_frames, t, alpha)], "o", color=fg, ms=7, zorder=5)
        tx.set_xlim(0, 2)
        tx.set_ylim(0, 1.12)
        tx.set_yticks([])
        tx.set_xticks([0, 1, 2])
        tx.set_xlabel("time (tapping periods)", fontsize=10.5, labelpad=2)
        tx.set_title("tip response", fontsize=12, loc="left", color=fg)
        hx = fig.add_axes([0.53, 0.17, 0.44, 0.20])
        hx.bar(np.arange(1, 6), A["harmonics"] / A["harmonics"][0], color=[mute, GOLD, ORANGE, PINK, "#8a4fa0"], width=0.62)
        hx.set_xticks(np.arange(1, 6))
        hx.set_yticks([])
        hx.set_xlabel("demodulation harmonic n", fontsize=10.5, labelpad=2)
        hx.set_title("signal at the tapping harmonics", fontsize=12, loc="left", color=fg)
        for axis in (tx, hx):
            for side in ("top", "right", "left"):
                axis.spines[side].set_visible(False)
        fig.canvas.draw()
        frames.append(Image.frombuffer("RGBA", fig.canvas.get_width_height(), fig.canvas.buffer_rgba()).convert("RGB"))
        plt.close(fig)
    palette = frames[0].quantize(colors=128, method=Image.Quantize.MEDIANCUT)
    colors, target = palette.getpalette()[:384], [int(bg[i:i + 2], 16) for i in (1, 3, 5)]
    nearest = min(range(128), key=lambda i: sum((colors[3 * i + j] - target[j]) ** 2 for j in range(3)))
    colors[3 * nearest:3 * nearest + 3] = target
    palette.putpalette(colors)
    indexed = []
    for f in frames:  # Pillow's nearest-colour lookup is coarse, so pin the page background exactly: no box around the GIF
        q = np.array(f.quantize(palette=palette, dither=Image.Dither.NONE))
        q[(np.array(f) == target).all(-1)] = nearest
        q = Image.fromarray(q, "P")
        q.putpalette(colors)
        indexed.append(q)
    frames = indexed
    frames[0].save(HERE / f"tapping-{theme}.gif", save_all=True, append_images=frames[1:], duration=60, loop=0, optimize=True)


if __name__ == "__main__":
    jobs = sys.argv[1:] or ["logo", "figure", "animation"]
    for job in jobs:
        for theme in THEMES:
            {"logo": logo, "figure": figure, "animation": animation}[job](theme)
            print("wrote", job, theme)
