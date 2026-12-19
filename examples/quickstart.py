"""Near-field spectra of bulk SiC and of a 20 nm SiC film on Si, normalized to Si."""

import matplotlib.pyplot as plt
import numpy as np

from spheroid_snom import Layer, Sample, Tip, nearfield_spectrum, phonon

sic = lambda nu: phonon(nu, eps_inf=6.6, nu_to=797, nu_lo=973, gamma=6)  # cm^-1
tip = Tip(radius=30, length=600, amplitude=50, h0=2)                     # nm; PEC tip
nu = np.arange(750, 1050, 1.0)
silicon = Sample(11.7)

spectra = {
    "bulk SiC": nearfield_spectrum(tip, Sample(sic), nu, harmonics=(2, 3), reference=silicon),
    "20 nm SiC on Si": nearfield_spectrum(tip, Sample(11.7, [Layer(sic, 20)]), nu, harmonics=(2, 3), reference=silicon),
}

fig, (amp, pha) = plt.subplots(2, 1, sharex=True, figsize=(6, 5))
for (name, s), ls in zip(spectra.items(), ("-", "--")):
    for i, (n, color) in enumerate(zip((2, 3), ("#2a1b4d", "#f0603f"))):
        amp.plot(nu, np.abs(s[i]), ls, color=color, label=f"{name}, n={n}")
        pha.plot(nu, np.unwrap(np.angle(s[i])), ls, color=color)
for ax in (amp, pha):
    ax.spines[["top", "right"]].set_visible(False)
amp.set_ylabel(r"$s_n$ (norm. to Si)")
pha.set_ylabel(r"$\varphi_n$ (rad)")
pha.set_xlabel(r"wavenumber (cm$^{-1}$)")
amp.legend(fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig("quickstart.png", dpi=150)
print("wrote quickstart.png")
