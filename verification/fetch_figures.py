"""Download the paper figures that verify_paper.py digitizes into verification/paper_figs/.

The figures are not redistributed with this package (both papers are CC BY-NC-ND 4.0).
Needs `pdftoppm` (poppler) to render two pages of the bulk-paper PDF.
"""
import subprocess
import tempfile
import urllib.request
from pathlib import Path

FIGS = Path(__file__).resolve().parent / "paper_figs"
LAYERED = "https://arxiv.org/html/2611.01057v2/{}.png"
BULK_PDF = "https://arxiv.org/pdf/2508.16365v2"


def get(url, path):
    req = urllib.request.Request(url, headers={"User-Agent": "spheroid-snom-verification"})
    with urllib.request.urlopen(req, timeout=60) as r:
        path.write_bytes(r.read())


def main():
    FIGS.mkdir(exist_ok=True)
    for src, name in [("main_fig1", "mesm_fig1"), ("si_fig_s4", "mesm_figS4")]:
        get(LAYERED.format(src), FIGS / f"{name}.png")
    with tempfile.TemporaryDirectory() as tmp:
        pdf = Path(tmp) / "bulk.pdf"
        get(BULK_PDF, pdf)
        for page, name in [(6, "esm_page6_fig2"), (23, "esm_page23_figS3")]:
            stem = Path(tmp) / name
            subprocess.run(["pdftoppm", "-f", str(page), "-l", str(page), "-r", "300",
                            "-png", "-singlefile", str(pdf), str(stem)], check=True)
            (FIGS / f"{name}.png").write_bytes(stem.with_suffix(".png").read_bytes())
    print("figures in", FIGS)


if __name__ == "__main__":
    main()
