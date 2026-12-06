"""Figuras do guia "Imagem real do SLcomp" a partir das saídas de executa.sh.

Uso: python figuras.py PASTA_DE_TRABALHO PASTA_DAS_FIGURAS
Requer Matplotlib (por exemplo, uv run --with matplotlib python figuras.py ...).
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.io.votable import parse
from astropy.visualization import AsinhStretch, ImageNormalize, make_lupton_rgb
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle

PIXEL = 0.262  # arcsec
work, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
se = sorted(work.glob("SErun-*"))[-1]
psfex = sorted(work.glob("psfex-*"))[-1]


def asinh(data, low=70, high=99.9):
    vmin, vmax = np.percentile(data[data != 0], [low, high])
    return ImageNormalize(vmin=vmin, vmax=vmax, stretch=AsinhStretch(0.05))


def clean(ax, title):
    ax.set_title(title, fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])


def save(fig, name):
    fig.savefig(out / name, dpi=110, bbox_inches="tight")
    plt.close(fig)


# Campo de 4' em cores (g, r, z) com o recorte de 1'
g, r, z = (fits.getdata(work / f"horseshoe_{b}.fits") for b in "grz")
rgb = make_lupton_rgb(z, r, g * 1.3, minimum=0, stretch=0.06, Q=10)
fig, ax = plt.subplots(figsize=(5.5, 5.5))
ax.imshow(rgb, origin="lower")
xmin = fits.getheader(work / "recorte.fits")["XMIN"]
ymin = fits.getheader(work / "recorte.fits")["YMIN"]
# XMIN e YMIN são pixels FITS (origem 1); no imshow, o pixel de índice i vai de i - 0,5 a i + 0,5.
ax.add_patch(Rectangle((xmin - 1.5, ymin - 1.5), 229, 229, fill=False, ec="w", lw=1))
ax.text(xmin + 4, ymin + 233, "recorte de 1'", color="w", fontsize=9)
clean(ax, "Cosmic Horseshoe, DESI Legacy DR10 (g, r, z), 4'")
save(fig, "campo.png")

# Recorte, segmentação, selo da lente e recorte sem vizinhos
cut = fits.getdata(work / "recorte.fits")
segmentation = fits.getdata(se / "recorte_seg.fits")
lens_id, system = (work / "ids.txt").read_text().splitlines()
system = [int(i) for i in system.split()]
labels = np.zeros_like(segmentation, dtype=float)
labels[segmentation > 0] = 1
labels[np.isin(segmentation, system)] = 2
labels[segmentation == int(lens_id)] = 3
colors = ListedColormap(["#111111", "#777777", "#f28e2b", "#4e79a7"])
stamp = fits.getdata(work / "lente.fits")
masked = fits.getdata(work / "recorte_limpo.fits")

fig, axes = plt.subplots(1, 4, figsize=(13, 3.6))
norm = asinh(cut)
axes[0].imshow(cut, origin="lower", cmap="gray", norm=norm)
clean(axes[0], "imcp: recorte de 1' (banda r)")
axes[1].imshow(labels, origin="lower", cmap=colors, vmin=0, vmax=3, interpolation="nearest")
clean(axes[1], "sextractor -segobj: lente (azul),\narco (laranja), vizinhos (cinza)")
axes[2].imshow(np.ma.masked_equal(stamp, 0), origin="lower", cmap="gray",
               norm=asinh(stamp, low=5, high=99.5))
axes[2].set_facecolor("#111111")
clean(axes[2], f"segobj2pstamp: lente\n({stamp.shape[1]} × {stamp.shape[0]} pixels)")
axes[3].imshow(masked, origin="lower", cmap="gray", norm=norm)
clean(axes[3], "mask: vizinhos zerados")
save(fig, "recorte.png")

# Modelo de PSF
psf_header = fits.getheader(psfex / "horseshoe_r.psf", 1)
model = fits.getdata(psfex / "horseshoe_r.psf", 1)["PSF_MASK"][0, 0]
model = model / model.sum()
# PSF_FWHM, no cabeçalho, é a estimativa inicial; FWHM_Mean é a largura do modelo ajustado.
fields = parse(psfex / "psfex.xml").get_table_by_id("PSF_Fields").array
fwhm = float(fields["FWHM_Mean"][0])
y, x = np.indices(model.shape)
center = (np.array(model.shape) - 1) / 2
radius = np.hypot(x - center[1], y - center[0]) * psf_header["PSF_SAMP"]
sigma = fwhm / 2.3548
fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), gridspec_kw={"width_ratios": [1, 1.4]})
axes[0].imshow(model, origin="lower", cmap="magma")
clean(axes[0], "psfex-run: modelo de PSF (25 × 25)")
axes[1].semilogy(radius.ravel(), model.ravel() / model.max(), ".", ms=3, color="#4e79a7",
                 label="modelo, por pixel")
rr = np.linspace(0, radius.max(), 200)
axes[1].semilogy(rr, np.exp(-rr**2 / (2 * sigma**2)), color="#f28e2b",
                 label=f"gaussiana com FWHM = {fwhm:.2f} px")
axes[1].set_ylim(1e-4, 1.5)
axes[1].set_xlim(0, 13)
axes[1].set_xlabel("raio (pixels de 0,262\")")
axes[1].set_ylabel("intensidade relativa")
axes[1].legend(fontsize=8, frameon=False)
axes[1].set_title(f"{psf_header['ACCEPTED']} de {psf_header['LOADED']} estrelas aceitas; "
                  f"FWHM = {fwhm * PIXEL:.2f}\"", fontsize=10)
save(fig, "psf.png")

print(f"lente {lens_id}; sistema {system}; FWHM {fwhm:.2f} px = {fwhm * PIXEL:.2f}\"; "
      f"estrelas {psf_header['ACCEPTED']}/{psf_header['LOADED']}")
