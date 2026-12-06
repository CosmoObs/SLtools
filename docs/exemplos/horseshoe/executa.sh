#!/usr/bin/env bash
# Exemplo do guia "Imagem real do SLcomp": Cosmic Horseshoe no DESI Legacy DR10.
#
# Uso: bash executa.sh PASTA_DE_TRABALHO
# Requer o ambiente da SLtools ativo (source .venv/bin/activate) e
# SExtractor e PSFEx no PATH.
set -euo pipefail

mkdir -p "$1"
cd "$1"

# 1. Baixar o recorte de 4' na banda r (endpoint atual no README do SLcomp)
URL=https://l5s5a0sibv6w.share.zrok.io/slcomp/Cutouts/FITS/4amin/DESI_Legacy
for banda in g r z; do
    curl -sf -o horseshoe_$banda.fits "$URL/J114833.1+193003.1_ls-dr10-image-$banda.fits"
done

# 2. Posição da lente em pixels
python - <<'EOF'
from astropy.io import fits
from sltools.coordinate.wcs_conversion import radec2xy

header = fits.getheader("horseshoe_r.fits")
x, y = radec2xy(header, 177.138083, 19.500880)
print(f"lente em x = {x:.1f}, y = {y:.1f} (pixels FITS)")
EOF

# 3. Recorte de 1' (229 pixels de 0,262") centrado na lente
imcp horseshoe_r.fits 177.138083 19.500880 --coord-degrees -s 229,229 --prefix recorte

# 4. Segmentação com SExtractor
printf 'NUMBER\nX_IMAGE\nY_IMAGE\nMAG_AUTO\nFLUX_RADIUS\n' > seg.param
printf 'DETECT_THRESH 2\nDETECT_MINAREA 5\nMAG_ZEROPOINT 22.5\n' > seg.sex
sextractor -segobj -q -p seg.param -c seg.sex recorte.fits
SE=$(ls -d SErun-* | tail -n 1)

# 5. Lente (objeto no centro) e arco (objetos a menos de 7" da lente)
python - "$SE" <<'EOF'
import sys
import numpy as np
from astropy.io import fits

se = sys.argv[1]
catalog = fits.getdata(f"{se}/recorte_cat.fit", 1)
segmentation = fits.getdata(f"{se}/recorte_seg.fits")
lens = segmentation[114, 114]
row = catalog[catalog["NUMBER"] == lens][0]
distance = 0.262 * np.hypot(catalog["X_IMAGE"] - row["X_IMAGE"],
                            catalog["Y_IMAGE"] - row["Y_IMAGE"])
system = catalog["NUMBER"][distance < 7]
neighbours = (segmentation > 0) & ~np.isin(segmentation, system)
fits.writeto("vizinhos.fits", neighbours.astype("i2"), overwrite=True)
with open("ids.txt", "w") as ids:
    ids.write(f"{lens}\n{' '.join(map(str, system))}\n")
print(f"lente: objeto {lens}; sistema: objetos {', '.join(map(str, system))}")
print(f"{neighbours.sum()} pixels de vizinhos mascarados")
EOF

# 6. Selo da lente e recorte sem os vizinhos
segobj2pstamp -o lente.fits "$SE/recorte_obj.fits" "$SE/recorte_seg.fits" "$(head -n 1 ids.txt)"
mask recorte.fits vizinhos.fits 0 > recorte_limpo.fits

# 7. PSF do campo de 4' com SExtractor e PSFEx
printf 'X_IMAGE\nY_IMAGE\nFLUX_APER(1)\nFLUXERR_APER(1)\nFLUX_RADIUS\nELONGATION\nFLAGS\nSNR_WIN\nVIGNET(25,25)\n' > psf.param
SEXTRACTOR=$(command -v source-extractor || command -v sex)
"$SEXTRACTOR" horseshoe_r.fits -c /dev/null -CATALOG_TYPE FITS_LDAC \
    -CATALOG_NAME horseshoe_r.cat -PARAMETERS_NAME psf.param -FILTER N \
    -PHOT_APERTURES 10 -MAG_ZEROPOINT 22.5 -SATUR_LEVEL 1e5 -VERBOSE_TYPE QUIET
psfex -dd > default.psfex
psfex-run horseshoe_r.cat -c default.psfex -nproc 4
