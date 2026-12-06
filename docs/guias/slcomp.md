# Exemplo com imagem real: Cosmic Horseshoe

Este guia trata uma imagem real do começo ao fim com os comandos da SLtools. A imagem vem do [SLcomp](https://github.com/CosmoObs/slcomp), a compilação de sistemas de lentes fortes da CosmoObs: um recorte de 4′ do DESI Legacy Surveys DR10 em torno do Cosmic Horseshoe (J114833.1+193003.1), um anel de Einstein com raio de cerca de 5″.

![Campo de 4′ em cores com o recorte de 1′ marcado](../assets/horseshoe/campo.png)

Os passos são:

1. baixar a imagem do SLcomp;
2. converter a posição da lente de (RA, Dec) para pixel;
3. recortar 1′ em torno da lente com `imcp`;
4. segmentar o recorte com `sextractor -segobj`;
5. separar a lente com `segobj2pstamp` e zerar os vizinhos com `mask`;
6. modelar a PSF do campo com SExtractor e `psfex-run`.

O script [`executa.sh`](../exemplos/horseshoe/executa.sh) roda tudo de uma vez, e [`figuras.py`](../exemplos/horseshoe/figuras.py) gera as figuras desta página a partir das saídas.

## Preparação

Os comandos rodam numa pasta de trabalho, com o ambiente da SLtools ativo e SExtractor e PSFEx no `PATH` (veja [Instalação](../instalacao.md#ferramentas-externas)):

```bash
source /caminho/para/SLtools/.venv/bin/activate
mkdir horseshoe && cd horseshoe
```

## 1. Baixar a imagem

Os recortes do SLcomp ficam num bucket compatível com S3, com leitura anônima. O endereço abaixo é o atual; se mudar, o novo estará no [README do SLcomp](https://github.com/CosmoObs/slcomp#download-data).

```bash
URL=https://l5s5a0sibv6w.share.zrok.io/slcomp/Cutouts/FITS/4amin/DESI_Legacy
for banda in g r z; do
    curl -sf -o horseshoe_$banda.fits "$URL/J114833.1+193003.1_ls-dr10-image-$banda.fits"
done
```

Cada arquivo tem 916 × 916 pixels de 0,262″, em nanomaggies (ponto zero AB de 22,5). As bandas g e z só entram na figura colorida; o tratamento usa a banda r.

## 2. Posição da lente em pixels

```python
from astropy.io import fits
from sltools.coordinate.wcs_conversion import radec2xy

header = fits.getheader("horseshoe_r.fits")
x, y = radec2xy(header, 177.138083, 19.500880)
print(f"lente em x = {x:.1f}, y = {y:.1f} (pixels FITS)")
```

```text
lente em x = 458.5, y = 458.5 (pixels FITS)
```

A lente está no centro, como em todo recorte do SLcomp.

## 3. Recortar 1′ em torno da lente

```bash
imcp horseshoe_r.fits 177.138083 19.500880 --coord-degrees -s 229,229 --prefix recorte
```

Com `--coord-degrees`, o centro é dado em RA e Dec. O recorte tem 229 × 229 pixels (1′) e fica em `recorte.fits`, com `CRPIX1` e `CRPIX2` deslocados para que o WCS aponte para o mesmo céu. `--prefix` é o nome da saída sem a extensão. O comando também grava um `logging.log` na pasta.

## 4. Segmentar o recorte

```bash
printf 'NUMBER\nX_IMAGE\nY_IMAGE\nMAG_AUTO\nFLUX_RADIUS\n' > seg.param
printf 'DETECT_THRESH 2\nDETECT_MINAREA 5\nMAG_ZEROPOINT 22.5\n' > seg.sex
sextractor -segobj -q -p seg.param -c seg.sex recorte.fits
SE=$(ls -d SErun-* | tail -n 1)
```

O comando cria um diretório `SErun-<data>` com o catálogo (`recorte_cat.fit`), a imagem de objetos (`recorte_obj.fits`) e a segmentação (`recorte_seg.fits`), em que cada pixel recebe o número do objeto a que pertence. No recorte, o SExtractor encontrou 20 objetos.

## 5. Separar a lente e limpar os vizinhos

A lente é o objeto no centro da segmentação. O arco do Horseshoe é detectado em três pedaços, a 4–6″ da lente. O trecho abaixo identifica o sistema (os objetos a menos de 7″ da lente) e grava uma máscara com os demais objetos:

```python
import glob
import numpy as np
from astropy.io import fits

se = sorted(glob.glob("SErun-*"))[-1]
catalog = fits.getdata(f"{se}/recorte_cat.fit", 1)
segmentation = fits.getdata(f"{se}/recorte_seg.fits")
lens = segmentation[114, 114]
row = catalog[catalog["NUMBER"] == lens][0]
distance = 0.262 * np.hypot(catalog["X_IMAGE"] - row["X_IMAGE"],
                            catalog["Y_IMAGE"] - row["Y_IMAGE"])
system = catalog["NUMBER"][distance < 7]
neighbours = (segmentation > 0) & ~np.isin(segmentation, system)
fits.writeto("vizinhos.fits", neighbours.astype("i2"))
```

```text
lente: objeto 1; sistema: objetos 1, 10, 11, 16
749 pixels de vizinhos mascarados
```

Com o número da lente (1) e a máscara, `segobj2pstamp` extrai o selo da lente e `mask` zera os vizinhos no recorte:

```bash
segobj2pstamp -o lente.fits "$SE/recorte_obj.fits" "$SE/recorte_seg.fits" 1
mask recorte.fits vizinhos.fits 0 > recorte_limpo.fits
```

O selo contém só os pixels da lente, na caixa que a envolve. Os pixels do arco que caem nessa caixa ficam zerados, porque pertencem a outros objetos. A caixa tem 59 × 44 pixels, mais que a lente, porque o SExtractor atribuiu ao objeto 1 dois grupos de 5 pixels separados dela, a cerca de 30 pixels; por isso a lente aparece num canto do selo.

![Recorte, segmentação, selo da lente e recorte sem os vizinhos](../assets/horseshoe/recorte.png)

## 6. Modelar a PSF

O PSFEx precisa de estrelas, então usa o campo de 4′ inteiro. O SExtractor gera o catálogo `FITS_LDAC` com os recortes `VIGNET` das fontes, e `psfex-run` roda o PSFEx num diretório próprio, como no guia [PSFEx](psfex.md). Conforme a instalação, o SExtractor se chama `source-extractor` ou `sex`; `executa.sh` usa o que encontrar.

```bash
printf 'X_IMAGE\nY_IMAGE\nFLUX_APER(1)\nFLUXERR_APER(1)\nFLUX_RADIUS\nELONGATION\nFLAGS\nSNR_WIN\nVIGNET(25,25)\n' > psf.param
source-extractor horseshoe_r.fits -c /dev/null -CATALOG_TYPE FITS_LDAC \
    -CATALOG_NAME horseshoe_r.cat -PARAMETERS_NAME psf.param -FILTER N \
    -PHOT_APERTURES 10 -MAG_ZEROPOINT 22.5 -SATUR_LEVEL 1e5 -VERBOSE_TYPE QUIET
psfex -dd > default.psfex
psfex-run horseshoe_r.cat -c default.psfex -nproc 4
```

O PSFEx selecionou 15 estrelas no campo e aceitou as 15. O modelo tem FWHM de 3,78 pixels (0,99″), o valor da coluna `FWHM` na saída do PSFEx e de `FWHM_Mean` em `psfex.xml`. O cabeçalho do modelo traz outro número, `PSF_FWHM = 4.50`: é a estimativa inicial, tirada do `FLUX_RADIUS` das estrelas, e não a largura do modelo ajustado. O modelo fica em `psfex-<data>/horseshoe_r.psf` e pode ser passado ao `sextractor` com `-psf` para fotometria por ajuste de PSF.

![Modelo de PSF e perfil radial comparado a uma gaussiana com o mesmo FWHM](../assets/horseshoe/psf.png)

As asas do perfil ficam acima da gaussiana, como é esperado numa PSF real; a dispersão nelas vem do número pequeno de estrelas num campo de 4′.

## Reproduzir as figuras

```bash
bash docs/exemplos/horseshoe/executa.sh /tmp/horseshoe
uv run --with matplotlib python docs/exemplos/horseshoe/figuras.py /tmp/horseshoe docs/assets/horseshoe
```

O primeiro comando precisa do ambiente da SLtools ativo. Os resultados acima foram obtidos com SExtractor 2.29.0 e PSFEx 3.24.2.

## Créditos dos dados

As imagens vêm do SLcomp, distribuído sob a licença [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Ao usá-las, cite Alves de Oliveira, França e Makler (2025), [*The Last Stand Before Rubin: a consolidated sample of strong lensing systems in wide-field surveys*](https://arxiv.org/abs/2509.09798), e o [DESI Legacy Imaging Surveys](https://www.legacysurvey.org/acknowledgment/), de onde vêm os recortes DR10.
