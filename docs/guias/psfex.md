# PSFEx

O comando `psfex-run` cria um diretório `psfex-<data>` com um link para o catálogo e uma cópia da configuração e roda PSFEx dentro dele. O modelo de PSF (`.psf`) e o relatório XML ficam nesse diretório.

## Requisitos

- SExtractor e PSFEx no `PATH`. No conda-forge: `astromatic-source-extractor` e `astromatic-psfex`.
- Um catálogo `FITS_LDAC` com recortes `VIGNET` das fontes.

## Exemplo completo

Os comandos abaixo geram o catálogo e o modelo para `imagem.fits`.

```bash
cat > psf.param <<'EOF'
X_IMAGE
Y_IMAGE
FLUX_APER(1)
FLUXERR_APER(1)
FLUX_RADIUS
ELONGATION
FLAGS
SNR_WIN
VIGNET(25,25)
EOF

# Conforme a instalação, o SExtractor se chama source-extractor ou sex.
source-extractor imagem.fits -c /dev/null -CATALOG_TYPE FITS_LDAC \
    -CATALOG_NAME imagem.cat -PARAMETERS_NAME psf.param \
    -PHOT_APERTURES 10 -SATUR_LEVEL 50000

psfex -dd > default.psfex
uv run --locked psfex-run imagem.cat -c default.psfex -nproc 4
```

`-nproc` é repassado como `-NTHREADS`. Se PSFEx falhar, o comando termina com o mesmo código de saída e informa o diretório de execução.

Se o PSFEx do seu sistema foi compilado sem PLplot, desative os gráficos de diagnóstico em `default.psfex` com `CHECKPLOT_TYPE NONE`.

## Verificação

O teste `tests/test_psfex.py` gera 150 estrelas gaussianas com FWHM de 3,0 px, extrai o catálogo com SExtractor e roda `psfex-run`. Com SExtractor 2.29.0 e PSFEx 3.24.2, o modelo aceitou 116 de 116 estrelas e mediu FWHM de 3,04 px.

O [exemplo com imagem real](slcomp.md) modela a PSF de um campo de 4′ do DESI Legacy Surveys.
