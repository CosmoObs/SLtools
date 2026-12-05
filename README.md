# SLtools

Rotinas de pesquisa em lentes gravitacionais fortes: imagens e coordenadas FITS, catálogos, detecção de arcos, modelos de lentes NFW e inferência cosmológica com o Rings2Cosmo.

📖 **Documentação:** <https://cosmoobs.github.io/SLtools/> (fonte em [`docs/`](docs/))

## Início rápido

```bash
uv sync --locked
uv run --locked python -m unittest discover -s tests -v
```

O `uv sync` cria `.venv/` com Python 3.12, Astropy e NumPy nas versões do [uv.lock](uv.lock) e instala `sltools` em modo editável. Os testes que dependem de SExtractor, PSFEx, SWIG ou compiladores são pulados quando essas ferramentas não estão no `PATH`.

```bash
# Máscara FITS: zera os pixels selecionados pela máscara
uv run --locked python bin/mask.py ciencia.fits mascara.fits 0 > ciencia_mascarada.fits

# Modelo de PSF a partir de um catálogo FITS_LDAC do SExtractor
uv run --locked python bin/psfex.py imagem.cat -c default.psfex
```

## Estado do código

| Fluxo | Estado |
| --- | --- |
| Máscara FITS, conversões WCS, recortes (`imcp`) | Testados |
| SExtractor com segmentação e selos por objeto | Testados com SExtractor 2.29 |
| PSFEx | Testado com PSFEx 3.24: FWHM de 3,04 px recuperado para estrelas de 3,0 px |
| Executáveis e extensões SWIG NFW | Testados; extensões comparadas com os executáveis |
| Notebooks do Rings2Cosmo | Executam com pandas 3 e NumPy 2; veja o [guia](docs/guias/rings2cosmo.md) |
| Demais pipelines | Compilam e importam em Python 3; sem validação com dados de referência |

Todos os arquivos Python compilam em Python 3.12. O que foi convertido e o que ainda falta está em [Migração para Python 3](docs/migracao.md).

## Documentação local

```bash
uv sync --locked --group docs
uv run --locked --group docs zensical serve   # http://localhost:8000
```

Veja [Como documentar](docs/documentacao.md) para escrever páginas e docstrings.
