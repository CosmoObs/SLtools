# SLtools

Rotinas de pesquisa em lentes gravitacionais fortes: imagens e coordenadas FITS, catálogos, detecção de arcos, modelos de lentes NFW e inferência cosmológica com o Rings2Cosmo.

📖 **Documentação:** <https://cosmoobs.github.io/SLtools/>

## Instalação

```bash
git clone https://github.com/CosmoObs/SLtools.git
cd SLtools
uv sync --locked
```

O `uv sync` cria `.venv/` com Python 3.12, Astropy e NumPy e instala `sltools` em modo editável. Programas externos (SExtractor, PSFEx, SWIG) e bibliotecas usadas por módulos específicos estão listados em [Instalação](https://cosmoobs.github.io/SLtools/instalacao/).

## Funcionalidades

| Funcionalidade | O que faz | Onde |
| --- | --- | --- |
| Máscara FITS | Substitui por um valor os pixels selecionados por uma imagem-máscara | `bin/mask.py` |
| Recortes | Recorta uma imagem FITS em torno de um centro em pixels ou em graus e ajusta o WCS do recorte | `bin/imcp.py`, `sltools.image.imcp.cutout` |
| Conversão pixel ↔ céu | Converte entre pixels FITS e (RA, Dec) usando o WCS do cabeçalho | `sltools.coordinate.wcs_conversion` |
| SExtractor | Roda o SExtractor em uma ou várias imagens; gera segmentação e imagem de objetos | `bin/sextractor.py` |
| Selos por objeto | Extrai o selo de um objeto a partir da segmentação do SExtractor | `bin/segobj2pstamp.py` |
| PSFEx | Modela a PSF de uma imagem a partir de um catálogo do SExtractor | `bin/psfex.py` |
| Halos NFW | Calcula a concentração c(M, z) e os parâmetros de lente κ_s e x_s | `sltools/lens/` |
| Rings2Cosmo | Estima parâmetros cosmológicos com lentes fortes e dispersão de velocidades | `sltools/rings2cosmo/` |
| Busca de arcos | Detectores de arcos de Horesh e Lenzen e geração de selos para inspeção visual | `sltools/pipelines/` |
| Inversão de lentes | Ajuste de modelos de lente com Lenstool e Gravlens | `sltools/inversion/` |

Exemplos de uso estão nos [guias](https://cosmoobs.github.io/SLtools/guias/fits-wcs/) e a lista completa de comandos e pacotes em [Ferramentas](https://cosmoobs.github.io/SLtools/ferramentas/).

## Testes

```bash
uv run --locked python -m unittest discover -s tests -v
```

Os testes que dependem de SExtractor, PSFEx, SWIG ou compiladores são pulados quando essas ferramentas não estão no `PATH`.
