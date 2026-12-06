# SLtools

Rotinas de pesquisa em lentes gravitacionais fortes: imagens e coordenadas FITS, catálogos, detecção de arcos e modelos de lentes NFW. Projetos de pesquisa que usam a biblioteca, como o Rings2Cosmo, ficam em `aplicacoes/`.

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
| Máscara FITS | Substitui por um valor os pixels selecionados por uma imagem-máscara | `mask` |
| Recortes | Recorta uma imagem FITS em torno de um centro em pixels ou em graus e ajusta o WCS do recorte | `imcp`, `sltools.image.imcp.cutout` |
| Conversão pixel ↔ céu | Converte entre pixels FITS e (RA, Dec) usando o WCS do cabeçalho | `sltools.coordinate.wcs_conversion` |
| SExtractor | Roda o SExtractor em uma ou várias imagens; gera segmentação e imagem de objetos | `sextractor` |
| Selos por objeto | Extrai o selo de um objeto a partir da segmentação do SExtractor | `segobj2pstamp` |
| PSFEx | Modela a PSF de uma imagem a partir de um catálogo do SExtractor | `psfex-run` |
| Halos NFW | Calcula a concentração c(M, z) e os parâmetros de lente κ_s e x_s | `sltools/lens/` |
| Busca de arcos | Detectores de arcos de Horesh e Lenzen e geração de selos para inspeção visual | `sltools/pipelines/` |

`mask`, `imcp`, `sextractor`, `segobj2pstamp` e `psfex-run` são comandos instalados pelo `uv sync`. Rode-os com `uv run --locked <comando>`, por exemplo `uv run --locked imcp --help`.

## Aplicações

`aplicacoes/` guarda projetos de pesquisa que usam a biblioteca: Rings2Cosmo (inferência cosmológica com lentes fortes e dispersão de velocidades), inversão de lentes com Lenstool e Gravlens, SOGRAS, CS82 e o método perturbativo para arcos. Cada um está descrito em [Aplicações](https://cosmoobs.github.io/SLtools/aplicacoes/).

Exemplos de uso estão nos [guias](https://cosmoobs.github.io/SLtools/guias/fits-wcs/), incluindo o [tratamento de uma imagem real do SLcomp](https://cosmoobs.github.io/SLtools/guias/slcomp/), do recorte à PSF, e a lista completa de comandos e pacotes em [Ferramentas](https://cosmoobs.github.io/SLtools/ferramentas/).

## Testes

```bash
uv run --locked --with scipy --with matplotlib python -m unittest discover -s tests -v
```

Os testes que dependem de SExtractor, PSFEx, SWIG ou compiladores são pulados quando essas ferramentas não estão no `PATH`; sem `--with scipy --with matplotlib`, também os que usam essas bibliotecas.
