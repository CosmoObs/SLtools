# SLtools

Biblioteca de pesquisa em lentes gravitacionais fortes. Reúne rotinas de coordenadas, preparação de imagens e catálogos, detecção de arcos, modelos de lentes e inferência cosmológica. Para escolher um ambiente, comece pela ferramenta que pretende usar.

## Executar a partir do checkout

O ambiente da raiz cobre as ferramentas FITS/WCS e a suíte de testes. A partir da raiz do checkout, o uv seleciona Python 3.12 e instala em `.venv/` as versões registradas no lockfile.

```bash
uv sync --locked
uv run --locked python -m unittest discover -s tests -v
```

Os módulos são carregados a partir do checkout. Para executar scripts em `bin/` que importam `sltools`, inclua a raiz no caminho de importação. O comando abaixo mostra as opções do wrapper de PSFEx.

```bash
PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}" uv run --locked python bin/psfex.py --help
```

Para substituir por zero os pixels selecionados por uma máscara FITS, use duas imagens primárias com as mesmas dimensões. Todo valor diferente de zero na máscara seleciona um pixel. A saída binária contém a imagem resultante e seu cabeçalho.

```bash
uv run --locked python bin/mask.py ciencia.fits mascara.fits 0 > ciencia_mascarada.fits
```

Para obter a posição celeste de um pixel, use o cabeçalho WCS da imagem. A origem das coordenadas de pixel é 1 e os ângulos são dados em graus.

```python
from astropy.io import fits
from sltools.coordinate.wcs_conversion import xy2radec

ra, dec = xy2radec(fits.getheader("ciencia.fits"), x=100, y=200)
```

## Quais ferramentas existem?

`bin/` contém cinco scripts de linha de comando. `sltools/bin/` contém atalhos da distribuição histórica. Os nomes `imcp.py` e `sextractor.py` existem nos dois diretórios. Na raiz são scripts de execução. Em `sltools/bin/` são atalhos para módulos de `sltools/image/`.

| Ferramenta | Função | Estado nesta revisão |
| --- | --- | --- |
| `bin/mask.py` | Aplica máscara a uma imagem FITS | Testado em Python 3 com leitura e escrita de FITS |
| `bin/psfex.py` | Cria diretório de execução e chama PSFEx com catálogo e configuração | Interface exercitada com executável simulado. A modelagem requer `psfex` no PATH |
| `imcp.py`, `bin/segobj2pstamp.py` | Recortam imagens e extraem selos por identificador de segmentação | Legado. O módulo de recorte importa `commands` do Python 2 |
| `sextractor.py` | Executa SExtractor para detecção, fotometria e segmentação | Legado. Requer o executável externo e configuração de instrumento |
| `sltools/bin/catalog2ds9region.py`, `table_matching.py` | Geram regiões para DS9 e associam tabelas por posição | Atalhos corrigidos. Implementações legadas |
| `ds92stamps.py`, `eyescan.py`, `compare_ImagevsStamps.py` em `sltools/bin/` | Produzem ou comparam recortes a partir de posições e regiões | Pipelines legados. Há imports de módulos ausentes, como `segobjs` em `ds92stamps.py` |
| `sltools/bin/horesh.py`, `lenzen.py` | Detecção de arcos | Pipelines legados, sem execução de ponta a ponta nesta revisão |
| `get_nfw_concentration`, `compute_nfw_lens_parameters` | Concentração de halos e parâmetros de lente NFW | Executáveis C/C++ e extensões Python compilados em Linux |

O atalho histórico `sltools/bin/objsshot.py` foi religado ao pipeline de recortes `pipelines/image2stamps.py`. O histórico Git desse arquivo registra a implementação de `objsshot`. O pipeline ainda é legado.

## Organização científica

| Diretórios sob `sltools/` | Conteúdo |
| --- | --- |
| `catalog/`, `image/`, `coordinate/`, `geometry/` | Catálogos FITS/ASCII, imagens, transformações de coordenadas e geometria |
| `lens/`, `models/`, `gravlens/`, `perturbative_method/` | Halos NFW, modelos radiais e elípticos, interface com Gravlens e método perturbativo |
| `paint_arcs/`, `pipelines/`, `inversion/` | Simulação e busca de arcos, processamento integrado e inversão de lentes |
| `rings2cosmo/`, `cosmology/`, `statistics/` | Inferência com lentes fortes, rotinas cosmológicas e estatística |
| `c_sources/`, `numerical_methods/` | Bibliotecas nativas e métodos numéricos |
| `io/`, `plot/`, `string/` | Entrada e saída, visualização e processamento de texto |
| `ASTROHACKWEEK/`, `SOGRAS/` | Material de projetos específicos. ASTROHACKWEEK inclui uma cópia histórica de parte do código |

## Dependências por fluxo

- **Imagens FITS e coordenadas WCS.** O [pyproject.toml](pyproject.toml) declara as faixas de Astropy e NumPy e o [uv.lock](uv.lock) fixa as versões usadas nos testes, incluindo as dependências transitivas. Outros módulos de imagem ainda importam PyFITS ou PyWCS ou chamam métodos antigos dessas bibliotecas.
- **Modelos NFW.** A distribuição usa Bash, make, compiladores C/C++, SWIG e cabeçalhos do Python. Para gerar o arquivo, execute `./build.sh sltools --no-doc` na raiz. Extraia o arquivo gerado e execute `./install.sh` na pasta extraída. O instalador imprime os caminhos a exportar. [Instruções de instalação](etc/INSTALL)
- **Ferramentas externas.** Pipelines específicos chamam SExtractor (`sex`), PSFEx, Gravlens ou os comandos `sky2xy` e `xy2sky` de WCSTools. A instalação desses programas é separada do ambiente Python.
- **Rings2Cosmo.** O módulo principal importa NumPy, SciPy, Astropy, emcee e corner. A variante `radial_beta` compila a extensão `VDmod` a partir dos fontes C e requer a biblioteca Cuba. [Instalação da extensão](sltools/rings2cosmo/radial_beta/README.md)
- **Documentação histórica.** O build completo usa Doxygen, o filtro `doxypy.py` e LaTeX para o PDF. A opção `--no-doc` dispensa essa cadeia. O conteúdo do arquivo de distribuição é selecionado pelo [manifesto de diretórios](etc/BUILD_FILES/DIRECTORIES_TO_INCLUDE_IN_BUILD). Os scripts da raiz e os estudos de Rings2Cosmo são usados a partir do checkout.

## Cobertura e migração

Na base `6a473a3`, 83 dos 177 arquivos Python rastreados, excluindo atalhos, falharam na compilação sintática com Python 3.12. A contagem inclui projetos históricos. Módulos que compilam também podem falhar por imports ausentes, divisão inteira do Python 2 ou chamadas antigas de bibliotecas.

A suíte cobre máscara FITS, transformações WCS, detecção de dependências, chamada ao PSFEx simulado e, com compilador C e make, o empacotamento e a leitura dos coeficientes NFW. Para migrar os pipelines de recorte e detecção, a referência deve incluir imagens com WCS, mapas de segmentação e os catálogos de saída correspondentes. No Rings2Cosmo, o exemplo de integral da extensão recompilada reproduziu o resultado da biblioteca histórica com Cuba 4.2.2. A inferência completa dos notebooks continua sem validação.
