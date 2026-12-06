# Instalação

## Ambiente Python

O projeto usa [uv](https://docs.astral.sh/uv/). Na raiz do checkout:

```bash
uv sync --locked
```

O comando instala Python 3.12 se necessário, cria `.venv/` com as versões fixadas em `uv.lock` e instala `sltools` em modo editável, de modo que `import sltools` lê os módulos do checkout. Também instala os comandos `mask`, `imcp`, `sextractor`, `segobj2pstamp` e `psfex-run`, que rodam com `uv run`:

```bash
uv run --locked psfex-run --help
```

O `pyproject.toml` declara apenas Astropy (≥ 6.0) e NumPy (≥ 1.26), usados pelos fluxos testados. A suíte também passa com essas versões mínimas. Módulos de análise específicos importam outras bibliotecas (SciPy, Matplotlib, pandas, emcee, corner). Instale-as conforme o fluxo:

```bash
uv pip install scipy matplotlib pandas
```

## Testes

```bash
uv run --locked python -m unittest discover -s tests -v
```

| Teste | Requisitos | O que verifica |
| --- | --- | --- |
| `test_workflows` | só o ambiente uv | Máscara FITS, conversões WCS, detecção de dependências e chamada ao PSFEx com executável simulado |
| `NativeExecutable` | `make` e `cc` | Compila o executável `get_nfw_concentration` e confere a tabela de concentração |
| `NativeExtensions` | Linux, `make`, `swig`, `gcc`, `g++` | Compila as extensões SWIG NFW e compara seus resultados com os executáveis |
| `test_segmentation` | SExtractor | Segmentação e selos por objeto com `sextractor -segobj` e `segobj2pstamp` |
| `test_psfex` | SExtractor e PSFEx | Catálogo `FITS_LDAC` e modelo de PSF de estrelas simuladas com `psfex-run` |

Testes sem os requisitos são pulados e aparecem como `skipped`.

## Ferramentas externas

Alguns pipelines chamam programas que não fazem parte do ambiente Python. SExtractor e PSFEx, usados pelos comandos `sextractor`, `segobj2pstamp` e `psfex-run` e pelo [exemplo com imagem real](guias/slcomp.md), estão no conda-forge e podem ir para o ambiente base do conda ou para um ambiente próprio:

```bash
conda install -c conda-forge astromatic-source-extractor astromatic-psfex
source-extractor --version
psfex --version
```

Com o conda ativo no terminal, os dois ficam no `PATH` também dentro de `uv run`. A tabela lista todos os programas externos:

| Programa | Usado por | Instalação sugerida |
| --- | --- | --- |
| SExtractor (`source-extractor` ou `sex`) | `sextractor`, recortes, PSFEx | `conda install -c conda-forge astromatic-source-extractor` |
| PSFEx (`psfex`) | `psfex-run` | `conda install -c conda-forge astromatic-psfex` |
| SWIG, `gcc`, `g++` | extensões NFW | gerenciador do sistema ou `conda install -c conda-forge swig` |
| Cuba | extensão `VDmod` do Rings2Cosmo | compilar a partir do código-fonte; veja [Rings2Cosmo](guias/rings2cosmo.md) |
| Autotools, GLib 2, GSL, GObject Introspection, gtk-doc | biblioteca C em `aplicacoes/metodo_perturbativo/c_sources/` (não verificada) | gerenciador do sistema |
| Gravlens, WCSTools (`sky2xy`, `xy2sky`) | pipelines históricos de inversão e recortes | binários dos autores |
