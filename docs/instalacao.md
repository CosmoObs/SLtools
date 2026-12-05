# Instalação

## Ambiente Python

O projeto usa [uv](https://docs.astral.sh/uv/). Na raiz do checkout:

```bash
uv sync --locked
```

O comando instala Python 3.12 se necessário, cria `.venv/` com as versões fixadas em `uv.lock` e instala `sltools` em modo editável, de modo que `import sltools` lê os módulos do checkout. Os scripts de `bin/` rodam com `uv run`:

```bash
uv run --locked python bin/psfex.py --help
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
| `NativeDistribution` | `make` e `cc` | Gera o `.tgz` com `build.sh`, compila `get_nfw_concentration` e confere a tabela de concentração |
| `NativeExtensions` | Linux, `make`, `swig`, `gcc`, `g++` | Compila as extensões SWIG NFW e compara seus resultados com os executáveis |

Testes sem os requisitos são pulados e aparecem como `skipped`.

## Ferramentas externas

Alguns pipelines chamam programas que não fazem parte do ambiente Python:

| Programa | Usado por | Instalação sugerida |
| --- | --- | --- |
| SExtractor (`source-extractor` ou `sex`) | `sextractor.py`, recortes, PSFEx | `conda install -c conda-forge astromatic-source-extractor` |
| PSFEx (`psfex`) | `bin/psfex.py` | `conda install -c conda-forge astromatic-psfex` |
| SWIG, `gcc`, `g++` | extensões NFW | gerenciador do sistema ou `conda install -c conda-forge swig` |
| Cuba | extensão `VDmod` do Rings2Cosmo | compilar a partir do código-fonte; veja [Rings2Cosmo](guias/rings2cosmo.md) |
| Gravlens, WCSTools (`sky2xy`, `xy2sky`) | pipelines históricos de inversão e recortes | binários dos autores |

## Distribuição histórica `.tgz`

`build.sh` empacota os módulos listados em `etc/BUILD_FILES/DIRECTORIES_TO_INCLUDE_IN_BUILD`:

```bash
./build.sh sltools          # gera sltools-v<versão>.tgz
./build.sh sltools -o /tmp/minha-build
```

Extraia o arquivo e execute `./install.sh` dentro da pasta extraída. O instalador compila as extensões NFW e imprime os `export` de `PYTHONPATH` e `PATH`. A opção `--no-doc` continua aceita por compatibilidade; a documentação não faz mais parte do pacote.

`./build.sh sltools --devel DESTINO` cria em `DESTINO/sltools` uma árvore de links simbólicos para o checkout. O script recusa destinos cuja árvore coincida com o checkout ou o contenha.
