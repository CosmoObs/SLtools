# Migração para Python 3

## Estado atual

Todos os arquivos Python do repositório compilam em Python 3.12 sem avisos. Na base `6a473a3`, 83 dos 177 arquivos falhavam já na análise sintática.

Compilar não garante que o resultado científico esteja certo. Os fluxos cobertos por testes estão marcados como *Testado* em [Ferramentas](ferramentas.md). Os demais foram convertidos mecanicamente e precisam de dados de referência para validação.

Num teste de importação isolado, com NumPy, SciPy, Astropy, pandas e Matplotlib instalados, 132 dos 171 módulos de `sltools` importam sem erro. Os 39 restantes falham por motivos que não dependem do Python 3:

| Motivo | Módulos |
| --- | --- |
| Bibliotecas externas ausentes do ambiente: `aplpy`, `minuit`, `pyper`, `esutil`, `ds9` | `image/mediatrix_*`, `image/arcfitting`, `statistics/data_statistics`, `pipelines/catalogs_cross_analysis`, `catalog/cs82/morpho_comparisons`, `inversion/pipelines/ds9_control` |
| Módulos que nunca foram versionados: `segobjs`, `fit_mag`, `progress_bar`, `sdss2image`, `paint_arcs_v1_1`, `cuts2`, `radec2xy_GBC` | `pipelines/ds92stamps`, `pipelines/finders/compare_ImagevsStamps`, `catalog/cs82/mag_pipeline`, `inversion/pipelines/sky_regions`, `inversion/pipelines/redmapper`, `pipelines/paint_arcs`, `SOGRAS/get_ra_dec`, `SOGRAS/match` |
| Scripts que leem arquivos, argumentos ou caminhos absolutos de outras máquinas ao serem importados | `SOGRAS/*`, `catalog/sogras/fotometria_final`, `catalog/cs82/qa_cs82`, `inversion/ds9_stuff`, `inversion/plot_mcmc`, `plot/plot_arcellipse_contour`, `models/pseudo_elliptical/pnfw/runing_cc` |
| Extensões nativas não compiladas | `lens/*` (veja [Modelos NFW](guias/nfw.md)) e `rings2cosmo/radial_beta` (veja [Rings2Cosmo](guias/rings2cosmo.md)) |

## O que foi alterado

| Mudança | Abrangência |
| --- | --- |
| `2to3` com os fixers padrão: `print`, `except`, `dict.keys()`, `xrange`, `ConfigParser`, `commands`, `raw_input`, `.next()` e afins | 108 arquivos |
| Indentação mista de tabs e espaços expandida com tabs de 8 colunas, que é a regra do Python 2 | 14 arquivos |
| `/` trocado por `//` onde o código dependia da divisão inteira do Python 2 | `bin/sextractor.py`, `inversion/pipelines/read_inversion_info.py`, `pipelines/eyescan.py`, `pipelines/finders/compare_ImagevsStamps.py` |
| Funções do módulo `string` (`string.split(s)`, `string.join(l)`) trocadas por métodos de `str` | 18 arquivos |
| PyWCS → `astropy.wcs` (`wcs_sky2pix` → `wcs_world2pix`, `wcs_pix2sky` → `wcs_pix2world`); `from pyfits import` → `astropy.io.fits` | 8 arquivos |
| APIs removidas do Astropy: `clobber=` → `overwrite=`, `new_table` → `BinTableHDU.from_columns`, `header.update(chave, valor)` → `header[chave] = valor` | 13 arquivos |
| APIs removidas de NumPy e SciPy: `np.float`, `np.float_`, `scipy.mgrid` | 3 arquivos |
| Sequências de escape inválidas (`"\s"`) com a barra dobrada; o valor das strings não muda | 15 arquivos |
| Imports implícitos entre módulos de `inversion/` trocados por `from sltools.inversion import ...` | 18 arquivos |

As demais divisões com operandos possivelmente inteiros nos arquivos migrados (cerca de 165) foram revisadas. Envolvem grandezas físicas em ponto flutuante, valores convertidos com `int()` logo em seguida ou arrays NumPy, e o resultado não muda. Em `catalog/cs82/maglimit.py`, `binsize/2` com `binsize` inteiro dava 0 no Python 2 e agora dá o centro do bin.

## Correções além da sintaxe

- `image/imcp.py`: o limite e o centro padrão do eixo x usavam o número de linhas, o WCS do recorte não era atualizado e o centro em graus tinha deslocamento de 1 pixel.
- `image/sextractor.py`: a configuração do usuário anulava as saídas do modo de segmentação, o modo silencioso usava `&>` (sintaxe do Bash) em `os.system`, o executável `source-extractor` do Debian não era encontrado, e o dicionário global de presets era modificado a cada chamada.
- `catalog/table_matching.py`: `Ntrue` e `Nfalse` eram usados antes de calculados.
- `bin/segobj2pstamp.py`, `inversion/lenstool.py`, `SOGRAS/gera_catalog_ord.py`: nomes inexistentes (`pyfits`, `matplolib`, `argv`).
- `inversion/pipelines/cross_section.py` tinha marcadores de conflito de merge versionados desde 2015. Foi mantido o lado `HEAD` (`npts = 21`); os valores do outro lado ficaram registrados em comentário.
- `io/teste_cron.py` foi removido: era um texto de teste de 2011, não código Python.

## Problemas conhecidos

O `pyflakes` ainda aponta nomes indefinidos que vêm de antes da migração e dependem da lógica científica:

- `image/mediatrix_decomposition.py`: `nearX` e `nearY`;
- `inversion/pseudo_elliptical_models.py`: `a1` e `a2`;
- `geometry/elementary_geometry.py`: `X`;
- `image/convolve.py`: `n_rs`;
- `image/segmentation_ids.py`: `seg_img`;
- `inversion/pipelines/redmapper.py`: `names`;
- `SOGRAS/cuts.py`: `n`.

`ASTROHACKWEEK/` é uma cópia histórica. Recebeu só a migração sintática e as trocas de API, sem as correções de lógica.
