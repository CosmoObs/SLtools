# Ferramentas

Os estados abaixo descrevem o que foi verificado nesta versão.

- **Testado:** coberto por testes automatizados em `tests/`.
- **Executa:** o comando roda e mostra a ajuda em Python 3, mas o resultado científico não foi comparado com uma referência.

## Linha de comando

Os cinco primeiros comandos são instalados pelo `uv sync` e rodam com `uv run --locked <comando>`. Os módulos de `sltools` rodam com `uv run --locked python -m <módulo>`, por exemplo `uv run --locked python -m sltools.pipelines.eyescan --help`.

| Comando | Função | Estado |
| --- | --- | --- |
| `mask` | Substitui pelos valores dados os pixels selecionados por uma máscara FITS | Testado |
| `psfex-run` | Cria um diretório de execução e roda PSFEx com catálogo e configuração | Testado com PSFEx real ([guia](guias/psfex.md)) |
| `sextractor` | Roda SExtractor em uma ou várias imagens; `-segobj` gera segmentação e imagem de objetos | Testado com SExtractor real |
| `segobj2pstamp` | Extrai o selo de um objeto a partir da imagem de objetos e da segmentação | Testado com SExtractor real |
| `imcp` | Recorta uma imagem FITS em pixels ou graus e atualiza o WCS do recorte | Testado (função `cutout`) |
| `sltools.pipelines.catalog2ds9region` | Gera regiões DS9 a partir de catálogos | Executa |
| `sltools.catalog.table_matching` | Associa por posição duas listas de regiões DS9 e grava a tabela (`.fit`) e as regiões associadas (`.reg`) | Testado |
| `sltools.pipelines.image2stamps` | Segmenta a imagem com SExtractor e grava um selo por objeto, ou só o do objeto em `--xo --yo` | Testado com SExtractor real |
| `sltools.pipelines.eyescan` | Para cada região DS9 (em pixels da imagem), recorta e segmenta um selo e grava o objeto mais próximo do centro e uma tabela com suas medidas, para inspeção visual | Testado com SExtractor real |
| `sltools.pipelines.finders.horesh`, `lenzen` | Detectores de arcos | Executa |
| `sltools.pipelines.ds92stamps` | Recorta um selo em volta de cada região DS9 (em pixels da imagem) e, com `-s`, anota o ID do objeto na segmentação | Testado |
| `sltools.pipelines.finders.compare_ImagevsStamps` | Para cada região DS9 (em pixels da imagem), compara o objeto segmentado no campo inteiro com o segmentado num selo | Testado com SExtractor real |
| `get_nfw_concentration` | Concentração de halos NFW (executável C e extensão Python) | Testado ([guia](guias/nfw.md)) |
| `compute_nfw_lens_parameters` | κ_s e x_s de lentes NFW (executável C++ e extensão Python) | Testado ([guia](guias/nfw.md)) |

As convenções de pixel diferem entre ferramentas. SExtractor, `xy2radec` e `radec2xy` usam pixels FITS, com origem 1. `cutout` e `imcp` com `x y` em pixels usam índices NumPy, com origem 0. Com `--coord-degrees`, `imcp` converte o centro para a mesma convenção.

## Pacotes Python

| Diretórios em `sltools/` | Conteúdo |
| --- | --- |
| `coordinate/`, `geometry/` | Conversões WCS e sexagesimais, geometria elementar |
| `image/`, `catalog/`, `io/` | Imagens FITS, recortes, SExtractor, catálogos FITS/ASCII, configuração e dependências |
| `cli/` | Os comandos `mask`, `imcp`, `sextractor`, `segobj2pstamp` e `psfex-run` |
| `lens/`, `models/`, `gravlens/` | Halos NFW, modelos radiais, interface com Gravlens |
| `paint_arcs/`, `pipelines/` | Simulação de arcos, busca de arcos e pipelines integrados |
| `statistics/`, `plot/`, `string/` | Estatística de dados, visualização e processamento de texto |

Os projetos de pesquisa que usam a biblioteca (Rings2Cosmo, inversão de lentes, SOGRAS, CS82 e o método perturbativo) ficam em `aplicacoes/` e estão descritos em [Aplicações](aplicacoes.md).
