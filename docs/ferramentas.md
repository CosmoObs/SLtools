# Ferramentas

Os estados abaixo descrevem o que foi verificado nesta versão.

- **Testado:** coberto por testes automatizados em `tests/`.
- **Executa:** o comando roda e mostra a ajuda em Python 3, mas o resultado científico não foi comparado com uma referência.
- **Incompleto:** depende de código que não está no repositório.

## Linha de comando

| Comando | Função | Estado |
| --- | --- | --- |
| `bin/mask.py` | Substitui pelos valores dados os pixels selecionados por uma máscara FITS | Testado |
| `bin/psfex.py` | Cria um diretório de execução e roda PSFEx com catálogo e configuração | Testado com PSFEx real ([guia](guias/psfex.md)) |
| `bin/sextractor.py` | Roda SExtractor em uma ou várias imagens; `-segobj` gera segmentação e imagem de objetos | Testado com SExtractor real |
| `bin/segobj2pstamp.py` | Extrai o selo de um objeto a partir da imagem de objetos e da segmentação | Testado com SExtractor real |
| `bin/imcp.py` | Recorta uma imagem FITS em pixels ou graus e atualiza o WCS do recorte | Testado (função `cutout`) |
| `sltools/bin/catalog2ds9region.py` | Gera regiões DS9 a partir de catálogos | Executa |
| `sltools/bin/table_matching.py` | Associa tabelas por posição | Executa |
| `sltools/bin/objsshot.py` | Recorta objetos em lote (pipeline `image2stamps`) | Executa; exige SExtractor no `PATH` |
| `sltools/bin/eyescan.py` | Gera selos para inspeção visual | Executa |
| `sltools/bin/horesh.py`, `lenzen.py` | Detectores de arcos | Executa |
| `sltools/bin/ds92stamps.py`, `compare_ImagevsStamps.py` | Selos a partir de regiões DS9 | Incompleto: importam `sltools.image.segobjs`, que nunca foi versionado |
| `get_nfw_concentration` | Concentração de halos NFW (executável C e extensão Python) | Testado ([guia](guias/nfw.md)) |
| `compute_nfw_lens_parameters` | κ_s e x_s de lentes NFW (executável C++ e extensão Python) | Testado ([guia](guias/nfw.md)) |

As convenções de pixel diferem entre ferramentas. SExtractor, `xy2radec` e `radec2xy` usam pixels FITS, com origem 1. `cutout` e `imcp.py` com `x y` em pixels usam índices NumPy, com origem 0. Com `--coord-degrees`, `imcp.py` converte o centro para a mesma convenção.

## Pacotes Python

| Diretórios em `sltools/` | Conteúdo |
| --- | --- |
| `coordinate/`, `geometry/` | Conversões WCS e sexagesimais, geometria elementar |
| `image/`, `catalog/`, `io/` | Imagens FITS, recortes, SExtractor, catálogos FITS/ASCII, configuração e dependências |
| `lens/`, `models/`, `gravlens/`, `perturbative_method/` | Halos NFW, modelos radiais e pseudo-elípticos, interface com Gravlens, método perturbativo (C++) |
| `paint_arcs/`, `pipelines/`, `inversion/` | Simulação e busca de arcos, pipelines integrados, inversão de lentes com Lenstool e Gravlens |
| `rings2cosmo/`, `cosmology/`, `statistics/` | Inferência cosmológica com lentes fortes, rotinas cosmológicas e estatística |
| `c_sources/`, `numerical_methods/` | Bibliotecas nativas e métodos numéricos |
| `plot/`, `string/` | Visualização e processamento de texto |
| `ASTROHACKWEEK/`, `SOGRAS/` | Projetos específicos. `ASTROHACKWEEK` inclui uma cópia histórica de parte do código |

O estado de cada módulo quanto ao Python 3 está em [Migração para Python 3](migracao.md).
