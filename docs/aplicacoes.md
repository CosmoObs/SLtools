# Aplicações

`aplicacoes/` reúne projetos de pesquisa que usam a biblioteca `sltools`. Eles não fazem parte do pacote instalado: rodam a partir do checkout e, na maioria, foram escritos para dados e máquinas específicos. Nenhum foi validado com dados de referência nesta versão, exceto onde indicado.

Os módulos de análise usam bibliotecas que não estão nas dependências do pacote, como SciPy e Matplotlib. Instale-as conforme [Instalação](instalacao.md) ou acrescente-as a um comando com `uv run --with scipy --with matplotlib ...`.

## Rings2Cosmo

`aplicacoes/rings2cosmo/` estima parâmetros cosmológicos e de perfil de massa a partir de lentes fortes com dispersão de velocidades medida. Os notebooks, os dados e a variante com anisotropia radial estão descritos no guia [Rings2Cosmo](guias/rings2cosmo.md).

## Inversão de lentes

`aplicacoes/inversao/` (antigo `sltools/inversion/`, de Gabriel Caminha) ajusta modelos de lente a sistemas de arcos com Lenstool e Gravlens. Reúne modelos radiais, elípticos e pseudo-elípticos, leitura de catálogos do redMaPPer, simulações do MOKA, o cálculo da seção de choque de halos NFW e estatísticas das inversões. Os pipelines ficam em `pipelines/` e importam o pacote `inversao`, por isso rodam de dentro de `aplicacoes/`:

```bash
cd aplicacoes
uv run --with scipy --with matplotlib python -m inversao.pipelines.inversion_stat --help
```

O cálculo da seção de choque de halos NFW elípticos grava três tabelas, com a aproximação, o modelo exato e uma interpolação entre os dois:

```bash
uv run --with scipy --with matplotlib python -m inversao.pipelines.cross_section --ell 0.4 --kappa-s 0.1 0.15 --npts 21 --outdir secao_de_choque
```

`c_src/` traz as rotinas em C++ dos modelos, com `Makefile` próprio. Alguns pipelines precisam de arquivos de entrada no diretório atual (`moka` lê `moka.out`) ou de módulos que não estão no repositório (`redmapper` importa `sdss2image`).

## SOGRAS

`aplicacoes/sogras/` tem os scripts de catálogo e fotometria do levantamento SOGRAS (SOAR Gravitational Arc Survey), de Maria Elidaiana Pereira e Gabriel Caminha: junção e cortes de catálogos, associação com o SDSS, histogramas de magnitude e de redshift fotométrico, arquivos de região DS9 e a fotometria final. Os scripts rodam de dentro da pasta e trazem fixos os caminhos de dados das máquinas originais (`/home/maria/...`, `/home/gbcaminha/...`); ajuste-os antes de usar.

## CS82

`aplicacoes/cs82/` analisa os catálogos do CFHT Stripe 82 Survey, de Bruno Moraes:

- `maglimit.py` calcula a magnitude limite ajustando a contagem de objetos por magnitude a N = a·10^(b·m) e procurando onde a completeza cai abaixo de um limiar.
- `mag_pipeline.py` aplica o cálculo a um ou vários catálogos FITS ou FITS_LDAC, com cortes em estelaridade, S/N e `FLAGS`, e grava um gráfico de controle por catálogo e uma tabela com os resultados. Testado com catálogos sintéticos em `tests/test_cs82.py`.
- `catalogs_cross_analysis.py` e `morpho_comparisons.py` comparam dois catálogos associados por posição. A associação usa o `esutil` (HTM), e os erros por quantil usam `sltools.statistics.data_statistics`, que chama o R pelo pacote `pyper`; nenhum dos dois está instalado.
- `qa_cs82.py` lê a tabela de resultados do `mag_pipeline` e mostra a distribuição dos valores pelos tiles do levantamento.

Os scripts importam os vizinhos pelo nome e rodam de dentro da pasta:

```bash
cd aplicacoes/cs82
uv run --with scipy --with matplotlib python mag_pipeline.py --help
```

## Método perturbativo

`aplicacoes/metodo_perturbativo/` implementa em C++ o método perturbativo para arcos gravitacionais (Alard 2007, 2008), em que a forma dos arcos é calculada a partir de perturbações de uma lente circular. Foi desenvolvido pelo grupo brasileiro do DES-SL entre 2010 e 2011. O conteúdo:

| Pasta | Conteúdo |
| --- | --- |
| `c_sources/` | Biblioteca C com Autotools e GLib; inclui `perturbative_method.h` (não verificada nesta versão) |
| `models/` | Modelos elípticos e pseudo-elípticos (PNFW e SIEP) |
| `examples/` | Programas de exemplo: arcos, curvas críticas, seção de choque, comparação com Gravlens |
| `statistics/` | Seção de choque e integração numérica em C++ |
| `numerical_methods/`, `mathematicaCode/`, `shellscripts/` | Rotinas numéricas, cálculos em Mathematica e scripts para gerar arcos e comparar com Gravlens |
| `writeups/` | Textos em LaTeX |

Os textos em `writeups/` descrevem o método e os resultados:

- notas que refazem os cálculos de Alard (2007) e Alard (2008) e verificam a cáustica da seção 4 do artigo de 2007;
- o método perturbativo para o modelo NFW pseudo-elíptico (PNFW), de Habib Dúmet-Montoya;
- o rascunho "Creating Simulated Arcs in the Strong Gravitational Lensing Perturbative Approach";
- o rascunho "On the validity of the Perturbative Approach for Strong Gravitational Lensing: Local Distortion for Pseudo-Elliptical Models", de H. S. Dúmet-Montoya, G. B. Caminha, B. Moraes, M. Makler e M. Gill, em `writeups/draft_pseudo_ellipt_paper/`.

Os exemplos em C++ incluem `../perturbative_method.h`, caminho que vinha da organização antiga. O arquivo está hoje em `c_sources/src/`, então os exemplos não compilam sem ajustar o `#include` ou o caminho de busca do compilador. Duas implementações da quadratura de Gauss-Legendre convivem na pasta (`c_sources/src/integration.h` e `statistics/integration.h`), cada uma usada por um conjunto de programas, e `examples/configfile_maker_gravlens.cpp` tem uma variante para o modelo SIEP em `models/pseudo_elliptical/siep/`.
