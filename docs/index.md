# SLtools

SLtools reúne rotinas de pesquisa em lentes gravitacionais fortes: coordenadas e imagens FITS, catálogos, detecção de arcos e modelos de lentes NFW. Projetos de pesquisa que usam a biblioteca, como o Rings2Cosmo, estão em [Aplicações](aplicacoes.md).

O código foi escrito ao longo de muitos anos e por vários grupos. Algumas partes foram modernizadas e têm testes. Outras são pipelines históricos que compilam em Python 3, mas nunca foram validados com dados de referência. A página [Ferramentas](ferramentas.md) mostra o estado de cada uma.

## Primeiros passos

```bash
git clone https://github.com/CosmoObs/SLtools.git
cd SLtools
uv sync --locked
uv run --locked python -m unittest discover -s tests -v
```

O `uv sync` cria `.venv/` com Python 3.12, Astropy e NumPy nas versões do `uv.lock` e instala `sltools` em modo editável. Detalhes e dependências opcionais em [Instalação](instalacao.md).

## Onde ir a seguir

| Para | Leia |
| --- | --- |
| Ver o tratamento completo de uma imagem real, do recorte à PSF | [Exemplo com imagem real](guias/slcomp.md) |
| Aplicar máscara a uma imagem ou converter pixel ↔ céu | [Imagens FITS e WCS](guias/fits-wcs.md) |
| Modelar a PSF de uma imagem | [PSFEx](guias/psfex.md) |
| Calcular concentração e parâmetros de lente NFW | [Modelos NFW](guias/nfw.md) |
| Rodar os notebooks de inferência cosmológica | [Rings2Cosmo](guias/rings2cosmo.md) |
| Conhecer os projetos de pesquisa em `aplicacoes/` | [Aplicações](aplicacoes.md) |
| Escrever ou publicar esta documentação | [Como documentar](documentacao.md) |
