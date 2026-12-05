# Como documentar

Esta documentação é gerada com [Zensical](https://zensical.org/) a partir de `docs/` e de `zensical.toml`. As páginas da seção *Referência da API* são montadas a partir das docstrings pelo [mkdocstrings](https://mkdocstrings.github.io/python/), que analisa o código sem importá-lo.

## Ver localmente

```bash
uv sync --locked --group docs
uv run --locked --group docs zensical serve
```

Abra <http://localhost:8000>. O site é recarregado a cada mudança em `docs/` ou nas docstrings. Para gerar o HTML estático em `site/`, que o Git ignora:

```bash
uv run --locked --group docs zensical build --clean --strict
```

`--strict` interrompe o build em qualquer aviso, como um link quebrado. É a mesma verificação feita no GitHub.

## Publicação

O workflow `.github/workflows/docs.yml` gera o site em cada pull request e publica em <https://cosmoobs.github.io/SLtools/> a cada push na `master`. Na primeira vez, um administrador do repositório precisa escolher **GitHub Actions** em *Settings → Pages → Build and deployment → Source*.

## Escrever docstrings

Use o estilo Google, em inglês, como nos módulos de `sltools/coordinate/` e `sltools/io/`:

```python
def radec2xy(hdr, ra, dec):
    """Return the FITS (x, y) pixel for the given (RA, Dec) in degrees.

    Args:
        hdr: FITS header with a celestial WCS.
        ra: Right ascension in degrees.
        dec: Declination in degrees.

    Returns:
        Tuple ``(x, y)`` in FITS pixel coordinates, whose first pixel is 1.
    """
```

Para incluir um módulo na referência, crie ou edite uma página em `docs/referencia/` com a diretiva `::: sltools.<pacote>.<modulo>` e acrescente a página ao `nav` de `zensical.toml`. Inclua apenas módulos testados: a referência deve descrever código que funciona.

As páginas de guia ficam em `docs/guias/` e são escritas em português.
