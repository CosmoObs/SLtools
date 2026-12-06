# Rings2Cosmo

`aplicacoes/rings2cosmo/` estima parâmetros cosmológicos e de perfil de massa a partir de lentes fortes com dispersão de velocidades medida. O módulo principal, `rings2cosmo.py`, implementa a verossimilhança e a amostragem com emcee. A variante `radial_beta/` usa anisotropia radial de Mamon e Łokas (2005) e uma extensão em C, `VDmod`.

## Ambiente

Os notebooks precisam de bibliotecas além das do `pyproject.toml`:

```bash
uv pip install scipy pandas matplotlib seaborn emcee corner jupyterlab
uv run jupyter lab aplicacoes/rings2cosmo
```

Para `radial_beta/`, compile a biblioteca Cuba e a extensão `VDmod` seguindo `aplicacoes/rings2cosmo/radial_beta/README.md`.

## Dados

| Arquivo | Conteúdo |
| --- | --- |
| `data/sample80.csv`, `data/sample80.txt` | Amostra de 80 lentes de Cao et al. (2015) |
| `data/sample103.csv`, `data/sample103.dat` | Amostra estendida com 103 lentes |
| `notebooks/SOAR_Sample.csv` | Amostra da proposta SOAR |

## Estado dos notebooks

Executados com Python 3.12, NumPy 2.5, pandas 3 e emcee em dezembro de 2026:

| Notebook | Resultado |
| --- | --- |
| `chi_2-statistics/ch2_cte_beta.ipynb` | Executa por completo |
| `notebooks/alpha_beta_gaussian.ipynb` | Executa por completo |
| `notebooks/debug.ipynb` | Executa por completo, incluindo o MCMC (cerca de 14 min) |
| `notebooks/test.ipynb` | Executa por completo (cerca de 6 min) |
| `notebooks/debug-Proposal-SOAR.ipynb` | A inferência executa. As células de comparação de amostras (a partir da 12ª célula de código) leem `data-mining/Database/Files/Database.csv`, de outro repositório, que precisa estar clonado ao lado deste |
| `radial_beta/pyObject_tests.ipynb` | Executa por completo com `VDmod` e Cuba 4.2.2 |
| `radial_beta/Untitled.ipynb` | Rascunho: chama `vel(..., virial_frac, ...)` e `minimization_loglikelihood(..., virial_frac)`, uma API que não corresponde nem a `rings2cosmo.py` nem a `radial_beta/rings2cosmo_Mamon.py` |

A execução confirma que o código roda. Os valores numéricos não foram comparados com resultados publicados.
