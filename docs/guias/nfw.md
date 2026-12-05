# Modelos NFW

Os dois módulos de `sltools/lens/` têm um executável e uma extensão Python gerada com SWIG.

## Concentração: `get_nfw_concentration`

Devolve a concentração de um halo de massa M (em M☉/h) no redshift z, segundo as relações c(M, z) de Gao et al. (2008) e a dispersão de Neto et al. (2007). As relações ficam em `get_nfw_concentration.conf`, que o executável lê do diretório atual.

```bash
cd sltools/lens/get_nfw_concentration
make
./get_nfw_concentration -m 1e13 -z 0.25 -p   # média de log10 c e dispersão
./get_nfw_concentration -m 1e13 -z 0.25 -s 42   # um valor sorteado, semente fixa
```

| Opção | Significado |
| --- | --- |
| `-m` | Massa do halo em M☉/h (obrigatória) |
| `-z` | Redshift, padrão 0, até o maior valor da tabela |
| `-p` | Imprime a média de log10 c (duas casas) e a dispersão em vez de sortear |
| `-s` | Semente do gerador; 0 usa o relógio |
| `-d` | Contraste de densidade; ainda sem efeito (Δ = 200) |

## Parâmetros de lente: `compute_nfw_lens_parameters`

```bash
cd sltools/lens/compute_nfw_lens_parameters
make
./compute_nfw_lens_parameters 0.3 1.0 1.0 5.0 0.3 0.7
```

Os argumentos são redshift da lente, redshift da fonte, massa em 10¹⁴ M☉/h, concentração, Ω_m e Ω_Λ. A saída traz κ_s e x_s, este em minutos de arco.

## Extensões Python

As extensões exigem SWIG, `gcc`, `g++` e os cabeçalhos do Python. Compile com o mesmo interpretador que vai importá-las:

```bash
make -C sltools/lens/get_nfw_concentration module_lnx PYTHONBIN="$(uv run python -c 'import sys; print(sys.executable)')"
make -C sltools/lens/compute_nfw_lens_parameters module_lnx PYTHONBIN="$(uv run python -c 'import sys; print(sys.executable)')"
```

No macOS use o alvo `module_mac`.

```python
from sltools.lens import get_nfw_concentration as g
from sltools.lens import compute_nfw_lens_parameters as c

g.read_config("sltools/lens/get_nfw_concentration/get_nfw_concentration.conf")
g.mean_log10c(1e13, 0.25), g.sigma_log10c(1e13, 0.25)
c.kappa_s(0.3, 1.0, 1.0, 5.0, 0.3, 0.7), c.x_s(0.3, 1.0, 5.0, 0.3, 0.7)
```

O teste `NativeExtensions` compila as duas extensões e confere que seus resultados coincidem com os dos executáveis.
