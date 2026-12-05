# Rings2Cosmo com anisotropia radial

Esta variante usa o modelo de anisotropia radial de Mamon e Łokas (2005). A extensão Python `VDmod` integra a expressão de dispersão de velocidades com a rotina Cuhre da biblioteca Cuba.

## Compilar a extensão

Com um ambiente Python ativado, instale os cabeçalhos e a biblioteca de Cuba, além de um compilador C. Para usar uma instalação de Cuba fora do caminho padrão, indique os diretórios correspondentes em `CFLAGS` e `LDFLAGS`. Uma biblioteca estática de Cuba usada na extensão precisa ter sido compilada com `-fPIC`.

A partir desta pasta, execute os comandos abaixo.

```bash
python -m pip install .
python test.py
```

O exemplo chama `VDmod.integralVD(0.006, 2.0, 2.4, 0.8)`. A extensão é compilada com `VDmodmodule.c` e `libVDIntegral.c`. Os notebooks de inferência dependem de bibliotecas Python adicionais.

Com Python 3.12 e Cuba 4.2.2 no Linux, o exemplo retornou `0.3011959491964317` tanto com os fontes recompilados quanto com a biblioteca histórica `libVDIntegral.so` carregada com a mesma versão de Cuba.
