# Rings2Cosmo com anisotropia radial

Esta variante usa o modelo de anisotropia radial de Mamon e Łokas (2005). A extensão Python `VDmod` integra a expressão de dispersão de velocidades com a rotina Cuhre da biblioteca Cuba.

## Compilar a Cuba

A Cuba não está no PyPI nem no conda-forge. Compile a versão 4.2.2 com `-fPIC`, para que a biblioteca estática possa entrar na extensão. Com GCC 15 ou mais recente, inclua `-std=gnu17`: o código da Cuba usa `bool` como identificador, o que o padrão C23 proíbe. A compilação deve ser serial, porque o `make` paralelo corrompe o `libcuba.a`.

```bash
curl -LO https://feynarts.de/cuba/Cuba-4.2.2.tar.gz
tar xzf Cuba-4.2.2.tar.gz && cd Cuba-4.2.2
CFLAGS="-O2 -fPIC -std=gnu17" ./configure --prefix="$HOME/.local/cuba"
make lib && make install
```

## Compilar a extensão

A partir desta pasta, com o ambiente Python ativado:

```bash
CFLAGS="-I$HOME/.local/cuba/include" LDFLAGS="-L$HOME/.local/cuba/lib" python -m pip install .
python test.py
```

O exemplo chama `VDmod.integralVD(0.006, 2.0, 2.4, 0.8)` e deve imprimir `0.3011959491964317`. Com Python 3.12 e Cuba 4.2.2 no Linux, esse valor coincide com o da biblioteca histórica `libVDIntegral.so`.

O notebook `pyObject_tests.ipynb` usa `VDmod` e `rings2cosmo_Mamon.py` desta pasta. Os demais notebooks do Rings2Cosmo estão descritos em `docs/guias/rings2cosmo.md`.
