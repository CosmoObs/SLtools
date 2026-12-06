# Imagens FITS e WCS

## Aplicar uma máscara

O comando `mask` lê duas imagens primárias com as mesmas dimensões. Todo pixel diferente de zero na máscara seleciona o pixel correspondente da imagem, que recebe o valor informado. A saída é escrita em binário na saída padrão, com o cabeçalho da imagem original e checksum.

```bash
uv run --locked mask ciencia.fits mascara.fits 0 > ciencia_mascarada.fits
```

Se as dimensões diferirem ou se o HDU primário não contiver imagem, o comando termina com código 1 e nada é escrito na saída.

## Converter entre pixel e céu

```python
from astropy.io import fits
from sltools.coordinate.wcs_conversion import radec2xy, xy2radec

header = fits.getheader("ciencia.fits")
ra, dec = xy2radec(header, x=100, y=200)
x, y = radec2xy(header, ra, dec)
```

Os pixels usam a convenção FITS, com origem em 1, e os ângulos estão em graus. A referência completa está em [Coordenadas](../referencia/coordenadas.md).

## Recortar uma imagem

```bash
uv run --locked imcp ciencia.fits 512 300 -s 101,101 --prefix recorte
```

O recorte é gravado em `recorte.fits`: `--prefix` é o nome da saída sem a extensão. O centro `x y` é dado em índices de pixel com origem 0 (colunas e linhas do array). Com `--coord-degrees`, informe RA e Dec em graus. O recorte preenche com zeros as regiões fora da imagem, grava em `XMIN` e `YMIN` a posição do canto na imagem original e desloca `CRPIX1` e `CRPIX2`, de modo que o WCS do recorte aponta para o mesmo céu.

Em Python:

```python
from astropy.io import fits
from sltools.image.imcp import cutout

data, header = fits.getdata("ciencia.fits", header=True)
selo, cabecalho = cutout(data, header, xc=512, yc=300, x_size=101, y_size=101)
```

O [exemplo com imagem real](slcomp.md) usa `imcp`, `mask` e a conversão de coordenadas num recorte do Cosmic Horseshoe.
