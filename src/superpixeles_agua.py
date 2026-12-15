"""
superpixeles_agua.py: superpíxeles de las coberturas de agua y no agua, y zonas de ejemplo
=========================================================================================
Proyecto final de Geoprocesamiento · Maestría en Geomática · Universidad Nacional de Colombia

Este módulo se utiliza en el notebook 04. Tiene dos partes:

1. Funciones de la semana 6, copiadas SIN CAMBIOS del notebook de la profesora
   (week6_segmentation_geobia.ipynb), porque allí están definidas dentro del notebook y no en
   un módulo:
       stretch            contraste de una banda para verla: percentiles 2 y 98 llevados a 0 y 1
       normalize_stack    lleva cada banda a 0 a 1 (percentiles 2 y 98) y ordena los ejes para scikit-image
       run_segmentation   segmenta con SLIC o Felzenszwalb; con mask, solo dentro de la máscara
       object_features    atributos de cada segmento: media y desviación de cada banda, píxeles, área y forma

2. Funciones propias del proyecto:
       grupo_estable         grupo del SINCHI que no cambia entre enero, julio y octubre de 2024
       separar_pedazos       cada pedazo suelto de un segmento pasa a ser un segmento propio
       juntar_etiquetas      une las etiquetas de cada cobertura en un solo raster, numeradas de 1 a N
       serie_superpixeles    mediana de los píxeles de cada superpíxel en cada capa de un cubo
       mas_representativo    correlación de cada candidato con la mediana de los candidatos
       poligonos             del raster de etiquetas a polígonos (como en la semana 6)

En el notebook se carga con

    from src import superpixeles_agua as sa

Cada función tiene un docstring; en el notebook se consulta con help(sa.nombre_de_la_funcion).
"""

import numpy as np                                                      # arreglos
import pandas as pd                                                     # tablas
from scipy import ndimage                                               # manchas y pedazos conectados (label)
from skimage.segmentation import slic, felzenszwalb                     # segmentación (semana 6)
from skimage.measure import regionprops_table                           # medidas de forma de cada segmento (semana 6)

OCHO_VECINOS = np.ones((3, 3), dtype=int)                               # dos píxeles están conectados si se tocan por un lado o una esquina


# =====================================================================================
# 1. Funciones de la semana 6 (week6_segmentation_geobia.ipynb), sin cambios
# =====================================================================================

def stretch(a, valid):
    '''Contrast stretch: map the 2nd–98th percentile of valid pixels to 0–1.'''
    lo, hi = np.nanpercentile(a[valid], [2, 98])
    return np.clip((a - lo) / (hi - lo), 0, 1)     # clip keeps values inside 0–1


def normalize_stack(stack, valid, p_low=2, p_high=98):
    '''Stretch each band to 0–1 and reorder the axes for scikit-image.

    stack : array (bands, rows, cols) with reflectance values
    valid : array (rows, cols) of True/False, True = usable pixel
    returns: array (rows, cols, bands) with values between 0 and 1
    '''
    n_bands = stack.shape[0]
    out = np.zeros(stack.shape[1:] + (n_bands,), dtype="float32")   # empty (rows, cols, bands)
    for i, band in enumerate(stack):
        # Percentiles are computed only over valid pixels (clouds would distort them)
        lo, hi = np.nanpercentile(band[valid], [p_low, p_high])
        out[..., i] = np.clip((band - lo) / (hi - lo + 1e-12), 0, 1)
    out[~valid] = 0          # invalid pixels set to 0 (they will be masked anyway)
    return out


def run_segmentation(img, valid, method, **params):
    '''Segment 'img' with SLIC or Felzenszwalb.

    img    : array (rows, cols, bands) with values 0–1  (from normalize_stack)
    valid  : array (rows, cols) True/False
    method : "slic" or "felzenszwalb"
    **params : the algorithm parameters, e.g. n_segments=1500, compactness=0.5
    returns: label image (rows, cols) of integers: 0 = invalid, 1..N = segments
    '''
    if method == "slic":
        # channel_axis=-1 → the last axis holds the bands
        # start_label=1   → segments are numbered from 1 (0 is reserved for invalid pixels)
        # mask=valid      → SLIC ignores invalid pixels and labels them 0
        labels = slic(img, channel_axis=-1, start_label=1, mask=valid, **params)
    elif method == "felzenszwalb":
        # Felzenszwalb numbers segments from 0, so we add 1 and then set invalid pixels to 0
        labels = felzenszwalb(img, channel_axis=-1, **params) + 1
        labels[~valid] = 0
    else:
        raise ValueError(f"Unknown method: {method}. Use 'slic' or 'felzenszwalb'.")
    return labels.astype("int32")


def object_features(labels, bands, pixel_area_m2):
    '''Compute spectral and shape attributes for each segment.

    labels : label image (0 = invalid)
    bands  : dictionary {name: 2-D array}, e.g. arrays
    pixel_area_m2 : area of one pixel in m² (100 for Sentinel-2 at 10 m)
    returns: DataFrame with one row per segment
    '''
    # --- Spectral attributes: one row per valid pixel, then group by segment ---
    flat = labels.ravel()
    keep = flat > 0
    pixels = pd.DataFrame({"segment_id": flat[keep]})
    for name, arr in bands.items():
        pixels[name] = arr.ravel()[keep]          # one column per band
    groups = pixels.groupby("segment_id")
    feats = groups.mean().add_suffix("_mean").join(groups.std().add_suffix("_std"))

    # --- Size ---
    feats["n_pixels"] = groups.size()
    feats["area_m2"] = feats["n_pixels"] * pixel_area_m2

    # --- Shape (scikit-image measures each labelled region) ---
    shape_attrs = pd.DataFrame(regionprops_table(
        labels, properties=("label", "eccentricity", "solidity", "extent")
    )).rename(columns={"label": "segment_id"}).set_index("segment_id")

    # Join both tables using the segment number as the key
    return feats.join(shape_attrs).reset_index()


# =====================================================================================
# 2. Funciones propias del proyecto
# =====================================================================================

def grupo_estable(sinchi):                                                        # grupo del SINCHI donde la cobertura no cambia entre las tres fechas
    """Grupo de cobertura del SINCHI que no cambia entre las tres fechas de 2024.

    Argumentos
    ----------
    sinchi : numpy array (3, filas, columnas)
        Grupo del SINCHI en enero, julio y octubre de 2024 (una capa por fecha).

    Resultado
    ---------
    numpy array (filas, columnas): el grupo, si es el mismo en las tres fechas; 0 si cambia.
    """
    igual = (sinchi[0] == sinchi[1]) & (sinchi[1] == sinchi[2])         # True si el grupo es el mismo en las tres fechas
    return np.where(igual, sinchi[0], 0)                                # el grupo donde no cambia; 0 donde cambia


def separar_pedazos(etiquetas):                                                   # separa los pedazos sueltos de cada segmento
    """Cada pedazo suelto de un segmento pasa a ser un segmento propio.

    SLIC con máscara puede dejar un segmento repartido en varios pedazos que no se tocan.
    Con scipy.ndimage.label se numeran los pedazos de cada segmento (dos píxeles están
    conectados si se tocan por un lado o por una esquina), y cada pedazo recibe su propio número.

    Argumentos
    ----------
    etiquetas : numpy array int (filas, columnas), 0 = sin segmento.

    Resultado
    ---------
    (nuevas, n_partidos):
        nuevas      numpy array int32 (filas, columnas), segmentos de una pieza numerados de 1 a N
        n_partidos  número de segmentos que estaban en más de un pedazo
    """
    nuevas = np.zeros(etiquetas.shape, dtype="int32")                   # salida, vacía (0)
    total, n_partidos = 0, 0                                            # último número usado y segmentos partidos
    for valor in np.unique(etiquetas[etiquetas > 0]):                   # cada segmento
        pedazos, n = ndimage.label(etiquetas == valor, structure=OCHO_VECINOS)   # sus pedazos, numerados de 1 a n
        nuevas[pedazos > 0] = pedazos[pedazos > 0] + total              # cada pedazo con un número nuevo
        total += n                                                      # avanza la numeración
        n_partidos += int(n > 1)                                        # cuenta el segmento si tenía varios pedazos
    return nuevas, n_partidos                                                     # devuelve las etiquetas nuevas y cuántos segmentos estaban partidos


def juntar_etiquetas(capas):                                                      # junta las etiquetas de varias coberturas con una numeración seguida
    """Une en un solo raster las etiquetas de varias coberturas, numeradas de 1 a N.

    Argumentos
    ----------
    capas : list de (etiquetas, codigo)
        etiquetas: numpy array int (filas, columnas) con segmentos 1..n de una cobertura (0 fuera);
        codigo: número de la cobertura.

    Resultado
    ---------
    (etiquetas, cobertura):
        etiquetas  numpy array int32 (filas, columnas), superpíxeles numerados de 1 a N (0 = sin superpíxel)
        cobertura  pandas.Series con el código de cobertura de cada superpíxel (índice = número del superpíxel)
    """
    salida = np.zeros(capas[0][0].shape, dtype="int32")                 # raster de salida, vacío (0)
    codigos, total = {}, 0                                              # cobertura de cada superpíxel y último número usado
    for etiquetas, codigo in capas:                                     # cada cobertura, en el orden de la lista
        n = int(etiquetas.max())                                        # número de segmentos de esa cobertura
        salida[etiquetas > 0] = etiquetas[etiquetas > 0] + total        # sus segmentos, a continuación de los anteriores
        codigos.update({total + k: codigo for k in range(1, n + 1)})    # cada número nuevo con su cobertura
        total += n                                                      # avanza la numeración
    return salida, pd.Series(codigos, name="codigo")                              # devuelve las etiquetas juntas y la cobertura de cada superpíxel


def serie_superpixeles(cubo, etiquetas):                                          # mediana de cada superpíxel en cada quincena
    """Mediana de los píxeles de cada superpíxel en cada capa de un cubo.

    Agrupa los píxeles por su etiqueta, como object_features de la semana 6, una capa a la vez.

    Argumentos
    ----------
    cubo : numpy array (capas, filas, columnas)
    etiquetas : numpy array int (filas, columnas), 0 = sin superpíxel.

    Resultado
    ---------
    pandas.DataFrame (capas x superpíxeles): una fila por capa y una columna por superpíxel.
    """
    plano = etiquetas.ravel()                                           # etiquetas como lista de píxeles
    dentro = plano > 0                                                  # píxeles que pertenecen a algún superpíxel
    filas = []                                                          # una serie por capa
    for capa in cubo:                                                   # cada capa (quincena)
        valores = pd.Series(capa.ravel()[dentro])                       # valores de los píxeles con superpíxel
        filas.append(valores.groupby(plano[dentro]).median())           # mediana por superpíxel
    return pd.DataFrame(filas).reset_index(drop=True)                   # capas x superpíxeles


def mas_representativo(series, candidatos):                                       # ordena los candidatos por su parecido con la mediana de todos
    """Correlación de cada candidato con la mediana de todos los candidatos.

    Argumentos
    ----------
    series : pandas.DataFrame (capas x superpíxeles), de serie_superpixeles.
    candidatos : list de int, números de los superpíxeles candidatos.

    Resultado
    ---------
    pandas.Series con la correlación de Pearson de cada candidato, de mayor a menor.
    El primero es el más representativo de los candidatos.
    """
    tabla = series[candidatos]                                          # solo las series de los candidatos
    mediana = tabla.median(axis=1)                                      # serie mediana de los candidatos, capa por capa
    return tabla.corrwith(mediana).sort_values(ascending=False)         # correlación de cada uno con la mediana, de mayor a menor


def poligonos(etiquetas, transform, crs):                                         # del raster de etiquetas a polígonos
    """Del raster de etiquetas a polígonos, como en la semana 6 (shapes de rasterio y dissolve).

    Argumentos
    ----------
    etiquetas : numpy array int32 (filas, columnas), 0 = sin superpíxel.
    transform : affine.Affine de la malla.
    crs : str, por ejemplo "EPSG:32618".

    Resultado
    ---------
    geopandas.GeoDataFrame con una fila por superpíxel: id_sp y geometry (MultiPolygon).
    """
    import geopandas as gpd                                             # capas vectoriales
    from rasterio.features import shapes                                # raster de etiquetas a polígonos
    from shapely.geometry import shape, MultiPolygon                    # geometrías

    partes = [(shape(geometria), int(valor))                            # cada mancha de píxeles con el mismo número
              # un polígono por cada grupo de píxeles con la misma etiqueta
              for geometria, valor in shapes(etiquetas, mask=etiquetas > 0, transform=transform)]
    gdf = gpd.GeoDataFrame({"id_sp": [v for _, v in partes]},           # número del superpíxel
                           geometry=[g for g, _ in partes], crs=crs)    # su geometría
    gdf = gdf.dissolve(by="id_sp").reset_index()                        # une las partes del mismo superpíxel
    gdf["geometry"] = [g if g.geom_type == "MultiPolygon" else MultiPolygon([g])   # un solo tipo de geometría,
                       for g in gdf.geometry]                           # que exige la File GDB
    return gdf                                                                    # devuelve los polígonos
