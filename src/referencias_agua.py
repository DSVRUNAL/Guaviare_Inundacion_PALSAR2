"""
referencias_agua.py  --  temporadas con el IDEAM y referencias de validación
===========================================================================
Proyecto final de Geoprocesamiento · Maestría en Geomática · Universidad Nacional de Colombia

Funciones del notebook 02: descarga de las normales climatológicas del IDEAM, reparto de los
puntos de validación entre los cuerpos de agua y selección de puntos separados una distancia
mínima. Incluye también la rasterización del IGAC (rasterizar_referencia), los grupos de
coberturas del SINCHI (grupo_sinchi), los bloques espaciales (grupos_espaciales) y el guardado
de rasters en COG (guardar_cog). En el notebook se carga con la instrucción

    from src import referencias_agua as ra

El módulo se estructura en tres partes, separadas por líneas con el signo "=":
    PARTE 1   Normales climatológicas del IDEAM
    PARTE 2   Puntos de validación
    PARTE 3   Referencias en la malla y guardado en COG
"""

import numpy as np                                                                # arreglos numéricos
import pandas as pd                                                               # tablas y fechas

URL_NORMALES = "https://www.datos.gov.co/resource/nsz2-kzcq.json"     # Normales Climatológicas de Colombia (IDEAM)
# nombres cortos de los meses, como vienen en la tabla del IDEAM
MESES = ["ene", "feb", "mar", "abr", "may", "jun", "jul", "ago", "sep", "oct", "nov", "dic"]


# ====================================================================================================
# PARTE 1 · NORMALES CLIMATOLÓGICAS DEL IDEAM
# ====================================================================================================

def normales_ideam(departamentos, lon, lat, url=URL_NORMALES):                    # baja las normales climatológicas del IDEAM de unos departamentos
    """Descargar las normales climatológicas del IDEAM de unos departamentos y medir su distancia a un punto.

    Las normales son las medias mensuales de periodos de 30 años (1961-1990, 1971-2000, 1981-2010
    y 1991-2020), calculadas por el IDEAM con la directriz de la OMM para normales climatológicas.
    Se publican en el portal de datos abiertos de Colombia (conjunto nsz2-kzcq).

    Parameters
    ----------
    departamentos : list of str
        Nombres como aparecen en el conjunto, por ejemplo ["Guaviare", "Meta"].
    lon, lat : float
        Punto de referencia (centro de la ventana), en grados.
    url : str, optional

    Returns
    -------
    pandas.DataFrame con una fila por estación, parámetro y periodo; los meses en columnas
    (ene a dic, en las unidades de cada parámetro) y la distancia al punto en km.
    """
    import requests                                                               # consultas por internet (solo se necesita aquí)
    lista = ",".join(f"'{d}'" for d in departamentos)                             # lista de departamentos para el filtro
    # consulta al portal de datos abiertos, con hasta 50.000 filas
    filas = requests.get(url, params={"$limit": 50000, "$where": f"departamento in ({lista})"}, timeout=300).json()
    tabla = pd.DataFrame(filas)                                                   # respuesta como tabla
    for columna in MESES + ["anual", "longitud", "latitud"]:                      # para cada mes, el total anual y las coordenadas,
        tabla[columna] = pd.to_numeric(tabla[columna], errors="coerce")           # se pasa de texto a número
    # distancia aproximada en km: un grado de latitud mide 111,32 km; el de longitud se reduce con el coseno de la latitud
    tabla["distancia_km"] = 111.32 * np.hypot((tabla["longitud"] - lon) * np.cos(np.radians(lat)), tabla["latitud"] - lat)
    return tabla                                                                  # devuelve la tabla


# ====================================================================================================
# PARTE 2 · PUNTOS DE VALIDACIÓN
# ====================================================================================================

def repartir(total, capacidad):                                                   # reparte un total de puntos en partes iguales entre unidades con capacidad limitada
    """Repartir un total de puntos en partes iguales entre unidades con capacidad limitada.

    Cada unidad (por ejemplo, un cuerpo de agua) recibe la misma cantidad de puntos, salvo las que
    no tienen suficientes píxeles: esas reciben todos los que tienen, y el sobrante se reparte en
    partes iguales entre las demás. Así los cuerpos grandes no acaparan la muestra y cada tamaño
    de cuerpo queda representado.

    Parameters
    ----------
    total : int
        Puntos por repartir.
    capacidad : array de int
        Máximo de puntos de cada unidad (sus píxeles disponibles).

    Returns
    -------
    numpy array de int con los puntos de cada unidad.
    """
    capacidad = np.asarray(capacidad, dtype=int)                                  # capacidad de cada unidad, como enteros
    asignados = np.zeros(len(capacidad), dtype=int)                               # puntos asignados a cada unidad (empiezan en 0)
    restante = min(int(total), int(capacidad.sum()))                              # puntos por repartir: el total, sin pasar de la capacidad de todas
    while restante > 0:                                                           # mientras queden puntos por repartir:
        abiertas = np.where(asignados < capacidad)[0]                    # unidades que aún pueden recibir puntos
        cuota = max(restante // len(abiertas), 1)                                 # cuota por unidad en esta ronda (al menos 1)
        for i in abiertas:                                                        # para cada unidad que todavía tiene cupo:
            extra = min(cuota, capacidad[i] - asignados[i], restante)             # lo que recibe: la cuota, sin pasar de su cupo ni de lo que queda
            asignados[i] += extra                                                 # se le suma
            restante -= extra                                                     # y se descuenta de lo que queda
            if restante == 0:                                                     # si ya no queda nada,
                break                                                             # termina
    return asignados                                                              # devuelve los puntos de cada unidad


def elegir_separados(x, y, n, distancia, rng):                                    # elige al azar puntos que queden separados entre sí
    """Elegir al azar hasta ``n`` puntos que estén separados al menos ``distancia`` entre sí.

    Los candidatos se recorren en orden aleatorio y se acepta uno si no hay otro punto aceptado a
    menos de ``distancia``. Para no comparar contra todos, los puntos aceptados se guardan en una
    malla de celdas del tamaño de la distancia: solo se revisan las 9 celdas vecinas.

    Parameters
    ----------
    x, y : numpy arrays, coordenadas de los candidatos (metros).
    n : int, puntos por elegir.
    distancia : float, separación mínima (metros).
    rng : numpy.random.Generator

    Returns
    -------
    numpy array con las posiciones (en x, y) de los puntos elegidos.
    """
    elegidos, celdas = [], {}                                                     # puntos elegidos y celdas donde quedaron
    for i in rng.permutation(len(x)):                                             # se recorren los candidatos en orden aleatorio:
        cx, cy = int(x[i] // distancia), int(y[i] // distancia)                   # celda del candidato (el lado de la celda es la distancia mínima)
        cerca = False                                                             # al inicio no tiene ningún punto cerca
        for dx in (-1, 0, 1):                                                     # se revisan las 9 celdas vecinas:
            for dy in (-1, 0, 1):                                                 # (tres en x por tres en y)
                for j in celdas.get((cx + dx, cy + dy), []):                      # para cada punto ya elegido en esa celda,
                    if (x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2 < distancia ** 2:  # si está a menos de la distancia mínima,
                        cerca = True                                              # el candidato queda descartado
        if not cerca:                                                             # si no tiene ninguno cerca:
            elegidos.append(i)                                                    # se elige
            celdas.setdefault((cx, cy), []).append(i)                             # y se anota en su celda
            if len(elegidos) == n:                                                # si ya se tienen los n puntos,
                break                                                             # termina
    return np.array(elegidos, dtype=int)                                          # devuelve las posiciones de los puntos elegidos


# ====================================================================================================
# PARTE 3 · REFERENCIAS EN LA MALLA Y GUARDADO EN COG
# ====================================================================================================

def grupo_sinchi(codigo, cobertura):                                              # grupo de revisión de una cobertura del SINCHI
    """Grupo de revisión de una cobertura del SINCHI (leyenda CORINE adaptada para Colombia).

        "zonas pantanosas y mosaicos húmedos" : códigos 411 y 2444.
        "zonas quemadas"                      : código 334 (posible comisión).
        "coberturas inundables"               : coberturas cuyo nombre incluye "inundable".
        "tierra firme y otras"                : las demás.

    Parameters
    ----------
    codigo : int
    cobertura : str

    Returns
    -------
    str
    """
    if codigo in (411, 2444):                                                     # si el código es 411 o 2444,
        return "zonas pantanosas y mosaicos húmedos"                              # es una zona pantanosa o un mosaico húmedo
    if codigo == 334:                                                             # si el código es 334,
        return "zonas quemadas"                                                   # es una zona quemada
    if "inundable" in str(cobertura):                                             # si el nombre de la cobertura dice "inundable",
        return "coberturas inundables"                                            # es una cobertura inundable
    return "tierra firme y otras"                                                 # en los demás casos, es tierra firme


def rasterizar_referencia(agua, otros, transform, shape, margen_m=20):            # pasa los polígonos de referencia a etiquetas sobre la malla del cubo
    """Convertir la cartografía de referencia en una imagen de etiquetas sobre la malla del cubo.

    Cada píxel recibe una de tres etiquetas:
        1   = agua: el centro del píxel cae dentro de un cuerpo de agua abierto de la referencia.
        0   = no agua: el píxel está a más de ``margen_m`` metros de cualquier polígono de agua.
        255 = excluido: el píxel está en el margen de los cuerpos de agua, dentro de un polígono
              que no se utiliza (por ejemplo pantanos o cuerpos menores a la unidad mínima de
              mapeo) o en su margen. Estos píxeles no se utilizan para entrenar ni para validar.
    El margen evita que los píxeles mezclados del borde se tomen como ejemplos de no agua.

    Parameters
    ----------
    agua : GeoDataFrame
        Cuerpos de agua abiertos que se utilizan como referencia, en el CRS del cubo.
    otros : GeoDataFrame
        Demás polígonos de agua de la referencia (no se utilizan, pero no son tierra).
    transform : affine.Affine
        Transformación de la malla (``transformacion``).
    shape : tuple (filas, columnas)
    margen_m : float, optional (default 20)

    Returns
    -------
    etiquetas : numpy array uint8 (filas, columnas)
    ids : numpy array int32 (filas, columnas)
        Posición (desde 1) del cuerpo de ``agua`` al que pertenece cada píxel; 0 fuera de ellos.
    """
    from rasterio.features import rasterize                                       # rasterización de polígonos (solo se necesita aquí)

    etiquetas = np.zeros(shape, dtype="uint8")                           # todo inicia como no agua
    todos = list(agua.geometry) + list(otros.geometry)                            # todos los polígonos: los de agua y los que no se usan
    zona_excluida = [g.buffer(margen_m) for g in todos]                  # polígonos ampliados con el margen
    if zona_excluida:                                                             # si hay zona excluida:
        # se rasteriza
        excluido = rasterize([(g, 1) for g in zona_excluida], out_shape=shape, transform=transform, fill=0, dtype="uint8")
        etiquetas[excluido == 1] = 255                                            # y esos píxeles quedan con 255 (excluido)
    # Los cuerpos de agua se rasterizan con su posición en la tabla (1, 2, 3...) para identificarlos.
    ids = rasterize([(g, i + 1) for i, g in enumerate(agua.geometry)], out_shape=shape, transform=transform, fill=0, dtype="int32")
    etiquetas[ids > 0] = 1                                                        # los píxeles de un cuerpo de agua quedan con 1
    return etiquetas, ids                                                         # devuelve las etiquetas y el número del cuerpo de cada píxel


def grupos_espaciales(shape, tam_px, n_grupos=5, semilla=42):                     # divide la zona en bloques cuadrados y los reparte en grupos
    """Dividir la zona en bloques cuadrados y repartir los bloques en grupos.

    Los píxeles vecinos se parecen entre sí (autocorrelación espacial). Por eso los puntos de
    validación se agrupan por bloques completos y no uno por uno: un cuerpo de agua queda entero
    en un solo grupo, salvo los que caen sobre el límite entre dos bloques. El grupo de cada
    punto queda en la tabla de puntos, para comparar resultados entre partes de la ventana.

    Parameters
    ----------
    shape : tuple (filas, columnas)
    tam_px : int
        Lado del bloque en píxeles (200 píxeles de 10 m = 2 km).
    n_grupos : int, optional (default 5)
    semilla : int, optional (default 42)
        Semilla del generador aleatorio: con la misma semilla se obtiene el mismo reparto.

    Returns
    -------
    bloque : numpy array int32 (filas, columnas), número del bloque de cada píxel.
    grupo : numpy array int32 (filas, columnas), grupo (0 a n_grupos - 1) de cada píxel.
    """
    filas, columnas = np.indices(shape)                                  # fila y columna de cada píxel
    n_col_bloques = int(np.ceil(shape[1] / tam_px))                               # número de bloques a lo ancho
    bloque = (filas // tam_px) * n_col_bloques + (columnas // tam_px)    # número de bloque, de 0 en adelante
    n_bloques = int(bloque.max()) + 1                                             # número total de bloques
    rng = np.random.default_rng(semilla)                                          # generador de números aleatorios con semilla fija, para que se pueda repetir
    # np.arange(n_bloques) % n_grupos reparte los grupos 0, 1, 2, 3, 4, 0, 1... (el mismo número de
    # bloques en cada grupo) y rng.permutation los desordena al azar.
    grupo_de_bloque = rng.permutation(np.arange(n_bloques) % n_grupos)
    grupo = grupo_de_bloque[bloque]                                      # grupo de cada píxel
    return bloque.astype("int32"), grupo.astype("int32")                          # devuelve el bloque y el grupo de cada píxel


def guardar_cog(path, bandas, transform, crs, nodata=None, nombres=None):         # guarda una o varias capas como GeoTIFF optimizado para la nube (COG)
    """Guardar una o varias capas como GeoTIFF optimizado para la nube (COG).

    Un COG es un GeoTIFF organizado en bloques y con versiones reducidas (overviews), de modo que
    un SIG o un navegador puede leer solo la parte y la escala que necesita, sin descargar todo
    el archivo. Lo leen QGIS, ArcGIS, rasterio y GDAL.

    Parameters
    ----------
    path : str
    bandas : numpy array (filas, columnas) o (capas, filas, columnas).
    transform : affine.Affine
    crs : str, por ejemplo "EPSG:32618".
    nodata : number, optional
    nombres : list of str, optional. Descripción de cada capa.

    Returns
    -------
    None. El archivo queda escrito en el disco.
    """
    import rasterio                                                               # lectura y escritura de rasters (solo se necesita aquí)

    bandas = np.asarray(bandas)                                                   # capas como arreglo
    if bandas.ndim == 2:                                                          # si es una sola capa,
        bandas = bandas[None]                                            # una sola capa -> (1, filas, columnas)
    # perfil del archivo: formato COG, tamaño, número de capas,
    perfil = {"driver": "COG", "height": bandas.shape[1], "width": bandas.shape[2], "count": bandas.shape[0],
              # tipo de dato, sistema de coordenadas, malla, valor sin dato
              "dtype": bandas.dtype.name, "crs": crs, "transform": transform, "nodata": nodata,
              "compress": "deflate"}                                              # y compresión
    with rasterio.open(path, "w", **perfil) as destino:                           # abre el archivo para escribir
        destino.write(bandas)                                                     # escribe las capas
        for i, nombre in enumerate(nombres or [], start=1):                       # para cada nombre,
            destino.set_band_description(i, nombre)                               # se pone como descripción de su banda
