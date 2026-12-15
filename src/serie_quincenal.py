"""
serie_quincenal.py: serie quincenal del cubo de ALOS-2 PALSAR-2 por fecha de pasada
====================================================================================
Proyecto final de Geoprocesamiento · Maestría en Geomática · Universidad Nacional de Colombia

Este módulo se utiliza en el notebook 03. Lleva el cubo por fecha de pasada (una capa por
cada fecha en que el satélite pasó sobre la ventana) a una serie regular de quincenas, con
las funciones de la semana 10 que están en el módulo del curso (ts_tools_semana11.py):

    cube_to_table   el cubo como tabla: una fila por fecha y una columna por píxel
    regularize      mediana de las fechas de cada quincena y número de fechas (n_obs)
    fill_gaps       rellena por interpolación en el tiempo solo los huecos de 1 o 2 quincenas
    table_to_cube   de la tabla otra vez al cubo

En el notebook se carga con

    from src import serie_quincenal as sq

Funciones del módulo:
    leer_cubo_fechas          lee el cubo por fecha de pasada (HDF5)
    tabla_fechas              cuántas fechas de pasada caen en cada quincena de cada ciclo
    serie_quincenal           regularize y fill_gaps, por bloques de filas del cubo
    guardar_serie_quincenal   escribe la serie quincenal en HDF5 con su receta
    leer_serie_quincenal      lee la serie quincenal guardada

Cada función tiene un docstring; en el notebook se consulta con help(sq.nombre_de_la_funcion).
"""

import numpy as np                                                      # arreglos
import pandas as pd                                                     # tablas y fechas

from src import ts_tools_semana11 as tt                                 # funciones del curso (semanas 10 y 11), sin cambios


def leer_cubo_fechas(ruta, variables=("HH", "HV")):                               # lee del cubo las variables y los datos de cada fecha de pasada
    """Lee el cubo por fecha de pasada.

    El cubo tiene una capa por fecha, en potencia lineal (gamma cero), y una tabla de
    atributos por fecha: fecha, trayectoria, dirección y cobertura.

    Argumentos
    ----------
    ruta : str
        Archivo HDF5 del cubo por fecha (CUBOS/ALOS2_2016_2024.h5).
    variables : tuple de str
        Variables que se leen, por ejemplo ("HH", "HV").

    Resultado
    ---------
    dict con:
        "fechas"     pandas.DatetimeIndex, una fecha por capa
        "atributos"  pandas.DataFrame con la fecha, la trayectoria, la dirección y la cobertura
        "ventana"    numpy array (filas, columnas): 1 dentro de la ventana, 0 fuera
        "transform_gdal"  tupla con la esquina y el tamaño del píxel de la malla (orden de GDAL)
        una entrada por variable: numpy array float32 (fechas, filas, columnas)
    """
    import h5py                                                         # lectura de archivos HDF5

    with h5py.File(ruta, "r") as f:                                     # "r" = solo lectura; el archivo se cierra al salir del bloque
        texto = lambda nombre: f[nombre][:].astype(str)               # función corta: lee una variable guardada como bytes y la pasa a texto
        fechas = pd.DatetimeIndex(pd.to_datetime(texto("fecha")))     # textos "2016-01-07"... convertidos en fechas de pandas
        cubo = {                                                        # diccionario con todo lo que se lee
            "fechas": fechas,                                           # una fecha por capa
            "atributos": pd.DataFrame({                                 # tabla con una fila por fecha:
                "fecha": fechas,                                        #   la fecha
                "trayectoria": texto("trayectoria"),                    #   136 o 137 (descendentes), 44 o 45 (ascendentes)
                "direccion": texto("direccion"),                        #   Descending o Ascending
                "cobertura_pct": f["cobertura_comun_HH_HV_pct"][:],     #   % de la ventana con HH y HV válidos
            }),                                                                   # fin de la tabla
            "ventana": f["AOI_mask"][:],                                # máscara de la ventana: 1 dentro, 0 fuera
            "transform_gdal": tuple(float(v) for v in f.attrs["transform_gdal"]),   # esquina y píxel de la malla, como tupla de números
        }                                                                         # fin del resultado
        for nombre in variables:                                        # cada variable pedida (HH, HV)
            cubo[nombre] = f[nombre][:]                                 # [:] lee toda la variable a la memoria
    return cubo                                                         # el diccionario completo


def tabla_fechas(fechas, quincenas):                                              # tabla con una fila por quincena: ciclo, número de quincena y pasadas
    """Número de fechas de pasada que caen en cada quincena.

    Argumentos
    ----------
    fechas : pandas.DatetimeIndex
        Fechas de pasada del cubo.
    quincenas : pandas.DatetimeIndex
        Primer día de cada quincena del periodo (del 1 al 14 y del 15 al fin de mes).

    Resultado
    ---------
    pandas.DataFrame con una fila por quincena: su primer día, el ciclo (diciembre a
    noviembre), su número dentro del ciclo (1 y 2 = diciembre, 3 y 4 = enero... 23 y 24 =
    noviembre) y el número de fechas de pasada.
    """
    conteo = pd.Series(1, index=fechas).resample("SMS").count()        # un 1 por fecha; resample cuenta cuántos caen en cada quincena
    conteo = conteo.reindex(quincenas, fill_value=0)                    # agrega las quincenas sin ninguna fecha, con 0
    ciclo = np.where(quincenas.month == 12, quincenas.year + 1, quincenas.year)   # diciembre pertenece al ciclo del año siguiente
    numero = (quincenas.month % 12) * 2 + (quincenas.day >= 15) + 1    # diciembre = 1 y 2, enero = 3 y 4... noviembre = 23 y 24
    return pd.DataFrame({"quincena": quincenas, "ciclo": ciclo, "numero": numero, "fechas": conteo.values})   # una fila por quincena


def serie_quincenal(valores, fechas, quincenas, max_gap=2, filas_bloque=60):      # lleva una variable del cubo por fecha a quincenas
    """Lleva una variable del cubo por fecha a quincenas, con regularize y fill_gaps (semana 10).

    El cubo se procesa por bloques de filas para no llenar la memoria. Para cada bloque:
    1) cube_to_table: una fila por fecha y una columna por píxel;
    2) regularize(step="SMS"): mediana de las fechas de cada quincena y su número (n_obs);
    3) reindex: se completan todas las quincenas del periodo (las que no tienen pasada quedan NaN);
    4) fill_gaps(max_gap): se rellenan los huecos de hasta max_gap quincenas seguidas;
    5) table_to_cube: el bloque vuelve a la forma del cubo.

    Argumentos
    ----------
    valores : numpy array (fechas, filas, columnas)
        La variable en potencia lineal.
    fechas : pandas.DatetimeIndex
        La fecha de cada capa.
    quincenas : pandas.DatetimeIndex
        Primer día de cada quincena del periodo.
    max_gap : int
        Hueco más largo que se rellena, en quincenas (2 quincenas = un mes).
    filas_bloque : int
        Filas del cubo que se procesan a la vez.

    Resultado
    ---------
    dict con:
        "valor"       float32 (quincenas, filas, columnas): dato real o rellenado; NaN en los huecos largos
        "n_obs"       uint8 (quincenas, filas, columnas): fechas usadas en cada quincena; 0 = sin fecha
        "n_rellenos"  número total de valores rellenados
    """
    _, n_filas, n_columnas = valores.shape                              # tamaño de la malla (el número de fechas no se usa aquí)
    valor = np.full((len(quincenas), n_filas, n_columnas), np.nan, dtype="float32")   # cubo de salida, vacío (NaN)
    n_obs = np.zeros((len(quincenas), n_filas, n_columnas), dtype="uint8")            # fechas por quincena; empieza en 0
    n_rellenos = 0                                                      # contador de valores rellenados
    for f0 in range(0, n_filas, filas_bloque):                         # f0 = primera fila del bloque: 0, 60, 120...
        f1 = min(f0 + filas_bloque, n_filas)                             # f1 = fila siguiente a la última (el último bloque es más corto)
        tabla = tt.cube_to_table(valores[:, f0:f1, :], fechas)           # 1) cubo a tabla: filas = fechas, columnas = píxeles del bloque
        regular, obs = tt.regularize(tabla, step="SMS")                  # 2) mediana y número de fechas de cada quincena
        regular = regular.reindex(quincenas)                             # 3) todas las quincenas del periodo; las que faltan quedan NaN
        obs = obs.reindex(quincenas, fill_value=0)                       #    y con 0 fechas
        lleno, n = tt.fill_gaps(regular, max_gap=max_gap)                # 4) rellena los huecos de hasta max_gap quincenas
        valor[:, f0:f1, :] = tt.table_to_cube(lleno, f1 - f0, n_columnas)   # 5) tabla a cubo, en las filas del bloque
        n_obs[:, f0:f1, :] = tt.table_to_cube(obs, f1 - f0, n_columnas)     #    lo mismo con el número de fechas
        n_rellenos += n                                                  # suma los valores rellenados del bloque
    return {"valor": valor, "n_obs": n_obs, "n_rellenos": n_rellenos}   # los tres resultados


def guardar_serie_quincenal(ruta, variables, n_obs, quincenas, receta):           # guarda la serie quincenal en un HDF5
    """Escribe la serie quincenal en HDF5, con la organización de save_cube_hdf5 (semana 10).

    Contenido del archivo:
        /time          días desde 1970-01-01: primer día de cada quincena
        /HH, /HV, /R   (quincenas, filas, columnas) float32; NaN = sin dato
        /n_obs         (quincenas, filas, columnas) uint8: fechas usadas en cada quincena
        atributos      la receta (fuente, escala, paso, huecos rellenados, malla y CRS)

    Cada variable se guarda en bloques de 48 quincenas por 40 x 40 píxeles, comprimidos con
    gzip de nivel 4; shuffle reordena los bytes antes de comprimir para que gzip comprima
    mejor. Son las mismas opciones de save_cube_hdf5.

    Argumentos
    ----------
    ruta : str
        Archivo de salida (si existe, se reemplaza).
    variables : dict
        {"HH": arreglo, "HV": arreglo, "R": arreglo}.
    n_obs : numpy array uint8
        Número de fechas de cada quincena (es el mismo para todas las variables).
    quincenas : pandas.DatetimeIndex
    receta : dict
        Atributos globales del archivo.
    """
    import h5py                                                         # escritura de archivos HDF5

    with h5py.File(ruta, "w") as f:                                     # "w" = crea el archivo (si existe, lo reemplaza)
        for clave, valor in receta.items():                             # cada entrada de la receta...
            f.attrs[clave] = valor                                      # ...queda como atributo global del archivo
        tiempo = f.create_dataset("time", data=tt.to_days(quincenas))   # primer día de cada quincena, en días desde 1970-01-01
        tiempo.attrs["units"] = "days since 1970-01-01 00:00:00"        # unidad de time, como en save_cube_hdf5
        for nombre, datos in variables.items():                         # HH, HV y R
            f.create_dataset(nombre, data=datos, chunks=(48, 40, 40),   # bloques de 48 quincenas de 40 x 40 píxeles,
                             compression="gzip", compression_opts=4, shuffle=True)   # comprimidos como en save_cube_hdf5
        f.create_dataset("n_obs", data=n_obs, chunks=(48, 40, 40),      # número de fechas de cada quincena, con los mismos bloques
                         compression="gzip", compression_opts=4, shuffle=True)       # y la misma compresión


def leer_serie_quincenal(ruta, variables=("HH", "HV", "R")):                      # lee la serie quincenal del HDF5
    """Lee la serie quincenal guardada con guardar_serie_quincenal.

    Resultado
    ---------
    dict con "quincenas" (pandas.DatetimeIndex), una entrada por variable, "n_obs" y "receta".
    """
    import h5py                                                         # lectura de archivos HDF5

    with h5py.File(ruta, "r") as f:                                     # "r" = solo lectura
        serie = {"quincenas": tt.from_days(f["time"][:]),               # de días desde 1970 a fechas
                 "n_obs": f["n_obs"][:],                                # número de fechas de cada quincena y píxel
                 "receta": dict(f.attrs)}                               # atributos globales como diccionario
        for nombre in variables:                                        # cada variable pedida
            serie[nombre] = f[nombre][:]                                # se lee completa a la memoria
    return serie                                                        # el diccionario completo
