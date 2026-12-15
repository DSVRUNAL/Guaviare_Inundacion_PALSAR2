"""
frecuencia_anomalias.py: ciclos fuera de lo normal, comparación con las referencias y revisiones
================================================================================================
Proyecto final de Geoprocesamiento · Maestría en Geomática · Universidad Nacional de Colombia

Este módulo se utiliza en el notebook 07. Parte del contraste de cada ciclo de cada superpíxel
(notebook 06) y de su cobertura de referencia (notebook 04). No clasifica: cuenta en cuántos
ciclos el contraste de un superpíxel es anómalo frente al de la tierra firme.

    rango_normal             rango normal del contraste de cada ciclo, en la tierra firme
    frecuencia               ciclos con el contraste fuera del rango normal de ese ciclo
    prob_por_azar            probabilidad de llegar a F ciclos fuera de lo normal por azar
    auc_separacion           AUC de Mann-Whitney entre dos grupos de valores
    raster_por_superpixel    lleva un valor por superpíxel a la malla
    mediana_cobertura_ciclo  mediana de una variable por cobertura y ciclo
    tendencia_por_ciclo      pendiente de Sen y prueba de Mann-Kendall de varias series por ciclo
    remuestrear_etiquetas    raster de superpíxeles en otra malla (la de Sentinel-2)

En el notebook se carga con

    from src import frecuencia_anomalias as fa
"""

import numpy as np                                                      # arreglos
import pandas as pd                                                     # tablas
from scipy.stats import binom, mannwhitneyu                             # distribución binomial y comparación de dos grupos

from src import ts_tools_semana11 as tt                                 # funciones del curso (semana 11), sin cambios



def rango_normal(contraste, es_tierra_firme, percentiles=(10, 90)):               # rango normal de cada ciclo: percentiles del contraste de la tierra firme
    """Rango normal del contraste de cada ciclo, calculado en la tierra firme.

    La tierra firme no se inunda: lo que cambia su contraste de un ciclo a otro es la variación
    normal de una zona sin agua (moteado, humedad del suelo, pasadas). Ese rango es la medida
    con la que se decide si el contraste de un superpíxel en un ciclo es anómalo.

    Argumentos
    ----------
    contraste : pandas.DataFrame (superpíxeles x ciclos)
        Mediana de Q en lluvias ÷ mediana de Q en la seca, en cada ciclo.
    es_tierra_firme : pandas.Series de bool
        True en los superpíxeles de tierra firme (mismo índice que contraste).
    percentiles : tuple
        Percentiles bajo y alto del rango normal (10 y 90: el 80% central).

    Resultado
    ---------
    pandas.DataFrame con una fila por ciclo y las columnas "bajo" y "alto".
    """
    tierra = contraste[es_tierra_firme]                                 # contraste de los superpíxeles de tierra firme
    return pd.DataFrame({"bajo": tierra.quantile(percentiles[0] / 100),   # percentil bajo de cada ciclo
                         "alto": tierra.quantile(percentiles[1] / 100)})  # percentil alto de cada ciclo


def frecuencia(contraste, rango_ciclo):                                           # cuenta en cuántos ciclos el contraste queda fuera del rango normal
    """Número de ciclos en que el contraste queda fuera del rango normal de ese ciclo.

    Argumentos
    ----------
    contraste : pandas.DataFrame (superpíxeles x ciclos)
    rango_ciclo : pandas.DataFrame de rango_normal (ciclos x ["bajo", "alto"])

    Resultado
    ---------
    (F, fuera):
        F      pandas.Series con la frecuencia de cada superpíxel (de 0 al número de ciclos)
        fuera  pandas.DataFrame con -1 (por debajo del rango), 0 (dentro) o 1 (por encima) en cada ciclo
    """
    abajo = contraste.lt(rango_ciclo["bajo"], axis=1)                   # contraste menor que el límite bajo de su ciclo
    arriba = contraste.gt(rango_ciclo["alto"], axis=1)                  # contraste mayor que el límite alto de su ciclo
    fuera = arriba.astype(int) - abajo.astype(int)                      # 1 arriba, -1 abajo, 0 dentro del rango (o sin dato)
    return (fuera != 0).sum(axis=1).rename("F"), fuera                  # ciclos fuera del rango, y el detalle por ciclo


def prob_por_azar(umbral, n_ciclos=9, p=0.2):                                     # probabilidad de tener ese número de ciclos anómalos, o más, solo por azar
    """Probabilidad de que una zona sin agua quede fuera de lo normal en umbral o más ciclos.

    En cada ciclo, el 20% de la tierra firme queda fuera de su rango del 80% central por
    definición. Si los ciclos fueran independientes, el número de ciclos fuera de lo normal de
    una zona sin agua seguiría una distribución binomial (n_ciclos, p).

    Argumentos
    ----------
    umbral : int, número de ciclos.
    n_ciclos : int, ciclos de la serie.
    p : float, probabilidad de quedar fuera del rango en un ciclo.

    Resultado
    ---------
    float entre 0 y 1: P(F >= umbral).
    """
    return float(binom.sf(umbral - 1, n_ciclos, p))                     # sf(k) = P(X > k), de modo que sf(umbral - 1) = P(X >= umbral)


def auc_separacion(grupo, referencia):                                            # AUC de Mann-Whitney entre un grupo y la referencia
    """AUC de Mann-Whitney entre dos grupos de valores.

    Es la probabilidad de que un valor del primer grupo, tomado al azar, sea mayor que uno del
    segundo (los empates cuentan la mitad). 0,5: los dos grupos no se distinguen. Cerca de 1:
    casi todos los valores del primer grupo son mayores. Es la medida que se usa en el notebook 05.

    Argumentos
    ----------
    grupo, referencia : array o pandas.Series con los valores de cada grupo.

    Resultado
    ---------
    float entre 0 y 1.
    """
    u = mannwhitneyu(grupo, referencia, alternative="two-sided").statistic   # estadístico U: pares en que el primer grupo es mayor
    return float(u / (len(grupo) * len(referencia)))                    # U dividido por el número de pares


def raster_por_superpixel(valores, etiquetas, sin_dato=0, dtype="uint8"):         # pinta en la malla el valor de cada superpíxel
    """Lleva un valor por superpíxel a la malla: cada píxel toma el valor de su superpíxel.

    Argumentos
    ----------
    valores : pandas.Series, un valor por superpíxel; el índice es el número del superpíxel.
    etiquetas : numpy array int (filas, columnas), número del superpíxel de cada píxel; 0 = ninguno.
    sin_dato : número que reciben los píxeles sin superpíxel o sin valor.
    dtype : tipo de dato del raster.

    Resultado
    ---------
    numpy array (filas, columnas) con el valor de cada píxel.
    """
    tabla = np.full(int(etiquetas.max()) + 1, sin_dato, dtype=dtype)    # una casilla por número de superpíxel (la 0 es "ninguno")
    tabla[valores.index.to_numpy()] = valores.to_numpy()                # cada casilla recibe el valor de su superpíxel
    return tabla[etiquetas]                                             # cada píxel busca la casilla de su etiqueta


def mediana_cobertura_ciclo(tabla, cobertura, ciclo):                             # mediana de una variable por cobertura y ciclo
    """Mediana de una variable por cobertura y ciclo.

    Primero resume cada cobertura en cada quincena (mediana entre sus superpíxeles) y después
    cada ciclo (mediana de sus quincenas).

    Argumentos
    ----------
    tabla : pandas.DataFrame (quincenas x superpíxeles)
        Una variable (HH, HV, R o Q). Se pasan solo las quincenas que entran (las reales).
    cobertura : pandas.Series
        Nombre de la cobertura de cada superpíxel; el índice es el número del superpíxel.
    ciclo : pandas.Series
        Ciclo de cada quincena, con el mismo índice que tabla.

    Resultado
    ---------
    pandas.DataFrame (ciclos x coberturas).
    """
    por_quincena = tabla[cobertura.index].T.groupby(cobertura).median().T   # mediana entre los superpíxeles de cada cobertura
    return por_quincena.groupby(ciclo).median()                             # mediana de las quincenas de cada ciclo


def tendencia_por_ciclo(series):                                                  # pendiente de Sen y Mann-Kendall de series con un valor por ciclo
    """Pendiente de Sen y prueba de Mann-Kendall de varias series con un valor por ciclo.

    Usa sens_slope y mann_kendall_hamed_rao de la semana 11, sin cambios.

    Argumentos
    ----------
    series : pandas.DataFrame (ciclos x series)
        El índice es el año de cada ciclo; cada columna es una serie.

    Resultado
    ---------
    pandas.DataFrame con una fila por serie: pendiente de Sen (por año), tau y valor p de
    Mann-Kendall con la corrección de Hamed y Rao, y el número de ciclos.
    """
    filas = {}                                                          # una fila por serie
    for nombre, serie in series.items():                                # cada columna
        serie = serie.dropna()                                          # solo los ciclos con valor
        sen = tt.sens_slope(serie.to_numpy(), serie.index.to_numpy(dtype=float))   # mediana de las pendientes entre pares de ciclos
        mk = tt.mann_kendall_hamed_rao(serie.to_numpy())                # prueba de tendencia monótona
        filas[nombre] = {"pendiente de Sen por año": sen["slope"], "tau": mk["tau"],   # magnitud y dirección
                         "p": mk["p"], "ciclos": len(serie)}            # evidencia y número de datos
    return pd.DataFrame(filas).T                                        # series en las filas


# lleva las etiquetas de los superpíxeles a otra malla (vecino más cercano)
def remuestrear_etiquetas(etiquetas, transform_origen, transform_destino, shape_destino):
    """Raster de superpíxeles en otra malla: cada píxel nuevo toma la etiqueta del píxel de origen
    en que cae su centro (vecino más cercano).

    Argumentos
    ----------
    etiquetas : numpy array int (filas, columnas) en la malla de origen.
    transform_origen, transform_destino : affine.Affine de las dos mallas (mismo sistema de coordenadas).
    shape_destino : tupla (filas, columnas) de la malla de destino.

    Resultado
    ---------
    numpy array int (shape_destino); 0 donde el centro cae fuera de la malla de origen.
    """
    filas, columnas = shape_destino                                     # tamaño de la malla de destino
    x = transform_destino.c + transform_destino.a * (np.arange(columnas) + 0.5)   # coordenada x del centro de cada columna
    y = transform_destino.f + transform_destino.e * (np.arange(filas) + 0.5)      # coordenada y del centro de cada fila
    col = np.floor((x - transform_origen.c) / transform_origen.a).astype(int)     # columna de origen de cada x
    fil = np.floor((y - transform_origen.f) / transform_origen.e).astype(int)     # fila de origen de cada y
    col_ok = (col >= 0) & (col < etiquetas.shape[1])                    # columnas que caen dentro de la malla de origen
    fil_ok = (fil >= 0) & (fil < etiquetas.shape[0])                    # filas que caen dentro de la malla de origen
    salida = np.zeros(shape_destino, dtype=etiquetas.dtype)             # 0 = fuera de la malla de origen
    salida[np.ix_(fil_ok, col_ok)] = etiquetas[np.ix_(fil[fil_ok], col[col_ok])]   # etiqueta del píxel de origen
    return salida                                                       # etiquetas en la malla de destino
