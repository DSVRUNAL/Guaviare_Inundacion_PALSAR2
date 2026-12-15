"""
fechado_inundacion.py: inicio, pico y fin de la temporada de inundación de cada ciclo
====================================================================================
Proyecto final de Geoprocesamiento · Maestría en Geomática · Universidad Nacional de Colombia

Este módulo se utiliza en el notebook 08 (paso 6 de la metodología, tarea 9). Fecha la temporada
de inundación en la serie de Q de cada superpíxel con el método de la semana 13 del curso
(fenología con series de NDVI), aplicado a la curva de Q en vez de a la del NDVI.

El módulo se estructura en dos partes, separadas por líneas con el signo "=":
    PARTE 1   Funciones del notebook de la semana 13 (week13_phenology.ipynb), copiadas sin cambios:
              crossing, fill_and_smooth, find_seasons y threshold_dates_v2
    PARTE 2   Funciones propias: curva_superpixel y fechar_temporadas

En el notebook se carga con

    from src import fechado_inundacion as fi
"""

import numpy as np                                                      # arreglos
import pandas as pd                                                     # tablas y fechas
from scipy.signal import savgol_filter, find_peaks                      # suavizado y búsqueda de picos (semana 13)

# Valores por defecto de las funciones de la semana 13. En el notebook de la profesora están definidos
# para el NDVI de MODIS (compuestos de 8 días); aquí son los de la serie quincenal de Q de este proyecto.
SG_WINDOW = 5                  # ventana de Savitzky-Golay: 5 quincenas
SG_ORDER = 2                   # grado del polinomio de cada ventana: parábola
MIN_PROMINENCE = 0.05          # un pico debe sobresalir al menos 0,05 (el 5% del nivel del superpíxel)
MIN_DISTANCE = 16              # dos picos están separados al menos 16 quincenas (8 meses): un pico por ciclo
THRESHOLD = 0.2                # regla 1: la temporada empieza cuando la curva ha subido el 20% de su amplitud


# ====================================================================================================
# PARTE 1 · FUNCIONES DE LA SEMANA 13, SIN CAMBIOS
# ====================================================================================================

def crossing(t, y, level, rising=True):
    """The first day the series y crosses `level`, by linear interpolation between composites.

    rising=True looks for a crossing upwards (y goes from below to above); rising=False, downwards.
    Returns NaN if there is no crossing.
    """
    for i in range(len(y) - 1):
        y1, y2 = y[i], y[i + 1]                    # two consecutive values
        if rising and y1 < level <= y2:
            return t[i] + (level - y1) / (y2 - y1) * (t[i + 1] - t[i])
        if (not rising) and y1 >= level > y2:
            return t[i] + (level - y1) / (y2 - y1) * (t[i + 1] - t[i])
    return np.nan


def fill_and_smooth(values, window=SG_WINDOW, order=SG_ORDER):
    """Fill the gaps of a series with straight lines and smooth it with Savitzky-Golay.

    values : 1-D array with NaN where there is no reliable value
    Returns: filled (gaps filled, not smoothed), smooth (filled and smoothed), n_filled (how many values were invented)
    """
    position = np.arange(len(values))              # 0, 1, 2, ... one number per composite
    valid = np.isfinite(values)                    # True where there is a value
    # np.interp draws straight lines between the valid values and reads them at every position.
    # At the two ends of the series it repeats the first / last valid value.
    filled = np.interp(position, position[valid], values[valid])
    smooth = savgol_filter(filled, window, order)  # one parabola per window of `window` values
    n_filled = int((~valid).sum())                 # ~valid = True where the value was missing
    return filled, smooth, n_filled


def find_seasons(y, prominence=MIN_PROMINENCE, distance=MIN_DISTANCE):
    """Cut a smoothed series into seasons.

    Returns a list with one dictionary per season: the positions of its start (valley before),
    its peak and its end (valley after), and whether it is complete.
    """
    peaks, props = find_peaks(y, prominence=prominence, distance=distance)
    seasons = []
    for k in range(len(peaks)):
        # The search range for the valley BEFORE the peak: from the previous peak (or the start of the series)
        if k == 0:
            left = 0
        else:
            left = peaks[k - 1]
        # The search range for the valley AFTER the peak: up to the next peak (or the end of the series)
        if k == len(peaks) - 1:
            right = len(y) - 1
        else:
            right = peaks[k + 1]
        start = left + np.argmin(y[left:peaks[k] + 1])        # np.argmin gives the position of the lowest value
        end = peaks[k] + np.argmin(y[peaks[k]:right + 1])
        complete = (start > 0) and (end < len(y) - 1)          # it does not touch the edges of the series
        seasons.append({"start": start, "peak": peaks[k], "end": end, "complete": complete})
    return seasons


def threshold_dates_v2(t, y, f=THRESHOLD):
    # Rule 1, corrected: the SOS is searched BACKWARDS from the peak.
    # Returns SOS, EOS (in the same units as t) and the base before the peak.
    ip = np.argmax(y)                                   # position of the peak inside the season
    base_before = y[:ip + 1].min()                      # lowest value on the way up
    base_after = y[ip:].min()                           # lowest value on the way down
    level_up = base_before + f * (y[ip] - base_before)
    level_down = base_after + f * (y[ip] - base_after)
    # [::-1] reverses the order: we walk from the peak back towards the valley and take the first time
    # the curve drops below the threshold. That is the LAST upward crossing before the peak.
    sos = crossing(t[:ip + 1][::-1], y[:ip + 1][::-1], level_up, rising=False)
    # EOS: as before, walking forwards from the peak
    eos = crossing(t[ip:], y[ip:], level_down, rising=False)
    return sos, eos, base_before


# ====================================================================================================
# PARTE 2 · FUNCIONES PROPIAS
# ====================================================================================================

def curva_superpixel(q, reales, invertir=False):                                  # prepara la curva de Q de un superpíxel para fecharla
    """Curva de un superpíxel lista para fechar: Q dividido por su mediana.

    Al dividir por la mediana todas las curvas quedan alrededor de 1, y la prominencia mínima de
    un pico (0,05) vale lo mismo para todos los superpíxeles: el 5% de su nivel. Solo se usan
    las quincenas reales; las rellenadas y las sin dato quedan como NaN y las rellena
    fill_and_smooth con líneas rectas, como en la semana 13.

    Argumentos
    ----------
    q : pandas.Series, Q del superpíxel en cada quincena.
    reales : pandas.Series de bool, True en las quincenas con al menos una pasada.
    invertir : bool. Si la zona baja con las lluvias (contraste menor que 1), se usa 1 ÷ Q, para
        que la temporada también quede como una subida.

    Resultado
    ---------
    numpy array con la curva; NaN en las quincenas que no son reales.
    """
    valores = q.where(reales)                                           # solo las quincenas reales; el resto, NaN
    if invertir:                                                        # si la zona baja con las lluvias,
        valores = 1 / valores                                           # se invierte la curva
    return (valores / valores.median()).to_numpy(dtype=float)           # dividida por su mediana


# fecha las temporadas de una curva: inicio, pico, fin, duración y amplitud
def fechar_temporadas(curva, quincenas, f=THRESHOLD, prominence=MIN_PROMINENCE, distance=MIN_DISTANCE):
    """Inicio, pico y fin de cada temporada de una curva, con las funciones de la semana 13.

    Pasos: fill_and_smooth (curva sin huecos y suavizada), find_seasons (temporadas de valle a
    valle, una por pico) y threshold_dates_v2 (regla 1: inicio y fin en la fracción f de la amplitud).

    Argumentos
    ----------
    curva : numpy array, curva del superpíxel (de curva_superpixel).
    quincenas : pandas.DatetimeIndex, primer día de cada quincena.
    f : float, fracción de la amplitud que define el inicio y el fin (0,2 = 20%).
    prominence, distance : prominencia mínima de un pico y distancia mínima entre picos (en quincenas).

    Resultado
    ---------
    (tabla, suave):
        tabla  pandas.DataFrame con una fila por temporada completa: inicio, pico y fin (fechas),
               duración en días, amplitud relativa y quincenas reales entre el inicio y el fin
        suave  numpy array con la curva suavizada
    """
    dias = (quincenas - pd.Timestamp("1970-01-01")).days.to_numpy(dtype=float)   # cada quincena como número de días
    _, suave, _ = fill_and_smooth(curva)                                # curva rellenada y suavizada
    filas = []                                                          # una fila por temporada
    for temporada in find_seasons(suave, prominence, distance):         # cada temporada, de valle a valle
        if not temporada["complete"]:                                   # las que tocan el borde de la serie
            continue                                                    # no se fechan
        tramo = slice(temporada["start"], temporada["end"] + 1)         # posiciones de la temporada
        inicio, fin, base = threshold_dates_v2(dias[tramo], suave[tramo], f)   # regla 1 de la semana 13
        if np.isnan(inicio) or np.isnan(fin):                           # si la curva no cruza el umbral,
            continue                                                    # no hay fecha
        ip = temporada["start"] + int(np.argmax(suave[tramo]))          # posición del máximo de la temporada: el pico que usa la regla 1
        pico = suave[ip]                                                # valor de la curva en el pico
        dentro = (dias >= inicio) & (dias <= fin)                       # quincenas entre el inicio y el fin
        filas.append({"inicio": pd.Timestamp("1970-01-01") + pd.Timedelta(days=round(inicio)),   # fecha del inicio
                      "pico": quincenas[ip],                            # fecha del pico
                      "fin": pd.Timestamp("1970-01-01") + pd.Timedelta(days=round(fin)),         # fecha del fin
                      "duracion_dias": round(fin - inicio),             # días entre el inicio y el fin
                      "amplitud": (pico - base) / base,                 # cuánto sube sobre su base
                      "quincenas_reales": int(np.isfinite(curva[dentro]).sum())})   # datos reales que la respaldan
    return pd.DataFrame(filas), suave                                   # tabla de temporadas y curva suavizada
