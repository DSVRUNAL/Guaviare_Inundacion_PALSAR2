# -*- coding: utf-8 -*-
"""Notebook 01_1: construcción y preparación del cubo de ALOS-2 por adquisición (fecha de pasada).

Este módulo almacena las funciones que estaban dentro del notebook consolidado.
No modifica el cubo original de forma automática: la ejecución la decide el notebook.
Incluye: consulta Earth Engine, cubo completo, inventarios, selección HH/HV y visor.

Nota de correspondencia: los notebooks 03 (serie quincenal) y 04 (superpíxeles)
son tareas posteriores y sus funciones NO se modifican aquí.
"""

# =========================
# 01.A · Cubo por adquisición (Earth Engine)
# =========================
def construir_cubo_completo_desde_earth_engine(RAIZ, RUTA_AOI, RUTA_REFERENCIA, CUBO_ORIGINAL, CAPA_AOI=None):
    """Ejecuta el flujo original del cubo completo (solo si falta el cubo o pides reanudar).

    Incluye catálogo, reproyección al AOI, calibración, filtro Lee, mosaicos,
    descargas reanudables por bloques, metadatos e inventario de cobertura.
    No crea ni altera el cubo de 2016-2024: eso ocurre en otro paso.

    CAPA_AOI es el nombre de la capa del polígono cuando RUTA_AOI es una File GDB
    (None = primera capa del archivo).
    """
    import os, json, math, hashlib, time, warnings                                # sistema, JSON, matemáticas, huellas, tiempo y avisos
    from collections import defaultdict                                           # diccionario que crea la lista de cada clave al usarla
    from datetime import datetime, timezone                                       # fechas con zona horaria (UTC)
    from pathlib import Path                                                      # rutas de archivos y carpetas
    from math import floor, ceil                                                  # redondeo hacia abajo y hacia arriba, para alinear la malla
    import ee                                                                     # Google Earth Engine
    import geopandas as gpd                                                       # datos vectoriales (el polígono del área)
    import h5py                                                                   # archivos HDF5 (el cubo)
    import numpy as np                                                            # arreglos numéricos
    import pandas as pd                                                           # tablas y fechas
    import rasterio                                                               # lectura de rasters
    import requests                                                               # descargas por internet
    from rasterio.features import geometry_mask                                   # máscara de los píxeles que caen dentro de un polígono
    from rasterio.io import MemoryFile                                            # abre un GeoTIFF que está en la memoria, sin guardarlo
    from rasterio.transform import from_origin                                    # transformación de la malla a partir de la esquina y el tamaño del píxel
    # ventanas (bloques) de un raster, su transformación y sus límites
    from rasterio.windows import Window, transform as ventana_transform, bounds as ventana_bounds
    from shapely.geometry import mapping                                          # geometría de shapely como diccionario GeoJSON
    from IPython.display import display                                           # muestra tablas en el notebook

    # ---- 1. CONFIGURACIÓN SAR / GEOMETRÍA ----
    # Parámetros originales: calibración gamma0, filtro Lee condicional y bloques de descarga.
    # Identifica la colección ALOS-2 ScanSAR L2.2 que se consulta en GEE.
    COLECCION = 'JAXA/ALOS/PALSAR-2/Level2_2/ScanSAR'
    # Proyecto de Google Earth Engine para autorizar la consulta.
    EE_PROJECT = os.environ.get('EE_PROJECT', 'ee-juatorreslo')
    CRS = 'EPSG:32618'                                                            # sistema de coordenadas del cubo: UTM zona 18 norte
    RES_M = 25                                                                    # tamaño del píxel en metros
    # Partir el raster en mosaicos menores para descargar sin exceder el límite del servicio.
    TILE = 512                 # descargas pequeñas; admite reanudación por bloque
    MAX_REINTENTOS = 4                                                            # veces que se intenta bajar un bloque antes de anotar el error
    APLICAR_LEE = True         # Lee 3 × 3 solo si la escena no viene filtrada
    LEE_ENL = 4.0              # hipótesis ajustable de looks equivalentes para Lee
    # Factor de calibración: pasar DN al cuadrado a potencia gamma cero lineal.
    CAL = 10 ** (-83.0 / 10.0)
    NODATA = -9999.0                                                              # valor de relleno que usa Earth Engine donde no hay dato

    # Las rutas se definen una única vez en la primera celda del notebook.
    ROOT = RAIZ
    AOI_PATH = RUTA_AOI                                                           # polígono del área de estudio
    REFERENCIA = RUTA_REFERENCIA                                                  # raster de referencia que fija la malla
    OUT = CUBO_ORIGINAL.parent                                                    # carpeta donde queda el cubo completo
    OUT.mkdir(parents=True, exist_ok=True)                                        # crea la carpeta si no existe
    H5_PATH = CUBO_ORIGINAL                                                       # archivo HDF5 del cubo completo
    CATALOGO_CSV = OUT / 'catalogo_escenas_ALOS2.csv'                             # tabla de todas las escenas del catálogo
    INVENTARIO_CSV = OUT / 'inventario_adquisiciones_ALOS2.csv'                   # tabla de cobertura de cada adquisición
    ERRORES_CSV = OUT / 'errores_descarga_ALOS2.csv'                              # tabla de los bloques que fallaron

    if not AOI_PATH.exists():                                                     # si no está el polígono del área de estudio,
        # se detiene con un mensaje
        raise FileNotFoundError(f'No encontré el área de estudio: {AOI_PATH}. Ajusta ROOT o AOI_PATH.')

    try:                                                                          # intenta
        ee.Initialize(project=EE_PROJECT)                                         # iniciar sesión en Earth Engine con el proyecto
    except Exception:                                                             # si no hay una sesión guardada,
        ee.Authenticate()                                                         # pide autenticarse en el navegador
        ee.Initialize(project=EE_PROJECT)                                         # y vuelve a iniciar sesión

    # Leer el polígono del área de estudio; en una File GDB se indica la capa.
    area = gpd.read_file(AOI_PATH, layer=CAPA_AOI)
    if area.crs is None:                                                          # si no tiene sistema de coordenadas,
        # se detiene con un mensaje
        raise ValueError('El área de estudio no tiene un sistema de referencia definido.')
    area = area.loc[area.geometry.notna() & ~area.geometry.is_empty].to_crs(CRS)  # deja las geometrías que existen y no están vacías, y las lleva al sistema del cubo
    if area.empty:                                                                # si no queda ninguna,
        raise ValueError('El área de estudio está vacía.')                        # se detiene con un mensaje
    # une todos los polígonos en una sola geometría (el nombre de la función cambia con la versión de geopandas)
    GEOM = area.geometry.union_all() if hasattr(area.geometry, 'union_all') else area.unary_union
    if not GEOM.is_valid:                                                         # si la geometría tiene algún defecto,
        GEOM = GEOM.buffer(0)                                                     # se repara con un buffer de 0
    if GEOM.is_empty:                                                             # si quedó vacía,
        raise ValueError('El polígono del área de estudio no es válido.')         # se detiene con un mensaje
    # Convertir el polígono de la ventana desde EPSG:32618 a la geometría Earth Engine.
    AOI_EE = ee.Geometry(mapping(gpd.GeoSeries([GEOM], crs=CRS).to_crs('EPSG:4326').iloc[0]))
    AOI_HASH = hashlib.sha256(GEOM.wkb).hexdigest()                               # huella del polígono: sirve para saber si un cubo se hizo con esta misma área

    if REFERENCIA.is_file():                                                      # si existe el raster de referencia:
        with rasterio.open(REFERENCIA) as ref:                                    # se abre
            if ref.crs != rasterio.crs.CRS.from_string(CRS):                      # si no está en el sistema de coordenadas del cubo,
                # se detiene con un mensaje
                raise ValueError(f'El ráster de referencia no está en {CRS}: {REFERENCIA}')
            TR, W, H = ref.transform, ref.width, ref.height                       # la malla del cubo es la del raster: transformación, ancho y alto
            # si el píxel no mide 25 m
            if not (np.isclose(abs(TR.a), RES_M) and np.isclose(abs(TR.e), RES_M)
                    and np.isclose(TR.b, 0) and np.isclose(TR.d, 0)):             # o la malla está girada,
                # se detiene con un mensaje
                raise ValueError('La malla de referencia no es ortogonal de 25 m.')
        ORIGEN_REJILLA = f'referencia: {REFERENCIA.name}'                         # se anota de dónde salió la malla
    else:                                                                         # si no hay raster de referencia:
        xmin, ymin, xmax, ymax = GEOM.bounds                                      # límites del polígono
        x0, y1 = floor(xmin/RES_M)*RES_M, ceil(ymax/RES_M)*RES_M                  # esquina superior izquierda, alineada a múltiplos de 25 m
        W, H = ceil((xmax-x0)/RES_M), ceil((y1-ymin)/RES_M)                       # número de columnas y de filas
        TR = from_origin(x0, y1, RES_M, RES_M)                                    # transformación de la malla
        ORIGEN_REJILLA = 'extensión del área de estudio, alineada a 25 m'         # se anota de dónde salió la malla

    # Máscara booleana de los píxeles que pertenecen al área de estudio.
    AOI_MASK = geometry_mask([mapping(GEOM)], out_shape=(H, W), transform=TR, invert=True)
    AREA_PIX = int(AOI_MASK.sum())                                                # número de píxeles dentro del área
    if AREA_PIX == 0:                                                             # si no hay ninguno,
        raise ValueError('El área de estudio no intersecta la malla de salida.')  # se detiene con un mensaje

    print('Área:', AOI_PATH)                                                      # archivo del área de estudio
    print('Malla:', H, '×', W, '|', CRS, '|', ORIGEN_REJILLA)                     # tamaño de la malla, sistema de coordenadas y origen de la malla
    print('Píxeles del área:', AREA_PIX)                                          # píxeles dentro del área
    print('Archivo:', H5_PATH)                                                    # archivo de salida

    # ---- 2. CATÁLOGO DE ESCENAS ----
    # Consulta escenas de Earth Engine, guarda fechas y metadatos orbitales.
    # Se agrupan únicamente escenas compatibles de una misma adquisición.
    # Solicitar del catálogo solo los metadatos necesarios para identificar adquisiciones.
    campos = [
        # identificador, fecha y fechas de la adquisición,
        'system:index', 'system:time_start', 'FirstAcquisitionDate', 'LastAcquisitionDate',
        'Polarizations', 'PassDirection', 'RSP_Path_Number', 'RSP_Frame_Number',  # polarizaciones, dirección de la pasada, trayectoria y cuadro,
        'BeamID', 'AntennaPointing', 'FilterApplied', 'FilterType',               # haz, lado de la antena y si la escena viene filtrada,
        'IncAngleNearRange', 'IncAngleFarRange', 'ObservationMode',               # ángulos de incidencia y modo de observación
    ]                                                                             # fin de la lista de metadatos
    # Filtrar las imágenes ScanSAR por intersección con el AOI y ordenarlas por fecha.
    col = ee.ImageCollection(COLECCION).filterBounds(AOI_EE).sort('system:time_start')
    # Consultar cuántas escenas hay en el catálogo.
    total = int(col.size().getInfo())
    if total == 0:                                                                # si no hay ninguna escena,
        # se detiene con un mensaje
        raise RuntimeError('Earth Engine no devuelve imágenes ScanSAR para el área seleccionada.')

    metas = []                                                                    # metadatos de todas las escenas
    # Recuperar los metadatos en grupos de 100 para no saturar getInfo().
    for inicio in range(0, total, 100):
        bloque = col.toList(min(100, total-inicio), inicio)                       # un grupo de hasta 100 escenas
        # sus metadatos, traídos de Earth Engine
        metas.extend(bloque.map(lambda x: ee.Image(x).toDictionary(campos)).getInfo())

    filas = []                                                                    # una fila por escena
    # Convertir cada respuesta del catálogo a una fila con fecha, órbita y bandas.
    for m in metas:
        idx = m.get('system:index')                                               # identificador de la escena
        ms = m.get('system:time_start')                                           # fecha de la escena en milisegundos
        if idx is None or ms is None:                                             # si falta alguno de los dos,
            raise ValueError(f'Una escena carece de índice o fecha: {m}')         # se detiene con un mensaje
        pols = m.get('Polarizations') or []                                       # polarizaciones de la escena (lista vacía si no vienen)
        filas.append({                                                            # fila de la escena:
            'id': idx, 'datetime_utc': pd.to_datetime(ms, unit='ms', utc=True),   # identificador y fecha con hora (UTC),
            # fecha del día,
            'fecha': pd.to_datetime(ms, unit='ms', utc=True).strftime('%Y-%m-%d'),
            'direccion': str(m.get('PassDirection') or 'SIN_DATO'),               # dirección de la pasada (ascendente o descendente),
            'trayectoria': m.get('RSP_Path_Number'),                              # número de la trayectoria,
            'frame': m.get('RSP_Frame_Number'),                                   # número del cuadro,
            'haz': str(m.get('BeamID') or 'SIN_DATO'),                            # haz,
            'antena': str(m.get('AntennaPointing') or 'SIN_DATO'),                # lado hacia el que mira la antena,
            'polarizaciones': ','.join(sorted(pols)),                             # polarizaciones en orden, separadas por comas,
            'filtro_origen': str(m.get('FilterApplied') or 'SIN_DATO'),           # si la escena ya viene filtrada,
            'tipo_filtro_origen': str(m.get('FilterType') or 'SIN_DATO'),         # tipo de filtro de origen,
            'angulo_cercano': m.get('IncAngleNearRange'),                         # ángulo de incidencia cercano,
            'angulo_lejano': m.get('IncAngleFarRange'),                           # ángulo de incidencia lejano,
            'modo': m.get('ObservationMode'),                                     # modo de observación,
            'primera_adquisicion': m.get('FirstAcquisitionDate'),                 # inicio de la adquisición
            'ultima_adquisicion': m.get('LastAcquisitionDate'),                   # y fin de la adquisición
        })                                                                        # fin de la fila

    # Ordenar la tabla de escenas antes de reagrupar mosaicos.
    escenas = pd.DataFrame(filas).sort_values(['datetime_utc', 'id']).reset_index(drop=True)
    # Si falta información orbital, no se fusionan escenas distintas por accidente.
    # Evitar unir escenas de órbitas, haces, fechas o polarizaciones distintas.
    def clave_grupo(r):
        """Clave que agrupa las escenas de una misma adquisición.

        Recibe una fila del catálogo (r) y devuelve una tupla con la fecha, la dirección, la
        trayectoria, el haz, la antena y las polarizaciones. Si a la escena le falta la trayectoria,
        la dirección o el haz, devuelve una clave propia para que quede sola.
        """
        # si a la escena le falta la trayectoria, la dirección o el haz,
        if pd.isna(r['trayectoria']) or r['direccion']=='SIN_DATO' or r['haz']=='SIN_DATO':
            return ('ESCENA_INDIVIDUAL', r['id'])                                 # se deja sola, con su propio identificador
        return (r['fecha'], r['direccion'], str(r['trayectoria']), r['haz'],      # si no, la clave es la fecha, la dirección, la trayectoria, el haz,
                r['antena'], r['polarizaciones'])                                 # la antena y las polarizaciones

    # Asignar a cada escena la clave que define una adquisición compatible.
    escenas['clave_temporal'] = escenas.apply(clave_grupo, axis=1)
    grupos = []                                                                   # lista de adquisiciones (una capa del cubo cada una)
    # Formar una capa por adquisición, conservando los IDs de escenas del mosaico.
    for clave, g in escenas.groupby('clave_temporal', sort=False):
        g = g.sort_values('id')                                                   # escenas de la adquisición, en orden
        a = g.iloc[0]                                                             # la primera escena da los datos comunes
        grupos.append({                                                           # registro de la adquisición:
            'clave': json.dumps(clave, ensure_ascii=False),                       # su clave como texto,
            'fecha': a['fecha'], 'datetime_utc': a['datetime_utc'],               # fecha del día y fecha con hora,
            'direccion': a['direccion'], 'trayectoria': a['trayectoria'],         # dirección y trayectoria,
            'haz': a['haz'], 'antena': a['antena'],                               # haz y antena,
            'polarizaciones': a['polarizaciones'],                                # polarizaciones,
            'ids': g['id'].tolist(), 'n_escenas': len(g),                         # identificadores de sus escenas y cuántas son,
            # y si venían filtradas de origen
            'filtradas_origen': ';'.join(sorted(set(g['filtro_origen'].astype(str)))),
        })                                                                        # fin del registro
    # Fijar el orden reproducible del eje temporal del HDF5.
    grupos.sort(key=lambda x: (x['datetime_utc'], x['clave']))
    for k, g in enumerate(grupos):                                                # para cada adquisición, en orden,
        g['indice_cubo'] = k                                                      # su posición en el cubo

    # Archivos de inventario legibles fuera del notebook.
    # Guardar fuera del HDF5 el catálogo completo de escenas originales.
    escenas.drop(columns='clave_temporal').to_csv(CATALOGO_CSV, index=False, encoding='utf-8-sig')
    print('Escenas encontradas:', len(escenas))                                   # número de escenas del catálogo
    print('Adquisiciones/capas:', len(grupos))                                    # número de adquisiciones (capas del cubo)
    print('Rango:', escenas.fecha.min(), '→', escenas.fecha.max())                # primera y última fecha
    print('Polarizaciones:', escenas.polarizaciones.value_counts().to_dict())     # cuántas escenas hay de cada combinación de polarizaciones
    # primeras 12 escenas del catálogo
    display(escenas[['fecha','id','trayectoria','direccion','polarizaciones','filtro_origen']].head(12))

    # ---- 3. PREPARACIÓN DE LAS BANDAS ----
    # MSK, DN² × 10^(-8.3), Lee 3×3 condicional y cociente HH/HV.
    # Se mantiene el cálculo original; no se alteran parámetros ni calibración.
    # El cubo contiene HH, HV, su cociente, otras polarizaciones y ángulo.
    BANDAS = ['HH', 'HV', 'HH_HV', 'VV', 'VH', 'LIN_deg']
    POLAR = ['HH', 'HV', 'VV', 'VH']                                              # polarizaciones que puede traer una escena


    # Filtro Lee sobre potencia lineal; mantiene bordes al ponderar la varianza local.
    def lee3x3(p):
        """Filtro de Lee en una ventana de 3 × 3 píxeles, para reducir el moteado.

        Recibe una imagen de Earth Engine en potencia lineal (p) y devuelve la imagen filtrada:
        media local + peso × (valor - media), donde el peso sale de la varianza local y del número
        de vistas (LEE_ENL). Conserva la máscara de la imagen original.
        """
        kernel = ee.Kernel.square(radius=1, units='pixels', normalize=False)      # vecindario cuadrado de 3 × 3 píxeles
        # Estimar la potencia media dentro de la ventana 3×3.
        media = p.reduceNeighborhood(ee.Reducer.mean(), kernel)
        # Estimar la varianza local de la vecindad para el peso del filtro.
        var = p.reduceNeighborhood(ee.Reducer.variance(), kernel).unmask(0)
        # Aproximar la contribución del moteado mediante ENL.
        ruido = media.pow(2).divide(LEE_ENL)
        # Calcular cuánto conservar del píxel original frente al promedio local.
        peso = var.subtract(ruido).max(0).divide(var.max(1e-12)).clamp(0, 1)
        # valor filtrado = media + peso × (valor - media), con la misma máscara y nunca menor que 1e-12
        return media.add(peso.multiply(p.subtract(media))).updateMask(p.mask()).max(1e-12)


    # Crear una banda enmascarada si una polarización no existe en una escena.
    def banda_o_vacia(im, nombre):
        """Banda de una escena, o una banda vacía si la escena no la tiene.

        Recibe la escena (im) y el nombre de la banda. Devuelve esa banda como número decimal o, si
        no existe, una imagen sin datos con el mismo nombre, para que todas las escenas tengan las
        mismas bandas.
        """
        sin = ee.Image.constant(0).toFloat().updateMask(ee.Image.constant(0))     # imagen vacía (toda sin dato)
        return ee.Image(ee.Algorithms.If(im.bandNames().contains(nombre),         # si la escena tiene esa banda,
                                         # se toma; si no, se usa la imagen vacía con ese nombre
                                         im.select(nombre).toFloat(), sin)).rename(nombre)


    # Aplicar máscara, calibración y Lee condicional a cada escena.
    def preparar_escena(im):
        """Prepara una escena: máscara, calibración a gamma cero y filtro de Lee.

        Recibe una escena de la colección y devuelve una imagen con HH, HV, VV y VH en potencia
        lineal (DN² × 10^(-8,3)) y el ángulo de incidencia en grados (LIN_deg). Solo quedan los
        píxeles válidos según la banda MSK, y el filtro de Lee se aplica cuando la escena no viene
        ya filtrada de origen.
        """
        # Interpretar los tres bits inferiores de MSK como píxel válido.
        valido = im.select('MSK').toInt().bitwiseAnd(7).eq(1)
        # Leer FilterApplied para no duplicar un filtro aplicado en origen.
        filtrada = ee.String(ee.Algorithms.If(im.get('FilterApplied'),
                                               # si la escena no trae la etiqueta, se toma como 'FALSE'
                                               im.get('FilterApplied'), 'FALSE'))
        filtrada = filtrada.toUpperCase().compareTo('TRUE').eq(0)                 # verdadero si la etiqueta dice TRUE (la escena ya viene filtrada)
        apiladas = []                                                             # polarizaciones ya preparadas
        # Procesar HH/HV/VV/VH con la misma receta.
        for p in POLAR:
            dn = banda_o_vacia(im, p)                                             # número digital de la polarización (vacía si la escena no la tiene)
            # Obtener gamma0 lineal; los DN no positivos se consideran inválidos.
            gamma = dn.pow(2).multiply(CAL).updateMask(valido.And(dn.gt(0)))
            # Activar Lee solo cuando lo permite la etiqueta de filtrado original.
            if APLICAR_LEE:
                # si ya viene filtrada se deja igual; si no, se le aplica el filtro de Lee
                gamma = ee.Image(ee.Algorithms.If(filtrada, gamma, lee3x3(gamma)))
            apiladas.append(gamma.rename(p).toFloat())                            # se guarda con el nombre de la polarización
        # La banda LIN está en centésimas de grado según el catálogo.
        # Pasar LIN de centésimas de grado a grados.
        lin = banda_o_vacia(im, 'LIN').multiply(0.01).updateMask(valido).rename('LIN_deg')
        # une las polarizaciones y el ángulo en una imagen y conserva la fecha de la escena
        return ee.Image.cat([*apiladas, lin]).copyProperties(im, ['system:time_start'])


    # Unir escenas compatibles de una adquisición y formar HH/HV.
    def imagen_adquisicion(g):
        """Mosaico de las escenas de una adquisición, listo para descargar.

        Recibe el grupo de escenas de una pasada (g) y devuelve una imagen con las bandas del cubo
        (HH, HV, el cociente HH_HV, VV, VH y LIN_deg), recortada al área de estudio y con -9999
        donde no hay dato. No mezcla escenas de fechas distintas.
        """
        cc = (ee.ImageCollection(COLECCION)                                       # de la colección,
              .filter(ee.Filter.inList('system:index', g['ids']))                 # las escenas de esta adquisición,
              .sort('system:index')                                               # en orden,
              .map(preparar_escena))                                              # cada una ya preparada
        # Mosaicar las escenas de la misma adquisición, sin componer diferentes fechas.
        mosaico = cc.mosaic()
        hh, hv = mosaico.select('HH'), mosaico.select('HV')                       # HH y HV del mosaico
        # Dividir HH entre HV solo donde ambas potencias son positivas.
        cociente = hh.divide(hv).updateMask(hh.gt(0).And(hv.gt(0))).rename('HH_HV')
        return (mosaico.select(['HH','HV'])                                       # HH y HV,
                .addBands(cociente)                                               # más su cociente,
                .addBands(mosaico.select(['VV','VH','LIN_deg']))                  # más las otras polarizaciones y el ángulo,
                .select(BANDAS).clip(AOI_EE).toFloat().unmask(NODATA, False))     # en el orden del cubo, recortado al área, y con -9999 donde no hay dato

    print('Bandas de salida:', ', '.join(BANDAS))                                 # bandas que tendrá el cubo
    # parámetros del filtro de Lee
    print('Lee 3 × 3:', APLICAR_LEE, '| ENL:', LEE_ENL, '| No se repite si FilterApplied=TRUE')

    # ---- 4. ESTRUCTURA HDF5 Y REANUDACIÓN ----
    # Guarda la malla, atributos, matrices y estado por bloque de descarga.
    # Número de bloques espaciales en vertical para descargar todo el raster.
    filas_tiles = ceil(H / TILE)
    cols_tiles = ceil(W / TILE)                                                   # número de bloques a lo ancho
    TRANSFORM = [float(TR.a), float(TR.b), float(TR.c),                           # transformación de la malla como lista de 6 números:
                 float(TR.d), float(TR.e), float(TR.f)]                           # tamaño del píxel, giro y coordenadas de la esquina
    CLAVES = [g['clave'] for g in grupos]                                         # clave de cada adquisición, en el orden del cubo
    # Huella del catálogo para detectar intentos de reutilizar otro conjunto de fechas.
    CLAVES_HASH = hashlib.sha256('\n'.join(CLAVES).encode('utf-8')).hexdigest()
    # Huella de AOI, malla, bandas y parámetros del tratamiento SAR.
    CONFIG_HASH = hashlib.sha256(json.dumps({
        'aoi': AOI_HASH, 'grid': [H, W, *TRANSFORM],                              # área de estudio y malla,
        'lee': APLICAR_LEE, 'enl': LEE_ENL, 'bandas': BANDAS,                     # filtro, número de vistas y bandas,
    }, sort_keys=True).encode('utf-8')).hexdigest()                               # todo convertido en una huella (sha256)
    strdt = h5py.string_dtype(encoding='utf-8')                                   # tipo de dato para guardar textos en el HDF5


    # Crear estructura HDF5 o verificar que una descarga parcial tenga el mismo catálogo.
    def inicializar_h5():
        """Crea el cubo HDF5 vacío o comprueba el que ya existe.

        Si el archivo no existe, guarda los atributos (fuente, malla, calibración y huellas del
        catálogo y de los parámetros), la máscara del área, los datos de cada adquisición, los
        contadores por bloque y una matriz por banda llena de NaN. Si ya existe, comprueba que
        sea del mismo catálogo y de la misma configuración; si no lo es, se detiene sin sobrescribirlo.
        """
        nuevo = not H5_PATH.exists()                                              # ¿el archivo todavía no existe?
        with h5py.File(H5_PATH, 'a') as h5:                                       # abre el HDF5 (lo crea si no existe)
            # La primera ejecución reserva todas las bandas, los metadatos y los estados.
            if nuevo:
                h5.attrs['fuente'] = COLECCION                                    # colección de origen
                # receta del procesamiento
                h5.attrs['procesamiento'] = 'DN**2 * 10**(-8.3); MSK(0:2)==1; Lee3x3 condicional'
                h5.attrs['escala'] = 'gamma cero, potencia lineal'                # escala de los valores
                h5.attrs['crs'] = CRS                                             # sistema de coordenadas
                # transformación de la malla en el orden de GDAL
                h5.attrs['transform_gdal'] = np.array([TR.c, TR.a, TR.b, TR.f, TR.d, TR.e])
                h5.attrs['transform_rasterio'] = np.array(TRANSFORM)              # transformación de la malla en el orden de rasterio
                h5.attrs['resolucion_m'] = RES_M                                  # tamaño del píxel en metros
                h5.attrs['malla_origen'] = ORIGEN_REJILLA                         # de dónde salió la malla
                h5.attrs['area_hash'] = AOI_HASH                                  # huella del área de estudio
                h5.attrs['catalogo_hash'] = CLAVES_HASH                           # huella del catálogo
                h5.attrs['config_hash'] = CONFIG_HASH                             # huella de los parámetros
                h5.attrs['lee_enl'] = LEE_ENL                                     # número de vistas del filtro de Lee
                h5.attrs['lee_condicional'] = APLICAR_LEE                         # si el filtro de Lee se aplica solo cuando hace falta
                # fecha y hora de creación (UTC)
                h5.attrs['fecha_creacion_utc'] = datetime.now(timezone.utc).isoformat()
                h5.attrs['nodata_python'] = 'NaN'                                 # cómo se guarda la falta de dato
                h5.attrs['calibracion_lineal'] = 'gamma0 = DN^2 * 10^(-83/10)'    # fórmula de la calibración
                # máscara del área de estudio (1 = dentro)
                h5.create_dataset('AOI_mask', data=AOI_MASK.astype('uint8'), compression='gzip')
                # clave de cada adquisición
                h5.create_dataset('clave', data=np.array(CLAVES, dtype=object), dtype=strdt)
                # para cada dato de las adquisiciones:
                for campo in ('fecha','direccion','trayectoria','polarizaciones','haz','antena','ids','filtro_origen'):
                    # sus valores como texto (la lista de escenas se guarda como JSON;
                    valores = [(json.dumps(g['ids']) if campo=='ids' else str(g.get(
                        # el filtro de origen sale del campo filtradas_origen)
                        'filtradas_origen' if campo=='filtro_origen' else campo, ''))) for g in grupos]
                    # se guarda como un arreglo de textos
                    h5.create_dataset(campo, data=np.array(valores, dtype=object), dtype=strdt)
                # Marcar cuáles bloques de cada adquisición ya se descargaron sin errores.
                h5.create_dataset('tile_ok', shape=(len(grupos),filas_tiles,cols_tiles),
                                  dtype='uint8', fillvalue=0)                     # con 0 = pendiente y 1 = bajado
                # Guardar los conteos de píxeles válidos por fecha y banda.
                h5.create_dataset('n_pix_validos', shape=(len(grupos),len(BANDAS)),
                                  dtype='int64', fillvalue=0)                     # como enteros, en 0
                # píxeles válidos por fecha, banda y bloque,
                h5.create_dataset('n_validos_tiles', shape=(len(grupos),len(BANDAS),filas_tiles,cols_tiles),
                                  dtype='int32', fillvalue=0)                     # como enteros, en 0
                # Inicializar las fechas como pendientes antes de descargar los bloques.
                h5.create_dataset('estado', data=np.array(['PENDIENTE']*len(grupos),dtype=object),
                                  dtype=strdt)                                    # como texto
                # último error de cada fecha (vacío al inicio),
                h5.create_dataset('ultimo_error', data=np.array(['']*len(grupos), dtype=object),
                                  dtype=strdt)                                    # como texto
                # Crear las matrices 3D con compresión gzip y NaN como valor faltante.
                for banda in BANDAS:
                    h5.create_dataset(                                            # crea la banda:
                        banda, shape=(len(grupos),H,W), dtype='float32',          # un arreglo (fechas, filas, columnas) de números decimales,
                        chunks=(1,min(TILE,H),min(TILE,W)),                       # guardado en bloques de 1 fecha × 512 × 512 píxeles,
                        compression='gzip', compression_opts=4, shuffle=True,     # comprimido con gzip,
                        fillvalue=np.nan)                                         # y lleno de NaN hasta que se escriba
            else:                                                                 # si el archivo ya existía:
                if (h5.attrs.get('catalogo_hash') != CLAVES_HASH or               # si su huella del catálogo
                    h5.attrs.get('config_hash') != CONFIG_HASH):                  # o la de los parámetros no coinciden,
                    # se detiene: es otro cubo
                    raise ValueError('El HDF5 existente usa otro catálogo, AOI, malla o filtro. '
                                     # y no se sobrescribe
                                     'No se sobrescribirá; usa otro nombre para H5_PATH.')
                # si le falta alguna banda o los conteos por bloque,
                if any(b not in h5 for b in BANDAS) or 'n_validos_tiles' not in h5:
                    # se detiene con un mensaje
                    raise ValueError('El HDF5 anterior no tiene la estructura esperada.')
        # avisa si el cubo se creó o se retomó, y cuántas adquisiciones tiene
        print('HDF5:', 'creado' if nuevo else 'retomado', '|', len(grupos), 'adquisiciones')


    inicializar_h5()                                                              # crea o comprueba el archivo

    # ---- 5. DESCARGA ALINEADA POR BLOQUES ----
    # Una adquisición y un bloque a la vez; si un bloque ya está completo, no se repite.
    # Las descargas fallidas se documentan y se pueden reanudar posteriormente.
    # Descargar un GeoTIFF para una ventana y comprobar que coincide con la malla.
    def obtener_bloque(img, ventana, sesion):
        """Descarga de Earth Engine un bloque de la imagen, alineado con la malla del cubo.

        Recibe la imagen de la adquisición, la ventana del bloque y la sesión de descargas.
        Devuelve los datos del bloque como arreglo (bandas, filas, columnas) y se detiene si el
        tamaño, el sistema de coordenadas o la alineación del GeoTIFF descargado no coinciden con
        los del cubo.
        """
        x0,y0,x1,y1 = ventana_bounds(ventana, TR)                                 # límites del bloque en metros
        tf = ventana_transform(ventana, TR)                                       # transformación del bloque
        # Una solicitud por bloque; el tamaño sin comprimir permanece bajo el límite de GEE.
        # Enviar a Earth Engine los límites reales del bloque en EPSG:32618.
        region = ee.Geometry.Rectangle([x0,y0,x1,y1], proj=CRS, geodesic=False)
        # Pedir un enlace temporal de descarga de GeoTIFF alineado con el cubo.
        url = img.getDownloadURL({
            'format': 'GEO_TIFF',                                                 # formato GeoTIFF,
            'region': region,                                                     # los límites del bloque,
            'crs': CRS,                                                           # el sistema de coordenadas
            'crs_transform': [float(tf.a),float(tf.b),float(tf.c),                # y la transformación del bloque,
                              float(tf.d),float(tf.e),float(tf.f)],               # para que salga alineado con la malla del cubo
        })                                                                        # fin de la solicitud
        # Descargar bytes en memoria con tiempos de espera explícitos.
        respuesta = sesion.get(url, timeout=(30,180))
        respuesta.raise_for_status()                                              # si el servidor responde con error, se detiene
        # Abrir el GeoTIFF en memoria para validar dimensiones, CRS y affine.
        with MemoryFile(respuesta.content) as mem:
            with mem.open() as src:                                               # abre el GeoTIFF que está en la memoria
                datos = src.read().astype('float32')                              # lee todas las bandas como números decimales
                # si el tamaño no es el del bloque,
                if datos.shape != (len(BANDAS),int(ventana.height),int(ventana.width)):
                    # se detiene con un mensaje
                    raise ValueError(f'Dimensiones incorrectas: {datos.shape}, esperadas '
                                     # que dice el tamaño esperado
                                     f'{(len(BANDAS),int(ventana.height),int(ventana.width))}')
                if src.crs != rasterio.crs.CRS.from_string(CRS):                  # si el sistema de coordenadas no es el del cubo,
                    # se detiene con un mensaje
                    raise ValueError(f'SRC inesperado en la descarga: {src.crs}')
                # si la transformación no coincide con la del bloque,
                if not np.allclose(tuple(src.transform)[:6],tuple(tf)[:6],atol=0.0001):
                    # se detiene: el bloque no se guarda
                    raise ValueError('Desalineación espacial de la descarga; no se guardará.')
        # Convertir los píxeles inválidos a NaN antes de guardarlos.
        datos[~np.isfinite(datos) | (datos == NODATA)] = np.nan
        return datos                                                              # devuelve el bloque


    # Recorrer adquisiciones y bloques; repetir únicamente los bloques incompletos.
    def ejecutar_descargas():
        """Descarga bloque por bloque todas las adquisiciones y las escribe en el cubo.

        Salta las adquisiciones y los bloques que ya están bajados, de modo que la descarga se
        puede retomar. Cada bloque se reintenta varias veces; al terminar una adquisición guarda
        sus píxeles válidos y su estado (OK_HH_HV, OK_HH, OK_OTRAS_POL, SIN_COBERTURA o PARCIAL).
        Los bloques que fallaron quedan anotados en un CSV de errores.
        """
        errores=[]                                                                # lista de los bloques que fallaron
        with requests.Session() as sesion, h5py.File(H5_PATH,'r+') as h5:         # abre una sesión de descargas y el cubo para escribir
            for g in grupos:                                                      # para cada adquisición:
                i = g['indice_cubo']                                              # su posición en el cubo
                # Evitar descargar otra vez una adquisición terminada.
                if bool(np.all(h5['tile_ok'][i])):
                    print(f"{i+1}/{len(grupos)}  {g['fecha']} | ya procesada")    # avisa que ya estaba procesada
                    continue                                                      # y pasa a la siguiente
                print(f"{i+1}/{len(grupos)}  {g['fecha']} | {g['direccion']} "    # avisa cuál adquisición se va a bajar:
                      # fecha, dirección, trayectoria y número de escenas
                      f"/ trayectoria {g['trayectoria']} | {g['n_escenas']} escenas")
                img = imagen_adquisicion(g)                                       # imagen de la adquisición, lista para bajar
                # Recorrer filas de bloques.
                for ri in range(filas_tiles):
                    # Recorrer columnas de bloques.
                    for ci in range(cols_tiles):
                        # Saltar un bloque ya confirmado en una ejecución anterior.
                        if h5['tile_ok'][i,ri,ci] == 1:
                            continue                                              # pasa al bloque siguiente
                        row, col = ri*TILE, ci*TILE                               # fila y columna donde empieza el bloque
                        hh, ww = min(TILE,H-row), min(TILE,W-col)                 # alto y ancho del bloque (los del borde son más pequeños)
                        win = Window(col,row,ww,hh)                               # ventana del bloque
                        local_mask = AOI_MASK[row:row+hh, col:col+ww]             # máscara del área de estudio en el bloque
                        if not local_mask.any():                                  # si el bloque no toca el área de estudio,
                            h5['tile_ok'][i,ri,ci] = 1                            # se marca como hecho,
                            h5.flush()                                            # se escribe en el disco
                            continue                                              # y pasa al bloque siguiente
                        # Reintentar los errores transitorios de descarga con espera incremental.
                        for intento in range(1, MAX_REINTENTOS+1):
                            try:                                                  # intenta:
                                # Recuperar el bloque y aplicar máscara del área de estudio.
                                valores = obtener_bloque(img, win, sesion)
                                valores[:, ~local_mask] = np.nan                  # fuera del área de estudio queda sin dato
                                for b, valores_b in zip(BANDAS, valores):         # para cada banda,
                                    h5[b][i, row:row+hh, col:col+ww] = valores_b  # escribe el bloque en su lugar del cubo
                                # Registrar conteos de píxeles válidos por banda y bloque.
                                h5['n_validos_tiles'][i,:,ri,ci] = np.isfinite(valores).sum(axis=(1,2))
                                h5['tile_ok'][i,ri,ci] = 1                        # marca el bloque como bajado
                                h5['ultimo_error'][i] = ''                        # borra el error anterior de esa fecha
                                h5.flush()                                        # escribe en el disco
                                break                                             # y no hace más intentos
                            except Exception as exc:                              # si el intento falló:
                                msg = f'{type(exc).__name__}: {str(exc)[:300]}'   # mensaje del error (tipo y texto)
                                if intento == MAX_REINTENTOS:                     # si era el último intento,
                                    h5['ultimo_error'][i] = msg                   # guarda el error de esa fecha
                                    # y lo anota en la lista:
                                    errores.append({'indice':i,'fecha':g['fecha'],
                                                    # fecha, bloque y mensaje
                                                    'bloque_fila':ri,'bloque_col':ci,'error':msg})
                                    print('  ERROR bloque',ri,ci,':',msg)         # muestra el error
                                else:                                             # si no era el último,
                                    time.sleep(min(30, 2**intento))               # espera (2, 4, 8 segundos, hasta 30) y vuelve a intentar
                # Comprobar que la adquisición terminó todos los bloques requeridos.
                completos = bool(np.all(h5['tile_ok'][i]))
                px = h5['n_validos_tiles'][i].sum(axis=(1,2))                     # píxeles válidos de cada banda en toda la fecha
                h5['n_pix_validos'][i,:] = px                                     # se guardan en el cubo
                if completos:                                                     # si se bajaron todos los bloques:
                    estado = ('SIN_COBERTURA' if not px.any() else                # sin cobertura si ninguna banda tiene píxeles;
                              'OK_HH_HV' if px[0] and px[1] else                  # OK_HH_HV si hay HH y HV;
                              'OK_HH' if px[0] else 'OK_OTRAS_POL')               # OK_HH si solo hay HH; si no, otras polarizaciones
                else:                                                             # si faltan bloques,
                    estado = 'PARCIAL'                                            # la fecha queda parcial
                # Registrar OK, PARCIAL o SIN_COBERTURA sin confundir ausencia de datos y descarga fallida.
                h5['estado'][i] = estado
                h5.flush()                                                        # escribe en el disco
                # estado de la fecha y porcentaje del área con HH y con HV
                print(f'  {estado} | HH {int(px[0]*100/AREA_PIX)}% | HV {int(px[1]*100/AREA_PIX)}%')
        if errores:                                                               # si quedaron errores,
            # se guardan en un CSV
            pd.DataFrame(errores).to_csv(ERRORES_CSV,index=False,encoding='utf-8-sig')
            print('Errores pendientes:',len(errores),'|',ERRORES_CSV)             # y se avisa cuántos son
        elif ERRORES_CSV.exists():                                                # si no hay errores y existe un CSV de una ejecución anterior,
            ERRORES_CSV.unlink()  # no quedan errores en esta ejecución


    ejecutar_descargas()                                                          # baja lo que falte

    # ---- 6. INVENTARIO DE COBERTURA ORIGINAL ----
    # Registra el porcentaje espacial por banda y el estado de cada pasada.
    # Registrar para cada adquisición la cobertura de HH, HV y HH/HV.
    def crear_inventario():
        """Tabla con una fila por adquisición: cobertura de cada banda, estado y bloques bajados.

        Lee solo los metadatos y los contadores del cubo, guarda la tabla en un CSV, muestra las
        primeras fechas y devuelve la tabla (pandas.DataFrame).
        """
        tabla=[]                                                                  # una fila por adquisición
        # Leer únicamente metadatos y contadores almacenados.
        with h5py.File(H5_PATH,'r') as h5:
            # Construir una fila por adquisición del cubo completo.
            for g in grupos:
                i=g['indice_cubo']                                                # posición de la adquisición en el cubo
                pp=h5['n_pix_validos'][i,:]                                       # píxeles válidos de cada banda
                estado=h5['estado'][i]                                            # estado de la fecha
                if isinstance(estado,bytes): estado=estado.decode()               # si viene como bytes, se pasa a texto
                tabla.append({                                                    # fila del inventario:
                    'indice':i, 'fecha':g['fecha'],                               # posición y fecha,
                    'direccion':g['direccion'],'trayectoria':g['trayectoria'],    # dirección y trayectoria,
                    'haz':g['haz'],'polarizaciones':g['polarizaciones'],          # haz y polarizaciones,
                    'n_escenas':g['n_escenas'],                                   # número de escenas,
                    'cobertura_HH_pct':round(100*pp[0]/AREA_PIX,2),               # porcentaje del área con HH,
                    'cobertura_HV_pct':round(100*pp[1]/AREA_PIX,2),               # con HV,
                    'cobertura_HH_HV_pct':round(100*pp[2]/AREA_PIX,2),            # con HH y HV a la vez,
                    'cobertura_VV_pct':round(100*pp[3]/AREA_PIX,2),               # con VV
                    'cobertura_VH_pct':round(100*pp[4]/AREA_PIX,2),               # y con VH,
                    'estado':estado,                                              # estado de la fecha,
                    'bloques_completos':int(h5['tile_ok'][i].sum()),              # bloques bajados
                    'bloques_totales':filas_tiles*cols_tiles,                     # y bloques totales,
                    'ids_escenas':' | '.join(g['ids']),                           # e identificadores de las escenas
                })                                                                # fin de la fila
            for b in BANDAS:                                                      # para cada banda,
                assert h5[b].shape == (len(grupos),H,W),b                         # se comprueba que tenga el tamaño esperado
        df=pd.DataFrame(tabla)                                                    # tabla del inventario
        # Exportar inventario de estados de descarga y cobertura.
        df.to_csv(INVENTARIO_CSV,index=False,encoding='utf-8-sig')
        print('Estados:',df.estado.value_counts().to_dict())                      # cuántas fechas hay en cada estado
        print('Inventario:',INVENTARIO_CSV)                                       # archivo del inventario
        print('Cubo:',H5_PATH)                                                    # archivo del cubo
        display(df[['fecha','trayectoria','direccion','polarizaciones',           # primeras 20 fechas del inventario:
                    'cobertura_HH_pct','cobertura_HV_pct','estado']].head(20))    # cobertura y estado
        return df                                                                 # devuelve la tabla

    inventario = crear_inventario()                                               # crea el inventario de cobertura

    # Devuelve la ruta del cubo original, sin crear nuevos derivados todavía.
    return H5_PATH

# =========================
# 01.B · Inventarios del cubo (metadatos solamente)
# =========================
# Funciones del inventario de adquisiciones, integradas aquí.
# Conservan los nombres, operaciones y criterios de inventario.

"""Inventario mensual de adquisiciones ALOS-2 almacenadas en HDF5.

Compatible con el archivo generado por
01_Cubo_Completo_ALOS2_PALSAR2_Lineal_Guaviare.ipynb y sus derivados.

Se limita a leer metadatos: no lee matrices raster, no reprocesa escenas
ni consulta Google Earth Engine. Conserva todas las adquisiciones,
independientemente de su cobertura espacial, y distingue las no descargadas.
"""

import json                                                                       # lectura y escritura de JSON
import os                                                                         # variables de entorno
from pathlib import Path                                                          # rutas de archivos y carpetas
import numpy as np                                                                # arreglos numéricos
import pandas as pd                                                               # tablas y fechas
import h5py                                                                       # archivos HDF5

NOMBRE_CUBO = "ALOS2_PALSAR2_todas_adquisiciones_gamma_lineal.h5"                 # nombre del cubo completo
BANDAS_CON_CONTEO = ("HH", "HV", "HH_HV", "VV", "VH", "LIN_deg")                  # bandas del cubo, en el orden de los conteos de píxeles válidos
MESES_ES = ("Enero", "Febrero", "Marzo", "Abril", "Mayo", "Junio",                # nombres de los meses,
            # para los reportes
            "Julio", "Agosto", "Septiembre", "Octubre", "Noviembre", "Diciembre")


def _texto(v):                                                                    # pasa a texto un valor del HDF5
    """Pasa a texto un valor leído del HDF5 (los bytes se decodifican como UTF-8)."""
    if isinstance(v, (bytes, np.bytes_)):                                         # si viene como bytes,
        return v.decode("utf-8", errors="replace")                                # se decodifica
    return str(v)                                                                 # si no, se convierte a texto


def localizar_cubo(ruta=None, base=None):                                         # busca el cubo completo: primero la ruta indicada, después las carpetas habituales
    """Devuelve la ruta existente al HDF5 original, priorizando la indicada."""
    if ruta is not None:                                                          # si se indicó una ruta:
        candidato = Path(ruta).expanduser()                                       # ruta completa
        if not candidato.is_file():                                               # si el archivo no existe,
            raise FileNotFoundError(f"No encontré el cubo HDF5: {candidato}")     # se detiene con un mensaje
        return candidato.resolve()                                                # devuelve la ruta
    carpetas = []                                                                 # carpetas donde se busca
    if os.environ.get("CUBOS_ROOT"):                                              # si existe la variable de entorno CUBOS_ROOT,
        carpetas.append(Path(os.environ["CUBOS_ROOT"]))                           # se busca primero ahí
    if base is not None:                                                          # si se indicó una carpeta base,
        carpetas.append(Path(base))                                               # también se busca ahí
    # y además en la carpeta actual, en la de arriba y en la carpeta de trabajo original
    carpetas.extend((Path.cwd(), Path.cwd().parent, Path("/workspace/TABAJO_FINAL")))
    for carpeta in carpetas:                                                      # para cada carpeta:
        for candidato in (carpeta / "CUBOS_ALOS2_COMPLETO" / NOMBRE_CUBO,         # se prueba dentro de CUBOS_ALOS2_COMPLETO
                          carpeta / NOMBRE_CUBO):                                 # y en la carpeta misma
            if candidato.is_file():                                               # si el archivo existe,
                return candidato.resolve()                                        # devuelve su ruta
    raise FileNotFoundError(                                                      # si no aparece en ninguna,
        "No encontré el HDF5 original. Define RUTA_CUBO con la ruta completa "    # se detiene con un mensaje
        # que dice cuál archivo se busca
        "de 'CUBOS_ALOS2_COMPLETO/ALOS2_PALSAR2_todas_adquisiciones_gamma_lineal.h5'."
    )                                                                             # fin del mensaje


# Lee una columna del HDF5; si no existe, utiliza valores vacíos controlados.
def _campo(h5, nombre, n, default=""):
    """Lee del cubo un dato con un valor por adquisición y lo devuelve como lista de textos.

    Si el cubo no tiene ese dato, devuelve el valor por defecto repetido n veces; si el dato no
    tiene n filas, se detiene con un mensaje.
    """
    if nombre not in h5:                                                          # si el cubo no tiene ese dato,
        return [default] * n                                                      # devuelve el valor por defecto para todas las fechas
    d = h5[nombre]                                                                # el dato en el cubo
    if len(d) != n:                                                               # si no tiene un valor por fecha,
        raise ValueError(f"'{nombre}' tiene {len(d)} filas y se esperaban {n}.")  # se detiene con un mensaje
    return [_texto(v) for v in d[:]]                                              # devuelve los valores como texto


# Recupera cuántas escenas de catálogo formaron cada adquisición.
def _escenas(ids):
    """Cantidad de escenas originales que formaron cada adquisición/mosaico."""
    if not ids or ids in ("None", "nan"):                                         # si no hay lista de escenas,
        return (pd.NA, "")                                                        # devuelve vacío
    try:                                                                          # intenta
        v = json.loads(ids)                                                       # leer la lista (está guardada como JSON)
        if isinstance(v, list):                                                   # si es una lista,
            return len(v), " | ".join(str(x) for x in v)                          # devuelve cuántas escenas son y sus identificadores
    except (TypeError, ValueError):                                               # si el texto no es JSON,
        pass                                                                      # sigue con el caso general
    # Algunos derivados guardan ids en texto, sin formar JSON.
    return pd.NA, ids


# Inspecciona los metadatos sin cargar a memoria las matrices HH y HV.
def leer_inventario_h5(ruta, anio_inicio=2016, anio_fin=2024):
    """Una fila por adquisición/grupo del HDF5 (no por píxel).

    `n_adquisiciones` cuenta cortes temporales del cubo, y `n_escenas_fuente`
    cuenta las escenas de catálogo que se unieron para obtener ese corte.
    La cobertura viene de `n_pix_validos`, no de volver a leer los rásteres.
    Las adquisiciones pendientes muestran cobertura desconocida (NaN), no cero.
    """
    if not (1900 <= int(anio_inicio) <= int(anio_fin) <= 2200):                   # si los años no tienen sentido,
        raise ValueError("Rango de años inválido.")                               # se detiene con un mensaje
    ruta = Path(ruta).expanduser()                                                # ruta completa del cubo
    if not ruta.is_file():                                                        # si no existe,
        raise FileNotFoundError(f"No existe: {ruta}")                             # se detiene con un mensaje
    with h5py.File(ruta, "r") as h5:                                              # abre el cubo solo para leer
        if "fecha" not in h5:                                                     # si no tiene las fechas,
            raise KeyError("El HDF5 carece del conjunto de datos 'fecha'.")       # se detiene con un mensaje
        n = len(h5["fecha"])                                                      # número de fechas del cubo
        # Convertir fechas del HDF5 al tipo fecha conservando la zona UTC.
        fechas = pd.to_datetime(_campo(h5, "fecha", n), errors="coerce", utc=True)
        if fechas.isna().any():                                                   # si alguna fecha no se pudo leer,
            ids_invalidos = np.flatnonzero(fechas.isna())[:10].tolist()           # se toman las primeras 10 posiciones con problema
            raise ValueError(f"Fechas no válidas en índices: {ids_invalidos}")    # y se detiene con un mensaje
        campos = {campo: _campo(h5, campo, n) for campo in (                      # datos de cada fecha:
            "direccion", "trayectoria", "haz", "antena", "polarizaciones",        # dirección, trayectoria, haz, antena, polarizaciones,
            "estado", "ids", "clave", "filtro_origen",                            # estado, escenas, clave y filtro de origen
        )}                                                                        # fin de la lista de datos
        mask = h5["AOI_mask"][:] if "AOI_mask" in h5 else None                    # máscara del área de estudio, si el cubo la tiene
        # Contar píxeles del AOI para calcular el porcentaje de cobertura.
        area_pix = int(np.count_nonzero(mask)) if mask is not None else 0
        # Sin AOI_mask evitamos porcentajes inventados.
        conteos = h5["n_pix_validos"][:] if "n_pix_validos" in h5 else None
        if conteos is not None and (conteos.ndim != 2 or conteos.shape[0] != n):  # si los conteos no tienen una fila por fecha,
            raise ValueError("Forma inválida de 'n_pix_validos'.")                # se detiene con un mensaje
        tile = h5["tile_ok"][:] if "tile_ok" in h5 else None                      # bloques bajados de cada fecha, si el cubo los tiene
        if tile is not None and (tile.ndim < 2 or tile.shape[0] != n):            # si no tienen una fila por fecha,
            raise ValueError("Forma inválida de 'tile_ok'.")                      # se detiene con un mensaje
        registros = []                                                            # una fila por adquisición
        # Crear una fila por adquisición, no por píxel.
        for i, fecha in enumerate(fechas):
            if fecha.year < anio_inicio or fecha.year > anio_fin:                 # si la fecha queda fuera de los años pedidos,
                continue                                                          # se salta
            estado = campos["estado"][i] or "SIN_ESTADO"                          # estado de la fecha
            # En el original, tile_ok = todos los bloques guardados correctamente.
            # En un derivado sin tile_ok, se considera el estado declarado.
            # Distinguir descarga completa de pendientes o parciales.
            terminado = (bool(np.all(tile[i])) if tile is not None
                         else estado not in ("PENDIENTE", "PARCIAL"))             # si el cubo no trae los bloques, se decide por el estado
            if estado in ("PENDIENTE", "PARCIAL"):                                # si la fecha quedó pendiente o parcial,
                terminado = False                                                 # no está terminada
            num_escenas, id_escenas = _escenas(campos["ids"][i])                  # número de escenas de la adquisición y sus identificadores
            fila = {                                                              # fila de la adquisición:
                "indice_cubo": i,                                                 # posición en el cubo,
                "fecha": fecha.strftime("%Y-%m-%d"),                              # fecha,
                "anio": int(fecha.year),                                          # año,
                "mes": int(fecha.month),                                          # mes,
                "mes_nombre": MESES_ES[fecha.month - 1],                          # nombre del mes,
                "anio_mes": fecha.strftime("%Y-%m"),                              # año y mes,
                "dia": int(fecha.day),                                            # día,
                "trayectoria": campos["trayectoria"][i],                          # trayectoria,
                "direccion": campos["direccion"][i],                              # dirección de la pasada,
                "haz": campos["haz"][i],                                          # haz,
                "antena": campos["antena"][i],                                    # antena,
                "polarizaciones": campos["polarizaciones"][i],                    # polarizaciones,
                "estado": estado,                                                 # estado,
                "descarga_completa": terminado,                                   # si la descarga terminó,
                "n_escenas_fuente": num_escenas,                                  # número de escenas,
                "ids_escenas_fuente": id_escenas,                                 # identificadores de las escenas,
                "clave": campos["clave"][i],                                      # clave de la adquisición
                "filtro_origen": campos["filtro_origen"][i],                      # y filtro de origen
            }                                                                     # fin de la fila
            # Calcular porcentajes solo cuando hay AOI y metadatos confiables.
            if conteos is not None and area_pix:
                for j, banda in enumerate(BANDAS_CON_CONTEO):                     # para cada banda del conteo,
                    if j < conteos.shape[1]:                                      # si el cubo tiene ese conteo,
                        # Pendiente/parcial = porcentaje potencialmente incompleto.
                        fila[f"cobertura_{banda}_pct"] = (
                            round(float(conteos[i, j]) * 100 / area_pix, 2)       # porcentaje del área con dato en esa banda
                            if terminado else np.nan)                             # (solo si la descarga terminó; si no, queda vacío)
            registros.append(fila)                                                # agrega la fila
    if not registros:                                                             # si no hay adquisiciones en esos años,
        # se detiene con un mensaje
        raise ValueError(f"El cubo no contiene adquisiciones entre {anio_inicio} y {anio_fin}.")
    df = pd.DataFrame(registros).sort_values(                                     # tabla ordenada por fecha
        ["fecha", "indice_cubo"], kind="stable").reset_index(drop=True)           # y por posición en el cubo
    # Regla conservadora: ambos canales disponibles en el mismo lugar.
    if "cobertura_HH_HV_pct" in df:
        df["tiene_HH_y_HV"] = (df["descarga_completa"] &                          # tiene HH y HV si la descarga terminó
                               df["cobertura_HH_HV_pct"].gt(0))                   # y hay píxeles con las dos polarizaciones a la vez
    else:                                                                         # si el cubo no trae esa cobertura,
        df["tiene_HH_y_HV"] = pd.NA                                               # queda sin dato
    return df                                                                     # devuelve la tabla


# Construye los 108 meses del periodo, incluyendo los meses sin imágenes.
def crear_resumen_mensual(detalle, anio_inicio=2016, anio_fin=2024):
    """Incluye cada mes del rango, incluso los meses sin adquisiciones."""
    registros = []                                                                # una fila por mes
    # Crear cada mes del período, incluso si no se obtuvo ninguna imagen.
    for p in pd.period_range(f"{anio_inicio}-01", f"{anio_fin}-12", freq="M"):
        b = detalle.loc[detalle["anio_mes"].eq(str(p))]                           # adquisiciones de ese mes
        # Enumerar fechas únicas de pasada en cada mes.
        fechas = sorted(b["fecha"].unique().tolist())
        complete = b.loc[b["descarga_completa"]]                                  # las que terminaron de bajar
        rutas = sorted({x for x in b["trayectoria"].dropna().astype(str)          # trayectorias del mes, sin repetir
                        if x and x not in ("None", "nan")})                       # y sin valores vacíos
        tot_fuente = (0 if b.empty else                                           # total de escenas del mes: 0 si no hay adquisiciones,
                      (int(b["n_escenas_fuente"].dropna().astype(int).sum())      # la suma de las escenas
                       if b["n_escenas_fuente"].notna().any() else pd.NA))        # o vacío si no se conoce
        registros.append({                                                        # fila del mes:
            "anio": p.year,                                                       # año,
            "mes": p.month,                                                       # mes,
            "mes_nombre": MESES_ES[p.month - 1],                                  # nombre del mes,
            "anio_mes": str(p),                                                   # año y mes,
            "n_adquisiciones_cubo": len(b),                                       # número de adquisiciones en el cubo,
            "n_fechas_distintas": len(fechas),                                    # número de fechas distintas,
            "fechas": " | ".join(fechas),                                         # las fechas,
            "dias_del_mes": ", ".join(f[-2:] for f in fechas),                    # los días del mes,
            "n_escenas_fuente": tot_fuente,                                       # número de escenas,
            "n_adquisiciones_completas": int(b["descarga_completa"].sum()),       # adquisiciones completas,
            "n_pendientes_o_parciales": int((~b["descarga_completa"]).sum()),     # pendientes o parciales,
            "n_sin_cobertura": int(b["estado"].eq("SIN_COBERTURA").sum()),        # sin cobertura,
            "n_con_HH_y_HV": (0 if b.empty else                                   # con HH y HV: 0 si no hay adquisiciones,
                              (int(b["tiene_HH_y_HV"].fillna(False).sum())        # la suma de las que tienen las dos
                               if b["tiene_HH_y_HV"].notna().any() else pd.NA)),  # o vacío si no se conoce,
            "trayectorias": ", ".join(rutas),                                     # trayectorias del mes
            # y cobertura media de HH y HV de las completas,
            "cobertura_HH_HV_media_pct": (round(float(complete["cobertura_HH_HV_pct"].mean()), 2)
                                         if "cobertura_HH_HV_pct" in complete     # si el cubo trae esa cobertura
                                         # y no está toda vacía;
                                         and not complete["cobertura_HH_HV_pct"].isna().all()
                                         else np.nan),                            # si no, queda vacía
        })                                                                        # fin de la fila
    return pd.DataFrame(registros)                                                # devuelve la tabla mensual


# Agrupa los conteos mensuales y conserva los totales por año.
def crear_resumen_anual(mensual):
    """Resumen por año a partir del resumen mensual.

    Recibe la tabla mensual y devuelve una tabla con los totales de cada año (adquisiciones,
    fechas distintas, completas, pendientes, sin cobertura y con HH y HV) y el número de meses
    con adquisiciones.
    """
    # columnas que se suman por año:
    columnas = ["n_adquisiciones_cubo", "n_fechas_distintas", "n_adquisiciones_completas",
                "n_pendientes_o_parciales", "n_sin_cobertura", "n_con_HH_y_HV"]   # adquisiciones, fechas, completas, pendientes, sin cobertura y con HH y HV
    # Sumar el total de pasadas por año.
    anual = mensual.groupby("anio", as_index=False)[columnas].sum(min_count=1)
    # agrega cuántos meses del año tienen adquisiciones:
    anual.insert(1, "meses_con_adquisiciones", mensual.groupby("anio")["n_adquisiciones_cubo"]
                 .apply(lambda v: int((v > 0).sum())).to_numpy())                 # se cuentan los meses con al menos una
    return anual                                                                  # devuelve la tabla anual


# Ordena el número de adquisiciones en una matriz año por mes.
def crear_matriz_mensual(mensual):
    """Matriz de años por meses con el número de adquisiciones del cubo.

    Recibe la tabla mensual y devuelve una tabla con una fila por año y una columna por mes
    (los 12 meses, con 0 donde no hay adquisiciones).
    """
    # Convertir el resumen mensual a matriz para consultar rápidamente fechas.
    matriz = mensual.pivot(index="anio", columns="mes", values="n_adquisiciones_cubo")
    # completa los 12 meses, pone 0 donde no hay y deja números enteros
    matriz = matriz.reindex(columns=range(1, 13), fill_value=0).fillna(0).astype(int)
    matriz.columns = MESES_ES                                                     # nombres de los meses en las columnas
    matriz.index.name = "Año"                                                     # nombre de las filas
    return matriz                                                                 # devuelve la matriz de años por meses


# Escribe CSV de trazabilidad; no modifica el HDF5.
def exportar_inventario(detalle, mensual, anual, matriz, carpeta_salida):
    """Exporta cuatro CSV UTF-8; abre fácilmente en Excel, QGIS o Python."""
    salida = Path(carpeta_salida)                                                 # carpeta de salida
    salida.mkdir(parents=True, exist_ok=True)                                     # se crea si no existe
    archivos = {                                                                  # archivos de salida:
        "detalle": salida / "01_adquisiciones_fechas_ALOS2_2016_2024.csv",        # una fila por adquisición,
        "mensual": salida / "02_inventario_mensual_ALOS2_2016_2024.csv",          # resumen por mes,
        "anual": salida / "03_resumen_anual_ALOS2_2016_2024.csv",                 # resumen por año
        "matriz": salida / "04_matriz_meses_ALOS2_2016_2024.csv",                 # y matriz de años por meses
    }                                                                             # fin de la lista
    for nombre, df in (("detalle", detalle), ("mensual", mensual),                # para cada tabla
                       ("anual", anual), ("matriz", matriz.reset_index())):       # (la matriz se guarda con su columna de años),
        df.to_csv(archivos[nombre], index=False, encoding="utf-8-sig")            # se escribe como CSV
    return archivos                                                               # devuelve las rutas de los archivos


# Orquesta la lectura y exportación del inventario.
def generar_inventario(ruta_cubo=None, carpeta_salida=None, anio_inicio=2016,
                       anio_fin=2024, base=None):                                 # (último año y carpeta base opcional)
    """Orquesta lectura y reportes. Solo metadatos, HDF5 en modo lectura."""
    ruta = localizar_cubo(ruta_cubo, base=base)                                   # ubica el cubo
    detalle = leer_inventario_h5(ruta, anio_inicio, anio_fin)                     # tabla con una fila por adquisición
    mensual = crear_resumen_mensual(detalle, anio_inicio, anio_fin)               # resumen por mes
    anual = crear_resumen_anual(mensual)                                          # resumen por año
    matriz = crear_matriz_mensual(mensual)                                        # matriz de años por meses
    # carpeta de salida (por defecto, junto al cubo)
    destino = Path(carpeta_salida) if carpeta_salida else ruta.parent / "INVENTARIO_2016_2024"
    archivos = exportar_inventario(detalle, mensual, anual, matriz, destino)      # guarda los cuatro CSV
    return {"cubo": ruta, "detalle": detalle, "mensual": mensual,                 # devuelve el cubo, las cuatro tablas
            "anual": anual, "matriz": matriz, "archivos": archivos}               # y las rutas de los archivos


# ------------------------------------------------------------
# Exportación a Excel: libro XLSX con las cuatro tablas.
# Usa solo la biblioteca estándar para escribir el archivo;
# no requiere dependencias adicionales ni altera el HDF5.
# ------------------------------------------------------------
# Genera las cuatro hojas de Excel con el exportador propio del módulo.
def exportar_inventario_excel(detalle, mensual, anual, matriz, carpeta_salida,
                             nombre="Inventario_ALOS2_2016_2024.xlsx"):           # (nombre del archivo de Excel)
    """Crea un Excel con cuatro hojas: Adquisiciones, Mensual, Anual y Matriz.

    Usa el inventario ya calculado (no vuelve a leer el cubo). Incluye
    filtros en los encabezados, primera fila inmovilizada y fechas de Excel
    para poder ordenar y filtrar las adquisiciones por día.
    """
    import datetime as dt                                                         # fechas, para convertirlas al número de día de Excel
    import math                                                                   # para saber si un número es finito
    import re                                                                     # expresiones regulares, para limpiar textos
    from xml.etree import ElementTree as ET                                       # construcción de los archivos XML del libro
    from zipfile import ZipFile, ZIP_DEFLATED                                     # un archivo .xlsx es un ZIP con varios XML dentro

    destino = Path(carpeta_salida).expanduser()                                   # carpeta de salida
    destino.mkdir(parents=True, exist_ok=True)                                    # se crea si no existe
    ruta = destino / nombre                                                       # ruta del archivo de Excel
    tablas = [                                                                    # las cuatro hojas del libro:
        ("Adquisiciones", detalle.reset_index(drop=True)),                        # una fila por adquisición,
        ("Mensual", mensual.reset_index(drop=True)),                              # resumen por mes,
        ("Anual", anual.reset_index(drop=True)),                                  # resumen por año
        ("Matriz", matriz.reset_index()),                                         # y matriz de años por meses
    ]                                                                             # fin de la lista
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"              # espacio de nombres de las hojas de cálculo
    # espacio de nombres de las relaciones del documento
    rel_ns = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    pkg_rel_ns = "http://schemas.openxmlformats.org/package/2006/relationships"   # espacio de nombres de las relaciones del paquete
    types_ns = "http://schemas.openxmlformats.org/package/2006/content-types"     # espacio de nombres de los tipos de contenido
    ET.register_namespace("", ns)                                                 # se usa sin prefijo en el XML

    def letra_columna(n):                                                         # letra de la columna de Excel para un número (1 = A, 27 = AA)
        """Letra de la columna de Excel que corresponde a un número (1 = A, 27 = AA)."""
        texto = ""                                                                # empieza vacío
        while n:                                                                  # mientras quede número:
            n, resto = divmod(n - 1, 26)                                          # cociente y resto de dividir por 26
            texto = chr(65 + resto) + texto                                       # la letra del resto va adelante
        return texto                                                              # devuelve las letras

    def texto_seguro(valor):                                                      # deja un texto apto para XML
        """Texto apto para XML: sin caracteres de control y con 32.767 caracteres como máximo."""
        # Elimina caracteres prohibidos en XML 1.0.
        return re.sub(r"[\x00-\x08\x0B\x0C\x0E-\x1F]", "", str(valor))[:32767]

    def valor_excel(valor, columna):                                              # convierte un valor al tipo y al texto que entiende Excel
        """Convierte un valor al tipo y al texto con que Excel lo guarda.

        Devuelve una pareja (tipo, valor): "n" para números y fechas (las fechas como número de
        días desde el 30 de diciembre de 1899), "b" para verdadero o falso, "inlineStr" para texto,
        y (None, None) cuando la celda queda vacía.
        """
        if valor is None or valor is pd.NA or valor is pd.NaT:                    # si no hay valor,
            return None, None                                                     # la celda queda vacía
        if isinstance(valor, np.generic):                                         # si es un número de numpy,
            valor = valor.item()                                                  # se pasa a número de Python
        if isinstance(valor, float) and not math.isfinite(valor):                 # si es infinito o NaN,
            return None, None                                                     # la celda queda vacía
        if isinstance(valor, (dt.datetime, dt.date)):                             # si es una fecha:
            fecha = valor.date() if isinstance(valor, dt.datetime) else valor     # se toma solo el día
            return "n", (fecha - dt.date(1899, 12, 30)).days                      # y se devuelve como número de días desde el 30 de diciembre de 1899 (así guarda Excel las fechas)
        if columna == "fecha" and isinstance(valor, str):                         # si es la columna de fecha y viene como texto,
            try:                                                                  # intenta
                fecha = dt.date.fromisoformat(valor[:10])                         # leerla como fecha
                return "n", (fecha - dt.date(1899, 12, 30)).days                  # y devolver su número de día de Excel
            except ValueError:                                                    # si no es una fecha válida,
                pass                                                              # sigue como texto
        if isinstance(valor, (bool, np.bool_)):                                   # si es verdadero o falso,
            return "b", "1" if valor else "0"                                     # se devuelve como 1 o 0
        if isinstance(valor, (int, float)) and not isinstance(valor, bool):       # si es un número,
            return "n", str(valor)                                                # se devuelve como número
        return "inlineStr", texto_seguro(valor)                                   # en los demás casos, como texto

    def xml_hoja(tabla):                                                          # arma el XML de una hoja a partir de una tabla
        """Arma el XML de una hoja de Excel a partir de una tabla.

        Recibe un pandas.DataFrame y devuelve los bytes del XML de la hoja, con la primera fila
        inmovilizada y los anchos de las columnas.
        """
        raiz_hoja = ET.Element(f"{{{ns}}}worksheet")                              # elemento raíz de la hoja
        vistas = ET.SubElement(raiz_hoja, f"{{{ns}}}sheetViews")                  # vistas de la hoja
        # una vista sin líneas de cuadrícula,
        vista = ET.SubElement(vistas, f"{{{ns}}}sheetView", workbookViewId="0", showGridLines="0")
        # con la primera fila inmovilizada
        ET.SubElement(vista, f"{{{ns}}}pane", ySplit="1", topLeftCell="A2", activePane="bottomLeft", state="frozen")
        # y la celda A2 seleccionada
        ET.SubElement(vista, f"{{{ns}}}selection", pane="bottomLeft", activeCell="A2", sqref="A2")
        # alto de las filas
        ET.SubElement(raiz_hoja, f"{{{ns}}}sheetFormatPr", defaultRowHeight="18")
        columnas = ET.SubElement(raiz_hoja, f"{{{ns}}}cols")                      # anchos de las columnas
        lista_columnas = [str(c) for c in tabla.columns]                          # nombres de las columnas
        for j, nombre_col in enumerate(lista_columnas, start=1):                  # para cada columna:
            # Ancho acotado para mantener el Excel fácil de navegar.
            muestra = tabla.iloc[:min(len(tabla), 70), j-1].tolist()
            # largo máximo entre el nombre y los valores de la muestra
            maxlen = max([len(nombre_col)] + [len(str(v)) for v in muestra if v is not None])
            ancho = min(46, max(12, maxlen + 2))                                  # ancho entre 12 y 46 caracteres
            if nombre_col in ("fecha", "anio_mes"):                               # si es la fecha o el año y mes,
                ancho = 15                                                        # ancho fijo de 15
            # se guarda el ancho de la columna
            ET.SubElement(columnas, f"{{{ns}}}col", min=str(j), max=str(j), width=str(ancho), customWidth="1")
        data = ET.SubElement(raiz_hoja, f"{{{ns}}}sheetData")                     # datos de la hoja
        # fila de encabezados, más alta
        fila_cab = ET.SubElement(data, f"{{{ns}}}row", r="1", ht="30", customHeight="1")
        for j, nombre_col in enumerate(lista_columnas, start=1):                  # para cada columna,
            # una celda de encabezado con su estilo
            cell = ET.SubElement(fila_cab, f"{{{ns}}}c", r=f"{letra_columna(j)}1", s="1", t="inlineStr")
            # y el nombre de la columna como texto
            ET.SubElement(ET.SubElement(cell, f"{{{ns}}}is"), f"{{{ns}}}t").text = texto_seguro(nombre_col)
        # para cada fila de la tabla (desde la fila 2 de Excel):
        for i, valores in enumerate(tabla.itertuples(index=False, name=None), start=2):
            fila = ET.SubElement(data, f"{{{ns}}}row", r=str(i))                  # se crea la fila
            # para cada valor de la fila:
            for j, (nombre_col, v) in enumerate(zip(lista_columnas, valores), start=1):
                tipo, valor = valor_excel(v, nombre_col)                          # tipo y valor que entiende Excel
                if tipo is None:                                                  # si no hay valor,
                    continue                                                      # no se crea la celda
                es_fecha = nombre_col == "fecha" and tipo == "n"                  # ¿es una fecha?
                # ¿es un porcentaje de cobertura?
                es_pct = "cobertura_" in nombre_col and "_pct" in nombre_col and tipo == "n"
                if es_fecha:                                                      # si es fecha,
                    estilo = "4" if i % 2 == 0 else "3"                           # estilo de fecha (las filas pares van con fondo)
                elif es_pct:                                                      # si es porcentaje,
                    estilo = "6" if i % 2 == 0 else "5"                           # estilo de porcentaje
                else:                                                             # en los demás casos,
                    estilo = "2" if i % 2 == 0 else "0"                           # estilo normal
                # se crea la celda con su referencia (por ejemplo B5), su estilo y su tipo
                celda = ET.SubElement(fila, f"{{{ns}}}c", r=f"{letra_columna(j)}{i}", s=estilo, t=tipo)
                if tipo == "inlineStr":                                           # si es texto,
                    # el texto va dentro de la celda
                    ET.SubElement(ET.SubElement(celda, f"{{{ns}}}is"), f"{{{ns}}}t").text = valor
                else:                                                             # si es número,
                    ET.SubElement(celda, f"{{{ns}}}v").text = str(valor)          # va como valor
        if len(lista_columnas):                                                   # si la hoja tiene columnas,
            ET.SubElement(raiz_hoja, f"{{{ns}}}autoFilter",                       # se activa el filtro
                          # en toda la tabla
                          ref=f"A1:{letra_columna(len(lista_columnas))}{len(tabla)+1}")
        return ET.tostring(raiz_hoja, encoding="utf-8", xml_declaration=True)     # devuelve el XML de la hoja

    # Libro y relaciones OOXML.
    workbook = ET.Element(f"{{{ns}}}workbook")
    sheets = ET.SubElement(workbook, f"{{{ns}}}sheets")                           # lista de las hojas del libro
    for numero, (nombre_hoja, _) in enumerate(tablas, start=1):                   # para cada hoja,
        ET.SubElement(sheets, f"{{{ns}}}sheet", {"name": nombre_hoja,             # se registra con su nombre,
                     "sheetId": str(numero), f"{{{rel_ns}}}id": f"rId{numero}"})  # su número y su relación
    rels = ET.Element(f"{{{pkg_rel_ns}}}Relationships")                           # relaciones del libro
    for numero in range(1, len(tablas) + 1):                                      # para cada hoja,
        ET.SubElement(rels, f"{{{pkg_rel_ns}}}Relationship", Id=f"rId{numero}",   # una relación
                      # hacia su archivo XML
                      Type=f"{rel_ns}/worksheet", Target=f"worksheets/sheet{numero}.xml")
    # y una relación más
    ET.SubElement(rels, f"{{{pkg_rel_ns}}}Relationship", Id=f"rId{len(tablas)+1}",
                  Type=f"{rel_ns}/styles", Target="styles.xml")                   # hacia los estilos
    root_rels = ET.Element(f"{{{pkg_rel_ns}}}Relationships")                      # relaciones del paquete
    ET.SubElement(root_rels, f"{{{pkg_rel_ns}}}Relationship", Id="rId1",          # una sola:
                  Type=f"{rel_ns}/officeDocument", Target="xl/workbook.xml")      # hacia el libro
    types = ET.Element(f"{{{types_ns}}}Types")                                    # tipos de contenido del paquete
    ET.SubElement(types, f"{{{types_ns}}}Default", Extension="rels",              # las relaciones
                  # son XML de relaciones
                  ContentType="application/vnd.openxmlformats-package.relationships+xml")
    # los XML son XML
    ET.SubElement(types, f"{{{types_ns}}}Default", Extension="xml", ContentType="application/xml")
    ET.SubElement(types, f"{{{types_ns}}}Override", PartName="/xl/workbook.xml",  # el libro
                  # es un libro de hoja de cálculo
                  ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml")
    ET.SubElement(types, f"{{{types_ns}}}Override", PartName="/xl/styles.xml",    # los estilos
                  # son estilos de hoja de cálculo
                  ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml")
    for numero in range(1, len(tablas)+1):                                        # para cada hoja,
        # se declara su archivo
        ET.SubElement(types, f"{{{types_ns}}}Override", PartName=f"/xl/worksheets/sheet{numero}.xml",
                      # como hoja de cálculo
                      ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml")

    # estilos del libro: formatos de fecha y de porcentaje, fuente del encabezado, fondo de las filas y los 7 estilos de celda
    estilos = f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="{ns}">
  <numFmts count="2"><numFmt numFmtId="164" formatCode="yyyy-mm-dd"/><numFmt numFmtId="165" formatCode="0.00&quot;%&quot;"/></numFmts>
  <fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><color rgb="FFFFFFFF"/><name val="Calibri"/></font></fonts>
  <fills count="4"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill><fill><patternFill patternType="solid"><fgColor rgb="FF24486A"/><bgColor indexed="64"/></patternFill></fill><fill><patternFill patternType="solid"><fgColor rgb="FFF1F5F9"/><bgColor indexed="64"/></patternFill></fill></fills>
  <borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>
  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
  <cellXfs count="7">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFill="1" applyFont="1"><alignment vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="0" fillId="3" borderId="0" xfId="0" applyFill="1"/>
    <xf numFmtId="164" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
    <xf numFmtId="164" fontId="0" fillId="3" borderId="0" xfId="0" applyFill="1" applyNumberFormat="1"/>
    <xf numFmtId="165" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
    <xf numFmtId="165" fontId="0" fillId="3" borderId="0" xfId="0" applyFill="1" applyNumberFormat="1"/>
  </cellXfs>
  <cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>''' 
    def serializar(obj):                                                          # convierte un elemento XML en bytes
        """Convierte un elemento XML en bytes, con la declaración de XML al inicio."""
        return ET.tostring(obj, encoding="utf-8", xml_declaration=True)           # con la declaración de XML al inicio

    # Guardar el archivo Excel con el formato OOXML estándar.
    with ZipFile(ruta, "w", compression=ZIP_DEFLATED) as archivo:
        archivo.writestr("[Content_Types].xml", serializar(types))                # tipos de contenido
        archivo.writestr("_rels/.rels", serializar(root_rels))                    # relaciones del paquete
        archivo.writestr("xl/workbook.xml", serializar(workbook))                 # el libro
        archivo.writestr("xl/_rels/workbook.xml.rels", serializar(rels))          # relaciones del libro
        archivo.writestr("xl/styles.xml", estilos.encode("utf-8"))                # estilos
        for numero, (_, tabla) in enumerate(tablas, start=1):                     # para cada hoja,
            # su XML
            archivo.writestr(f"xl/worksheets/sheet{numero}.xml", xml_hoja(tabla))
    return ruta                                                                   # devuelve la ruta del archivo de Excel

# =========================
# 01.C · Selección 2016 a 2024 de adquisiciones con HH/HV
# =========================
# Funciones de la selección de HH y HV, incorporadas sin cambiar los criterios.
# Se añaden comentarios sobre el objetivo de cada función.

"""Extrae de un HDF5 ALOS-2 las adquisiciones completas con HH y HV disponibles.

Diseñado para el archivo de 01_Cubo_Completo_ALOS2_PALSAR2_Lineal_Guaviare.ipynb.
No usa GEE ni reprocesa las bandas. No impone cobertura mínima.
Se conservan la malla original, las bandas existentes y los metadatos por adquisición.
"""

from datetime import datetime, timezone                                           # fechas con zona horaria (UTC)
from pathlib import Path                                                          # rutas de archivos y carpetas
import os                                                                         # variables de entorno y reemplazo de archivos

import h5py                                                                       # archivos HDF5
import numpy as np                                                                # arreglos numéricos
import pandas as pd                                                               # tablas y fechas

NOMBRE_ORIGEN = "ALOS2_PALSAR2_todas_adquisiciones_gamma_lineal.h5"               # nombre del cubo completo
NOMBRE_SALIDA = "ALOS2_2016_2024_adquisiciones_HH_HV.h5"                          # nombre por defecto del cubo derivado
BANDAS_ORIGEN = ("HH", "HV", "HH_HV", "VV", "VH", "LIN_deg")                      # bandas del cubo completo


# Convierte cadenas de h5py a texto estándar de Python.
def decodificar(valor):
    """Pasa a texto un valor leído del HDF5 (los bytes se decodifican como UTF-8)."""
    if isinstance(valor, (bytes, np.bytes_)):                                     # si viene como bytes,
        return valor.decode("utf-8", errors="replace")                            # se decodifica
    return str(valor)                                                             # si no, se convierte a texto


def localizar_original(ruta=None):                                                # busca el cubo completo: primero la ruta indicada, después las carpetas habituales
    """Busca el cubo en la carpeta habitual del proyecto; admite ruta explícita."""
    if ruta is not None:                                                          # si se indicó una ruta:
        p = Path(ruta).expanduser()                                               # ruta completa
        if not p.is_file():                                                       # si el archivo no existe,
            raise FileNotFoundError(f"No existe el cubo original: {p}")           # se detiene con un mensaje
        return p.resolve()                                                        # devuelve la ruta
    candidatos = []                                                               # carpetas donde se busca
    if os.getenv("CUBOS_ROOT"):                                                   # si existe la variable de entorno CUBOS_ROOT,
        candidatos.append(Path(os.environ["CUBOS_ROOT"]))                         # se busca primero ahí
    # y además en la carpeta de trabajo original, en la carpeta actual y en las de arriba
    candidatos.extend([Path("/workspace/TABAJO_FINAL"), Path.cwd(), *Path.cwd().parents])
    for base in candidatos:                                                       # para cada carpeta,
        # se prueba dentro de CUBOS_ALOS2_COMPLETO y en la carpeta misma
        for p in (base / "CUBOS_ALOS2_COMPLETO" / NOMBRE_ORIGEN, base / NOMBRE_ORIGEN):
            if p.is_file():                                                       # si el archivo existe,
                return p.resolve()                                                # devuelve su ruta
    raise FileNotFoundError(                                                      # si no aparece en ninguna,
        "No se encontró el cubo original. Define RUTA_ORIGINAL en el notebook."   # se detiene con un mensaje
    )                                                                             # fin del mensaje


# Revisa forma temporal/espacial y presencia de HH, HV y máscara del AOI.
def _validar_origen(f):
    """Comprueba que el cubo completo tenga la estructura esperada.

    Recibe el archivo HDF5 abierto y revisa que existan HH, HV, fecha y AOI_mask, y que las
    bandas, la máscara y las fechas tengan tamaños compatibles. Devuelve el número de
    adquisiciones, el alto y el ancho; si algo no coincide, se detiene con un mensaje.
    """
    # Asegurar que los datasets obligatorios estén presentes.
    for nombre in ("HH", "HV", "fecha", "AOI_mask"):
        if nombre not in f:                                                       # si al cubo le falta ese dato,
            raise KeyError(f"Falta {nombre!r} en el cubo original")               # se detiene con un mensaje
    if len(f["HH"].shape) != 3 or f["HV"].shape != f["HH"].shape:                 # si HH no tiene tres dimensiones o HV no tiene el mismo tamaño,
        # se detiene con un mensaje
        raise ValueError("HH y HV deben tener dimensiones (adquisición, fila, columna) iguales")
    n, alto, ancho = f["HH"].shape                                                # número de fechas, alto y ancho
    if f["AOI_mask"].shape != (alto, ancho) or not np.any(f["AOI_mask"][:]):      # si la máscara del área no tiene ese tamaño o está vacía,
        raise ValueError("AOI_mask incompatible o vacía")                         # se detiene con un mensaje
    if len(f["fecha"]) != n:                                                      # si no hay una fecha por capa,
        raise ValueError("El número de fechas no coincide con HH y HV")           # se detiene con un mensaje
    for b in BANDAS_ORIGEN:                                                       # para cada banda del cubo,
        if b in f and f[b].shape != (n, alto, ancho):                             # si existe y no tiene el mismo tamaño que HH,
            # se detiene con un mensaje
            raise ValueError(f"La banda {b} no coincide con las dimensiones de HH")
    return n, alto, ancho                                                         # devuelve el número de fechas, el alto y el ancho


# Cuenta píxeles válidos simultáneamente en HH y HV por bloques.
def _contar_pixeles(f, i, mask, alto, bloque_filas):
    """Recuento de píxeles positivos y co-válidos; alternativa a n_pix_validos."""
    hh_n = hv_n = comun = 0                                                       # contadores en 0: HH, HV y los dos a la vez
    # Evitar leer toda la imagen en RAM para contar píxeles válidos.
    for y in range(0, alto, bloque_filas):
        fin = min(y + bloque_filas, alto)                                         # última fila del bloque
        m = mask[y:fin]                                                           # máscara del área en el bloque
        hh = f["HH"][i, y:fin]                                                    # HH del bloque
        hv = f["HV"][i, y:fin]                                                    # HV del bloque
        # Exigir datos finitos y potencias positivas dentro del AOI.
        ok_hh = m & np.isfinite(hh) & (hh > 0)
        # Aplicar el mismo criterio de validez en HV.
        ok_hv = m & np.isfinite(hv) & (hv > 0)
        hh_n += int(ok_hh.sum())                                                  # suma los píxeles válidos de HH
        hv_n += int(ok_hv.sum())                                                  # suma los píxeles válidos de HV
        # El solape es la intersección de HH y HV: no es la unión.
        comun += int((ok_hh & ok_hv).sum())
    return hh_n, hv_n, comun                                                      # devuelve los tres conteos


# Selecciona fechas de 2016-2024: descarga completa y solape HH/HV > 0.
def inventariar_hh_hv(ruta_original, anio_inicial=2016, anio_final=2024,
                      bloque_filas=256):                                          # (número de filas que se leen cada vez)
    """Selecciona toda adquisición completa con al menos un píxel común HH/HV.

    No exige 80 %, ni otra cobertura mínima. Excluye fechas sin píxeles
    simultáneamente válidos en HH y HV, y descargas incompletas.
    """
    if anio_inicial > anio_final or bloque_filas < 1:                             # si los años o el tamaño del bloque no tienen sentido,
        raise ValueError("Años o bloque_filas inválidos")                         # se detiene con un mensaje
    filas = []                                                                    # una fila por adquisición
    with h5py.File(ruta_original, "r") as f:                                      # abre el cubo completo solo para leer
        n, alto, _ = _validar_origen(f)                                           # comprueba la estructura y toma el número de fechas y el alto
        mask = np.asarray(f["AOI_mask"][:], dtype=bool)                           # máscara del área de estudio
        area_n = int(mask.sum())                                                  # número de píxeles del área
        # fechas del cubo
        fechas = pd.to_datetime([decodificar(s) for s in f["fecha"][:]], errors="coerce")
        if fechas.isna().any():                                                   # si alguna fecha no se pudo leer,
            raise ValueError("El cubo contiene fechas inválidas")                 # se detiene con un mensaje
        metadatos = {                                                             # datos de cada fecha:
            # sus valores como texto (vacíos si el cubo no los tiene),
            campo: [decodificar(x) for x in f[campo][:]] if campo in f else [""] * n
            # para la trayectoria, la dirección, el estado, las polarizaciones y la clave
            for campo in ("trayectoria", "direccion", "estado", "polarizaciones", "clave")
        }                                                                         # fin de los datos
        cuentas = f["n_pix_validos"] if "n_pix_validos" in f else None            # conteos de píxeles válidos guardados en el cubo, si existen
        # Evaluar cada adquisición que cae en el intervalo seleccionado.
        for i, fecha in enumerate(fechas):
            if fecha.year < anio_inicial or fecha.year > anio_final:              # si la fecha queda fuera de los años pedidos,
                continue                                                          # se salta
            estado = metadatos["estado"][i].strip().upper()                       # estado de la fecha, en mayúsculas
            # Excluir capas de una adquisición cuya descarga no terminó.
            completo = bool(np.all(f["tile_ok"][i] == 1)) if "tile_ok" in f else (
                estado not in ("PARCIAL", "PENDIENTE", "DESCARGA_INCOMPLETA")     # si el cubo no trae los bloques, se decide por el estado
            )                                                                     # fin de la condición
            # La ausencia de HH o HV con 0 pixeles válidos hace inútil esa adquisición.
            # El tercer conteo, cuando existe, corresponde a HH/HV y verifica el solape.
            # Priorizar los conteos de metadatos creados al construir el cubo completo.
            if cuentas is not None and cuentas.ndim == 2 and cuentas.shape[1] >= 3:
                hh_n, hv_n, comun = map(int, cuentas[i, :3])                      # píxeles con HH, con HV y con los dos, tomados de los conteos guardados
            else:                                                                 # si el cubo no trae los conteos,
                # se cuentan leyendo las bandas por bloques
                hh_n, hv_n, comun = _contar_pixeles(f, i, mask, alto, bloque_filas)
            # Excluir descargas incompletas aunque haya algunos píxeles descargados.
            if not completo:
                motivo = "DESCARGA_INCOMPLETA"                                    # la descarga no terminó
            elif hh_n <= 0 or hv_n <= 0:                                          # si no hay píxeles con HH o con HV,
                motivo = "FALTA_HH_O_HV_VALIDO"                                   # falta una de las dos polarizaciones
            # No guardar fechas sin ningún píxel válido simultáneo en HH y HV.
            elif comun <= 0:
                motivo = "SIN_PIXELES_COMUNES"                                    # no hay píxeles con las dos a la vez
            else:                                                                 # en los demás casos,
                motivo = "SELECCIONADA"                                           # la fecha entra al cubo
            filas.append({                                                        # fila de la adquisición:
                "indice_origen": i,                                               # posición en el cubo completo,
                "fecha": fecha.strftime("%Y-%m-%d"),                              # fecha,
                "trayectoria": metadatos["trayectoria"][i],                       # trayectoria,
                "direccion": metadatos["direccion"][i],                           # dirección de la pasada,
                "polarizaciones_catalogo": metadatos["polarizaciones"][i],        # polarizaciones del catálogo,
                "clave": metadatos["clave"][i],                                   # clave de la adquisición,
                "estado_origen": metadatos["estado"][i],                          # estado en el cubo completo,
                "descarga_completa": completo,                                    # si la descarga terminó,
                "pixeles_HH": hh_n,                                               # píxeles con HH,
                "pixeles_HV": hv_n,                                               # píxeles con HV,
                "pixeles_comunes_HH_HV": comun,                                   # píxeles con HH y HV a la vez,
                "cobertura_comun_pct": round(100.0 * comun / area_n, 4),          # porcentaje del área con HH y HV,
                "seleccionada": motivo == "SELECCIONADA",                         # si la fecha entra o no
                "motivo": motivo,                                                 # y el motivo
            })                                                                    # fin de la fila
    if not filas:                                                                 # si no hay ninguna adquisición en esos años,
        # se detiene con un mensaje
        raise ValueError(f"No hay adquisiciones entre {anio_inicial} y {anio_final} en el origen")
    # devuelve la tabla ordenada por fecha
    return pd.DataFrame(filas).sort_values(["fecha", "indice_origen"]).reset_index(drop=True)


# Copia cada dataset y solo los índices elegidos; mantiene compresión y atributos.
def _subconjunto_de_dataset(origen, salida, nombre, indices, n_total, bloque_filas):
    """Copia un dato del cubo completo al cubo nuevo, solo con las adquisiciones elegidas.

    origen y salida son los archivos HDF5 abiertos, nombre es el dato, indices son las
    posiciones de las adquisiciones elegidas y n_total el número de adquisiciones del original.
    La máscara del área y los datos sin eje de fechas se copian completos; las bandas se copian
    por bloques de bloque_filas filas, con los mismos bloques, compresión y atributos.
    """
    ds = origen[nombre]                                                           # el dato en el cubo completo
    if not isinstance(ds, h5py.Dataset):                                          # si no es un arreglo (es un grupo),
        # El HDF5 del notebook original tiene datasets en la raíz, no grupos.
        raise TypeError(f"El elemento inesperado {nombre} no es un dataset")
    if nombre == "AOI_mask" or ds.ndim == 0:                                      # si es la máscara del área o un valor suelto,
        origen.copy(ds, salida, name=nombre)                                      # se copia completo
        return                                                                    # y termina
    if ds.shape[0] != n_total:                                                    # si no tiene una fila por fecha,
        # Matrices constantes o metadatos sin eje temporal: copia íntegra.
        origen.copy(ds, salida, name=nombre)
        return                                                                    # y termina
    forma = (len(indices),) + ds.shape[1:]                                        # tamaño del dato nuevo: solo las fechas elegidas
    kwargs = {"shape": forma, "dtype": ds.dtype}                                  # se crea con el mismo tipo de dato
    if ds.chunks is not None:                                                     # si el original está guardado por bloques,
        kwargs["chunks"] = (min(ds.chunks[0], len(indices)),) + ds.chunks[1:]     # se usan los mismos bloques (sin pasar del número de fechas)
    if ds.compression is not None:                                                # si está comprimido,
        kwargs["compression"] = ds.compression                                    # se usa la misma compresión
        kwargs["compression_opts"] = ds.compression_opts                          # con el mismo nivel
    if ds.shuffle:                                                                # si usa el reordenamiento de bytes,
        kwargs["shuffle"] = True                                                  # también
    if ds.fletcher32:                                                             # si usa suma de comprobación,
        kwargs["fletcher32"] = True                                               # también
    if ds.fillvalue is not None:                                                  # si tiene un valor de relleno,
        kwargs["fillvalue"] = ds.fillvalue                                        # el mismo
    nuevo = salida.create_dataset(nombre, **kwargs)                               # crea el dato en el cubo nuevo
    for k, v in ds.attrs.items():                                                 # para cada atributo del original,
        nuevo.attrs[k] = v                                                        # se copia
    if ds.ndim == 3 and nombre in BANDAS_ORIGEN:                                  # si es una banda (tres dimensiones):
        for j, idx in enumerate(indices):                                         # para cada fecha elegida,
            for y in range(0, ds.shape[1], bloque_filas):                         # se copia por bloques de filas, para no llenar la memoria:
                yf = min(y + bloque_filas, ds.shape[1])                           # última fila del bloque
                nuevo[j, y:yf, :] = ds[int(idx), y:yf, :]                         # se copia el bloque tal cual
            if j == 0 or (j + 1) % 25 == 0 or j + 1 == len(indices):              # en la primera fecha, cada 25 y en la última,
                print(f"    {nombre}: {j+1}/{len(indices)}")                      # se avisa el avance
    else:                                                                         # si es un dato por fecha (una dimensión):
        for j, idx in enumerate(indices):                                         # para cada fecha elegida,
            nuevo[j] = ds[int(idx)]                                               # se copia su valor


# Escribe una copia separada del original y dos CSV de selección, sin reprocesar SAR.
def crear_cubo_hh_hv(ruta_original=None, carpeta_salida=None,
                     anio_inicial=2016, anio_final=2024, bloque_filas=256,        # (años, filas por bloque,
                     sobrescribir=False, nombre_salida="ALOS2_2016_2024.h5"):     # si se reemplaza el archivo y nombre de salida)
    """Crea un HDF5 independiente de adquisiciones completas con HH y HV.

    Copia fielmente los datos ya procesados, sin promediar fechas, sin umbral
    espacial y sin alterar el archivo original. Escribe también CSVs de control.
    """
    origen = localizar_original(ruta_original)                                    # ubica el cubo completo
    salida_dir = (Path(carpeta_salida).expanduser().resolve() if carpeta_salida   # carpeta de salida: la indicada
                  else origen.parent.parent / "CUBOS_ALOS2_2016_2024_HH_HV")      # o, si no se indica, una carpeta junto a la del cubo completo
    salida_dir.mkdir(parents=True, exist_ok=True)                                 # se crea si no existe
    salida_h5 = salida_dir / nombre_salida                                        # ruta del cubo final
    csv_inventario = salida_dir / "inventario_seleccion_HH_HV_2016_2024.csv"      # tabla de todas las fechas, con el motivo de cada una
    # tabla de las fechas que entran
    csv_elegidas = salida_dir / "adquisiciones_seleccionadas_HH_HV_2016_2024.csv"
    if salida_h5.resolve() == origen:                                             # si la salida es el mismo archivo del cubo completo,
        raise ValueError("El archivo de salida coincide con el HDF5 original")    # se detiene: no se puede escribir sobre el original
    # Reutilizar el cubo derivado anterior en vez de duplicar procesamiento.
    if salida_h5.exists() and not sobrescribir:
        with h5py.File(salida_h5, "r") as f:                                      # abre el cubo que ya existe
            # de cuál cubo completo salió
            orig_registrado = decodificar(f.attrs.get("archivo_origen_absoluto", ""))
            # y de qué años es
            rango = (int(f.attrs.get("anio_inicial", -1)), int(f.attrs.get("anio_final", -1)))
        # si salió de otro cubo o es de otros años,
        if orig_registrado != str(origen) or rango != (anio_inicial, anio_final):
            # se detiene con un mensaje
            raise ValueError("El cubo de salida existe con otro origen o periodo; usa sobrescribir=True")
        if origen.stat().st_mtime > salida_h5.stat().st_mtime:                    # si el cubo completo es más nuevo que el derivado,
            # se detiene con un mensaje
            raise ValueError("El origen es más reciente; utiliza sobrescribir=True para actualizar")
        if not csv_inventario.exists() or not csv_elegidas.exists():              # si faltan los CSV,
            # se detiene con un mensaje
            raise FileNotFoundError("Faltan CSV de salida; utiliza sobrescribir=True")
        # avisa que se reutiliza
        print("El cubo seleccionado ya existe. Se reutiliza sin volver a copiar.")
        inv = pd.read_csv(csv_inventario)                                         # lee la tabla de fechas
        return {"cubo": salida_h5, "inventario": inv,                             # devuelve el cubo, la tabla,
                "seleccionadas": inv.loc[inv.seleccionada == True].copy(),        # las fechas que entran
                # y las rutas de los CSV
                "csv_inventario": csv_inventario, "csv_seleccionadas": csv_elegidas}

    # Construir selección trazable, incluida causa de exclusión.
    inventario = inventariar_hh_hv(origen, anio_inicial, anio_final, bloque_filas)
    seleccionadas = inventario.loc[inventario["seleccionada"]].copy()             # fechas que entran al cubo
    if seleccionadas.empty:                                                       # si no entra ninguna,
        inventario.to_csv(csv_inventario, index=False, encoding="utf-8-sig")      # se guarda la tabla para revisarla
        # y se detiene con un mensaje
        raise ValueError("No se encontraron adquisiciones completas con HH y HV válidos")
    # Conservar índices del HDF5 completo para comprobar procedencia.
    indices = seleccionadas["indice_origen"].to_numpy(dtype=np.int64)
    temporal = salida_h5.with_suffix(".h5.temporal")                              # archivo temporal mientras se copia
    if temporal.exists():                                                         # si quedó uno de una ejecución anterior,
        temporal.unlink()                                                         # se borra
    try:                                                                          # intenta:
        with h5py.File(origen, "r") as src, h5py.File(temporal, "w") as dst:      # abre el cubo completo para leer y el temporal para escribir
            n_total, _, _ = _validar_origen(src)                                  # comprueba la estructura y toma el número de fechas
            # Se copian atributos y todos los datasets originales; para los que
            # tienen eje de adquisiciones se copian únicamente las fechas elegidas.
            for k, v in src.attrs.items():
                dst.attrs[k] = v                                                  # se copia
            dst.attrs["tipo_cubo"] = "adquisiciones_HH_HV"                        # tipo de cubo
            # periodo
            dst.attrs["periodo_filtro"] = f"{anio_inicial}-01-01/{anio_final}-12-31"
            dst.attrs["anio_inicial"] = int(anio_inicial)                         # año inicial
            dst.attrs["anio_final"] = int(anio_final)                             # año final
            dst.attrs["archivo_origen_absoluto"] = str(origen)                    # ruta del cubo completo del que salió
            dst.attrs["archivo_origen_nombre"] = origen.name                      # nombre de ese archivo
            # fecha y hora de la copia (UTC)
            dst.attrs["fecha_derivacion_utc"] = datetime.now(timezone.utc).isoformat()
            dst.attrs["criterio_seleccion"] = (                                   # criterio de selección:
                # pasadas completas con píxeles comunes en HH y HV, sin umbral de cobertura
                "Adquisiciones completas con pixeles positivos comunes en HH y HV; sin umbral de cobertura"
            )                                                                     # fin del texto
            dst.attrs["cubo_por_fecha"] = True                                    # es un cubo por fecha de pasada
            dst.attrs["sin_composicion_temporal"] = True                          # sin composición en el tiempo
            # Copiar las bandas y los metadatos existentes sin transformación radiométrica.
            for nombre in src:
                print(f"  Copiando {nombre}")                                     # avisa cuál dato se copia
                # copia solo las fechas elegidas
                _subconjunto_de_dataset(src, dst, nombre, indices, n_total, bloque_filas)
            dst.create_dataset("indice_origen", data=indices.astype("int32"))     # posición de cada fecha en el cubo completo
            dst.create_dataset("cobertura_comun_HH_HV_pct", data=np.asarray(      # porcentaje del área con HH y HV de cada fecha,
                seleccionadas["cobertura_comun_pct"], dtype="float32"))           # como números decimales
        # Publicar el HDF5 final solo tras terminar de copiar todos los datasets.
        os.replace(temporal, salida_h5)
    finally:                                                                      # en todos los casos,
        if temporal.exists():                                                     # si quedó el temporal,
            temporal.unlink()                                                     # se borra

    inventario.to_csv(csv_inventario, index=False, encoding="utf-8-sig")          # guarda la tabla de todas las fechas
    seleccionadas.to_csv(csv_elegidas, index=False, encoding="utf-8-sig")         # guarda la tabla de las fechas que entran
    print(f"\nAdquisiciones examinadas: {len(inventario)}")                       # número de fechas examinadas
    print(f"Con HH y HV válidos: {len(seleccionadas)}")                           # número de fechas que entran
    print("Motivos:", inventario["motivo"].value_counts().to_dict())              # cuántas fechas hay por motivo
    print("Nuevo cubo:", salida_h5)                                               # ruta del cubo nuevo
    return {"cubo": salida_h5, "inventario": inventario,                          # devuelve el cubo, la tabla,
            "seleccionadas": seleccionadas,                                       # las fechas que entran
            "csv_inventario": csv_inventario, "csv_seleccionadas": csv_elegidas}  # y las rutas de los CSV

# =========================
# 01.D · Visor por adquisición (solo lectura)
# =========================
# Clase de visor original (incorporada aquí para no depender de otros .py).
# -*- coding: utf-8 -*-
"""Visor interactivo ipywidgets de HDF5 ALOS-2; lectura por capa (no cubo completo)."""

from pathlib import Path                                                          # rutas de archivos y carpetas
import html                                                                       # para escribir textos de forma segura en HTML

import h5py                                                                       # archivos HDF5
import matplotlib.pyplot as plt                                                   # gráficas
from matplotlib.ticker import FuncFormatter                                       # formato de los números de la barra de color
import numpy as np                                                                # arreglos numéricos
from IPython.display import clear_output, display                                 # mostrar y limpiar la salida del notebook


ETIQUETAS = {                                                                     # nombre de cada banda en el visor:
    'HH': 'HH · γ⁰ lineal',                                                       # HH en potencia lineal,
    'HV': 'HV · γ⁰ lineal',                                                       # HV en potencia lineal,
    'HH_HV': 'HH/HV · cociente lineal',                                           # cociente HH ÷ HV,
    'LIN_deg': 'LIN · ángulo de incidencia (°)',                                  # ángulo de incidencia en grados,
    'VV': 'VV · γ⁰ lineal',                                                       # VV en potencia lineal
    'VH': 'VH · γ⁰ lineal',                                                       # y VH en potencia lineal
}                                                                                 # fin de los nombres


# Abre solo las dos bandas o fechas que se visualizan, sin cargar 168 capas de una vez.
class VisorCubosALOS2:
    """Interfaz para explorar original, filtrado y quincenal desde un mismo notebook."""

    def __init__(self, rutas: dict[str, Path | str]):                             # recibe los cubos que se pueden ver (nombre y ruta)
        """Prepara el visor con los cubos que existen en el disco.

        rutas es un diccionario con el nombre y la ruta de cada cubo. Se detiene si falta
        ipywidgets o si ninguno de los archivos existe.
        """
        try:                                                                      # intenta
            import ipywidgets as widgets                                          # cargar los controles de Jupyter
        except ImportError as e:                                                  # si no están instalados,
            # se detiene con un mensaje que dice cómo instalarlos
            raise ImportError('Falta ipywidgets. En tu entorno Jupyter ejecuta: %pip install ipywidgets') from e
        self.w = widgets                                                          # guarda el módulo de los controles
        self.rutas = {nombre: Path(ruta).expanduser().resolve()                   # deja solo los cubos que existen,
                      for nombre, ruta in rutas.items() if Path(ruta).is_file()}  # con su ruta completa
        if not self.rutas:                                                        # si no hay ninguno,
            # se detiene con un mensaje
            raise FileNotFoundError('No hay archivos HDF5 disponibles para visualizar.')
        self._actualizando = False                                                # bandera para no redibujar mientras se cambian los controles
        self._cargar_metadatos(next(iter(self.rutas.values())))                   # lee los datos generales del primer cubo
        self._crear_controles()                                                   # crea los controles

    def _cargar_metadatos(self, ruta):                                            # lee los datos generales de un cubo
        """Lee del cubo los datos generales que usa el visor.

        Guarda en el objeto las bandas disponibles, el tamaño, las fechas y los datos de cada capa
        (trayectoria, dirección, estado y cobertura, entre otros), sin cargar las imágenes.
        """
        self.ruta_activa = Path(ruta)                                             # guarda cuál cubo está activo
        with h5py.File(self.ruta_activa, 'r') as f:                               # abre el cubo solo para leer
            self.bandas = [b for b in ETIQUETAS if b in f and f[b].ndim == 3]     # bandas que el visor reconoce y que el cubo tiene
            if not self.bandas:                                                   # si no hay ninguna,
                # se detiene con un mensaje
                raise ValueError(f'No hay bandas raster reconocidas en {self.ruta_activa}.')
            self.n, self.alto, self.ancho = f[self.bandas[0]].shape               # número de capas, alto y ancho
            self.fechas = [decodificar(x) for x in f['fecha'][:]]                 # fecha de cada capa
            if len(self.fechas) != self.n:                                        # si no hay una fecha por capa,
                # se detiene con un mensaje
                raise ValueError('El eje temporal no coincide con la forma de los rasters.')
            def obtener(nombre, defecto=''):                                      # lee un dato por capa; si el cubo no lo tiene, usa un valor por defecto
                """Lee del cubo un dato por capa como lista de textos; si no existe, repite el valor por defecto."""
                # (los valores se pasan a texto)
                return [decodificar(x) for x in f[nombre][:]] if nombre in f else [defecto]*self.n
            self.trayectorias = obtener('trayectoria')                            # trayectoria de cada capa
            self.direcciones = obtener('direccion')                               # dirección de cada capa
            self.estados = obtener('estado', 'SIN_ESTADO')                        # estado de cada capa
            self.fines = obtener('periodo_fin')                                   # fecha final del periodo, en los cubos por quincena
            # número de observaciones por capa, si el cubo lo tiene
            self.n_obs = list(np.asarray(f['n_obs'][:], dtype=int)) if 'n_obs' in f else None
            # máscara del área de estudio, si el cubo la tiene
            self.aoi = np.asarray(f['AOI_mask'][:], dtype=bool) if 'AOI_mask' in f else None
            # píxeles del área (o toda la malla si no hay máscara)
            n_area = int(self.aoi.sum()) if self.aoi is not None else self.alto*self.ancho
            if 'n_pix_validos' in f:                                              # si el cubo trae los conteos de píxeles válidos:
                c = np.asarray(f['n_pix_validos'][:])                             # se leen
                # Orden HDF5: HH, HV, HH_HV, VV, VH, LIN_deg.
                orden = ['HH', 'HV', 'HH_HV', 'VV', 'VH', 'LIN_deg']
                # porcentaje del área con dato en cada banda y capa (entre 0 y 100),
                self.coberturas = {b: np.clip(c[:, orden.index(b)]*100/max(n_area,1),0,100)
                                   # para las bandas que tienen conteo
                                   for b in self.bandas if orden.index(b)<c.shape[1]}
            else:                                                                 # si no trae los conteos,
                self.coberturas = {}                                              # no hay coberturas
            # capas completas: todos sus bloques bajados
            self.completos = (np.all(np.asarray(f['tile_ok'][:]) == 1, axis=(1,2))
                              if 'tile_ok' in f else np.array([                   # o, si el cubo no trae los bloques,
                                  # las que no están parciales ni pendientes
                                  x not in ('PARCIAL', 'PENDIENTE') for x in self.estados]))
            # transformación de la malla, si el cubo la tiene
            tr = np.asarray(f.attrs['transform_rasterio']) if 'transform_rasterio' in f.attrs else None
            self.crs = decodificar(f.attrs.get('crs', 'Sin SRC'))                 # sistema de coordenadas
            self.extent = None                                                    # límites del mapa (se calculan abajo)
            if tr is not None and len(tr)==6:                                     # si hay transformación de 6 números:
                a,b,c,d,e,ff = map(float,tr)                                      # tamaño del píxel, giro y esquina
                if abs(b)<1e-9 and abs(d)<1e-9:                                   # si la malla no está girada,
                    self.extent = (c, c+a*self.ancho, ff+e*self.alto, ff)         # límites: izquierda, derecha, abajo y arriba

    def _crear_controles(self):                                                   # crea los controles del visor
        """Crea los controles del visor (listas, botones y casillas) y el panel que los reúne."""
        w = self.w                                                                # módulo de los controles
        # lista para escoger el cubo,
        self.fuente = w.Dropdown(options=[(nombre, str(r)) for nombre,r in self.rutas.items()],
                                # con su etiqueta
                                description='Cubo:', style={'description_width':'initial'},
                                layout=w.Layout(width='min(100%, 780px)'))        # y su ancho
        # botones para escoger qué se compara: dos variables de una fecha
        self.modo = w.ToggleButtons(options=[('Dos variables · misma fecha','variables'),
                                              # o una variable en dos fechas,
                                              ('Una variable · dos fechas','fechas')],
                                     # empezando por dos variables,
                                     value='variables', description='Comparación:',
                                     style={'description_width':'initial'})       # con su etiqueta
        # lista para filtrar por año
        self.anio = w.Dropdown(description='Año:', layout=w.Layout(width='180px'))
        # lista para filtrar por trayectoria,
        self.orbita = w.Dropdown(description='Trayectoria:', layout=w.Layout(width='250px'),
                                style={'description_width':'initial'})            # con su etiqueta
        # casilla: solo capas con datos
        self.solo_datos = w.Checkbox(value=True, description='Solo con datos', indent=False)
        # casilla: solo capas completas
        self.solo_completos = w.Checkbox(value=True, description='Solo completos', indent=False)
        self.fecha1 = w.Dropdown(description='Fecha/periodo:',                    # lista de la primera fecha,
                                 style={'description_width':'initial'},           # con su etiqueta
                                 layout=w.Layout(width='min(100%, 870px)'))       # y su ancho
        self.fecha2 = w.Dropdown(description='Comparar con:',                     # lista de la segunda fecha,
                                 style={'description_width':'initial'},           # con su etiqueta
                                 layout=w.Layout(width='min(100%, 870px)'))       # y su ancho
        # botón para ir a la fecha anterior
        self.anterior = w.Button(description='◀ Anterior', layout=w.Layout(width='125px'))
        # botón para ir a la fecha siguiente
        self.siguiente = w.Button(description='Siguiente ▶', layout=w.Layout(width='125px'))
        # lista de la primera variable,
        self.b1 = w.Dropdown(description='Variable 1:', style={'description_width':'initial'},
                             layout=w.Layout(width='270px'))                      # con su ancho
        # lista de la segunda variable,
        self.b2 = w.Dropdown(description='Variable 2:', style={'description_width':'initial'},
                             layout=w.Layout(width='270px'))                      # con su ancho
        self.info = w.HTML()                                                      # texto con los datos de la capa
        self.salida = w.Output()                                                  # espacio donde se dibujan los mapas
        self.panel = w.VBox([                                                     # panel con todos los controles, de arriba hacia abajo:
            self.fuente, self.modo,                                               # cubo y tipo de comparación,
            # filtros en una fila
            w.HBox([self.anio, self.orbita, self.solo_datos, self.solo_completos],
                   layout=w.Layout(flex_flow='row wrap')),                        # (pasan a la línea siguiente si no caben),
            w.HBox([self.fecha1, self.anterior, self.siguiente],                  # primera fecha con los botones
                   layout=w.Layout(flex_flow='row wrap')),                        # (igual),
            self.fecha2,                                                          # segunda fecha,
            w.HBox([self.b1, self.b2], layout=w.Layout(flex_flow='row wrap')),    # las dos variables,
            self.info, self.salida                                                # los datos de la capa y los mapas
        ])                                                                        # fin del panel
        self.fuente.observe(self._cambiar_fuente, names='value')                  # si cambia el cubo, se leen sus datos
        self.modo.observe(self._dibujar, names='value')                           # si cambia el tipo de comparación, se redibuja
        for c in (self.anio, self.orbita, self.solo_datos, self.solo_completos):  # si cambia un filtro,
            c.observe(self._recargar_fechas, names='value')                       # se vuelve a armar la lista de fechas
        for c in (self.fecha1, self.fecha2, self.b1, self.b2):                    # si cambia una fecha o una variable,
            c.observe(self._dibujar, names='value')                               # se redibuja
        self.anterior.on_click(lambda _: self._mover(-1))                         # el botón anterior retrocede una fecha
        self.siguiente.on_click(lambda _: self._mover(+1))                        # el botón siguiente avanza una fecha
        self._actualizar_listas()                                                 # llena las listas por primera vez

    def _actualizar_listas(self):                                                 # llena las listas de años, trayectorias y variables
        """Llena las listas de años, trayectorias y variables con lo que tiene el cubo activo y vuelve a armar las fechas."""
        self._actualizando = True                                                 # se avisa que se están cambiando los controles
        try:                                                                      # intenta:
            # años disponibles, con la opción Todos
            self.anio.options = [('Todos', 'Todos')] + [(a,a) for a in sorted({x[:4] for x in self.fechas})]
            self.anio.value = 'Todos'                                             # empieza en Todos
            # trayectorias disponibles, con la opción Todas
            self.orbita.options = [('Todas','Todas')] + [(x,x) for x in sorted(set(self.trayectorias))]
            self.orbita.value = 'Todas'                                           # empieza en Todas
            vars_ = [(ETIQUETAS[b], b) for b in self.bandas]                      # variables del cubo, con su nombre
            self.b1.options = vars_                                               # opciones de la primera variable
            self.b2.options = vars_                                               # opciones de la segunda variable
            self.b1.value = 'HH' if 'HH' in self.bandas else self.bandas[0]       # la primera empieza en HH
            self.b2.value = 'HV' if 'HV' in self.bandas else self.bandas[-1]      # la segunda empieza en HV
        finally:                                                                  # en todos los casos,
            self._actualizando = False                                            # se termina el cambio de controles
        self._recargar_fechas()                                                   # se arma la lista de fechas

    def _cambiar_fuente(self, change):                                            # cuando se escoge otro cubo
        """Responde cuando se escoge otro cubo: lee sus datos generales y actualiza las listas."""
        if self._actualizando or not change['new']:                               # si se están cambiando los controles o no hay cubo,
            return                                                                # no hace nada
        self._actualizando = True                                                 # se avisa que se están cambiando los controles
        try:                                                                      # intenta
            self._cargar_metadatos(change['new'])                                 # leer los datos generales del cubo nuevo
        finally:                                                                  # en todos los casos,
            self._actualizando = False                                            # se termina el cambio
        self._actualizar_listas()                                                 # se llenan otra vez las listas

    def _cobertura(self, i, b):                                                   # texto con la cobertura de una capa y una banda
        """Texto con el porcentaje de cobertura de la capa i en la banda b, o 'no calculada' si el cubo no lo trae."""
        if b in self.coberturas:                                                  # si se conoce la cobertura,
            return f'{self.coberturas[b][i]:.1f}%'                                # se devuelve como porcentaje con un decimal
        return 'no calculada'                                                     # si no, se dice que no está calculada

    def _etiqueta(self, i):                                                       # texto que identifica una capa en las listas
        """Texto que identifica la capa i en las listas: número, fecha, trayectoria, observaciones y cobertura."""
        periodo = (f" a {self.fines[i]}" if self.fines[i] else '')                # fecha final del periodo, si la hay
        obs = f' · n={self.n_obs[i]}' if self.n_obs is not None else ''           # número de observaciones, si lo hay
        # número de la capa, fecha, trayectoria,
        return (f'{i+1:03d} · {self.fechas[i]}{periodo} · ruta {self.trayectorias[i]}'
                f'{obs} · cobertura {self._cobertura(i,"HH_HV")}')                # observaciones y cobertura de HH y HV

    def _indices(self):                                                           # capas que cumplen los filtros
        """Posiciones de las capas que cumplen los filtros de año, trayectoria, completas y con datos."""
        resultado=[]                                                              # lista de resultado
        for i in range(self.n):                                                   # para cada capa:
            # si se escogió un año y la fecha no es de ese año,
            if self.anio.value != 'Todos' and not self.fechas[i].startswith(self.anio.value):
                continue                                                          # se salta
            # si se escogió una trayectoria y la capa es de otra,
            if self.orbita.value != 'Todas' and self.trayectorias[i] != self.orbita.value:
                continue                                                          # se salta
            if self.solo_completos.value and not self.completos[i]:               # si se piden solo completas y la capa no lo está,
                continue                                                          # se salta
            if self.solo_datos.value:                                             # si se piden solo capas con datos:
                # si se conoce la cobertura y es 0,
                if 'HH_HV' in self.coberturas and self.coberturas['HH_HV'][i] <= 0:
                    continue                                                      # se salta
                # si no se conoce y el estado dice que no hay cobertura,
                if not self.coberturas and self.estados[i] in ('SIN_COBERTURA', 'SIN_OBSERVACION'):
                    continue                                                      # se salta
            resultado.append(i)                                                   # la capa cumple los filtros
        return resultado                                                          # devuelve las capas

    def _recargar_fechas(self, *_):                                               # vuelve a armar las listas de fechas según los filtros
        """Vuelve a armar las listas de fechas según los filtros, conserva la selección si sigue disponible y redibuja."""
        if self._actualizando:                                                    # si se están cambiando los controles,
            return                                                                # no hace nada
        self._actualizando = True                                                 # se avisa que se están cambiando los controles
        try:                                                                      # intenta:
            indices = self._indices()                                             # capas que cumplen los filtros
            opc = [(self._etiqueta(i), i) for i in indices]                       # opciones: el texto de cada capa y su posición
            viejos = self.fecha1.value, self.fecha2.value                         # fechas que estaban escogidas
            self.fecha1.options = opc                                             # opciones de la primera fecha
            self.fecha2.options = opc                                             # opciones de la segunda fecha
            # se conserva la primera fecha si sigue en la lista; si no, la primera de la lista
            self.fecha1.value = viejos[0] if viejos[0] in indices else (indices[0] if indices else None)
            self.fecha2.value = viejos[1] if viejos[1] in indices else (          # se conserva la segunda fecha si sigue en la lista;
                # si no, la segunda de la lista (o la primera)
                indices[1] if len(indices)>1 else (indices[0] if indices else None))
            # las listas y los botones
            for item in (self.fecha1, self.fecha2, self.anterior, self.siguiente):
                item.disabled = not bool(indices)                                 # se desactivan si no hay capas
        finally:                                                                  # en todos los casos,
            self._actualizando = False                                            # se termina el cambio
        self._dibujar()                                                           # se redibuja

    def _leer(self, i, banda):                                                    # lee una capa de una banda
        """Lee la capa i de una banda y deja sin dato (NaN) lo no válido y lo que queda fuera del área."""
        with h5py.File(self.ruta_activa, 'r') as f:                               # abre el cubo solo para leer
            z = np.asarray(f[banda][i], dtype='float32').copy()                   # la capa como números decimales
        inval = ~np.isfinite(z) | (z == -9999)                                    # no válidos: no finitos o con el valor de relleno
        if banda != 'LIN_deg':                                                    # si no es el ángulo de incidencia,
            inval |= z <= 0                                                       # tampoco valen los valores menores o iguales a 0
        if self.aoi is not None:                                                  # si hay máscara del área,
            inval |= ~self.aoi                                                    # tampoco vale lo que queda fuera
        z[inval] = np.nan                                                         # lo no válido queda sin dato
        return z                                                                  # devuelve la capa

    @staticmethod                                                                 # función que no usa los datos del visor
    def _limites(z):                                                              # límites de color de una capa
        """Límites de color de una capa: percentiles 2 y 98 de sus valores con dato (None si no hay datos)."""
        data = z[np.isfinite(z)]                                                  # valores con dato
        if not len(data):                                                         # si no hay ninguno,
            return None                                                           # no hay límites
        lo, hi = map(float, np.percentile(data, (2,98)))                          # percentiles 2 y 98, para que los extremos no aplasten los colores
        if hi <= lo:                                                              # si los dos límites son iguales,
            hi = lo + max(abs(lo)*1e-4, 1e-8)                                     # se separa un poco el de arriba
        return lo, hi                                                             # devuelve los límites

    def _plot(self, ax, cax, z, titulo, banda, limites):                          # dibuja una capa en un eje, con su barra de color
        """Dibuja una capa en un eje, con su título y su barra de color."""
        ax.set_title(titulo, fontsize=10)                                         # título
        ax.set_facecolor('#EEF1F5')                                               # fondo gris claro donde no hay dato
        if self.extent:                                                           # si se conocen los límites del mapa:
            kw = {'extent':self.extent}                                           # se usan para ubicar la imagen
            # eje x en kilómetros
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{x/1000:g}'))
            # eje y en kilómetros
            ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y/1000:g}'))
            ax.set_xlabel('Este (km)')                                            # nombre del eje x
            ax.set_ylabel('Norte (km)')                                           # nombre del eje y
        else:                                                                     # si no se conocen,
            kw = {}                                                               # sin límites
            ax.set_xlabel('Columna (píxel)')                                      # eje x en columnas
            ax.set_ylabel('Fila (píxel)')                                         # eje y en filas
        ax.set_aspect('equal', adjustable='box')                                  # misma escala en x y en y
        if limites is None:                                                       # si la capa no tiene datos:
            # se escribe un aviso en el centro,
            ax.text(.5,.5,'Sin píxeles válidos',ha='center',va='center',transform=ax.transAxes)
            cax.axis('off')                                                       # se oculta la barra de color
            return                                                                # y termina
        cmap = plt.get_cmap('viridis').copy()                                     # paleta de colores viridis
        cmap.set_bad('#EEF1F5')                                                   # los píxeles sin dato van en gris claro
        # dibuja la capa, sin suavizar,
        im = ax.imshow(np.ma.masked_invalid(z), origin='upper', interpolation='nearest',
                       cmap=cmap, vmin=limites[0], vmax=limites[1], **kw)         # con los límites de color
        cb = ax.figure.colorbar(im, cax=cax)                                      # barra de color
        cb.set_label('Grados' if banda=='LIN_deg' else 'Cociente HH/HV'           # nombre de la barra: grados, cociente
                     if banda=='HH_HV' else 'γ⁰ lineal', fontsize=9)              # o potencia lineal, según la banda

    def _dibujar(self, *_):                                                       # dibuja los dos mapas con lo que está escogido
        """Dibuja los dos mapas con lo que está escogido en los controles.

        Según el modo, compara dos variables de una fecha o una variable en dos fechas (con los
        mismos límites de color), y actualiza el texto con los datos de las capas y los avisos.
        """
        if self._actualizando:                                                    # si se están cambiando los controles,
            return                                                                # no hace nada
        comparar_fechas = self.modo.value == 'fechas'                             # ¿se comparan dos fechas?
        self.fecha2.layout.display = '' if comparar_fechas else 'none'            # la segunda fecha solo se muestra al comparar fechas
        self.b2.layout.display = 'none' if comparar_fechas else ''                # la segunda variable solo se muestra al comparar variables
        i = self.fecha1.value                                                     # primera fecha
        if i is None:                                                             # si no hay ninguna capa:
            # se avisa,
            self.info.value = '<b>No hay capas que cumplan los filtros actuales.</b>'
            with self.salida:                                                     # en el espacio de los mapas
                clear_output(wait=True)                                           # se borra lo que había
            return                                                                # y termina
        j = self.fecha2.value if comparar_fechas else i                           # segunda fecha (la misma si se comparan variables)
        if j is None:                                                             # si no hay,
            return                                                                # termina
        b1 = self.b1.value                                                        # primera variable
        b2 = b1 if comparar_fechas else self.b2.value                             # segunda variable (la misma si se comparan fechas)
        mezcla = ('<br><b>Atención:</b> trayectorias/direcciones distintas; '     # aviso si las dos fechas son de trayectorias o direcciones distintas:
                  # las diferencias pueden venir de la geometría
                  'las diferencias pueden deberse a la geometría de observación.'
                  if comparar_fechas and (                                        # (solo al comparar fechas
                      self.trayectorias[i]!=self.trayectorias[j] or               # de otra trayectoria
                      self.direcciones[i]!=self.direcciones[j]) else '')          # o de otra dirección)
        # aviso si la capa reúne varias trayectorias o direcciones
        mezcla_periodo = ('<br><b>Aviso:</b> esta composición reúne diferentes trayectorias o direcciones.'
                          # (en los cubos por periodo);
                          if self.trayectorias[i] == 'MIXTA' or self.direcciones[i] == 'MIXTA'
                          else '')                                                # si no, vacío
        self.info.value = (                                                       # texto con los datos de lo que se muestra:
            f'<b>{html.escape(self.ruta_activa.name)}</b>: {self.n} capas · '     # archivo y número de capas,
            f'{self.alto}×{self.ancho} · {html.escape(self.crs)}<br>'             # tamaño y sistema de coordenadas,
            f'{html.escape(self.fechas[i])} · {html.escape(self.estados[i])} · '  # fecha y estado de la primera capa,
            f'{html.escape(b1)}: {self._cobertura(i,b1)}'                         # su variable y su cobertura,
            # fecha, variable y cobertura de la segunda,
            f' | {html.escape(self.fechas[j])} · {html.escape(b2)}: {self._cobertura(j,b2)}'
            f'{mezcla}{mezcla_periodo}')                                          # y los avisos
        with self.salida:                                                         # en el espacio de los mapas:
            clear_output(wait=True)                                               # se borra lo que había
            try:                                                                  # intenta:
                z1, z2 = self._leer(i, b1), self._leer(j, b2)                     # leer las dos capas
                lim1, lim2 = self._limites(z1), self._limites(z2)                 # límites de color de cada una
                if comparar_fechas and lim1 is not None and lim2 is not None:     # si se comparan fechas y las dos tienen datos,
                    lim1 = lim2 = (min(lim1[0],lim2[0]), max(lim1[1],lim2[1]))    # se usan los mismos límites en los dos mapas
                fig = plt.figure(figsize=(10,5), layout='constrained')            # figura
                gs = fig.add_gridspec(1,4,width_ratios=[1,.05,1,.05],wspace=.1)   # con dos mapas y dos barras de color
                ax1=fig.add_subplot(gs[0,0]); cb1=fig.add_subplot(gs[0,1])        # primer mapa y su barra
                ax2=fig.add_subplot(gs[0,2]); cb2=fig.add_subplot(gs[0,3])        # segundo mapa y su barra
                self._plot(ax1,cb1,z1,f'{b1} · {self.fechas[i]}',b1,lim1)         # dibuja el primer mapa
                self._plot(ax2,cb2,z2,f'{b2} · {self.fechas[j]}',b2,lim2)         # dibuja el segundo mapa
                display(fig)                                                      # muestra la figura
                plt.close(fig)                                                    # y la cierra para liberar memoria
            except Exception as e:                                                # si algo falla,
                print(f'Error visualizando capas: {type(e).__name__}: {e}')       # se muestra el error

    def _mover(self, paso):                                                       # pasa a la fecha anterior o a la siguiente
        """Pasa a la fecha anterior o a la siguiente de la lista (paso = -1 o 1), sin salirse de ella."""
        ids = [i for _,i in self.fecha1.options]                                  # posiciones de las fechas de la lista
        if self.fecha1.value in ids:                                              # si la fecha escogida está en la lista,
            k = ids.index(self.fecha1.value)                                      # su lugar en la lista
            self.fecha1.value = ids[max(0, min(len(ids)-1, k+paso))]              # se pasa al lugar siguiente o anterior, sin salirse de la lista

    def mostrar(self):                                                            # muestra el visor
        """Muestra el panel del visor en el notebook y devuelve el propio visor."""
        display(self.panel)                                                       # muestra el panel
        return self                                                               # devuelve el visor


def mostrar_visor(rutas: dict[str, str | Path]):                                  # abre el visor con los cubos indicados
    """Abre el visor sobre cualquier subconjunto existente de las rutas dadas."""
    return VisorCubosALOS2(rutas).mostrar()                                       # crea el visor y lo muestra

