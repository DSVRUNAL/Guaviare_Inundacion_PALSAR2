# Ciclos de inundación y zonas inundables con series de tiempo de ALOS-2 PALSAR-2

Proyecto final de Geoprocesamiento, 2026-2. Maestría en Geomática, Universidad Nacional de Colombia, sede Bogotá.
Reto A5 de MapBiomas Agua: los cuerpos de agua pequeños se subestiman y el producto responde poco a las sequías y a las inundaciones.

**Autores:** Gizela Guzmán Lugo, Julián Torres Lozano y David Varon Rojas.

## Pregunta

¿Las zonas que las referencias marcan como agua o como inundables en una ventana del Guaviare cambian entre la época seca y la de lluvias de forma distinta que la tierra firme, y ese cambio se repite de un ciclo a otro entre 2016 y 2024?

La respuesta depende del tiempo: no sale de un mapa, sino de comparar la seca y las lluvias de cada uno de los 9 ciclos, y de contar en cuántos ciclos la zona se comporta distinto que la tierra firme.

**Hipótesis.** Las zonas inundables tienen cambios en la señal de radar entre la época seca y la de lluvias, por tanto la identificación de las zonas inundables se puede extender hacia su temporalidad: en cuántos ciclos se repite el cambio y en qué fechas empieza y termina la temporada de inundación.

## Área y periodo

- **Ventana:** 17,05 × 16,05 km (27.365 ha) en el departamento del Guaviare. Esquina superior izquierda en (659.350; 252.525) m, EPSG:32618.
- **Periodo:** 9 ciclos hidrológicos, de diciembre de 2015 a noviembre de 2024. Cada ciclo va de diciembre a noviembre: seca de diciembre a marzo y lluvias de abril a noviembre, con el centro de mayo a agosto.

## Datos

| Dato | Fuente | Uso |
|---|---|---|
| ALOS-2 PALSAR-2 ScanSAR nivel 2.2, HH y HV, 25 m | JAXA, colección `JAXA/ALOS/PALSAR-2/Level2_2/ScanSAR` de Google Earth Engine | Serie de tiempo: 168 fechas de pasada |
| Sentinel-2 L2A, 10 m | `COPERNICUS/S2_SR_HARMONIZED` de Google Earth Engine (2019 a 2024) y Copernicus Data Space (2016 a 2018) | Revisión a la vista de las zonas (notebook 04) y del cambio de vegetación (notebook 07) |
| Coberturas de la tierra de enero, julio y octubre de 2024 | Instituto SINCHI | Referencia: zonas pantanosas, coberturas inundables y tierra firme |
| Cuerpos de agua de la cartografía 1:10.000, 2023 | IGAC | Referencia: cuerpos de agua |
| Lluvia diaria y normales 1991 a 2020 | IDEAM | Temporadas de cada ciclo |
| Fechas de pasada de ALOS-2 | Alaska Satellite Facility | Comprobación de las fechas del cubo |

### Datos grandes (por enlace)

Los cubos no están en el repositorio. Se descargan y se dejan en estas carpetas:

| Archivo | Tamaño | Carpeta | Enlace |
|---|---|---|---|
| `ALOS2_2016_2024.h5` (cubo por fecha de pasada) | 843 MB | `CUBOS/` | https://drive.google.com/drive/folders/10Kz-Kj9ogRsU0MyfrM3llitSR0WjSfC0 |
| `CUBO_SENTINEL2_2016_2024.h5` (cubo mensual) | 4,7 GB | `CUBOS/` | https://drive.google.com/drive/folders/10Kz-Kj9ogRsU0MyfrM3llitSR0WjSfC0 |
| `guaviare_alos2_quincenal_2016_2024.h5` (serie quincenal) | 825 MB | `resultados/cubos/` | No se descarga: la genera el notebook 03 con el cubo de ALOS-2 |

Los dos cubos están en la misma carpeta de Google Drive, compartida en modo de solo lectura. Para abrirla se inicia sesión con una cuenta de la Universidad Nacional de Colombia.

## Vista del cubo

| Parámetro | Valor | Por qué |
|---|---|---|
| Sistema de coordenadas | EPSG:32618 (UTM zona 18 norte) | Metros, para medir áreas; es la zona de la ventana |
| Extensión | 682 × 642 píxeles desde (659.350; 252.525) | La ventana de estudio |
| Resolución | 25 m | La del producto ScanSAR nivel 2.2 |
| Periodo | Del 7 de enero de 2016 al 28 de noviembre de 2024: 168 fechas | 9 ciclos: más de los 3 años de datos dentro del año que pide el proyecto |
| Paso de tiempo | Quincena (día 1 al 14 y día 15 al fin de mes): 216 quincenas | El satélite repite cada 14 días por trayectoria; con dos trayectorias hay de 0 a 3 pasadas por quincena |
| Agregación | Mediana de las pasadas de cada quincena | No cambia con un valor extremo |
| Huecos | Se rellenan los de 1 o 2 quincenas; los más largos quedan sin dato | 131 quincenas reales, 78 rellenadas y 7 sin dato |
| Escala | Gamma cero en potencia lineal: DN² × 10^(-8,3) | Las medianas y los cocientes se calculan en potencia, no en decibeles |
| Máscara y filtro | Bits 0 a 2 de la banda MSK iguales a 1; filtro de Lee de 3 × 3 (4 vistas) | Solo datos válidos y menos moteado |

En el radar no hay nubes: el mapa de observaciones válidas (`resultados/figuras/guaviare_alos2_quincenas_observaciones_validas.png`) es uniforme, con 131 quincenas reales en cada píxel.

## Método

| Paso | Qué se hace | Notebook | Módulo |
|---|---|---|---|
| Cubos | Sentinel-2 mensual y ALOS-2 en Google Earth Engine y Copernicus Data Space | `01_Cubos_Guaviare_Sentinel2_ALOS2_2016_2024` | |
| Referencias | Rasterización del SINCHI y del IGAC, puntos de validación y temporadas del IDEAM | `02_referencias_validacion_y_temporadas` | `referencias_agua` |
| Serie quincenal | De 168 fechas a 216 quincenas, con `regularize` y `fill_gaps` del curso; mapa de observaciones válidas | `03_serie_quincenal` | `serie_quincenal`, `ts_tools_semana11` |
| Superpíxeles | SLIC por cobertura sobre la mediana del HH y del HV; 3.040 superpíxeles y 4 zonas de estudio | `04_superpixeles_zonas` | `superpixeles_agua` |
| Cociente con el control | R = HH ÷ HV de cada superpíxel; Q = R ÷ R del control; firmas por cobertura | `05_Paso7_Series_Superpixeles_Firmas_Guaviare` | `superpixeles_agua` |
| Año típico y anomalías | Año típico de 2016 a 2023, anomalías de 2024, contraste lluvias ÷ seca por ciclo, pendiente de Sen y Mann-Kendall | `06_Año_tipico_anomalias_Guaviare` | `ts_tools_semana11` |
| Frecuencia de anomalías | Ciclos con el contraste fuera del rango normal de la tierra firme, COG y GeoParquet, comparación con las referencias y revisiones | `07_frecuencia_anomalias_comparacion` | `frecuencia_anomalias` |
| Fechado de la temporada | Inicio, pico y fin de la temporada de inundación de cada ciclo en la curva de Q, con las funciones de la semana 13 del curso (fenología) | `08_fechado_temporada_inundacion` | `fechado_inundacion` |

`ts_tools_semana11.py` es el módulo del curso (semanas 10 y 11), sin cambios.

El método no usa clasificadores ni asigna categorías: detecta, en la serie de cada superpíxel, los ciclos en que su cambio entre la seca y las lluvias es anómalo frente al de la tierra firme, y cuenta cuántas veces ocurre.

## Cómo ejecutar

1. Instalar Python 3.10 o superior y las librerías:

   ```
   pip install -r requirements.txt
   ```

2. Descargar los cubos de la tabla "Datos grandes" y dejarlos en `CUBOS/`.
3. Abrir JupyterLab en la carpeta `notebooks/` y ejecutar los notebooks en orden: 03, 04, 05, 06, 07 y 08. Cada uno lee lo que dejó el anterior en `resultados/`.

Los notebooks 01 y 02 no hace falta ejecutarlos: sus salidas ya están en `CUBOS/` (por enlace) y en `datos/validacion`. El 01 necesita una cuenta de Google Earth Engine y una de Copernicus Data Space; las claves se piden por teclado y no quedan escritas. El 02 necesita las capas originales del SINCHI y del IGAC.

El cubo por fecha de pasada (`ALOS2_2016_2024.h5`) se construyó en Google Earth Engine con la receta que está en los atributos del archivo: `gamma0 = DN² × 10^(-83/10)`, máscara `MSK(0:2) == 1`, filtro de Lee de 3 × 3 y todas las adquisiciones completas, sin composición en el tiempo.

| Notebook | Entradas | Salidas | Tiempo |
|---|---|---|---|
| 03 | `CUBOS/ALOS2_2016_2024.h5`, `datos/fechas_alos2_scansar_asf.csv` | `resultados/cubos/guaviare_alos2_quincenal_2016_2024.h5`, tablas y figuras `guaviare_alos2_*` | 2 a 3 min |
| 04 | Serie quincenal, `datos/validacion`, `CUBOS/CUBO_SENTINEL2_2016_2024.h5` | `resultados/superpixeles`, tablas y figuras `guaviare_superpixeles_*` y `guaviare_zonas_*` | 1 min |
| 05 | Serie quincenal, raster y atributos de los superpíxeles | `resultados/paso7_firmas` | 2 min |
| 06 | `resultados/paso7_firmas` (Q y control), atributos y zonas | `resultados/paso8_anio_tipico` | 1 min |
| 07 | `resultados/paso8_anio_tipico`, `resultados/paso7_firmas`, superpíxeles, puntos de validación, cubo de Sentinel-2 | `resultados/frecuencia`, tablas `guaviare_frecuencia_*`, `guaviare_comparacion_*` y `guaviare_revision_*` | 1 min |
| 08 | `resultados/paso7_firmas` (Q y control), `resultados/paso8_anio_tipico` (contraste), atributos y zonas | Tablas y figuras `guaviare_fechado_*` | 1 min |

## Estructura

```
README.md
requirements.txt
src/            funciones con docstring, importadas por los notebooks
notebooks/      un notebook por bloque de pasos
datos/          entradas pequeñas: fechas de pasada, referencias rasterizadas, puntos de validación, IDEAM
CUBOS/          cubos (por enlace)
resultados/     figuras, tablas, superpíxeles (COG, File GDB), frecuencia (COG, GeoParquet, File GDB)
docs/           artículo y presentación (PDF)
```

## Resultados

- **Serie.** 168 fechas de pasada, 216 quincenas (131 reales). El ciclo 2023 tiene dos huecos largos (7 quincenas sin dato).
- **Superpíxeles.** 3.040, de los cuales 2.838 tienen 9 píxeles o más: 2.210 de tierra firme, 566 de coberturas inundables, 33 de zonas pantanosas y 29 de cuerpos de agua.
- **En cada ciclo**, el contraste entre las lluvias y la seca queda fuera del rango normal de la tierra firme en el 33% al 61% de las zonas pantanosas y en el 31% al 66% de los cuerpos de agua, frente al 20% de la tierra firme.
- **Frecuencia.** Tienen 4 o más ciclos anómalos, de 9, el 67% de las zonas pantanosas, el 69% de los cuerpos de agua, el 29% de las coberturas inundables y el 12% de la tierra firme (por azar se espera el 9%).
- **Comparación con las referencias.** AUC de Mann-Whitney de la frecuencia frente a la tierra firme: 0,86 en las zonas pantanosas y en los cuerpos de agua y 0,69 en las coberturas inundables. Con los 1.268 puntos de validación que tienen frecuencia: 0,90.
- **Fechas de la temporada.** Con la regla del 20% de la amplitud (semana 13), la temporada de Q empieza a mediados de febrero (mediana del 14 al 25 de febrero, según la cobertura), llega al pico el 15 de mayo y termina del 7 al 14 de septiembre. El calendario es el mismo en las cuatro coberturas; cambia la amplitud: 0,58 en las zonas pantanosas y 0,65 en los cuerpos de agua, frente a 0,33 en la tierra firme.
- **Tendencia.** Las pendientes de Sen de las tres zonas de agua son positivas (de 0,03 a 0,13 por año); después de la corrección de Holm ninguna es significativa al 5%.
- **Revisión.** El HV de las coberturas de agua baja de 2,5 a 3,9 dB entre 2016 y 2024 y su NDVI de Sentinel-2 baja de 0,12 a 0,45: el nivel de Q y su tendencia reflejan en parte un cambio de la vegetación. El contraste dentro de cada ciclo no depende de ese cambio.

## Formatos de salida

| Producto | Formato | Por qué |
|---|---|---|
| Serie quincenal (3 variables × 216 × 642 × 682) | HDF5 en bloques de 48 × 40 × 40, con gzip | Para leer la serie de un píxel se leen pocos bloques; es el formato de los cubos del curso |
| Raster de superpíxeles y raster de la frecuencia | GeoTIFF optimizado para la nube (COG) | Mapas en una malla regular: se abren en un SIG y se leen por partes y a varias escalas |
| Polígonos de los superpíxeles con su frecuencia | GeoParquet | Tabla con geometría: por columnas, comprimida y con los tipos de dato |
| Los mismos polígonos y las zonas de estudio | File GDB | Para ArcGIS Pro |
| Tablas | CSV | Se abren en cualquier programa |

## Limitaciones

- El control baja su HH en 2023 y 2024; el contraste dentro del ciclo no lo recibe, pero el nivel y la tendencia sí.
- Las referencias son de 2023 y 2024 y las superficies cambiaron durante el periodo.
- Cada temporada de cada ciclo tiene una mediana de 5 quincenas reales.
- A 25 m, los cuerpos de agua de menos de 0,56 ha (9 píxeles) quedan sin frecuencia.
- Las fechas del inicio y del fin de la temporada dependen del umbral (con f = 0,5 el inicio se mueve de 11 a 48 días) y tienen un margen de al menos una quincena. El pico es la fecha más firme.

## Uso de herramientas de inteligencia artificial

Se utilizó Claude de Anthropic para auditar los códigos escritos en los notebooks además de complementar las gráficas y garantizar reproducibilidad al ejecutar todo en un entorno virtualizado por el agente.

## Fuentes

- JAXA. ALOS-2 PALSAR-2 ScanSAR Level 2.2. Google Earth Engine.
- Agencia Espacial Europea. Sentinel-2 L2A. Google Earth Engine y Copernicus Data Space.
- Instituto SINCHI (2024). Coberturas de la tierra de la Amazonía colombiana.
- IGAC (2023). Cartografía básica 1:10.000.
- IDEAM. Datos hidrometeorológicos (DHIME) y normales climatológicas 1991 a 2020.
- MapBiomas Colombia. Reto de MapBiomas Agua presentado al curso.
- Castillo Villamor, L. (2026). Material del curso de Geoprocesamiento: módulo `ts_tools` y notebooks de las semanas 6, 8, 10, 11 y 13.
