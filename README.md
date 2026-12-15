# Ciclos de inundación y zonas inundables con series de tiempo de ALOS-2 PALSAR-2

Proyecto final de Geoprocesamiento, 2026-2. Maestría en Geomática, Universidad Nacional de Colombia, sede Bogotá.
Reto A5 de MapBiomas Agua: encontrar una forma en la que identificar las zonas inundables y establecer su temporalidad se haga desde una perspectiva automatizada con resultados confiables.

**Autores:** Gizela Guzmán Lugo, Julián Torres Lozano y David Varon Rojas.

## Pregunta

¿Las zonas inundables tienen cambios en la señal de radar entre la época seca y la de lluvias que permitan extender su identificación hacia su temporalidad: en cuántos ciclos se repite el cambio y en qué fechas empieza y termina la temporada de inundación?

La respuesta es el resultado de la comparación de temporadas: se comparan la época seca y la de lluvias de cada uno de los 9 ciclos de 2016 a 2024 en una ventana del Guaviare, con el fin de establecer en cuántos ciclos y en qué fechas una zona cambia de forma diferente a la tierra firme.

**Hipótesis.** Las zonas inundables tienen cambios en la señal de radar entre la época seca y la de lluvias, por tanto la identificación de las zonas inundables se puede extender hacia su temporalidad: el cambio se repite en más ciclos que en la tierra firme y la temporada de inundación tiene fechas de inicio y de fin que se pueden establecer con la serie de tiempo.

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

El proyecto tiene dos cubos. El análisis se hace con el de ALOS-2 PALSAR-2. El de Sentinel-2 se usa solo para visualización.

### Cubo de ALOS-2 PALSAR-2 (el del análisis)

| Parámetro | Valor | Por qué |
|---|---|---|
| Sistema de coordenadas | EPSG:32618 (UTM zona 18 norte) | Metros, para medir áreas; es la zona de la ventana |
| Extensión | 682 × 642 píxeles desde (659.350; 252.525) | La ventana de estudio |
| Resolución | 25 m | La del producto ScanSAR nivel 2.2 |
| Periodo | Del 7 de enero de 2016 al 28 de noviembre de 2024: 168 fechas | 9 ciclos. El proyecto pide al menos 3 años con varias fechas por año |
| Paso de tiempo | Quincena (día 1 al 14 y día 15 al fin de mes): 216 quincenas | El satélite repite cada 14 días por trayectoria; con dos trayectorias hay de 0 a 3 pasadas por quincena |
| Agregación | Mediana de las pasadas de cada quincena | No cambia con un valor extremo |
| Huecos | Se rellenan los de 1 o 2 quincenas; los más largos quedan sin dato | 131 quincenas reales, 78 rellenadas y 7 sin dato |
| Escala | Gamma cero en potencia lineal: DN² × 10^(-8,3) | Las medianas y los cocientes se calculan en potencia, no en decibeles |
| Máscara y filtro | Bits 0 a 2 de la banda MSK iguales a 1; filtro de Lee de 3 × 3 (4 vistas) | Solo datos válidos y menos moteado |

En el radar no hay nubes: el mapa de observaciones válidas (`resultados/figuras/guaviare_alos2_quincenas_observaciones_validas.png`) es uniforme, con 131 quincenas reales en cada píxel.

### Cubo de Sentinel-2 (solo para visualización)

| Parámetro | Valor | Por qué |
|---|---|---|
| Sistema de coordenadas | EPSG:32618 (UTM zona 18 norte) | El mismo del cubo de radar, para sobreponerlos |
| Extensión | 1.704 × 1.605 píxeles desde (659.350; 252.530) | La misma ventana de estudio |
| Resolución | 10 m | La de las bandas visibles y del infrarrojo cercano |
| Periodo | De enero de 2016 a diciembre de 2024: 108 meses | El mismo periodo del radar |
| Paso de tiempo | Mes | Una composición por mes junta varias escenas y reduce los píxeles tapados por nubes |
| Agregación | Mediana de los píxeles válidos de las escenas del mes (de 0 a 8 escenas por mes) | No cambia con un valor extremo |
| Variables | Reflectancia de las bandas B02, B03, B04, B08, B11 y B12, y los índices NDWI, MNDWI y AWEIsh | Color natural, falso color e índices de agua |
| Máscara | Clases 2, 4, 5, 6 y 7 de la banda SCL: se quitan nubes, sombras de nube, cirros y píxeles defectuosos | Solo superficie visible |
| Huecos | No se rellenan: sin dato donde no hubo observación válida | 106 meses con imagen y 2 sin imagen (marzo de 2016 y abril de 2017) |
| Fuente | Google Earth Engine (80 meses) y Copernicus Data Space (28 meses, todos de 2016 a 2018) | La fuente de cada mes queda guardada en el cubo (`month_source`) |

Este cubo no entra en el cálculo de la frecuencia ni de las fechas. Se usa en dos revisiones: mirar las cuatro zonas de estudio en febrero y agosto de 2024 (notebook 04) y revisar con el NDVI de un mes seco por ciclo que la vegetación cambió (notebook 07).

## Método

### Términos que se usan

- **Ciclo.** Un año hidrológico, de diciembre a noviembre. Hay 9, de 2016 a 2024.
- **Superpíxel.** Grupo de píxeles vecinos de la misma cobertura y con una señal de radar parecida. Es la unidad de análisis: hay 3.040.
- **Control.** Un superpíxel de bosque de tierra firme, que no se inunda. Sirve de comparación.
- **R y Q.** R es la señal HH dividida por la señal HV de un superpíxel. Q es el R del superpíxel dividido por el R del control: si Q vale 1, el superpíxel se ve igual que el control.
- **Contraste.** El Q de las lluvias (mayo a agosto) dividido por el Q de la seca (diciembre a marzo), en cada ciclo. Mide cuánto cambia el superpíxel entre las dos épocas.
- **Rango normal.** El intervalo en que queda el contraste del 80% de los superpíxeles de tierra firme en ese ciclo (del percentil 10 al 90).
- **Ciclo anómalo.** Un ciclo en que el contraste del superpíxel queda fuera del rango normal.
- **Frecuencia.** El número de ciclos anómalos de un superpíxel, de 0 a 9.
- **AUC.** La probabilidad de que un superpíxel de una cobertura de agua, tomado al azar, tenga más frecuencia que uno de tierra firme. Con 0,5 no se distinguen; con 1 se distinguen siempre.
- **Amplitud.** Cuánto sube Q entre el mínimo y el pico de la temporada.

### Pasos

| Paso | Qué se hace | Notebook | Módulo |
|---|---|---|---|
| Cubos | Cubo mensual de Sentinel-2 en Google Earth Engine y Copernicus Data Space (notebook 01). Cubo de ALOS-2 por fecha de pasada en Google Earth Engine, con el inventario de adquisiciones y la selección de las fechas con HH y HV (notebook 01_1): es el cubo del análisis | [01](notebooks/01_Cubos_Guaviare_Sentinel2_ALOS2_2016_2024.ipynb)<br>[01_1](notebooks/01_1_Cubo_ALOS2_por_fecha.ipynb) | [paso\_01\_<wbr>cubo\_<wbr>adquisiciones](src/paso_01_cubo_adquisiciones.py) |
| Referencias | Rasterización del SINCHI y del IGAC, puntos de validación y temporadas del IDEAM | [02](notebooks/02_referencias_validacion_y_temporadas.ipynb) | [referencias\_<wbr>agua](src/referencias_agua.py) |
| Serie quincenal | De 168 fechas a 216 quincenas, con `regularize` y `fill_gaps` del curso; mapa de observaciones válidas | [03](notebooks/03_serie_quincenal.ipynb) | [serie\_<wbr>quincenal](src/serie_quincenal.py)<br>[ts\_tools\_<wbr>semana11](src/ts_tools_semana11.py) |
| Superpíxeles | SLIC por cobertura sobre la mediana del HH y del HV; 3.040 superpíxeles y 4 zonas de estudio | [04](notebooks/04_superpixeles_zonas.ipynb) | [superpixeles\_<wbr>agua](src/superpixeles_agua.py) |
| Cociente con el control | R = HH ÷ HV de cada superpíxel; Q = R ÷ R del control; firmas por cobertura | [05](notebooks/05_Paso7_Series_Superpixeles_Firmas_Guaviare.ipynb) | [superpixeles\_<wbr>agua](src/superpixeles_agua.py) |
| Año típico y anomalías | Año típico de 2016 a 2023, anomalías de 2024, contraste lluvias ÷ seca por ciclo, pendiente de Sen y Mann-Kendall | [06](notebooks/06_A%C3%B1o_tipico_anomalias_Guaviare.ipynb) | [ts\_tools\_<wbr>semana11](src/ts_tools_semana11.py) |
| Frecuencia de anomalías | Ciclos con el contraste fuera del rango normal de la tierra firme, COG y GeoParquet, comparación con las referencias y revisiones | [07](notebooks/07_frecuencia_anomalias_comparacion.ipynb) | [frecuencia\_<wbr>anomalias](src/frecuencia_anomalias.py) |
| Fechado de la temporada | Inicio, pico y fin de la temporada de inundación de cada ciclo en la curva de Q, con las funciones de la semana 13 del curso (fenología) | [08](notebooks/08_fechado_temporada_inundacion.ipynb) | [fechado\_<wbr>inundacion](src/fechado_inundacion.py) |

En la columna Notebook va el número del notebook y en la columna Módulo el archivo de `src`; los dos son enlaces al archivo. `ts_tools_semana11.py` es el módulo del curso (semanas 10 y 11), sin cambios.

El método no usa clasificadores ni asigna categorías: detecta, en la serie de cada superpíxel, los ciclos en que su cambio entre la seca y las lluvias es anómalo frente al de la tierra firme, y cuenta cuántas veces ocurre.

## Cómo ejecutar

1. Instalar Python 3.10 o superior y las librerías:

   ```
   pip install -r requirements.txt
   ```

2. Descargar los cubos de la tabla "Datos grandes" y dejarlos en `CUBOS/`.
3. Abrir JupyterLab en la carpeta `notebooks/` y ejecutar los notebooks en orden: 03, 04, 05, 06, 07 y 08. Cada uno lee solo lo que dejaron los anteriores en `resultados/`; ninguno depende de uno posterior.

Los notebooks 01, 01_1 y 02 no hace falta ejecutarlos: sus salidas ya están en `CUBOS/` (por enlace) y en `datos/validacion`. El 01 necesita una cuenta de Google Earth Engine y una de Copernicus Data Space; las claves se piden por teclado y no quedan escritas. El 01_1 necesita una cuenta de Google Earth Engine; el proyecto se indica en la variable de entorno `EE_PROJECT`. El 02 necesita las capas originales del SINCHI y del IGAC.

El cubo por fecha de pasada (`ALOS2_2016_2024.h5`) lo construye el notebook 01_1 en Google Earth Engine, con las funciones de `src/paso_01_cubo_adquisiciones.py`: `gamma0 = DN² × 10^(-83/10)`, máscara `MSK(0:2) == 1`, filtro de Lee de 3 × 3 cuando la escena no viene filtrada y todas las adquisiciones completas con HH y HV, sin composición en el tiempo. La misma receta queda guardada en los atributos del archivo.

El polígono con que se construyeron los cubos es la capa `zona_cubos` de la File GDB `datos/validacion/validacion_agua_guaviare.gdb`, que está en el repositorio: un rectángulo de 17 × 16 km trazado en MAGNA-SIRGAS Origen Nacional (EPSG:9377). Los notebooks 01 y 01_1 leen esa capa. Con ella, la malla y la máscara del área son las mismas de los cubos entregados: 682 × 642 píxeles de 25 m en ALOS-2 y 1.704 × 1.605 píxeles de 10 m en Sentinel-2. En la malla UTM el rectángulo queda girado 0,08°, por eso el 0,5% de los píxeles del borde queda fuera del polígono y no tiene dato (435.775 de 437.844 quedan dentro). La capa `zona_estudio` de la misma GDB es un marco un poco más grande (17,12 × 16,08 km), alineado con UTM; los cubos no se construyeron con ella.

| Notebook | Entradas | Salidas | Tiempo |
|---|---|---|---|
| 03 | `CUBOS/ALOS2_2016_2024.h5`, `datos/fechas_alos2_scansar_asf.csv` | `resultados/cubos/guaviare_alos2_quincenal_2016_2024.h5`, tabla de observaciones (`guaviare_alos2_quincenas_observaciones.csv`) y figuras `guaviare_alos2_*` | 1 a 2 min |
| 04 | Serie quincenal y tabla de observaciones del 03, `datos/validacion`, `CUBOS/CUBO_SENTINEL2_2016_2024.h5` | `resultados/superpixeles`, tablas y figuras `guaviare_superpixeles_*` y `guaviare_zonas_*`, y la serie de las cuatro zonas (`guaviare_alos2_quincenal_zonas.csv`) | 1 min |
| 05 | Serie quincenal, tabla de observaciones, raster y atributos de los superpíxeles, serie de las cuatro zonas | `resultados/paso7_firmas` | 2 min |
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
docs/           artículo (PDF y Word) y presentación (PDF, PowerPoint y HTML)
```

## Resultados

- **Serie.** 168 fechas de pasada, 216 quincenas (131 reales). El ciclo 2023 tiene dos huecos largos (7 quincenas sin dato).
- **Superpíxeles.** 3.040, de los cuales 2.838 tienen 9 píxeles o más: 2.210 de tierra firme, 566 de coberturas inundables, 33 de zonas pantanosas y 29 de cuerpos de agua.
- **En cada ciclo**, el contraste entre las lluvias y la seca queda fuera del rango normal de la tierra firme en el 33% al 61% de las zonas pantanosas y en el 31% al 66% de los cuerpos de agua, frente al 20% de la tierra firme.
- **Frecuencia.** Tienen 4 o más ciclos anómalos, de 9, el 67% de las zonas pantanosas, el 69% de los cuerpos de agua, el 29% de las coberturas inundables y el 12% de la tierra firme (por azar se espera el 9%).
- **Comparación con las referencias.** AUC de Mann-Whitney de la frecuencia frente a la tierra firme: 0,86 en las zonas pantanosas y en los cuerpos de agua y 0,69 en las coberturas inundables. Con los 1.268 puntos de validación que tienen frecuencia: 0,90.
- **Fechas de la temporada.** La temporada en que sube Q empieza el 19 de febrero, día 50 del año (del 14 al 25 de febrero según la cobertura), llega al pico el 15 de mayo, día 135, y termina el 9 de septiembre, día 252 (del 7 al 14 de septiembre según la cobertura). El inicio y el fin se toman donde la curva pasa por el 20% de su amplitud, como en el notebook de fenología de la semana 13 del curso. El calendario es el mismo en las cuatro coberturas; cambia la amplitud: 0,58 en las zonas pantanosas y 0,65 en los cuerpos de agua, frente a 0,33 en la tierra firme.
- **Tendencia.** Las pendientes de Sen de Q en las tres zonas de estudio con agua (pantano, cobertura inundable y cuerpo de agua) son positivas (de 0,03 a 0,13 por año); la prueba de Mann-Kendall da p menor que 0,05 en 3 de las 6 series, sin ajuste por las 6 pruebas, por tanto se toman como indicios y no como cambios confirmados.
- **Revisión.** Entre 2016 y 2024 el HV de las coberturas de agua pierde de 2,5 a 3,9 dB (pasa de cerca de -12 dB a valores de -14,5 a -16,1 dB) y su NDVI de Sentinel-2 pierde de 0,12 a 0,45 (pasa de cerca de 0,8 a valores de 0,68 a 0,37). Por eso el nivel de Q y su tendencia reflejan en parte un cambio de la vegetación. El contraste no depende de ese cambio, porque se calcula dentro de cada ciclo.

## Formatos de salida

| Producto | Formato | Por qué |
|---|---|---|
| Serie quincenal (3 variables × 216 × 642 × 682) | HDF5 en bloques de 48 × 40 × 40, con gzip | Para leer la serie de un píxel se leen pocos bloques; es el formato de los cubos del curso |
| Raster de superpíxeles y raster de la frecuencia | GeoTIFF optimizado para la nube (COG) | Mapas en una malla regular: se abren en un SIG y se leen por partes y a varias escalas |
| Polígonos de los superpíxeles con su frecuencia | GeoParquet | Tabla con geometría: por columnas, comprimida y con los tipos de dato |
| Los mismos polígonos y las zonas de estudio | File GDB | Para ArcGIS Pro |
| Tablas | CSV | Se abren en cualquier programa |

## Limitaciones

- El control baja su HH en 2023 y 2024. Eso no cambia el contraste, que se calcula dentro de cada ciclo, pero sí el nivel de Q y su tendencia.
- Las referencias son de 2023 y 2024 y las superficies cambiaron durante el periodo.
- Cada temporada de cada ciclo tiene una mediana de 5 quincenas reales.
- A 25 m, los cuerpos de agua de menos de 0,56 ha (9 píxeles) quedan sin frecuencia.
- Las fechas del inicio y del fin de la temporada dependen del umbral: si se usa el 50% de la amplitud en vez del 20%, el inicio se mueve de 11 a 48 días. Además tienen un margen de al menos una quincena. El pico es la fecha más firme.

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
