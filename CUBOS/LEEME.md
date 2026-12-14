# Cubos (por enlace)

Los cubos no se suben al repositorio por su tamaño. Se descargan y se dejan en esta carpeta, con estos nombres:

| Archivo | Tamaño | Qué es | Enlace |
|---|---|---|---|
| `ALOS2_2016_2024.h5` | 843 MB | ALOS-2 PALSAR-2 ScanSAR por fecha de pasada: 168 fechas, HH y HV en potencia lineal, 25 m | https://drive.google.com/drive/folders/10Kz-Kj9ogRsU0MyfrM3llitSR0WjSfC0 |
| `CUBO_SENTINEL2_2016_2024.h5` | 4,7 GB | Sentinel-2 L2A mensual: 108 meses, 6 bandas y 3 índices, 10 m | https://drive.google.com/drive/folders/10Kz-Kj9ogRsU0MyfrM3llitSR0WjSfC0 |

Los dos cubos están en la misma carpeta de Google Drive, compartida en modo de solo lectura. Para abrirla se inicia sesión con una cuenta de la Universidad Nacional de Colombia.

El notebook `notebooks/01_Cubos_Guaviare_Sentinel2_ALOS2_2016_2024.ipynb` contiene el código con que se construyó el cubo de Sentinel-2 en Google Earth Engine y Copernicus Data Space. El cubo de ALOS-2 por fecha de pasada se construyó en Google Earth Engine con la receta que está en los atributos del archivo y que resume el README.
