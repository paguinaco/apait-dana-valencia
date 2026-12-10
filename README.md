# apait-dana-valencia
Análisis de la inundación de la DANA de valencia de octubre de 2024 con Google Earth Engine, Sentinel-1, Sentinel-2 y Copernicus EMS

## DANA de Valencia: detección preliminar de inundación en l’Horta Sud

Proyecto de APAIT, Grupo C. Se analiza la primera pasada de Sentinel-1 sobre 20 municipios de l’Horta Sud después de la DANA del 29 de octubre de 2024. Sentinel-2 se utiliza como apoyo visual para observar posibles cambios en el suelo, sin llegar a calcular la superficie cubierta por barro.

## Archivos
- scripts/analisis/APAIT_DANA_GEE.js : script principal de análisis, comparación con EMS, validación por puntos, resultados por municipio y composiciones SWIR de Sentinel-2.
- scripts/analisis/APAIT_DANA_GEE_diagnosticos.js : pruebas complementarias de sensibilidad, comparación entre distintos años, análisis de zonas urbanas, cobertura despejada de Sentinel-2 y comparación por separado con EMS Flood trace.

El archivo de diagnósticos necesita las variables del script principal. Para ejecutarlo, abre el script principal en Google Earth Engine y pega el contenido del archivo de diagnósticos al final del mismo editor.

## Datos y método

El área de estudio está formada por 20 municipios cuyos límites se obtienen del asset del IGN. Se comparan imágenes Sentinel-1 GRD en VV de la misma pasada ascendente y órbita relativa 103:

- **PRE:** 7 y 19 de octubre de 2024.
- **POST:** 31 de octubre de 2024, a las 19:02 hora local.
- **Tiempo desde el máximo modelado del Poyo:** aproximadamente 47,47 horas.

Durante el procesamiento se aplica un filtro de mediana focal para reducir el speckle (radio de 50 m), un umbral Otsu sobre VV POST y una caída de VV POST–PRE de al menos 3 dB. También se eliminan las zonas de agua permanente con JRC (>80 % de ocurrencia), se seleccionan pendientes inferiores a 5° con SRTM y se eliminan los grupos de menos de 10 píxeles. La escala de cálculo es de 20 m.

La máscara EMS utilizada para comparar los resultados corresponde a **Flooded area**. **Flood trace** se analiza por separado. Para obtener la matriz de validación se utiliza una muestra estratificada de puntos y se comparan los resultados con EMS. Estos datos se utilizan como referencia, ya que no son observaciones realizadas directamente sobre el terreno.

Sentinel-2 SR Harmonized se filtra con Cloud Score+ (cs_cdf ≥ 0,60). Las composiciones SWIR se utilizan únicamente como apoyo visual y no forman parte de la máscara de inundación.

## Fuentes de datos

Sentinel-1 GRD y Sentinel-2 SR Harmonized (Copernicus/ESA); Cloud Score+ (Google); JRC Global Surface Water; SRTM; ESA WorldCover; límites municipales del IGN; cartografía de inundación Copernicus EMS, evento EMSR773; Cartografía base de los mapas: Google maps . Los assets usados están indicados en «Ejecución».

## Ejecución

1. Abrir APAIT_DANA_GEE.js en el editor de Google Earth Engine y ejecútalo.
2. Para obtener los diagnósticos, pegar APAIT_DANA_GEE_diagnosticos.js al final del mismo editor y ejecútalo.
3. Ejecutar las tareas de exportación desde la pestaña **Tasks** de Earth Engine.

Para ejecutar los scripts es necesario tener acceso a estos assets:

- projects/apait-509517/assets/recintos_municipales_inspire_peninbal_etrs89
- projects/apait-509517/assets/ems_horta_sud_observed_event
## Qué genera cada script

| Resultado, cifra o figura | Script que lo genera |
|---|---|
| Fechas y número de escenas Sentinel-1 PRE y POST, órbita y horas desde el máximo del Poyo | scripts/analisis/APAIT_DANA_GEE.js |
| Histograma de VV POST y umbral Otsu | scripts/analisis/APAIT_DANA_GEE.js |
| Mapa de la máscara preliminar de inundación GEE | scripts/analisis/APAIT_DANA_GEE.js |
| Superficie GEE total y por cobertura del suelo | scripts/analisis/APAIT_DANA_GEE.js |
| Superficie GEE por municipio y gráfico de los municipios con más superficie detectada | scripts/analisis/APAIT_DANA_GEE.js |
| Mapa de acuerdo GEE–EMS, superficie de solape y matriz de confusión | scripts/analisis/APAIT_DANA_GEE.js |
| Composiciones SWIR de Sentinel-2 | scripts/analisis/APAIT_DANA_GEE.js |
| Porcentaje despejado de Sentinel-2 por fecha | scripts/analisis/APAIT_DANA_GEE_diagnosticos.js |
| Tablas y CSV de sensibilidad a los umbrales de pendiente y caída de VV | `scripts/analisis/APAIT_DANA_GEE_diagnosticos.js |
| Comparación de la detección con la referencia de 2023 | scripts/analisis/APAIT_DANA_GEE_diagnosticos.js |
| Diagnóstico del aumento de VV en zonas urbanas | scripts/analisis/APAIT_DANA_GEE_diagnosticos.js |
| Comparación con EMS Flood trace | scripts/analisis/APAIT_DANA_GEE_diagnosticos.js |

## Resultados obtenidos

La superficie detectada inicialmente con GEE en el área de estudio (AOI) es de **1.884,41 ha**: **1.232,86 ha** en cultivos, **644,75 ha** en otras coberturas y **6,80 ha** en zonas urbanas. Los municipios con mayor superficie detectada son Silla (727,35 ha), Alfafar (563,24 ha), Catarroja (306,64 ha) y Massanassa (220,14 ha).

EMS registra **64,11 ha** de Flooded area en el AOI. La superficie en la que coinciden ambas máscaras es de **7,35 ha**: el 11,46 % de la superficie EMS y el 0,39 % de la superficie GEE. La matriz de confusión obtenida mediante puntos fue `[[96, 4], [92, 8]]`, con una exactitud del productor del 8 % para la clase inundada. La exactitud global ajustada del 95,8 % debe interpretarse con cuidado debido a la gran diferencia entre las clases inundada y no inundada.

La suma de las superficies de la tabla municipal es de **1.887,68 ha**, 3,27 ha más que el cálculo global del AOI. Se mantienen ambos resultados, ya que se han obtenido mediante cálculos zonales diferentes.

## Sentinel-2 y cobertura de nubes

El porcentaje despejado del AOI fue del 67,09 % el 31 de octubre, 19,20 % el 5 de noviembre, 99,80 % el 10 de noviembre y 6,68 % el 15 de noviembre. La imagen SWIR del 31 de octubre es la más cercana a la fecha de la DANA, pero solo permite observar parte de la zona. La del 10 de noviembre permite observarla casi por completo. Los cambios visibles en el suelo sirven como indicios, pero no permiten delimitar las zonas cubiertas por barro.

## Limitaciones

La superficie obtenida con GEE se considera una primera aproximación y no la superficie real confirmada de la inundación. La coincidencia con EMS es baja y el radar puede no detectar agua en zonas urbanas debido a efectos de doble rebote. Los resultados dependen de la fecha de captura de las imágenes, los umbrales utilizados, la resolución de 20 m y las capas de referencia.
