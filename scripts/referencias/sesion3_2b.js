/*******************************************************************************
 * APAIT · Proyecto GEE · Sesión 3 · Demo 3.2b
 * CARTOGRAFÍA MULTITEMPORAL: PÉRDIDA ANUAL DE HIELO
 *
 * Ejemplo: glaciar Pasterze (Austria), bajo el Grossglockner, 2016–2022.
 * Técnica: un composite de finales de verano por año, la misma clasificación
 * (NDSI) en todos ellos y la serie de superficies.
 ******************************************************************************/

// ===== 0. ZONA DE ESTUDIO Y PARÁMETROS ======================================
// Cuenca del glaciar: lengua (este) y circo bajo el Johannisberg (oeste)
var aoi = ee.Geometry.Polygon([[
  [-0.52, 39.30], [-0.30, 39.30], [-0.30, 39.47],
  [-0.52, 39.47], [-0.52, 39.30]
]]);

var ANIOS = [2016, 2017, 2018, 2019, 2020, 2021, 2022];
var DIA_INICIO = [8, 15];     // 15 de agosto
var DIA_FIN    = [9, 30];     // 30 de septiembre: mínimo de nieve estacional
var ESCALA = 20;
var UMBRAL_NDSI = 0.4;
var UMBRAL_NIR  = 0.11;       // separa nieve/hielo (NIR alto) de agua (NIR bajo)

Map.centerObject(aoi, 13);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['yellow']}, '0. AOI');

// ===== 1. DATOS: SENTINEL-2 NIVEL 1C (serie homogénea desde 2016) ============
var S2TOA = ee.ImageCollection('COPERNICUS/S2_HARMONIZED');
var CS    = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var BANDAS = ['B2', 'B3', 'B4', 'B8', 'B11', 'B12'];
var visNieve = {bands: ['B11', 'B8', 'B3'], min: 0, max: 0.6};   // nieve y hielo en cian
var visRGB   = {bands: ['B4', 'B3', 'B2'],  min: 0, max: 0.6};

function mascaraS2(img) {
  return img.select(BANDAS).divide(10000)
    .updateMask(img.select('cs_cdf').gte(0.60))
    .set('system:time_start', img.get('system:time_start'));
}

// Composite de finales de verano de un año
function compositeVerano(anio) {
  anio = ee.Number(anio);
  var col = S2TOA.filterBounds(aoi)
    .filterDate(ee.Date.fromYMD(anio, DIA_INICIO[0], DIA_INICIO[1]),
                ee.Date.fromYMD(anio, DIA_FIN[0], DIA_FIN[1]))
    .linkCollection(CS, ['cs_cdf'])
    .map(mascaraS2);
  return col.median().clip(aoi).set('anio', anio).set('n_escenas', col.size());
}

// ===== 2. MÁSCARA DE HIELO Y NIEVE (NDSI) ===================================
function hielo(img) {
  return img.normalizedDifference(['B3', 'B11']).gt(UMBRAL_NDSI)
    .and(img.select('B8').gt(UMBRAL_NIR))
    .rename('hielo');
}

// ===== 3. PRIMER Y ÚLTIMO AÑO: COMPOSITE, NDSI Y MÁSCARA =====================
var cIni = compositeVerano(ANIOS[0]);
var cFin = compositeVerano(ANIOS[ANIOS.length - 1]);
print('3. Escenas en el composite ' + ANIOS[0] + ':', cIni.get('n_escenas'));
print('3. Escenas en el composite ' + ANIOS[ANIOS.length - 1] + ':', cFin.get('n_escenas'));

Map.addLayer(cIni, visRGB,   '3a. Color verdadero ' + ANIOS[0], false);
Map.addLayer(cIni, visNieve, '3b. Nieve/hielo ' + ANIOS[0] + ' (cian)');
Map.addLayer(cFin, visNieve, '3c. Nieve/hielo ' + ANIOS[ANIOS.length - 1] + ' (cian)');
Map.addLayer(cFin.normalizedDifference(['B3', 'B11']),
  {min: -0.5, max: 1, palette: ['8b4513', 'ffffff', '00bfff']},
  '3d. NDSI ' + ANIOS[ANIOS.length - 1], false);
Map.addLayer(hielo(cIni).selfMask(), {palette: ['00bfff']}, '3e. Hielo ' + ANIOS[0]);
Map.addLayer(hielo(cFin).selfMask(), {palette: ['0000cd']}, '3f. Hielo ' + ANIOS[ANIOS.length - 1]);

// ===== 4. MÁSCARA DE CADA AÑO (capas desactivadas: activadlas en orden) ========
ANIOS.forEach(function (a) {
  Map.addLayer(hielo(compositeVerano(a)).selfMask(), {palette: ['4169e1']},
    '4. Hielo ' + a, false);
});

// ===== 5. CAMBIO ENTRE EL PRIMER Y EL ÚLTIMO AÑO =============================
var hIni = hielo(cIni);
var hFin = hielo(cFin);
var perdido = hIni.and(hFin.not()).selfMask().rename('ha');
var ganado  = hFin.and(hIni.not()).selfMask().rename('ha');
Map.addLayer(perdido, {palette: ['ff0000']}, '5a. Hielo perdido ' + ANIOS[0] + '–' + ANIOS[ANIOS.length - 1]);
Map.addLayer(ganado,  {palette: ['00ff00']}, '5b. Hielo "ganado" (nieve residual o error)', false);

var HA = ee.Image.pixelArea().divide(1e4);
print('5. Hielo perdido (ha):', perdido.multiply(HA).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('ha'));

// ===== 6. SERIE ANUAL DE SUPERFICIE =========================================
var serieHielo = ee.FeatureCollection(ee.List(ANIOS).map(function (a) {
  var img = compositeVerano(a);
  var ha = hielo(img).multiply(HA).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
  }).get('hielo');
  return ee.Feature(null, {anio: a, ha_hielo: ha, n_escenas: img.get('n_escenas')});
}));
print('6. Serie anual:', serieHielo);
print(ui.Chart.feature.byFeature({features: serieHielo, xProperty: 'anio', yProperties: ['ha_hielo']})
  .setChartType('ColumnChart')
  .setOptions({title: '6. Superficie de hielo y nieve a finales de verano (ha)',
               legend: {position: 'none'}, colors: ['4169e1'], vAxis: {title: 'ha'}}));

// ===== 7. ¿A QUÉ ALTITUD SE PIERDE EL HIELO? =================================
// Desglose del hielo perdido por franjas de 200 m de altitud (MDE SRTM)
var mde = ee.Image('USGS/SRTMGL1_003').clip(aoi);
Map.addLayer(ee.Terrain.hillshade(mde), {min: 0, max: 255}, '7a. Sombreado del relieve', false);
var franja = mde.divide(200).floor().multiply(200).toInt().rename('franja');
Map.addLayer(franja, {min: 0, max: 3600, palette: ['ffffcc', 'a1dab4', '41b6c4', '225ea8']},
  '7b. Franjas de altitud (200 m)', false);

var porFranja = ee.List(HA.addBands(franja).updateMask(perdido.mask()).reduceRegion({
  reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'franja'}),
  geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('groups'));
var tablaFranjas = ee.FeatureCollection(porFranja.map(function (g) {
  g = ee.Dictionary(g);
  return ee.Feature(null, {
    franja: ee.Number(g.get('franja')).format('%d').cat(' m'),
    ha: ee.Number(g.get('sum'))
  });
}));
print(ui.Chart.feature.byFeature({features: tablaFranjas, xProperty: 'franja', yProperties: ['ha']})
  .setChartType('ColumnChart')
  .setOptions({title: '7. Hielo perdido por franja de altitud (ha)', legend: {position: 'none'},
               colors: ['ff0000'], hAxis: {title: 'altitud (inicio de la franja)'}}));

// LIMITACIONES:
// - Un año frío deja nieve residual que se confunde con hielo (capa 5b).
// - Cloud Score+ puede enmascarar nieve como si fuera nube: revisad las capas 3b/3c.
// - El hielo cubierto de derrubios (lengua del Pasterze) no da NDSI alto y no se detecta.