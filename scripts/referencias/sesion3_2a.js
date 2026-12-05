
/*******************************************************************************
 * APAIT · Proyecto GEE · Sesión 3 · Demo 3.2a
 * CARTOGRAFÍA MULTITEMPORAL: AVANCE DE COLADAS DE LAVA
 *
 * DANA Valencia
 ******************************************************************************/

// ===== 0. ZONA DE ESTUDIO Y PARÁMETROS ======================================
// Desde Leilani Estates (oeste) hasta Kapoho y la línea de costa (este)
var aoi = ee.Geometry.Polygon([[
  [-0.52, 39.30], [-0.30, 39.30], [-0.30, 39.47],
  [-0.52, 39.47], [-0.52, 39.30]
]]);
var PRE  = ['2024-10-01', '2024-10-28'];   // referencia anterior a la DANA
var POST = ['2024-10-30', '2024-11-15'];   // primera pasada posterior a la DANA
var ESCALA   = 20;
var INICIO_ERUPCION = ee.Date('2024-10-29');

Map.centerObject(aoi, 12);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['yellow']}, '0. AOI');

// ===== 1. DATOS: SENTINEL-2 NIVEL 1C ========================================
// En 2018, fuera de Europa, el nivel 2A no tiene cobertura completa:
// se usa el nivel 1C (reflectancia en el techo de la atmósfera).
var S2TOA = ee.ImageCollection('COPERNICUS/S2_HARMONIZED');
var CS    = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var BANDAS = ['B2', 'B3', 'B4', 'B8', 'B11', 'B12'];
var visSWIR = {bands: ['B12', 'B8', 'B4'], min: 0, max: 0.5};

function mascaraS2(img) {
  return img.select(BANDAS).divide(10000)
    .updateMask(img.select('cs_cdf').gte(0.60))
    .set('system:time_start', img.get('system:time_start'));
}

// linkCollection descarta las escenas sin Cloud Score+ (evita imágenes sin bandas)
var preLava = S2TOA.filterBounds(aoi).filterDate(PRE[0], PRE[1])
  .linkCollection(CS, ['cs_cdf']).map(mascaraS2).median().clip(aoi);
Map.addLayer(preLava, visSWIR, '1. Composite antes de la erupción (SWIR)');

var escenas = S2TOA.filterBounds(aoi).filterDate(POST[0], POST[1])
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 80))
  .linkCollection(CS, ['cs_cdf'])
  .map(mascaraS2);
print('1. Nº de escenas durante la erupción:', escenas.size());

// ===== 2. UNA ESCENA DURANTE LA ERUPCIÓN ====================================
// Se ordena ANTES de enmascarar: mascaraS2 no conserva la nubosidad
var escenaEj = mascaraS2(ee.Image(
  S2TOA.filterBounds(aoi).filterDate(POST[0], POST[1])
    .linkCollection(CS, ['cs_cdf'])
    .sort('CLOUDY_PIXEL_PERCENTAGE').first())).clip(aoi);
print('2. Fecha de la escena de ejemplo:',
  ee.Date(escenaEj.get('system:time_start')).format('YYYY-MM-dd'));
Map.addLayer(escenaEj, visSWIR, '2. Escena durante la erupción (lava caliente en rojo-amarillo)');

// ===== 3. CLASIFICACIÓN DE LAVA EN UNA FECHA ================================
// Lava caliente: emite en el SWIR, así que B12 supera al NIR (B8)
// Lava fría nueva: muy oscura en NIR y mucho más oscura que antes
var UMBRAL_B12      = 0.30;
var UMBRAL_NIR_LAVA = 0.12;
var CAIDA_NIR       = 0.08;

function lava(img) {
  var caliente = img.select('B12').gt(img.select('B8'))
    .and(img.select('B12').gt(UMBRAL_B12));
  var fria = img.select('B8').lt(UMBRAL_NIR_LAVA)
    .and(preLava.select('B8').subtract(img.select('B8')).gt(CAIDA_NIR));
  // 2 = caliente, 1 = fría, 0 = no lava
  return caliente.multiply(2).add(fria.and(caliente.not())).rename('lava');
}
Map.addLayer(lava(escenaEj).selfMask(), {min: 1, max: 2, palette: ['444444', 'ff4500']},
  '3. Lava en esa fecha (gris = fría, naranja = caliente)');

// ===== 4. MISMA CLASIFICACIÓN EN TODAS LAS FECHAS ===========================
// Cada escena se convierte en una imagen con el día de detección (días desde
// el inicio de la erupción) en los píxeles de lava.
var lavaPorFecha = escenas.map(function (img) {
  var dia = ee.Date(img.get('system:time_start')).difference(INICIO_ERUPCION, 'day');
  return ee.Image.constant(dia).toInt16().rename('dia')
    .updateMask(lava(img).gt(0))
    .set('system:time_start', img.get('system:time_start'));
});

// ===== 5. MAPA DE PRIMERA DETECCIÓN =========================================
var llegada = lavaPorFecha.min().clip(aoi);
Map.addLayer(llegada, {min: 0, max: 120,
  palette: ['ffff00', 'ff8000', 'ff0000', '800000', '000000']},
  '5. Día de primera detección (amarillo = mayo · negro = septiembre)');

// Nº de veces que se detecta lava en cada píxel: los detectados una sola vez
// suelen ser falsos positivos (sombras, nubes no enmascaradas)
var nDetecciones = lavaPorFecha.count().clip(aoi);
Map.addLayer(nDetecciones, {min: 1, max: 10, palette: ['ffffcc', 'fd8d3c', '800026']},
  '5b. Nº de detecciones por píxel', false);
var llegadaFiable = llegada.updateMask(nDetecciones.gte(2));
Map.addLayer(llegadaFiable, {min: 0, max: 120,
  palette: ['ffff00', 'ff8000', 'ff0000', '800000', '000000']},
  '5c. Primera detección (al menos 2 detecciones)', false);

// ===== 6. SUPERFICIE ACUMULADA DE LAVA ======================================
// Se calcula a partir del mapa de llegada (una sola reducción, muy ligera):
// hectáreas por día de primera detección y suma acumulada.
var HA = ee.Image.pixelArea().divide(1e4);
var porDia = ee.List(HA.addBands(llegadaFiable).reduceRegion({
  reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'dia'}),
  geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('groups'));

// Grupos ordenados por día
var diasOrdenados = ee.FeatureCollection(porDia.map(function (g) {
  g = ee.Dictionary(g);
  return ee.Feature(null, {dia: g.get('dia'), ha: g.get('sum')});
})).sort('dia').toList(500);

// Suma acumulada con iterate(): cada paso añade las hectáreas nuevas de ese día
var acumulada = ee.FeatureCollection(ee.List(diasOrdenados.iterate(function (f, lista) {
  f = ee.Feature(f);
  lista = ee.List(lista);
  var anterior = ee.Number(ee.Algorithms.If(lista.size().gt(0),
    ee.Feature(lista.get(-1)).get('ha_acumuladas'), 0));
  var dia = ee.Number(f.get('dia'));
  return lista.add(ee.Feature(null, {
    'system:time_start': INICIO_ERUPCION.advance(dia, 'day').millis(),
    dia: dia,
    ha_nuevas: f.get('ha'),
    ha_acumuladas: anterior.add(f.get('ha'))
  }));
}, ee.List([]))));

print('6. Superficie de lava acumulada:', acumulada);
print(ui.Chart.feature.byFeature({
  features: acumulada, xProperty: 'system:time_start', yProperties: ['ha_acumuladas']
}).setChartType('LineChart').setOptions({
  title: '6. Superficie cubierta por lava (ha acumuladas)', vAxis: {title: 'ha'},
  pointSize: 3, lineWidth: 2, legend: {position: 'none'}, colors: ['b22222']
}));

// ===== 7. NUEVA TIERRA GANADA AL MAR ========================================
// Píxeles que eran agua antes (MNDWI > 0) y ahora tienen lava
var mar = preLava.normalizedDifference(['B3', 'B11']).gt(0);
Map.addLayer(mar.selfMask(), {palette: ['1e90ff']}, '7a. Agua antes de la erupción', false);
var tierraNueva = mar.and(llegadaFiable.mask()).selfMask().rename('ha');
Map.addLayer(tierraNueva, {palette: ['00ff00']}, '7b. Tierra nueva ganada al mar');
print('7. Tierra nueva ganada al mar (ha):', tierraNueva.multiply(HA).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('ha'));

// ===== 8. SUPERFICIE TOTAL Y COBERTURA AFECTADA =============================
var lavaFinal = llegadaFiable.mask().rename('ha').selfMask();
print('8. Superficie total cubierta por lava (ha):', lavaFinal.multiply(HA).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('ha'));

// Qué había antes donde llegó la lava (WorldCover es de 2020–2021: posterior a la
// erupción, así que aquí se usa NDVI previo como aproximación de vegetación)
var vegetacionPrevia = preLava.normalizedDifference(['B8', 'B4']).gt(0.5);
Map.addLayer(lavaFinal.and(vegetacionPrevia).selfMask(), {palette: ['006400']},
  '8. Lava sobre vegetación densa previa', false);
