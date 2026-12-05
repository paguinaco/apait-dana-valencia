var puntosAfectado = /* color: #d63000 */ee.FeatureCollection(
        [ee.Feature(
            ee.Geometry.Point([-0.4245126459998705, 39.42736616524336]),
            {
              "system:index": "0"
            }),
        ee.Feature(
            ee.Geometry.Point([-0.41180970410533924, 39.40773912721196]),
            {
              "system:index": "1"
            }),
        ee.Feature(
            ee.Geometry.Point([-0.38983704785533924, 39.422592529473185]),
            {
              "system:index": "2"
            })]),
    puntosNoAfectado = /* color: #98ff00 */ee.FeatureCollection(
        [ee.Feature(
            ee.Geometry.Point([-0.45163514355846424, 39.35360354635349]),
            {
              "system:index": "0"
            }),
        ee.Feature(
            ee.Geometry.Point([-0.46811463574596424, 39.372980416363816]),
            {
              "system:index": "1"
            }),
        ee.Feature(
            ee.Geometry.Point([-0.43790223340221424, 39.36767221950642]),
            {
              "system:index": "2"
            })]);


/*******************************************************************************
 * APAIT · Proyecto GEE · Sesión 3 · Demo 3.3
 * VALIDACIÓN, PRODUCTO DE REFERENCIA Y RANDOM FOREST
 *
 * Ejemplo: incendio de la Sierra de la Culebra (Sarracín–Ferreras, Zamora),
 *          15–24 de junio de 2022.
 *
 * PUNTOS DE VALIDACIÓN
 * - Modo recomendado (el de vuestro proyecto): dibujad con las herramientas de
 *   geometría dos capas de puntos de tipo FeatureCollection y renombradlas
 *   exactamente "puntosAfectado" y "puntosNoAfectado". Unos 30–50 por clase,
 *   fotointerpretados sobre los composites (capas 1a y 2a), distintos de los
 *   usados para ajustar el umbral. Volved a pulsar Run.
 * - Si no existen esas capas, el script genera PSEUDO-REFERENCIA automática
 *   solo para que la demo funcione. Esa exactitud sale inflada (se valida el
 *   mapa con datos derivados del mismo índice) y NO sirve para el proyecto.
 ******************************************************************************/

// ===== 0. ZONA DE ESTUDIO Y PARÁMETROS ======================================
// Polígono que engloba el área quemada (de Mahíde/Villardeciervos al valle del Tera)
var aoi = ee.Geometry.Polygon([[
  [-0.52, 39.30], [-0.30, 39.30], [-0.30, 39.47], [-0.52, 39.47], [-0.52, 39.30]
]]);
var PRE    = ['2024-10-01', '2024-10-28'];
var POST   = ['2024-10-30', '2024-11-15'];
var ESCALA = 20;                             // m
var MIN_PIXELES = 25;                        // 25 píxeles de 20 m = 1 ha

Map.centerObject(aoi, 10);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['yellow']}, '0. AOI');

// ===== 1. RESULTADO DE LA SESIÓN 2 ==========================================
// Composites → dNBR → umbral de Otsu → limpieza → máscaras auxiliares.
// Es la misma cadena de los scripts S2_3 y S2_4a, condensada.
var S2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED');
var CS = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var BANDAS = ['B2', 'B3', 'B4', 'B8', 'B11', 'B12'];

function mascaraS2(img) {
  return img.select(BANDAS).divide(10000)
    .updateMask(img.select('cs_cdf').gte(0.60))
    .set('system:time_start', img.get('system:time_start'));
}
function compositeS2(fechas) {
  return S2.filterBounds(aoi).filterDate(fechas[0], fechas[1])
    .linkCollection(CS, ['cs_cdf']).map(mascaraS2).median().clip(aoi);
}
function otsu(histograma) {
  histograma = ee.Dictionary(histograma);
  var cuentas = ee.Array(histograma.get('histogram'));
  var medias  = ee.Array(histograma.get('bucketMeans'));
  var n       = medias.length().get([0]);
  var total   = cuentas.reduce(ee.Reducer.sum(), [0]).get([0]);
  var suma    = medias.multiply(cuentas).reduce(ee.Reducer.sum(), [0]).get([0]);
  var media   = suma.divide(total);
  var varEntre = ee.List.sequence(1, n.subtract(1)).map(function (i) {
    var cA = cuentas.slice(0, 0, i);
    var nA = cA.reduce(ee.Reducer.sum(), [0]).get([0]);
    var mA = medias.slice(0, 0, i).multiply(cA)
      .reduce(ee.Reducer.sum(), [0]).get([0]).divide(nA);
    var nB = total.subtract(nA);
    var mB = suma.subtract(nA.multiply(mA)).divide(nB);
    return nA.multiply(mA.subtract(media).pow(2))
      .add(nB.multiply(mB.subtract(media).pow(2)));
  });
  return medias.slice(0, 0, n.subtract(1)).sort(varEntre).get([-1]);
}

var pre  = compositeS2(PRE);
var post = compositeS2(POST);
var dNBR = pre.normalizedDifference(['B8', 'B12'])
  .subtract(post.normalizedDifference(['B8', 'B12'])).rename('dNBR');
var umbral = ee.Number(otsu(dNBR.reduceRegion({
  reducer: ee.Reducer.histogram(255, 0.01),
  geometry: aoi, scale: ESCALA, maxPixels: 1e10, bestEffort: true
}).get('dNBR')));

var moda = dNBR.gt(umbral).unmask(0).clip(aoi)
  .focalMode({radius: 1, kernelType: 'square', units: 'pixels'});
var tam = moda.selfMask().connectedPixelCount({maxSize: 100, eightConnected: true});
var limpia = moda.updateMask(tam.gte(MIN_PIXELES)).unmask(0);

var aguaPerm = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').gt(80).unmask(0);
var wc = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map').clip(aoi);
var combustible = wc.eq(10).or(wc.eq(20)).or(wc.eq(30)).or(wc.eq(40));

// Máscara final 0/1 (1 = afectado) y clases de severidad USGS
var afectado = limpia.and(aguaPerm.not()).and(combustible).rename('afectado').clip(aoi);
var severidad = ee.Image(0)
  .where(dNBR.gte(0.10), 1).where(dNBR.gte(0.27), 2)
  .where(dNBR.gte(0.44), 3).where(dNBR.gte(0.66), 4)
  .updateMask(afectado).unmask(0).rename('severidad').toByte().clip(aoi);

var PALETA_SEV  = ['ffffff', 'fee08b', 'fdae61', 'f46d43', 'a50026'];
var NOMBRES_SEV = ['Sin afectar', 'Baja', 'Moderada-baja', 'Moderada-alta', 'Alta'];
print('1. Umbral de Otsu (dNBR):', umbral);
Map.addLayer(post, {bands: ['B12', 'B8', 'B4'], min: 0, max: 0.4}, '1a. Composite POST (SWIR)', false);
Map.addLayer(dNBR, {min: -0.2, max: 0.8,
  palette: ['1a9850', 'ffffbf', 'fdae61', 'd73027', '7b3294']}, '1b. dNBR', false);
Map.addLayer(afectado.selfMask(), {palette: ['a50026']}, '1c. Afectado (resultado de la sesión 2)');

// ===== 2. PUNTOS DE VALIDACIÓN ==============================================
Map.addLayer(pre, {bands: ['B12', 'B8', 'B4'], min: 0, max: 0.4}, '2a. Composite PRE (SWIR)', false);

var pred = afectado.rename('pred');   // predicción 0/1 que se va a validar
var validacion;

// Modo recomendado: si existen las importaciones `puntosAfectado` y
// `puntosNoAfectado` (dibujadas en el mapa), se usan; la propiedad `clase`
// se asigna aquí automáticamente (1 y 0).
if (typeof puntosAfectado !== 'undefined' && typeof puntosNoAfectado !== 'undefined') {
  validacion = ee.FeatureCollection(puntosAfectado).map(function (f) { return f.set('clase', 1); })
    .merge(ee.FeatureCollection(puntosNoAfectado).map(function (f) { return f.set('clase', 0); }));
  print('2. Validación con puntos DIBUJADOS (fotointerpretados).');
} else {
  // Pseudo-referencia: puntos muy probablemente quemados (dNBR alto y NIR bajo
  // tras el fuego) y muy probablemente intactos (sin cambio y vegetación densa)
  var seguroQuemado = dNBR.gt(0.44).and(post.select('B8').lt(0.15));
  var seguroIntacto = dNBR.abs().lt(0.05)
    .and(pre.normalizedDifference(['B8', 'B4']).gt(0.5));
  var claseRef = ee.Image(0).where(seguroQuemado, 1).rename('clase').toInt()
    .updateMask(seguroQuemado.or(seguroIntacto)).clip(aoi);
  validacion = claseRef.stratifiedSample({
    numPoints: 50, classBand: 'clase', region: aoi, scale: ESCALA,
    seed: 7, geometries: true, tileScale: 4
  });
  print('2. AVISO: validación con PSEUDO-REFERENCIA automática (solo para la demo).');
}

print('2. Nº de puntos por clase:', validacion.aggregate_histogram('clase'));
Map.addLayer(validacion.filter(ee.Filter.eq('clase', 1)), {color: 'ff0000'}, '2b. Puntos de referencia: afectado');
Map.addLayer(validacion.filter(ee.Filter.eq('clase', 0)), {color: '00ff00'}, '2c. Puntos de referencia: no afectado');

// Puntos propuestos por muestreo estratificado sobre la predicción: sirven de
// guía para fotointerpretar (se revisan uno a uno con el Inspector)
var candidatos = pred.stratifiedSample({
  numPoints: 40, classBand: 'pred', region: aoi, scale: ESCALA,
  seed: 42, geometries: true, tileScale: 4
});
Map.addLayer(candidatos, {color: 'ffff00'}, '2d. Puntos propuestos para fotointerpretar', false);

// ===== 3. VALOR PREDICHO EN CADA PUNTO ======================================
var muestras = pred.sampleRegions({
  collection: validacion, properties: ['clase'], scale: ESCALA, geometries: true, tileScale: 4
});
print('3. Muestras (clase = referencia, pred = mapa):', muestras.limit(10));

// Aciertos y errores en el mapa
var iguales = ee.Filter.equals({leftField: 'clase', rightField: 'pred'});
Map.addLayer(muestras.filter(iguales),       {color: 'ffffff'}, '3a. Aciertos (blanco)');
Map.addLayer(muestras.filter(iguales.not()), {color: '000000'}, '3b. Errores (negro)');

// ===== 4. MATRIZ DE CONFUSIÓN Y MÉTRICAS ====================================
var matriz = muestras.errorMatrix('clase', 'pred');
print('4. Matriz de confusión (filas = referencia, columnas = mapa; 0 = no afectado, 1 = afectado):', matriz);
print('4. Exactitud global:', matriz.accuracy());
print('4. Kappa:', matriz.kappa());
print('4. Exactitud del productor por clase (1 − omisión):', matriz.producersAccuracy());
print('4. Exactitud del usuario por clase (1 − comisión):', matriz.consumersAccuracy());

// ===== 5. PRODUCTO DE REFERENCIA: MODIS MCD64A1 (área quemada, 500 m) ========
// Solo la imagen de junio: en julio empezó el incendio de Losacio, al este
var ref = ee.ImageCollection('MODIS/061/MCD64A1')
  .filterDate('2024-10-01', '2024-11-15')
  .select('BurnDate').max().gt(0).unmask(0).rename('ref').clip(aoi);
Map.addLayer(ref.selfMask(), {palette: ['0000ff']}, '5a. Referencia MCD64A1 (500 m)');

// Mapa de acuerdo: 1 = solo referencia, 2 = solo nuestro mapa, 3 = ambos
var acuerdo = pred.multiply(2).add(ref).selfMask();
Map.addLayer(acuerdo, {min: 1, max: 3, palette: ['0000ff', 'ff0000', '800080']},
  '5b. Acuerdo (azul: solo MODIS · rojo: solo nuestro · morado: ambos)');

var HA = ee.Image.pixelArea().divide(1e4);
print('5. Superficie según nuestro mapa (ha):', pred.multiply(HA).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('pred'));
print('5. Superficie según MCD64A1 (ha):', ref.multiply(HA).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: 500, maxPixels: 1e10
}).get('ref'));

// Acuerdo en superficie: hectáreas de cada combinación
var haAcuerdo = ee.List(HA.addBands(acuerdo.rename('acuerdo')).reduceRegion({
  reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'acuerdo'}),
  geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('groups'));
print('5. Hectáreas por combinación (1 solo MODIS · 2 solo nuestro · 3 ambos):', haAcuerdo);

// ===== 6. (OPCIONAL) RANDOM FOREST ==========================================
// Predictores: bandas post + índices; entrenamiento con el 70 % de los puntos
var predictores = post
  .addBands(post.normalizedDifference(['B8', 'B4']).rename('NDVI_post'))
  .addBands(post.normalizedDifference(['B8', 'B12']).rename('NBR_post'))
  .addBands(dNBR);

var datos = predictores.sampleRegions({
  collection: validacion, properties: ['clase'], scale: ESCALA, tileScale: 4
}).randomColumn('azar', 7);
var entrenamiento = datos.filter(ee.Filter.lt('azar', 0.7));
var prueba        = datos.filter(ee.Filter.gte('azar', 0.7));
print('6. Puntos de entrenamiento / prueba:', entrenamiento.size(), prueba.size());

var rf = ee.Classifier.smileRandomForest(100).train({
  features: entrenamiento, classProperty: 'clase', inputProperties: predictores.bandNames()
});
var clasificado = predictores.classify(rf).clip(aoi);
Map.addLayer(clasificado.selfMask(), {palette: ['ff00ff']}, '6a. Clasificación Random Forest', false);

// Comparación con el método de umbral: 1 = solo umbral, 2 = solo RF, 3 = ambos
Map.addLayer(pred.add(clasificado.multiply(2)).selfMask(),
  {min: 1, max: 3, palette: ['ffa500', 'ff00ff', '800000']},
  '6b. Umbral frente a RF (naranja: solo umbral · rosa: solo RF · granate: ambos)', false);

var matrizRF = prueba.classify(rf).errorMatrix('clase', 'classification');
print('6. Matriz RF (puntos de prueba):', matrizRF);
print('6. Exactitud RF (prueba):', matrizRF.accuracy());
print('6. Importancia de las variables:', ee.Dictionary(rf.explain()).get('importance'));