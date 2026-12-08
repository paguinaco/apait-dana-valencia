/******************************************************************************
 * APAIT · Grupo C · DANA de Valencia (29/10/2024)
 * Detección preliminar de inundación con Sentinel-1 VV
 * AOI municipal, contraste con Copernicus EMS y apoyo visual Sentinel-2.
 * Las superficies son provisionales: la comparación con EMS muestra baja
 * coincidencia y EMS no equivale a observaciones de campo.
 ******************************************************************************/

// 1. AOI: municipios seleccionados del asset IGN.
var limitesMunicipales = ee.FeatureCollection(
  'projects/apait-509517/assets/recintos_municipales_inspire_peninbal_etrs89'
);
var nombresMunicipios = [
  'Alaquàs', 'Albal', 'Alcàsser', 'Aldaia', 'Alfafar',
  'Benetússer', 'Beniparrell', 'Catarroja', 'Llocnou de la Corona',
  'Manises', 'Massanassa', 'Mislata', 'Paiporta', 'Picanya',
  'Picassent', 'Quart de Poblet', 'Sedaví', 'Silla', 'Torrent',
  'Xirivella'
];

// El rectángulo auxiliar selecciona el municipio Torrent de Valencia.
var rectanguloTorrent = ee.Geometry.Rectangle([-0.52, 39.30, -0.30, 39.47]);
var municipios = limitesMunicipales
  .filter(ee.Filter.inList('NAMEUNIT', nombresMunicipios))
  .filter(ee.Filter.neq('NAMEUNIT', 'Torrent'))
  .merge(
    limitesMunicipales
      .filter(ee.Filter.eq('NAMEUNIT', 'Torrent'))
      .filterBounds(rectanguloTorrent)
  );
var aoi = municipios.geometry();

Map.centerObject(aoi, 11);
Map.addLayer(ee.Image().byte().paint(aoi, 0, 2),
  {palette: ['ffff00']}, 'AOI municipal');
print('Número de municipios del AOI:', municipios.size());

// 2. Parámetros del análisis.
var PRE_INICIO = '2024-10-01';
var PRE_FIN = '2024-10-29'; // fecha final exclusiva
var FECHA_POST = '2024-10-31';
var ESCALA_M = 20;
var RADIO_SPECKLE_M = 50;
var CAIDA_MINIMA_DB = 3;
var OCURRENCIA_AGUA_JRC = 80;
var PENDIENTE_MAX_GRADOS = 5;
var MIN_PIXELES_CONECTADOS = 10;
var ORBITA_RELATIVA = 103;
var SENTIDO_PASADA = 'ASCENDING';

// 3. Sentinel-1: misma pasada y órbita en PRE y POST.
var sentinel1 = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(aoi)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
  .filter(ee.Filter.eq('orbitProperties_pass', SENTIDO_PASADA))
  .filter(ee.Filter.eq('relativeOrbitNumber_start', ORBITA_RELATIVA))
  .select('VV');

var escenasPre = sentinel1.filterDate(PRE_INICIO, PRE_FIN);
var escenasPost = sentinel1.filterDate(FECHA_POST, '2024-11-01');
print('Escenas S1 PRE:', escenasPre.size());
print('Fechas S1 PRE:', escenasPre.aggregate_array('system:time_start')
  .map(function(t) { return ee.Date(t).format('YYYY-MM-dd HH:mm', 'UTC'); }));
print('Escenas S1 POST del 31/10:', escenasPost.size());

// Tiempo desde el máximo modelado de la rambla del Poyo.
// 19:35 en Valencia el 29/10 equivale a 18:35 UTC.
var picoModeladoPoyoUTC = ee.Date('2024-10-29T18:35:00Z');
var escenaPostTiempo = ee.Image(escenasPost.sort('system:time_start').first());
var instantePostUTC = ee.Date(escenaPostTiempo.get('system:time_start'));

print('Escena POST en hora local:', instantePostUTC.format('YYYY-MM-dd HH:mm', 'Europe/Madrid'));
print('Horas desde el máximo modelado del Poyo:', instantePostUTC.difference(picoModeladoPoyoUTC, 'hour'));

var vvPre = escenasPre.median().clip(aoi);
var vvPost = escenasPost.mosaic().clip(aoi);
function suavizarSpeckle(imagen) {
  return imagen.focalMedian(RADIO_SPECKLE_M, 'circle', 'meters');
}
var vvPreSuave = suavizarSpeckle(vvPre);
var vvPostSuave = suavizarSpeckle(vvPost);
var cambioVV = vvPostSuave.subtract(vvPreSuave).rename('cambioVV');

Map.addLayer(vvPreSuave, {min: -25, max: 0}, 'S1 VV PRE', false);
Map.addLayer(vvPostSuave, {min: -25, max: 0}, 'S1 VV POST 31 oct', false);
Map.addLayer(cambioVV, {
  min: -8, max: 8, palette: ['0000ff', 'ffffff', 'ff0000']
}, 'Cambio VV POST - PRE (dB)', false);

// Histograma y umbral automático de Otsu para VV POST.
print(ui.Chart.image.histogram({
  image: vvPostSuave,
  region: aoi,
  scale: ESCALA_M,
  maxBuckets: 200,
  maxPixels: 1e10
}).setOptions({
  title: 'Histograma de Sentinel-1 VV POST (dB)',
  hAxis: {title: 'VV (dB)'},
  vAxis: {title: 'Número de píxeles'},
  legend: {position: 'none'}
}));

function otsu(histograma) {
  histograma = ee.Dictionary(histograma);
  var cuentas = ee.Array(histograma.get('histogram'));
  var medias = ee.Array(histograma.get('bucketMeans'));
  var n = medias.length().get([0]);
  var total = cuentas.reduce(ee.Reducer.sum(), [0]).get([0]);
  var suma = medias.multiply(cuentas).reduce(ee.Reducer.sum(), [0]).get([0]);
  var mediaGlobal = suma.divide(total);
  var varianzaEntreClases = ee.List.sequence(1, n.subtract(1)).map(function(i) {
    var cuentasA = cuentas.slice(0, 0, i);
    var totalA = cuentasA.reduce(ee.Reducer.sum(), [0]).get([0]);
    var mediaA = medias.slice(0, 0, i).multiply(cuentasA)
      .reduce(ee.Reducer.sum(), [0]).get([0]).divide(totalA);
    var totalB = total.subtract(totalA);
    var mediaB = suma.subtract(totalA.multiply(mediaA)).divide(totalB);
    return totalA.multiply(mediaA.subtract(mediaGlobal).pow(2))
      .add(totalB.multiply(mediaB.subtract(mediaGlobal).pow(2)));
  });
  return medias.slice(0, 0, n.subtract(1))
    .sort(varianzaEntreClases).get([-1]);
}

var histogramaVV = vvPostSuave.reduceRegion({
  reducer: ee.Reducer.histogram(255, 0.1),
  geometry: aoi,
  scale: ESCALA_M,
  maxPixels: 1e10,
  bestEffort: true
}).get('VV');
var umbralOtsuVV = ee.Number(otsu(histogramaVV));
print('Umbral Otsu VV POST (dB):', umbralOtsuVV);

// 4. Máscara inicial: Otsu + caída VV + exclusión de agua permanente + pendiente.
var aguaPost = vvPostSuave.lt(umbralOtsuVV);
var caidaVV = cambioVV.lt(-CAIDA_MINIMA_DB);
var aguaPermanente = ee.Image('JRC/GSW1_4/GlobalSurfaceWater')
  .select('occurrence').clip(aoi)
  .gt(OCURRENCIA_AGUA_JRC).unmask(0);
var pendiente = ee.Terrain.slope(ee.Image('USGS/SRTMGL1_003')).clip(aoi);
var zonaLlana = pendiente.lt(PENDIENTE_MAX_GRADOS);
var candidataInundacion = aguaPost
  .and(caidaVV)
  .and(aguaPermanente.not())
  .and(zonaLlana);
var pixelesConectados = candidataInundacion.selfMask().connectedPixelCount({
  maxSize: 50,
  eightConnected: true
});
var inundacion = candidataInundacion
  .updateMask(pixelesConectados.gte(MIN_PIXELES_CONECTADOS))
  .selfMask()
  .rename('inundacion');
Map.addLayer(inundacion, {palette: ['0000ff']}, 'Inundación GEE preliminar');

// 5. Referencia Copernicus EMS. Para las superficies se usa solo Flooded area.
var ems = ee.FeatureCollection(
  'projects/apait-509517/assets/ems_horta_sud_observed_event'
);
var emsAgua = ems.filter(ee.Filter.eq('notation', 'Flooded area'));
var emsTraza = ems.filter(ee.Filter.eq('notation', 'Flood trace'));
Map.addLayer(emsAgua.style({
  color: 'ffff00', fillColor: '00000000', width: 2
}), {}, 'EMS · Flooded area');
Map.addLayer(emsTraza.style({
  color: 'ff8c00', fillColor: '00000000', width: 1
}), {}, 'EMS · Flood trace', false);

var proyeccionS1 = vvPost.projection();
var emsRaster = ee.Image(0).byte()
  .paint(emsAgua, 1)
  .rename('EMS')
  .setDefaultProjection(proyeccionS1)
  .clip(aoi);
var geeRaster = inundacion.unmask(0).gt(0).clip(aoi).rename('GEE');
var geeBool = geeRaster.eq(1);
var emsBool = emsRaster.eq(1);
var soloGEE = geeBool.and(emsBool.not());
var soloEMS = geeBool.not().and(emsBool);
var ambos = geeBool.and(emsBool);

var acuerdo = ee.Image(0)
  .where(soloGEE, 1)
  .where(soloEMS, 2)
  .where(ambos, 3)
  .updateMask(soloGEE.or(soloEMS).or(ambos))
  .rename('clase');
Map.addLayer(acuerdo, {
  min: 1, max: 3, palette: ['e31a1c', 'ffcc00', '1a9641']
}, 'Acuerdo GEE - EMS (1 GEE, 2 EMS, 3 ambos)', false);

var areaHa = ee.Image.pixelArea().divide(10000).rename('ha');
var hectareasGEE = areaHa.updateMask(geeBool).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, crs: proyeccionS1,
  scale: ESCALA_M, maxPixels: 1e10, tileScale: 4
}).get('ha');
print('Superficie GEE preliminar (ha):', hectareasGEE);
var resumenAcuerdo = areaHa.addBands(acuerdo).reduceRegion({
  reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'clase'}),
  geometry: aoi, crs: proyeccionS1, scale: ESCALA_M,
  maxPixels: 1e10, tileScale: 4
});
print('Acuerdo GEE vs EMS en hectáreas (1=solo GEE, 2=solo EMS, 3=ambos):',
  resumenAcuerdo);

// 6. Validación por muestra aleatoria estratificada contra EMS.
// Clase 0 significa “EMS no cartografió Flooded area”, no verdad de campo.
var imagenValidacion = emsRaster.unmask(0).rename('referencia')
  .addBands(geeRaster.unmask(0).rename('clasificacion'))
  .toInt8();
var puntosValidacion = imagenValidacion.stratifiedSample({
  numPoints: 100,
  classBand: 'referencia',
  region: aoi,
  scale: ESCALA_M,
  seed: 2024,
  classValues: [0, 1],
  classPoints: [100, 100],
  geometries: true,
  tileScale: 4
});
var matrizValidacion = puntosValidacion.errorMatrix(
  'referencia', 'clasificacion', [0, 1]
);
print('Número de puntos de validación:', puntosValidacion.size());
print('Matriz de confusión por puntos (filas EMS, columnas GEE):',
  matrizValidacion);
print('Exactitud del productor [clase 0, clase 1]:',
  matrizValidacion.producersAccuracy());

// Exactitudes del usuario ponderadas por la proporción real de clases EMS.
var areaTotalAOI = ee.Number(areaHa.reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, crs: proyeccionS1,
  scale: ESCALA_M, maxPixels: 1e10, tileScale: 4
}).get('ha'));
var areaEMS1 = ee.Number(areaHa.updateMask(emsBool).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, crs: proyeccionS1,
  scale: ESCALA_M, maxPixels: 1e10, tileScale: 4
}).get('ha'));
var peso1 = areaEMS1.divide(areaTotalAOI);
var peso0 = ee.Number(1).subtract(peso1);
var n00 = ee.Number(puntosValidacion
  .filter(ee.Filter.eq('referencia', 0))
  .filter(ee.Filter.eq('clasificacion', 0)).size());
var n01 = ee.Number(puntosValidacion
  .filter(ee.Filter.eq('referencia', 0))
  .filter(ee.Filter.eq('clasificacion', 1)).size());
var n10 = ee.Number(puntosValidacion
  .filter(ee.Filter.eq('referencia', 1))
  .filter(ee.Filter.eq('clasificacion', 0)).size());
var n11 = ee.Number(puntosValidacion
  .filter(ee.Filter.eq('referencia', 1))
  .filter(ee.Filter.eq('clasificacion', 1)).size());
var p00 = n00.divide(100);
var p01 = n01.divide(100);
var p10 = n10.divide(100);
var p11 = n11.divide(100);
var c00 = peso0.multiply(p00);
var c01 = peso0.multiply(p01);
var c10 = peso1.multiply(p10);
var c11 = peso1.multiply(p11);
var exactitudUsuario0 = c00.divide(c00.add(c10));
var exactitudUsuario1 = c11.divide(c01.add(c11));
var exactitudGlobalAjustada = c00.add(c11);
print('Proporción EMS Flooded area dentro del AOI:', peso1);
print('Exactitud del usuario ajustada [clase 0, clase 1]:',
  ee.List([exactitudUsuario0, exactitudUsuario1]));
print('Exactitud global ajustada (interpretar con cautela):',
  exactitudGlobalAjustada);

// 7. Superficie preliminar por municipio y cobertura.
var worldCover = ee.ImageCollection('ESA/WorldCover/v200').first()
  .select('Map').clip(aoi).unmask(0);
var cultivo = geeBool.and(worldCover.eq(40));
var urbano = geeBool.and(worldCover.eq(50));
var otrasCoberturas = geeBool.and(worldCover.neq(0))
  .and(worldCover.neq(40)).and(worldCover.neq(50));
var sinDatoCobertura = geeBool.and(worldCover.eq(0));
var bandasSuperficie = areaHa.multiply(geeBool).rename('GEE_ha')
  .addBands(areaHa.multiply(cultivo).rename('cultivos_ha'))
  .addBands(areaHa.multiply(urbano).rename('urbano_ha'))
  .addBands(areaHa.multiply(otrasCoberturas).rename('otras_coberturas_ha'))
  .addBands(areaHa.multiply(sinDatoCobertura).rename('sin_dato_WorldCover_ha'))
  .addBands(areaHa.multiply(emsBool).rename('EMS_Flooded_area_ha'))
  .addBands(areaHa.multiply(geeBool.and(emsBool)).rename('solape_GEE_EMS_ha'));

var tablaMunicipal = municipios.map(function(municipio) {
  var valores = bandasSuperficie.reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: municipio.geometry(),
    crs: proyeccionS1,
    scale: ESCALA_M,
    maxPixels: 1e10,
    tileScale: 4
  });
  return ee.Feature(null, {
    municipio: municipio.get('NAMEUNIT'),
    GEE_ha: valores.get('GEE_ha', 0),
    cultivos_ha: valores.get('cultivos_ha', 0),
    urbano_ha: valores.get('urbano_ha', 0),
    otras_coberturas_ha: valores.get('otras_coberturas_ha', 0),
    sin_dato_WorldCover_ha: valores.get('sin_dato_WorldCover_ha', 0),
    EMS_Flooded_area_ha: valores.get('EMS_Flooded_area_ha', 0),
    solape_GEE_EMS_ha: valores.get('solape_GEE_EMS_ha', 0)
  });
}).sort('municipio');
print('Superficie preliminar, desglose por municipio (ha):', tablaMunicipal);
Export.table.toDrive({
  collection: tablaMunicipal,
  description: 'APAIT_DANA_superficie_por_municipio',
  fileNamePrefix: 'APAIT_DANA_superficie_por_municipio',
  fileFormat: 'CSV',
  selectors: [
    'municipio',
    'GEE_ha',
    'cultivos_ha',
    'urbano_ha',
    'otras_coberturas_ha',
    'sin_dato_WorldCover_ha',
    'EMS_Flooded_area_ha',
    'solape_GEE_EMS_ha'
  ]
});
var resumenCoberturas = bandasSuperficie.select([
  'GEE_ha', 'cultivos_ha', 'urbano_ha', 'otras_coberturas_ha',
  'sin_dato_WorldCover_ha'
]).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, crs: proyeccionS1,
  scale: ESCALA_M, maxPixels: 1e10, tileScale: 4
});
print('Superficie GEE preliminar por cobertura (ha):', resumenCoberturas);

// 8. Sentinel-2: apoyo visual para inspeccionar el suelo/barro tras el episodio.
// cs_cdf >= 0.60 conserva píxeles despejados; no se usa para medir inundación.
var sentinel2Post = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(aoi)
  .filterDate('2024-10-30', '2024-11-16')
  .select(['B2', 'B3', 'B4', 'B8', 'B11', 'B12']);
var cloudScorePlus = ee.ImageCollection(
  'GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED'
);

function mosaicoS2Despejado(fecha) {
  var inicio = ee.Date(fecha);
  return sentinel2Post
    .filterDate(inicio, inicio.advance(1, 'day'))
    .linkCollection(cloudScorePlus, ['cs_cdf'])
    .map(function(imagen) {
      return imagen.updateMask(imagen.select('cs_cdf').gte(0.60));
    })
    .median()
    .clip(aoi);
}
var s2_31Oct = mosaicoS2Despejado('2024-10-31');
var s2_10Nov = mosaicoS2Despejado('2024-11-10');
var visualSWIR = {bands: ['B12', 'B8', 'B4'], min: 0, max: 3000};
Map.addLayer(s2_31Oct, visualSWIR, 'S2 31 oct · SWIR · cobertura parcial', false);
Map.addLayer(s2_10Nov, visualSWIR, 'S2 10 nov · SWIR · AOI despejado', false);