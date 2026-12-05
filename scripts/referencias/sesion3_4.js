/*******************************************************************************
 * APAIT · Proyecto GEE · Sesión 3 · Demo 3.4
 * MAPA FINAL, PANEL DE RESULTADOS Y EXPORTACIÓN
 *
 * Ejemplo: incendio de la Sierra de la Culebra (Sarracín–Ferreras, Zamora),
 *          15–24 de junio de 2022.
 * 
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

// ===== 2. MAPA LIMPIO PARA PRESENTAR ========================================
// Se quitan las capas de trabajo y se deja solo lo que iría en una figura
Map.layers().reset();
Map.setOptions('SATELLITE');
Map.centerObject(aoi, 11);
Map.addLayer(post, {bands: ['B12', 'B8', 'B4'], min: 0, max: 0.4}, '2a. Composite POST (SWIR)', false);
Map.addLayer(severidad.selfMask(), {min: 0, max: 4, palette: PALETA_SEV}, '2b. Severidad');

// ===== 3. PERÍMETRO VECTORIAL (se dibuja antes de exportarlo) ================
var perimetro = afectado.selfMask().toInt().reduceToVectors({
  geometry: aoi, scale: ESCALA, geometryType: 'polygon',
  eightConnected: true, labelProperty: 'afectado', maxPixels: 1e10, tileScale: 4
});
print('3. Nº de polígonos del perímetro:', perimetro.size());
Map.addLayer(perimetro.style({color: '000000', fillColor: '00000000', width: 1}), {}, '3. Perímetro');
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['ffff00']}, '3b. AOI', false);

// ===== 4. LEYENDA ===========================================================
var leyenda = ui.Panel({style: {position: 'bottom-left', padding: '8px 12px'}});
leyenda.add(ui.Label('Severidad (dNBR, USGS)', {fontWeight: 'bold', margin: '0 0 6px 0'}));
NOMBRES_SEV.slice(1).forEach(function (nombre, i) {
  leyenda.add(ui.Panel([
    ui.Label('', {backgroundColor: '#' + PALETA_SEV[i + 1], padding: '8px', margin: '0 6px 4px 0'}),
    ui.Label(nombre, {margin: '0 0 4px 0'})
  ], ui.Panel.Layout.flow('horizontal')));
});
leyenda.add(ui.Panel([
  ui.Label('', {border: '2px solid black', padding: '6px', margin: '0 6px 4px 0'}),
  ui.Label('Perímetro', {margin: '0 0 4px 0'})
], ui.Panel.Layout.flow('horizontal')));
Map.add(leyenda);

// ===== 5. PANEL LATERAL CON TÍTULO, DATOS, CIFRA Y GRÁFICO =================
var HA = ee.Image.pixelArea().divide(1e4);
var panel = ui.Panel({style: {width: '330px', padding: '10px'}});
panel.add(ui.Label('Incendio de la Sierra de la Culebra (junio de 2022)',
  {fontSize: '18px', fontWeight: 'bold'}));
panel.add(ui.Label('Sentinel-2 L2A · pre ' + PRE.join(' a ') + ' · post ' + POST.join(' a ')));
panel.add(ui.Label('Método: dNBR, umbral de Otsu, limpieza morfológica y máscaras de agua y cobertura.',
  {fontSize: '12px', color: '555555'}));

var etiquetaArea = ui.Label('Calculando superficie...', {fontSize: '16px', color: 'a50026'});
panel.add(etiquetaArea);

// evaluate(): pide el valor al servidor SIN bloquear el navegador
afectado.multiply(HA).rename('ha').reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('ha').evaluate(function (v, error) {
  etiquetaArea.setValue(error ? 'Error: ' + error
    : 'Superficie afectada: ' + Math.round(v).toLocaleString('es-ES') + ' ha');
});

// Hectáreas por clase de severidad para el gráfico del panel
var grupos = ee.List(HA.addBands(severidad.selfMask()).reduceRegion({
  reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'clase'}),
  geometry: aoi, scale: ESCALA, maxPixels: 1e10, tileScale: 4
}).get('groups'));
var haSev = ee.FeatureCollection(grupos.map(function (g) {
  g = ee.Dictionary(g);
  return ee.Feature(null, {
    clase: ee.List(NOMBRES_SEV).get(ee.Number(g.get('clase'))),
    ha: ee.Number(g.get('sum')).round()
  });
}));
panel.add(ui.Chart.feature.byFeature({features: haSev, xProperty: 'clase', yProperties: ['ha']})
  .setChartType('ColumnChart')
  .setOptions({title: 'Hectáreas por severidad', legend: {position: 'none'}, colors: ['f46d43']}));
panel.add(ui.Label('APAIT · Grado en Ingeniería Informática', {fontSize: '11px', color: '888888'}));
ui.root.insert(0, panel);

// ===== 6. EXPORTACIONES =====================================================
// Sistema de referencia oficial en la España peninsular: ETRS89 / UTM 30N.
// Cambiadlo según vuestra zona (ver README).
var CRS = 'EPSG:25830';

// 6a. Ráster de clases de severidad (GeoTIFF, 1 byte por píxel)
Export.image.toDrive({
  image: severidad, description: 'severidad_culebra', folder: 'APAIT',
  region: aoi, scale: ESCALA, crs: CRS, maxPixels: 1e10
});

// 6b. dNBR continuo (GeoTIFF en coma flotante)
Export.image.toDrive({
  image: dNBR.toFloat(), description: 'dNBR_culebra', folder: 'APAIT',
  region: aoi, scale: ESCALA, crs: CRS, maxPixels: 1e10
});

// 6c. Perímetro (Shapefile)
Export.table.toDrive({
  collection: perimetro, description: 'perimetro_culebra', folder: 'APAIT', fileFormat: 'SHP'
});

// 6d. Tabla de hectáreas por severidad (CSV)
Export.table.toDrive({
  collection: haSev, description: 'ha_severidad_culebra', folder: 'APAIT',
  fileFormat: 'CSV', selectors: ['clase', 'ha']
});

// 6e. Composite post en color SWIR, como imagen RGB de 8 bits para figuras
Export.image.toDrive({
  image: post.visualize({bands: ['B12', 'B8', 'B4'], min: 0, max: 0.4}),
  description: 'composite_post_rgb', folder: 'APAIT',
  region: aoi, scale: ESCALA, crs: CRS, maxPixels: 1e10
});

print('6. Exportaciones preparadas: abrid la pestaña Tasks y pulsad Run en cada una.');