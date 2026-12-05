var geometry = /* color: #d63000 */ee.Geometry.Polygon(
        [[[-0.42888507952325794, 39.470779678942534],
          [-0.45772419085138294, 39.4809824939009],
          [-0.5047594081365392, 39.470779678942534],
          [-0.5092226039373204, 39.434991752549166],
          [-0.4930864345037267, 39.40289953500078],
          [-0.43918476214044544, 39.36006916611858],
          [-0.39661274065607044, 39.357945543230535],
          [-0.36159381975763294, 39.427991005834166],
          [-0.40622577776544544, 39.44124927059672]]]),
    rect = /* color: #98ff00 */ee.Geometry.MultiPoint();

    var aoi= geometry;
var PRE = ['2024-10-01', '2024-10-28'];
var POST = ['2024-10-30', '2024-11-15'];
/*
//Rectangulo por coordenadas
var rect = ee.Geometry.Rectangle([-0.52, 39.30,-0.30, 39.47]);
Map.addLayer(rect, {color: 'yellow'}, '2, Rectangulo');

//Coleccion filtrada por zona y fechas
var s2=ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(aoi)
  .filterDate(POST[0], POST[1]);
print('4. Nº de imagenes post:', s2.size());

//Fechas disponibles (operacion en servidor, sin bucles for)
print('5. Fechas:', s2.aggregate_array('system:time_start')
  .map(function (t){ return ee.Date(t).format('YYYY-MM-dd'); }))

//Nubosidad de cada escena, para elegir ventanas
print(ui.Chart.feature.byFeature({
  features: s2, xProperty: 'system:time_start', yProperties: ['CLOUDY_PIXEL_PERCENTAGE']
}).setOptions({title: '6.Nubosidad por escena (%)'}));

//Una imagen concreta: propiedades en consola y vista en el mapa
var primera=s2.first();
print('7. Primera imagen: ', primera);
Map.addLayer(primera, {bands: ['B4', 'B3', 'B2'], min:0, max:3000}, '7.Primera imagen');

//Todas las huellas de las escenas: se ve cómo se cubre el ADI
Map.addLayer(ee.FeatureCollection(s2.map(function(img){ return ee.Feature(img.geometry()); })), 
{color: 'white'}, '8.Huellas de las escenas', false);

*/

var S2= ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED');
var S2TOA=ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED');
var CS= ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var BANDAS=['B2', 'B3', 'B4', 'B8', 'B11', 'B12'];
var visRGB= {bands: ['B4', 'B3', 'B2'], min:0, max:0.3};

var colPost= S2.filterBounds(aoi).filterDate(POST[0], POST[1]);

//1.Imagen menos nubosa, sin tocar (valores 0-10000)
var menosNubosa=colPost.sort('CLOUDY_PIXEL_PERCENTAGE').first();
Map.addLayer(menosNubosa.clip(aoi), {bands:['B4', 'B3', 'B2'], min:0, max:3000}, '1.Menos nubosa');

//2. Mediana sin enmascarar: restos de nubes y sombras
Map.addLayer(colPost.median().divide(10000).clip(aoi), visRGB, '2.Mediana sin mascara');

//3.Probabilidad de cielo despejado de Cloud Score+ (0=nube, 1=despejado)
var colCS=colPost.linkCollection(CS, ['cs_cdf']);
Map.addLayer(ee.Image(colCS.sort('CLOUDY_PIXEL_PERCENTAGE', false).first())
    .select('cs_cdf')
    .clip(aoi),
  {min:0, max:1, palette:['black', 'white']},
  '3. cs_cdf de la escena más nubosa'
);

//4.Función de mascara: se ve su efecto sobre esa misma escena
function mascaraS2(img){
  return img.select(BANDAS).divide(10000)
  .updateMask(img.select('cs_cdf').gte(0.60))
  .set('system:time_start', img.get('system:time_start'));
  
}
Map.addLayer(mascaraS2(ee.Image(colCS.sort('CLOUDY_PIXEL_PERCENTAGE', false).first())).clip(aoi),
visRGB, '4. Escena nubosa enmascarada');

//5. Composites limpios pre y post
function compositeS2(fechas, coleccion){
  coleccion= coleccion || S2;
  return coleccion.filterBounds(aoi).filterDate(fechas[0], fechas[1])
  .linkCollection(CS, ['cs_cdf']).map(mascaraS2).median().clip(aoi);
}

var pre= compositeS2(PRE);
var post= compositeS2(POST);
Map.addLayer(pre, visRGB, '5.Composite PRE');
Map.addLayer(post, visRGB, '5.Composite POST');

//6. Cuantas observaciones validas tiene cada pixel del composite post
var nValidas= S2.filterBounds(aoi).filterDate(POST[0], POST[1])
  .linkCollection(CS, ['cs_cdf']).map(mascaraS2)
  .select('B4').count().clip(aoi);
Map.addLayer(nValidas, {min:0, max:10, palette: ['red', 'yellow', 'green']}, '6.Nºde observaciones validas');

Map.addLayer(post, {bands:['B8', 'B11', 'B4'], min:0, max:0.4}, '4. Agua y humedad');

//mapa doble con cortinilla pre/post

var visSWIR={bands:['B12', 'B8', 'B4'], min:0, max: 0.4};
var mapaIzq= ui.Map();
var mapaDer=ui.Map();
mapaIzq.addLayer(pre, visSWIR, 'Pre');
mapaDer.addLayer(post, visSWIR, 'Post');
mapaIzq.add(ui.Label('PRE'));
mapaDer.add(ui.Label('POST', {position: 'top-right'}));

var enlace= ui.Map.Linker( [mapaIzq, mapaDer]); //zoom y centro sincronizados
ui.root.widgets().reset([ui.SplitPanel({
  firstPanel: mapaIzq, secondPanel: mapaDer, wipe: true, style: {stretch: 'both'}
})]);
mapaIzq.centerObject(aoi,11);