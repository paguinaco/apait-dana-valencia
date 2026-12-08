/******************************************************************************
 * APAIT · Grupo C · Diagnósticos Sentinel-1 / EMS
 *
 * Este archivo es un complemento, no un script independiente.
 * Para ejecutarlo: abre APAIT_DANA_GEE.js en Earth Engine y pega este bloque
 * al final del mismo editor. Reutiliza las variables y capas del flujo
 * principal. No modifica la variable `inundacion`.
 ******************************************************************************/

// A. Comparación interanual con octubre-noviembre de 2023.
var s1Ref2023Diag = sentinel1.filterDate('2023-10-01', '2023-11-16');
print('Escenas S1 de referencia 2023:', s1Ref2023Diag.size());
print('Fechas S1 de referencia 2023:',
  s1Ref2023Diag.aggregate_array('system:time_start')
    .map(function(t) { return ee.Date(t).format('YYYY-MM-dd HH:mm', 'UTC'); }));

var vvRef2023SuaveDiag = suavizarSpeckle(
  s1Ref2023Diag.median().clip(aoi)
);
var anomalia2024vs2023Diag = vvPostSuave.subtract(vvRef2023SuaveDiag);
var deteccionNoHabitualDiag = inundacion.unmask(0).gt(0)
  .and(anomalia2024vs2023Diag.lt(-3))
  .selfMask();
Map.addLayer(deteccionNoHabitualDiag, {palette: ['00ffff']},
  'Diagnóstico · detección no habitual frente a 2023', false);

function sumarHaDiag(mascara) {
  return ee.Image.pixelArea().divide(10000)
    .updateMask(mascara)
    .rename('ha')
    .reduceRegion({
      reducer: ee.Reducer.sum(),
      geometry: aoi,
      crs: vvPost.projection(),
      scale: ESCALA_M,
      maxPixels: 1e10,
      tileScale: 4
    })
    .get('ha');
}
print('Detección también anómala respecto a 2023 (ha):',
  sumarHaDiag(deteccionNoHabitualDiag));

// B. Comparación paso a paso: qué parte de EMS Flooded area pasa cada filtro.
var emsVisibleDiag = emsRaster.eq(1);
function imprimirSolapeEMSdiag(mascara, etiqueta) {
  print(etiqueta, sumarHaDiag(
    emsVisibleDiag.and(ee.Image(mascara).unmask(0).gt(0))
  ));
}

var pasaOtsuDiag = aguaPost.unmask(0).gt(0);
var pasaCaidaDiag = caidaVV.unmask(0).gt(0);
var pasaAmbosDiag = pasaOtsuDiag.and(pasaCaidaDiag);
var pasaSinJrcDiag = pasaAmbosDiag.and(aguaPermanente.unmask(0).not());
var pasaPendienteDiag = pasaSinJrcDiag.and(zonaLlana.unmask(0).gt(0));

imprimirSolapeEMSdiag(ee.Image(1), 'EMS Flooded area total (ha):');
imprimirSolapeEMSdiag(pasaOtsuDiag, 'EMS que pasa Otsu (ha):');
imprimirSolapeEMSdiag(pasaAmbosDiag, 'EMS que pasa Otsu y caída VV (ha):');
imprimirSolapeEMSdiag(pasaSinJrcDiag, 'EMS tras excluir agua JRC (ha):');
imprimirSolapeEMSdiag(pasaPendienteDiag, 'EMS tras aplicar pendiente (ha):');
imprimirSolapeEMSdiag(inundacion, 'EMS en la máscara final (ha):');

// C. Sensibilidad: retirar Otsu o pendiente, por separado.
function limpiarComponentesDiag(mascara, nombre) {
  var conectados = mascara.selfMask().connectedPixelCount({
    maxSize: 50,
    eightConnected: true
  });
  return mascara
    .updateMask(conectados.gte(MIN_PIXELES_CONECTADOS))
    .selfMask()
    .rename(nombre);
}

var maskSinOtsuDiag = caidaVV
  .and(aguaPermanente.unmask(0).not())
  .and(zonaLlana);
var maskSinPendienteDiag = aguaPost
  .and(caidaVV)
  .and(aguaPermanente.unmask(0).not());

var deteccionSinOtsuDiag = limpiarComponentesDiag(
  maskSinOtsuDiag, 'sinOtsu'
);
var deteccionSinPendienteDiag = limpiarComponentesDiag(
  maskSinPendienteDiag, 'sinPendiente'
);

function imprimirEscenarioDiag(nombre, mascara) {
  print(nombre + ' · superficie GEE (ha):', sumarHaDiag(mascara));
  print(nombre + ' · solape EMS (ha):',
    sumarHaDiag(mascara.and(emsVisibleDiag)));
}

imprimirEscenarioDiag('Sin Otsu', deteccionSinOtsuDiag);
imprimirEscenarioDiag('Sin pendiente', deteccionSinPendienteDiag);

Map.addLayer(deteccionSinOtsuDiag, {palette: ['00ffff']},
  'Diagnóstico · sin Otsu', false);
Map.addLayer(deteccionSinPendienteDiag, {palette: ['ffff00']},
  'Diagnóstico · sin pendiente', false);

// D. Solape separado con EMS Flood trace.
var emsTrazaRasterDiag = ee.Image(0).byte()
  .paint(emsTraza, 1)
  .eq(1)
  .setDefaultProjection(vvPost.projection())
  .clip(aoi);
var geeBinDiag = inundacion.unmask(0).gt(0).clip(aoi);

print('EMS Flood trace total (ha):', sumarHaDiag(emsTrazaRasterDiag));
print('Solape GEE con EMS Flood trace (ha):',
  sumarHaDiag(geeBinDiag.and(emsTrazaRasterDiag)));

// E. Diagnóstico de aumento de VV en zona urbana.
// Reutiliza `worldCover` y `emsVisibleDiag` del flujo principal.
var urbanoMaskDiag = worldCover.eq(50);
Map.addLayer(
  urbanoMaskDiag.selfMask(),
  {palette: ['808080']},
  '8a. Zonas urbanas (WorldCover)',
  false
);
var aumentoVVurbanoDiag = cambioVV
  .gt(CAIDA_MINIMA_DB)
  .and(urbanoMaskDiag);

print('EMS Flooded area en zona urbana (ha):',
  sumarHaDiag(emsVisibleDiag.and(urbanoMaskDiag)));
print('Zona urbana con aumento de VV > 3 dB (ha):',
  sumarHaDiag(aumentoVVurbanoDiag));
print('Solape EMS con aumento urbano de VV (ha):',
  sumarHaDiag(aumentoVVurbanoDiag.and(emsVisibleDiag)));

Map.addLayer(aumentoVVurbanoDiag.selfMask(), {palette: ['00ffff']},
  'Diagnóstico · aumento de VV en zona urbana', false);

// F. Sensibilidad del resultado al umbral de pendiente.
// 90° funciona como aproximación a no aplicar el filtro de pendiente.
function sumarHaPendienteDiag(mascara) {
  return ee.Image.pixelArea()
    .divide(10000)
    .updateMask(ee.Image(mascara))
    .rename('ha')
    .reduceRegion({
      reducer: ee.Reducer.sum(),
      geometry: aoi,
      crs: vvPost.projection(),
      scale: ESCALA_M,
      maxPixels: 1e10,
      tileScale: 4
    })
    .get('ha');
}

var emsPendienteDiag = emsRaster.eq(1);
var superficieEMSTotalPendienteDiag = ee.Number(
  sumarHaPendienteDiag(emsPendienteDiag)
);
var umbralesPendienteDiag = ee.List([3, 5, 10, 15, 90]);

var tablaPendienteDiag = ee.FeatureCollection(
  umbralesPendienteDiag.map(function(umbral) {
    umbral = ee.Number(umbral);
    var filtroPendienteDiag = pendiente.lt(umbral);

    var mascaraPendienteDiag = aguaPost
      .and(caidaVV)
      .and(aguaPermanente.not())
      .and(filtroPendienteDiag);

    var componentesPendienteDiag = mascaraPendienteDiag
      .selfMask()
      .connectedPixelCount({
        maxSize: 50,
        eightConnected: true
      });

    var deteccionPendienteDiag = mascaraPendienteDiag
      .updateMask(
        componentesPendienteDiag.gte(MIN_PIXELES_CONECTADOS)
      )
      .selfMask();

    var superficieGEEDiag = ee.Number(
      sumarHaPendienteDiag(deteccionPendienteDiag)
    );

    var solapeEMSDiag = ee.Number(
      sumarHaPendienteDiag(
        deteccionPendienteDiag.and(emsPendienteDiag)
      )
    );

    return ee.Feature(null, {
      pendiente_max_grados: umbral,
      GEE_ha: superficieGEEDiag,
      solape_EMS_ha: solapeEMSDiag,
      porcentaje_EMS_capturado: solapeEMSDiag
        .divide(superficieEMSTotalPendienteDiag)
        .multiply(100),
      porcentaje_GEE_solapado: solapeEMSDiag
        .divide(superficieGEEDiag)
        .multiply(100)
    });
  })
);

print('Sensibilidad al umbral de pendiente:', tablaPendienteDiag);

// G. Sensibilidad al umbral de caída VV, manteniendo pendiente < 5°.
var umbralesCaidaDiag = ee.List([2, 3, 4, 5, 6]);
var superficieEMSTotalCaidaDiag = ee.Number(
  sumarHaPendienteDiag(emsPendienteDiag)
);

var tablaCaidaDiag = ee.FeatureCollection(
  umbralesCaidaDiag.map(function(umbral) {
    umbral = ee.Number(umbral);

    var mascaraCaidaDiag = aguaPost
      .and(cambioVV.lt(umbral.multiply(-1)))
      .and(aguaPermanente.not())
      .and(pendiente.lt(5));

    var componentesCaidaDiag = mascaraCaidaDiag
      .selfMask()
      .connectedPixelCount({
        maxSize: 50,
        eightConnected: true
      });

    var deteccionCaidaDiag = mascaraCaidaDiag
      .updateMask(
        componentesCaidaDiag.gte(MIN_PIXELES_CONECTADOS)
      )
      .selfMask();

    var superficieGEEDiag = ee.Number(
      sumarHaPendienteDiag(deteccionCaidaDiag)
    );

    var solapeEMSDiag = ee.Number(
      sumarHaPendienteDiag(
        deteccionCaidaDiag.and(emsPendienteDiag)
      )
    );

    return ee.Feature(null, {
      caida_minima_dB: umbral,
      GEE_ha: superficieGEEDiag,
      solape_EMS_ha: solapeEMSDiag,
      porcentaje_EMS_capturado: solapeEMSDiag
        .divide(superficieEMSTotalCaidaDiag)
        .multiply(100),
      porcentaje_GEE_solapado: solapeEMSDiag
        .divide(superficieGEEDiag)
        .multiply(100)
    });
  })
);

print('Sensibilidad al umbral de caída VV:', tablaCaidaDiag);
//Porcentaje del AOI despejado en cada fecha Sentinel-2.
var fechasS2DisponiblesDiag = ee.List(
  sentinel2Post.aggregate_array('system:time_start')
).map(function(t) {
  return ee.Date(t).format('YYYY-MM-dd', 'UTC');
}).distinct().sort();

var tablaCoberturaS2Diag = ee.FeatureCollection(
  fechasS2DisponiblesDiag.map(function(fecha) {
    var imagenDia = mosaicoS2Despejado(
      ee.Date.parse('YYYY-MM-dd', ee.String(fecha))
    );

    var mascaraDespejada = imagenDia
      .select('B4')
      .mask()
      .unmask(0)
      .rename('despejado');

    var porcentajeDespejado = ee.Number(
      mascaraDespejada.reduceRegion({
        reducer: ee.Reducer.mean(),
        geometry: aoi,
        crs: vvPost.projection(),
        scale: ESCALA_M,
        maxPixels: 1e10,
        tileScale: 4
      }).get('despejado')
    ).multiply(100);

    return ee.Feature(null, {
      fecha: fecha,
      AOI_despejado_pct: porcentajeDespejado
    });
  })
).sort('fecha');

print('Cobertura despejada de Sentinel-2 por fecha (% del AOI):',
  tablaCoberturaS2Diag);
print('Fechas S2 evaluadas:',
  tablaCoberturaS2Diag.aggregate_array('fecha'));
print('Porcentaje despejado del AOI por fecha:',
  tablaCoberturaS2Diag.aggregate_array('AOI_despejado_pct'));
//Exportación de tablas a Google Drive.
Export.table.toDrive({
  collection: tablaPendienteDiag,
  description: 'APAIT_DANA_sensibilidad_pendiente',
  fileNamePrefix: 'APAIT_DANA_sensibilidad_pendiente',
  fileFormat: 'CSV'
});

Export.table.toDrive({
  collection: tablaCaidaDiag,
  description: 'APAIT_DANA_sensibilidad_caidaVV',
  fileNamePrefix: 'APAIT_DANA_sensibilidad_caidaVV',
  fileFormat: 'CSV'
});
Export.table.toDrive({
  collection: tablaCoberturaS2Diag,
  description: 'APAIT_DANA_cobertura_S2',
  fileNamePrefix: 'APAIT_DANA_cobertura_S2',
  fileFormat: 'CSV'
});