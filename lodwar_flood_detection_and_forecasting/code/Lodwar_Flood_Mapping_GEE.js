// Lodwar Flood Detection: Sentinel-2 NDWI flood mapping
// Author: Haileyesus Belay Lakew
// Paper: https://doi.org/10.3389/frwa.2025.1683545

var region = ee.Geometry.Rectangle([35.55, 3.06, 35.64, 3.13]);

var startdate = '2016-01-01';
var enddate = '2023-12-31';

var sentinel2 = ee.ImageCollection('COPERNICUS/S2')
  .filterDate(startdate, enddate)
  .filterBounds(region)
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 10));

function calculateNDWI(image) {
  var ndwi = image.normalizedDifference(['B3', 'B8']).rename('NDWI');
  return image.addBands(ndwi);
}

var ndwiImages = sentinel2.map(calculateNDWI);

var dryThreshold = ndwiImages.select('NDWI')
  .reduce(ee.Reducer.percentile([20]));
var wetThreshold = ndwiImages.select('NDWI')
  .reduce(ee.Reducer.percentile([80]));

var floodDifference = wetThreshold.subtract(dryThreshold);
var floodedAreas = floodDifference.gt(0.2);
var floodedAreasClipped = floodedAreas.clip(region);

Map.addLayer(
  floodedAreasClipped.updateMask(floodedAreasClipped),
  {palette: ['0000FF']},
  'Flooded Areas'
);

var floodPolygons = floodedAreasClipped
  .selfMask()
  .reduceToVectors({
    geometry: region,
    scale: 10,
    geometryType: 'polygon',
    eightConnected: true,
    labelProperty: 'flooded',
    maxPixels: 1e13
  });

floodPolygons = floodPolygons.map(function(feature) {
  var areaHa = feature.area({maxError: 1}).divide(10000);
  return feature.set({
    'class': 'flooded',
    'area_ha': areaHa
  });
});

Map.addLayer(floodPolygons, {color: 'FF0000'}, 'Flood polygons');

Export.table.toDrive({
  collection: floodPolygons,
  description: 'Lodwar_Flood_Extent_SHP',
  folder: 'GEE_Exports',
  fileNamePrefix: 'Lodwar_Flood_Extent',
  fileFormat: 'SHP',
  selectors: ['class', 'area_ha']
});
