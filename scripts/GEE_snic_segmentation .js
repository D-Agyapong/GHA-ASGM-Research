var aoi = ee.FeatureCollection("assets/"),
    image = ee.Image("assets/");

var col = image;
var col_renamed = col.rename(['B2','B3','B4', 'B5', 'B6', 'B7', 'B8', 'B11', 'B12']);
print(col_renamed);

// Reflectance RGB visualization
var visRefl = {bands: ['B4','B3','B2'], min: 0, max: 2000};
Map.centerObject(aoi);

// Scale reflectance for segmentation
var min2 = col_renamed.select(['B8','B4','B3','B2']).toFloat().divide(10000);

// ======== SNIC Segmentation ========
var seeds = ee.Algorithms.Image.Segmentation.seedGrid(8);
var snic = ee.Algorithms.Image.Segmentation.SNIC({
  image: min2, 
  compactness: 0.1,
  connectivity: 8,
  neighborhoodSize: 10,
  size: 5,
  seeds: seeds
});
var clusters = snic.select('clusters').rename('Cluster_ID').clip(aoi);
Map.addLayer(clusters, {palette: 'FF0000'}, 'Segments');

// Export results
Export.image.toDrive({
  image: clusters,
  description: 'file.name',
  region: aoi,
    scale: 10,
  crs: 'EPSG:32630',
  maxPixels:  1e13});
