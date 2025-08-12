// Step 01: AOI, Time Periods, NDBI Thresholds and Visulization Parameters
var aoi = ee.Geometry.Rectangle([76.575, 12.225, 76.725, 12.375]);

// Selecting the years for analysis
var year2000 = '2000';
var year2024 = '2024';

// NDBI threshold to classify built-up areas
var NDBI_THRESHOLD = 0;

// Visualization parameters for NDBI and built-up areas
var ndbiVisParams = { min: -1, max: 1, palette: ['blue', 'white', 'brown'] };
var builtupVisParams2000 = { min: 0, max: 1, palette: ['white', 'red'] };
var builtupVisParams2024 = { min: 0, max: 1, palette: ['white', 'blue'] };
var expansionVisParams = { min: -1, max: 1, palette: ['gray', 'green', 'purple'] };

// Step 02: NDBI Calculation using Landsat Data
function calculateNDBI(year, aoi) {
    var startDate = ee.Date.fromYMD(parseInt(year, 10), 1, 1);
    var endDate = startDate.advance(1, 'year');
    var collection;
    // Landsat 5 for 2000
    if (parseInt(year, 10) < 2012) {
        collection = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
            .filterBounds(aoi)
            .filterDate(startDate, endDate)
            .filter(ee.Filter.lt('CLOUD_COVER', 10))
            .map(function (image) {
                // Calculate NDBI using SWIR1 (B5) and NIR (B4) for Landsat 5
                var opticalBands = image.select('SR_B.').multiply(0.0000275).add(-0.2);
                var ndbi = opticalBands.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDBI');
                return opticalBands.addBands(ndbi).addBands(image.select('QA_PIXEL'));
            });
    } else {
        // Landsat 8 for 2024
        collection = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
            .filterBounds(aoi)
            .filterDate(startDate, endDate)
            .filter(ee.Filter.lt('CLOUD_COVER', 10))
            .map(function (image) {
                // Calculate NDBI using SWIR1 (B6) and NIR (B5) for Landsat 8
                var opticalBands = image.select('SR_B.').multiply(0.0000275).add(-0.2);
                var ndbi = opticalBands.normalizedDifference(['SR_B6', 'SR_B5']).rename('NDBI');
                return opticalBands.addBands(ndbi).addBands(image.select('QA_PIXEL'));
            });
    }
    // Cloud masking function for Landsat 5 and Landsat 8
    function maskClouds(image) {
        var qa = image.select('QA_PIXEL');
        if (parseInt(year, 10) < 2012) {
            // Landsat 5 uses QA_PIXEL for cloud and cloud shadow (bits 3 and 5)
            var cloudMask = qa.bitwiseAnd(1 << 3).or(qa.bitwiseAnd(1 << 5));
            return image.updateMask(cloudMask.not());
        } else {
            // Landsat 8 uses QA_PIXEL for cloud, cloud shadow and snow (bits 3, 4, 5)
            var cloudMask = qa.bitwiseAnd(1 << 3).or(qa.bitwiseAnd(1 << 4)).or(qa.bitwiseAnd(1 << 5));
            return image.updateMask(cloudMask.not());
        }
    }
    var composite = collection.map(maskClouds).median().clip(aoi);
    return composite.select('NDBI');
}

// Step 03: NDBI Calculation and Built-up areas extraction

// Calculate NDBI for both years 2000 and 2024
var ndbi2000 = calculateNDBI(year2000, aoi);
var ndbi2024 = calculateNDBI(year2024, aoi);

// Creating binary built-up raster maps by previously defined thresholding NDBI
var builtup2000 = ndbi2000.gt(NDBI_THRESHOLD).selfMask().rename('Builtup');
var builtup2024 = ndbi2024.gt(NDBI_THRESHOLD).selfMask().rename('Builtup');

// Calculate and generate vector polygons from the raster built-up areas
var vectors2000 = builtup2000.reduceToVectors({
    geometry: aoi,
    scale: 90,
    geometryType: 'polygon',
    eightConnected: false,
    labelProperty: 'builtup',
    maxPixels: 1e10
});

var vectors2024 = builtup2024.reduceToVectors({
    geometry: aoi,
    scale: 90,
    geometryType: 'polygon',
    eightConnected: false,
    labelProperty: 'builtup',
    maxPixels: 1e10
});

// Calculate the expansions of built-up areas from 2000 to 2024
var expansion = builtup2024.and(builtup2000.not()).selfMask();

// Step 04: Area calculation for built-up areas
function calculateAreaSqKm(image) {
    var area = image.multiply(ee.Image.pixelArea()).reduceRegion({
        reducer: ee.Reducer.sum(),
        geometry: aoi,
        scale: 30,
        maxPixels: 1e12
    });
    return ee.Number(area.get('Builtup')).divide(1e6);
}

// Calculate areas for both years 2000 and 2024
var area2000 = calculateAreaSqKm(builtup2000);
var area2024 = calculateAreaSqKm(builtup2024);

// Step 05: Export all the results from previous steps

// Export NDBI image in Tif format for both years 2000 and 2024
Export.image.toDrive({
    image: ndbi2000.clip(aoi),
    description: 'NDBI_2000',
    folder: 'GEE_Exports',
    scale: 30,
    region: aoi,
    fileFormat: 'GeoTIFF'
});

Export.image.toDrive({
    image: ndbi2024.clip(aoi),
    description: 'NDBI_2024',
    folder: 'GEE_Exports',
    scale: 30,
    region: aoi,
    fileFormat: 'GeoTIFF'
});

//Export built-up raster image and vector polygons for both years 2000 and 2024
var redMask2000 = builtup2000.visualize(builtupVisParams2000);
var blueMask2024 = builtup2024.visualize(builtupVisParams2024);

Export.image.toDrive({
    image: redMask2000.clip(aoi),
    description: 'BuiltupRaster_2000',
    folder: 'GEE_Exports',
    scale: 30,
    region: aoi,
    fileFormat: 'GeoTIFF'
});

Export.image.toDrive({
    image: blueMask2024.clip(aoi),
    description: 'BuiltupRaster_2024',
    folder: 'GEE_Exports',
    scale: 30,
    region: aoi,
    fileFormat: 'GeoTIFF'
});

Export.table.toDrive({
    collection: vectors2000,
    description: 'BuiltupPolygons_2000',
    folder: 'GEE_Exports',
    fileFormat: 'SHP'
});

Export.table.toDrive({
    collection: vectors2024,
    description: 'BuiltupPolygons_2024',
    folder: 'GEE_Exports',
    fileFormat: 'SHP'
});

// Step 07: I have created user interface for Visualization and Analysis which includes Area Statistics and Charts

var mainPanel = ui.Panel({
    style: {
        width: '350px',
        padding: '10px'
    }
});

mainPanel.add(ui.Label({
    value: 'Urban Expansion: Mysore',
    style: { fontSize: '20px', fontWeight: 'bold' }
}));

var makeLegend = function (title, palette) {
    var legendTitle = ui.Label(title, { fontWeight: 'bold' });
    var colorBar = ui.Thumbnail({
        image: ee.Image.pixelLonLat().select(0),
        params: { bbox: [0, 0, 1, 0.1], palette: palette },
        style: { stretch: 'horizontal', margin: '0px 8px', maxHeight: '24px' },
    });
    var labels = ui.Panel({
        widgets: [
            ui.Label('Low', { margin: '4px 8px' }),
            ui.Label('High', { margin: '4px 8px', textAlign: 'right', stretch: 'horizontal' })
        ],
        layout: ui.Panel.Layout.flow('horizontal')
    });
    return ui.Panel([legendTitle, colorBar, labels]);
};

// Adding Lengends and Area Statistics to the main panel
mainPanel.add(makeLegend('NDBI Value', ndbiVisParams.palette));
var legend2000 = ui.Panel([ui.Label('■', { color: 'red' }), ui.Label('Built-up 2000')], ui.Panel.Layout.flow('horizontal'));
var legend2024 = ui.Panel([ui.Label('■', { color: 'blue' }), ui.Label('Built-up 2024')], ui.Panel.Layout.flow('horizontal'));
var legendExpansion = ui.Panel([ui.Label('■', { color: 'yellow' }), ui.Label('New Expansion (2000-2024)')], ui.Panel.Layout.flow('horizontal'));

mainPanel.add(ui.Panel([legend2000, legend2024, legendExpansion]));
mainPanel.add(ui.Label('Area Statistics', { fontSize: '16px', fontWeight: 'bold', margin: '10px 0 5px 0' }));

var areaLabel2000 = ui.Label('Calculating area for 2000...');
var areaLabel2024 = ui.Label('Calculating area for 2024...');

mainPanel.add(areaLabel2000);
mainPanel.add(areaLabel2024);
area2000.evaluate(function (area) {
    areaLabel2000.setValue('Built-up Area in 2000: ' + area.toFixed(2) + ' sq km');
});

area2024.evaluate(function (area) {
    areaLabel2024.setValue('Built-up Area in 2024: ' + area.toFixed(2) + ' sq km');
});

var chartData = ee.FeatureCollection([
    ee.Feature(null, { 'Year': '2000', 'Area': area2000 }),
    ee.Feature(null, { 'Year': '2024', 'Area': area2024 })
]);

var chart = ui.Chart.feature.byFeature({
    features: chartData,
    xProperty: 'Year',
    yProperties: ['Area']
}).setChartType('ColumnChart')
    .setOptions({
        title: 'Built-up Area Change',
        hAxis: { title: 'Year' },
        vAxis: { title: 'Area (sq km)' },
        legend: { position: 'none' },
        color: ['blue']
    });

mainPanel.add(chart);
mainPanel.add(ui.Label('Conclusion', { fontSize: '16px', fontWeight: 'bold', margin: '10px 0 5px 0' }));
var conclusionText = 'The Normalized Difference Built-up Index (NDBI) uses the NIR and SWIR bands to emphasize manufactured built-up areas. It is ratio based to mitigate the effects of terrain illumination differences as well as atmospheric effects.'
mainPanel.add(ui.Label(conclusionText, { fontSize: '12px', whiteSpace: 'pre-wrap' }));

// Step 08: Visualization of results and Map Layout
var leftMap = ui.Map();
var rightMap = ui.Map();

leftMap.centerObject(aoi, 11);
rightMap.centerObject(aoi, 11);

leftMap.addLayer(ndbi2000, ndbiVisParams, 'NDBI Raster 2000');
leftMap.addLayer(builtup2000, builtupVisParams2000, 'Built-up Raster 2000');
leftMap.addLayer(vectors2000, { color: 'red' }, 'Built-up Polygons 2000');
leftMap.add(ui.Label('2000', { position: 'top-left', fontSize: '24px', fontWeight: 'bold' }));
rightMap.addLayer(ndbi2024, ndbiVisParams, 'NDBI Raster 2024');
rightMap.addLayer(builtup2024, builtupVisParams2024, 'Built-up Raster 2024');
rightMap.addLayer(vectors2024, { color: 'blue' }, 'Built-up Polygons 2024');
rightMap.addLayer(expansion, expansionVisParams, 'Urban Expansion');
rightMap.add(ui.Label('2024', { position: 'top-right', fontSize: '24px', fontWeight: 'bold' }));

var change = builtup2024.subtract(builtup2000);
rightMap.addLayer(change, expansionVisParams, 'Change Detection');
var linker = ui.Map.Linker([leftMap, rightMap]);
var splitPanel = ui.SplitPanel({
    firstPanel: leftMap,
    secondPanel: rightMap,
    orientation: 'horizontal',
    wipe: true
});

// Step 09: Final UI Layout
ui.root.clear();
ui.root.add(ui.Panel([mainPanel, splitPanel], ui.Panel.Layout.flow('horizontal'), { stretch: 'both' }));
