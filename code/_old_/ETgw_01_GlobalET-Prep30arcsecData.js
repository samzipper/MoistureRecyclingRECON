// Aggregate monthly PML ET to 30 arcseconds and export each image as a GeoTIFF to Drive.
// Stored ET values are integer tenths of a millimeter.
// Masked pixels are exported as NoData (-32768), distinct from zero ET.
// ET is masked to its native raster bounds; aligned 2x2 means produce 30-arcsecond pixels.
// Run in the Earth Engine Code Editor.

var startYear = 2012;
var endYear = 2012;
var ETsource = 'PML'; // 'PML' (more datasets to be added in future)
var driveFolder = 'ETgw_01_GlobalET-Prep30arcsecData';
var runMode = 'global'; // 'global' or 'bbox'
var runChecks = true;

// Bounding box around the contiguous United States for testing.
var boundingBox = {
  minLongitude: -125,
  minLatitude: 24,
  maxLongitude: -66,
  maxLatitude: 50
};

// 30 arcsecond grid: 0.008333333 degrees per pixel
var pixelDegrees = 1 / 120;
var targetTransform = [pixelDegrees, 0, -180, 0, -pixelDegrees, 90];
var noDataValue = -32768;

var startDate = ee.Date.fromYMD(startYear, 1, 1);
var endDate = ee.Date.fromYMD(endYear + 1, 1, 1);
var yearCount = endYear - startYear + 1;
var years = ee.List.sequence(startYear, endYear);
var months = ee.List.sequence(1, 12);

// Load PML ET dataset
var dataset = ee.ImageCollection('projects/pml_evapotranspiration/PML/OUTPUT/PML_V22a')
    .filterDate(startDate.advance(-8, 'day'), endDate)
    .select('ET');
var etProjection = ee.Image(dataset.first()).projection();
var nativePixelBounds;
var blockCenterProjection;
var nativeTransform;
var outputNoData = ee.Image.constant(noDataValue).rename('ET').toInt16()
    .reproject({crs: 'EPSG:4326', crsTransform: targetTransform});

function gridForRun() {
  if (runMode === 'global') {
    // BBox explicitly treats a 360-degree longitude span as the entire world.
    return ee.Geometry.BBox(-180, -90, 180, 90);
  }
  if (runMode !== 'bbox') {
    throw new Error('Unknown run mode: ' + runMode);
  }
  var bounds = [
    boundingBox.minLongitude,
    boundingBox.minLatitude,
    boundingBox.maxLongitude,
    boundingBox.maxLatitude
  ];
  if (bounds.some(function(value) {
    return typeof value !== 'number' || !isFinite(value);
  }) || boundingBox.minLongitude < -180 || boundingBox.maxLongitude > 180 ||
      boundingBox.minLatitude < -90 || boundingBox.maxLatitude > 90 ||
      boundingBox.minLongitude >= boundingBox.maxLongitude ||
      boundingBox.minLatitude >= boundingBox.maxLatitude) {
    throw new Error('Bounding box must have valid min/max longitude and latitude values.');
  }
  return ee.Geometry.Rectangle([
    boundingBox.minLongitude,
    boundingBox.minLatitude,
    boundingBox.maxLongitude,
    boundingBox.maxLatitude
  ], null, false);
}

function monthlyMeanET(year, month) {
  var monthStart = ee.Date.fromYMD(year, month, 1);
  var monthEnd = monthStart.advance(1, 'month');
  var daysInMonth = monthEnd.difference(monthStart, 'day');

  var integrated = dataset
      .filterDate(monthStart.advance(-8, 'day'), monthEnd)
      .map(function(image) {
        var compositeStart = ee.Date(image.get('system:time_start'));
        var nextYear = ee.Date.fromYMD(ee.Number(compositeStart.get('year')).add(1), 1, 1);
        var compositeEnd = compositeStart.advance(8, 'day').millis()
            .min(nextYear.millis());
        var overlapDays = compositeEnd.min(monthEnd.millis())
            .subtract(compositeStart.millis().max(monthStart.millis()))
            .divide(86400000).max(0);
        var rate = image.select('ET').multiply(0.01);
        var depth = rate.multiply(overlapDays);
        var validDays = rate.multiply(0).add(overlapDays).rename('valid_days');
        return depth.addBands(validDays).toFloat();
      })
      .sum();

  return integrated.select('ET').divide(daysInMonth)
      .updateMask(integrated.select('valid_days').eq(daysInMonth))
      .setDefaultProjection(etProjection)
      .toFloat();
}

function monthlyETDepthAt30arcsec(year, month) {
  year = ee.Number(year);
  month = ee.Number(month);
  var monthStart = ee.Date.fromYMD(year, month, 1);
  var daysInMonth = monthStart.advance(1, 'month').difference(monthStart, 'day');

  var etRate = monthlyMeanET(year, month);
  var etDepth = etRate.multiply(daysInMonth)
      .rename('ET')
      .setDefaultProjection(etProjection)
      .updateMask(nativeRasterMask());

  var aggregated = aggregateNativeBlocks(etDepth);

  // Apply bounding box if in bbox mode
  if (runMode === 'bbox') {
    var bbox = gridForRun();
    aggregated = aggregated.clip(bbox);
  }

  aggregated = aggregated.multiply(10).round().toInt16();

  return aggregated.set({
    'system:time_start': monthStart.millis(),
    year: year,
    month: month,
    dataset: ETsource,
    units: '0.1 mm',
    scale_factor: 0.1
  });
}

function nativeRasterMask() {
  var pixels = ee.Image.pixelCoordinates(etProjection);
  return pixels.select('x').gte(nativePixelBounds[0])
      .and(pixels.select('x').lt(nativePixelBounds[2]))
      .and(pixels.select('y').gte(nativePixelBounds[1]))
      .and(pixels.select('y').lt(nativePixelBounds[3]));
}

function aggregateNativeBlocks(image) {
  var native = image.reproject(etProjection);
  // Negative translations bring the eastern/southern neighbors to each anchor.
  var neighbors = native
      .addBands(native.translate(-1, 0, 'pixels', etProjection))
      .addBands(native.translate(0, -1, 'pixels', etProjection))
      .addBands(native.translate(-1, -1, 'pixels', etProjection));
  var means = neighbors.reduce(ee.Reducer.mean()).rename('ET').reproject(etProjection);
  // Move anchor centers half a native pixel southeast to the centers of their 2x2 blocks.
  return means.changeProj(etProjection, blockCenterProjection)
      .reproject({crs: 'EPSG:4326', crsTransform: targetTransform});
}

function createImageCollection() {
  print('Creating 30-arcsecond monthly ET image collection...');
  var allMonths = ee.ImageCollection(ee.List.sequence(0, yearCount * 12 - 1)
      .map(function(index) {
        index = ee.Number(index);
        var year = ee.Number(startYear).add(index.divide(12).floor());
        var month = index.mod(12).add(1);
        return monthlyETDepthAt30arcsec(year, month);
      })).sort('system:time_start');

  print('Expected image count: ' + (yearCount * 12));
  print('Date range: ' + startYear + ' to ' + endYear);
  print('Resolution: 30 arcseconds (0.008333333°)');
  print('Projection: EPSG:4326 (WGS84)');

  return allMonths;
}

function validateETDataset(callback) {
  dataset.aggregate_array('system:time_start').evaluate(function(times, error) {
    if (error) {
      throw new Error('Could not read PML ET dates: ' + error);
    }
    if (!times || times.length === 0) {
      throw new Error('No PML ET data found for the specified date range.');
    }
    print('PML ET data available: ' + times.length + ' images');
    ee.Image(dataset.first()).evaluate(function(info, metadataError) {
      if (metadataError) {
        throw new Error('Could not read PML raster metadata: ' + metadataError);
      }
      var band = info && info.bands && info.bands.filter(function(candidate) {
        return candidate.id === 'ET';
      })[0];
      print('PML ET band metadata JSON:', JSON.stringify(band));
      if (!band || !Array.isArray(band.dimensions) || band.dimensions.length !== 2 ||
          band.dimensions.some(function(value) {
            return typeof value !== 'number' || !isFinite(value) ||
                value <= 0 || Math.floor(value) !== value;
          }) || !band.crs || !Array.isArray(band.crs_transform) ||
          band.crs_transform.length !== 6 || band.crs_transform.some(function(value) {
            return typeof value !== 'number' || !isFinite(value);
          })) {
        throw new Error('PML ET band must provide finite raster dimensions, CRS, and transform. ' +
            'No native bounds inferred from its unbounded image geometry; see metadata JSON.');
      }
      var origin = band.origin;
      if (origin === undefined) {
        origin = [0, 0];
        print('PML band has no pixel-origin offset; using its transform origin.');
      }
      if (!Array.isArray(origin) || origin.length !== 2 || origin.some(function(value) {
        return typeof value !== 'number' || !isFinite(value) || Math.floor(value) !== value;
      })) {
        throw new Error('PML ET band has an invalid pixel-origin offset.');
      }
      nativeTransform = band.crs_transform;
      var halfPixel = pixelDegrees / 2;
      function closeTo(value, expected) {
        return Math.abs(value - expected) < 1e-10;
      }
      var columnOffset = (targetTransform[2] - nativeTransform[2]) / pixelDegrees;
      var rowOffset = (targetTransform[5] - nativeTransform[5]) / -pixelDegrees;
      if (band.crs !== 'EPSG:4326' ||
          !closeTo(nativeTransform[0], halfPixel) ||
          !closeTo(nativeTransform[4], -halfPixel) ||
          !closeTo(nativeTransform[1], 0) || !closeTo(nativeTransform[3], 0) ||
          !closeTo(columnOffset, Math.round(columnOffset)) ||
          !closeTo(rowOffset, Math.round(rowOffset))) {
        throw new Error('Direct 2x2 aggregation requires an aligned, north-up ' +
            '15-arcsecond EPSG:4326 source grid.');
      }
      etProjection = ee.Projection(band.crs, nativeTransform);
      var shiftedTransform = nativeTransform.slice();
      shiftedTransform[2] += nativeTransform[0] / 2;
      shiftedTransform[5] += nativeTransform[4] / 2;
      blockCenterProjection = ee.Projection(band.crs, shiftedTransform);
      nativePixelBounds = [
        origin[0], origin[1],
        origin[0] + band.dimensions[0], origin[1] + band.dimensions[1]
      ];
      print('Native PML projection:', etProjection);
      print('Native PML raster bounds (pixel coordinates):', nativePixelBounds);
      callback();
    });
  });
}

function runPreflightChecks(collection, onSuccess) {
  var checksRemaining = 7;
  function checkPassed(name) {
    print('PASS: ' + name);
    checksRemaining--;
    if (checksRemaining === 0) {
      print('All preflight checks passed; creating Drive export tasks.');
      onSuccess();
    }
  }
  function throwCheckError(name, error) {
    throw new Error('Preflight check failed (' + name + '): ' + error);
  }

  var testColumn = 2 * Math.floor(-nativeTransform[2] / nativeTransform[0] / 2);
  var testRow = 2 * Math.floor(-nativeTransform[5] / nativeTransform[4] / 2);
  var testPixels = ee.Image.pixelCoordinates(etProjection);
  var testX = testPixels.select('x').subtract(testColumn);
  var testY = testPixels.select('y').subtract(testRow);
  var testMask = testX.gte(0).and(testX.lt(4)).and(testY.gte(0)).and(testY.lt(4))
      .and(testX.eq(0).and(testY.eq(0)).not())
      .and(testX.gte(2).and(testY.gte(2)).not());
  var testImage = testX.add(testY.multiply(10)).toFloat().updateMask(testMask);
  var expectedBlocks = [
    {column: 0, row: 0, expected: 22 / 3},
    {column: 2, row: 0, expected: 7.5},
    {column: 0, row: 2, expected: 25.5},
    {column: 2, row: 2, expected: noDataValue}
  ];
  var testPoints = ee.FeatureCollection(expectedBlocks.map(function(block) {
    var longitude = nativeTransform[2] +
        (testColumn + block.column + 1) * nativeTransform[0];
    var latitude = nativeTransform[5] +
        (testRow + block.row + 1) * nativeTransform[4];
    return ee.Feature(ee.Geometry.Point([longitude, latitude]), {
      column: block.column, row: block.row, expected: block.expected
    });
  }));
  aggregateNativeBlocks(testImage).unmask(outputNoData).sampleRegions({
    collection: testPoints,
    properties: ['column', 'row', 'expected'],
    projection: ee.Projection('EPSG:4326', targetTransform)
  }).evaluate(function(result, error) {
    if (error) {
      throwCheckError('2x2 aggregation', error);
    }
    var actualBlocks = result && result.features && result.features.map(function(feature) {
      return feature.properties;
    });
    print('2x2 aggregation actual/expected JSON:', JSON.stringify(actualBlocks));
    if (!result || !result.features || result.features.length !== 4 ||
        result.features.some(function(feature) {
          var properties = feature.properties;
          return !properties || typeof properties.ET !== 'number' ||
              !isFinite(properties.ET) ||
              Math.abs(properties.ET - properties.expected) > 1e-5;
        })) {
      throwCheckError('2x2 aggregation', 'Synthetic block means, alignment, or masks are incorrect. ' +
          'Actual/expected blocks: ' + JSON.stringify(actualBlocks));
    }
    checkPassed('2x2 block alignment, partial masks, and fully masked blocks');
  });

  collection.size().evaluate(function(count, error) {
    if (error) {
      throwCheckError('collection size', error);
    }
    if (count !== yearCount * 12) {
      throwCheckError('collection size', 'Expected ' + (yearCount * 12) +
          ' images, found ' + count + '.');
    }
    checkPassed('collection contains ' + count + ' monthly images');
  });

  collection.aggregate_array('system:time_start').evaluate(function(times, error) {
    if (error) {
      throwCheckError('monthly dates', error);
    }
    if (!times || times.length !== yearCount * 12) {
      throwCheckError('monthly dates', 'Missing or invalid timestamps.');
    }
    times.forEach(function(time, index) {
      var expected = Date.UTC(startYear + Math.floor(index / 12), index % 12, 1);
      if (time !== expected) {
        throwCheckError('monthly dates', 'Unexpected or missing month at image ' + index + '.');
      }
    });
    print('Monthly timestamps:', times);
    checkPassed('timestamps are consecutive months from January ' + startYear);
  });

  collection.first().bandNames().evaluate(function(names, error) {
    if (error) {
      throwCheckError('band names', error);
    }
    if (!names || names.length !== 1 || names[0] !== 'ET') {
      throwCheckError('band names', 'Expected the single ET band; found ' + names + '.');
    }
    checkPassed('each image is expected to contain the ET band');
  });

  collection.first().projection().evaluate(function(info, error) {
    if (error) {
      throwCheckError('projection', error);
    }
    var expectedCrs = 'EPSG:4326';
    var transformMatches = info && info.transform &&
        info.transform.length === targetTransform.length &&
        info.transform.every(function(value, index) {
          return Math.abs(value - targetTransform[index]) < 1e-10;
        });
    if (!info || info.crs !== expectedCrs || !transformMatches) {
      throwCheckError('projection', 'Expected ' + expectedCrs +
          ' with a 30-arcsecond transform; found ' + JSON.stringify(info) + '.');
    }
    print('Output projection:', info);
    checkPassed('output projection is EPSG:4326 on the 30-arcsecond grid');
  });

  var exportRegion = gridForRun();
  var regionChecks = runMode === 'global' ? ee.Dictionary({
    west: exportRegion.contains(ee.Geometry.Point([-179, 0]), 1),
    center: exportRegion.contains(ee.Geometry.Point([0, 0]), 1),
    east: exportRegion.contains(ee.Geometry.Point([179, 0]), 1)
  }) : ee.Dictionary({area_m2: exportRegion.area(1)});
  regionChecks.evaluate(function(result, error) {
    if (error) {
      throwCheckError('export region', error);
    }
    if (!result || (runMode === 'global' &&
        (!result.west || !result.center || !result.east)) ||
        (runMode === 'bbox' && !(result.area_m2 > 0))) {
      throwCheckError('export region', 'Region is empty or does not cover the intended area.');
    }
    print('Export region checks:', result);
    checkPassed('export region covers the intended area');
  });

  var sampleImage = ee.Image(collection.first());
  var sampleRegion = ee.Geometry.Rectangle([-98.1, 37.9, -97.9, 38.1], null, false);
  var sampleStats = sampleImage.multiply(0.1).reduceRegion({
    reducer: ee.Reducer.minMax().combine({
      reducer2: ee.Reducer.mean(),
      sharedInputs: true
    }),
    geometry: sampleRegion,
    crs: 'EPSG:4326',
    crsTransform: targetTransform,
    maxPixels: 10000
  });
  // Sample ET separately from structural checks to make masked/empty output explicit.
  sampleStats.evaluate(function(stats, error) {
    if (error) {
      throwCheckError('sample ET values', error);
    }
    if (!stats || stats.ET_mean === null || stats.ET_min === null ||
        stats.ET_max === null || !isFinite(stats.ET_mean) ||
        !isFinite(stats.ET_min) || !isFinite(stats.ET_max) ||
        stats.ET_min > stats.ET_max) {
      throwCheckError('sample ET values', 'No valid ET statistics at the Kansas sample location.');
    }
    print('January ' + startYear + ' sample ET statistics (mm):', stats);
    checkPassed('sample monthly ET values are present');
  });

  if (runMode === 'bbox') {
    Map.addLayer(gridForRun(), {color: 'yellow'}, 'Preflight bounds');
  }
  var previewRegion = runMode === 'bbox' ? gridForRun() :
      ee.Geometry.Rectangle([-100, 36, -96, 40], null, false);
  print('Map previews are restricted to:', previewRegion);
  Map.addLayer(collection.first().multiply(0.1).clip(previewRegion),
      {min: 0, max: 300, palette: ['white', 'orange', 'darkred']},
      'January ' + startYear + ' ET (mm)');
  if (yearCount > 0) {
    Map.addLayer(ee.Image(collection.filter(ee.Filter.eq('month', 7)).first())
        .multiply(0.1).clip(previewRegion),
        {min: 0, max: 300, palette: ['white', 'orange', 'darkred']},
        'July ' + startYear + ' ET (mm)');
  }
}

function exportMonthlyImages(collection) {
  var exportRegion = gridForRun();
  var exportCount = 0;
  for (var year = startYear; year <= endYear; year++) {
    for (var month = 1; month <= 12; month++) {
      var image = ee.Image(collection
          .filter(ee.Filter.eq('year', year))
          .filter(ee.Filter.eq('month', month))
          .first());
      var yearLabel = ('0000' + year).slice(-4);
      var monthLabel = ('0' + month).slice(-2);
      var name = 'GlobalET_30arcsec_' + ETsource + '_' + yearLabel + monthLabel;
      Export.image.toDrive({
        image: image.unmask({value: outputNoData, sameFootprint: false}),
        description: name,
        folder: driveFolder,
        fileNamePrefix: name,
        fileFormat: 'GeoTIFF',
        formatOptions: {noData: noDataValue},
        region: exportRegion,
        crs: 'EPSG:4326',
        crsTransform: targetTransform,
        maxPixels: 1e13
      });
      exportCount++;
    }
  }
  print('Created ' + exportCount + ' GeoTIFF export tasks in Google Drive folder: ' +
      driveFolder + '. Start them from the Tasks tab.');
}

function prepareAndExport() {
  var collection = createImageCollection();
  if (runChecks) {
    runPreflightChecks(collection, function() {
      exportMonthlyImages(collection);
    });
  } else {
    print('Preflight checks are disabled (runChecks = false).');
    exportMonthlyImages(collection);
  }
}

validateETDataset(prepareAndExport);
