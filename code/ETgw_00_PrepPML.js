// Run in the Earth Engine Code Editor. Start the generated tasks in the Tasks tab.
// Each quadrant GeoTIFF contains mean monthly PML ET across years, in mm/month.
// Export domain: 180W to 180E and 60S to 90N.
// PML's 8-day mean rates are weighted by their overlap with each calendar month.
// Each 30-arcsecond pixel requires valid monthly ET in every requested year.

var startYear = 2001;
var endYear = 2024;
var driveFolder = 'ETgw_00_PrepPML';
var yearCount = endYear - startYear + 1;
var runReferenceChecks = true;
var referencePoint = [-98, 38]; // Longitude, latitude; choose a fully covered land cell.
var referenceMonths = [2, 7];

// EPSG:4326 is the WGS 84 CRS. The transform defines the global 30-arcsecond grid.
var pixelDegrees = 1 / 120;
var targetTransform = [pixelDegrees, 0, -180, 0, -pixelDegrees, 90];
// Inset each boundary slightly while keeping all intended pixel centers inside.
var inset = pixelDegrees / 100;
var quadrants = [
  {name: 'NW', region: ee.Geometry.BBox(-180 + inset, inset, -inset, 90 - inset)},
  {name: 'NE', region: ee.Geometry.BBox(inset, inset, 180 - inset, 90 - inset)},
  {name: 'SW', region: ee.Geometry.BBox(-180 + inset, -60 + inset, -inset, -inset)},
  {name: 'SE', region: ee.Geometry.BBox(inset, -60 + inset, 180 - inset, -inset)}
];
var noDataValue = -9999;

var startDate = ee.Date.fromYMD(startYear, 1, 1);
var endDate = ee.Date.fromYMD(endYear + 1, 1, 1);
var dataset = ee.ImageCollection('projects/pml_evapotranspiration/PML/OUTPUT/PML_V22a')
    .filterDate(startDate, endDate)
    .select('ET');
var nativeProjection = ee.Image(dataset.first()).projection();
var nativePixelBounds;
var nativeTransform;
var blockCenterProjection;
var nativeExtent;
var outputDataExtent;
var nativeSouth;
var outputNoData = ee.Image.constant(noDataValue).rename('ET').toFloat()
    .reproject({crs: 'EPSG:4326', crsTransform: targetTransform});

function nativeRasterMask() {
  var pixels = ee.Image.pixelCoordinates(nativeProjection);
  return pixels.select('x').gte(nativePixelBounds[0])
      .and(pixels.select('x').lt(nativePixelBounds[2]))
      .and(pixels.select('y').gte(nativePixelBounds[1]))
      .and(pixels.select('y').lt(nativePixelBounds[3]));
}

function nativeBlockMeans(image) {
  return image.reproject(nativeProjection)
      .reduceNeighborhood({
        reducer: ee.Reducer.mean(),
        kernel: ee.Kernel.fixed(2, 2, [[1, 1], [1, 1]], 0, 0, false),
        inputWeight: 'mask',
        skipMasked: false
      })
      .rename('ET')
      .reproject(nativeProjection);
}

function aggregateNativeBlocks(image) {
  var means = nativeBlockMeans(image);
  // Place each 2x2 block's mean at its center before sampling the output grid.
  return means.changeProj(nativeProjection, blockCenterProjection)
      .reproject({crs: 'EPSG:4326', crsTransform: targetTransform});
}

function monthlyETDepth(year, month) {
  var monthStart = ee.Date.fromYMD(year, month, 1);
  var monthEnd = monthStart.advance(1, 'month');
  var daysInMonth = monthEnd.difference(monthStart, 'day');

  var integrated = dataset.filterDate(monthStart.advance(-8, 'day'), monthEnd)
      .map(function(image) {
        var compositeStart = ee.Date(image.get('system:time_start'));
        // The last composite in a year ends on January 1, even in leap years.
        var nextYear = ee.Date.fromYMD(ee.Number(compositeStart.get('year')).add(1), 1, 1);
        var compositeEnd = compositeStart.advance(8, 'day').millis()
            .min(nextYear.millis());
        var overlapDays = compositeEnd.min(monthEnd.millis())
            .subtract(compositeStart.millis().max(monthStart.millis()))
            .divide(86400000).max(0);
        var rate = image.multiply(0.01);
        var validDays = rate.multiply(0).add(overlapDays).rename('valid_days');
        return rate.multiply(overlapDays).rename('ET').addBands(validDays).toFloat();
      }).sum();

  // Only aggregate native pixels with data for every day of the month.
  var nativeDepth = integrated.select('ET')
      .updateMask(integrated.select('valid_days').eq(daysInMonth))
      .setDefaultProjection(nativeProjection)
      .toFloat()
      .updateMask(nativeRasterMask())
      .clip(nativeExtent);
  return aggregateNativeBlocks(nativeDepth).clip(outputDataExtent);
}

function monthlyClimatology(month) {
  var yearlyDepths = ee.ImageCollection.fromImages(
      ee.List.sequence(startYear, endYear).map(function(year) {
        return monthlyETDepth(year, month);
      }));
  return yearlyDepths.mean()
      .updateMask(yearlyDepths.count().eq(yearCount))
      .setDefaultProjection('EPSG:4326', targetTransform)
      .toFloat()
      .clip(outputDataExtent);
}

function createExports() {
  for (var month = 1; month <= 12; month++) {
    var monthName = 'PML_ET_30arcsec_' + startYear + '-' + endYear +
        '_' + ('0' + month).slice(-2);
    var image = monthlyClimatology(month).unmask({
      value: outputNoData,
      sameFootprint: false
    });
    quadrants.forEach(function(quadrant) {
      var name = monthName + '_' + quadrant.name;
      Export.image.toDrive({
        image: image,
        description: name,
        folder: driveFolder,
        fileNamePrefix: name,
        region: quadrant.region,
        crs: 'EPSG:4326',
        crsTransform: targetTransform,
        maxPixels: 1e10,
        fileFormat: 'GeoTIFF',
        formatOptions: {noData: noDataValue}
      });
    });
  }
  print('Created ' + (12 * quadrants.length) + ' monthly climatology export tasks for ' +
      startYear + '-' + endYear + ' (mm/month). Start them in the Tasks tab.');
}

function checkAggregation() {
  var testColumn = 2 * Math.floor(-nativeTransform[2] / nativeTransform[0] / 2);
  var testRow = 2 * Math.floor(-nativeTransform[5] / nativeTransform[4] / 2);
  var pixels = ee.Image.pixelCoordinates(nativeProjection);
  // Pixel coordinates are at centers; convert them to integer pixel indices.
  var x = pixels.select('x').floor().subtract(testColumn);
  var y = pixels.select('y').floor().subtract(testRow);
  var mask = x.gte(0).and(x.lt(4)).and(y.gte(0)).and(y.lt(4))
      .and(x.eq(0).and(y.eq(0)).not())
      .and(x.gte(2).and(y.gte(2)).not());
  var testImage = x.add(y.multiply(10)).rename('ET').toFloat().updateMask(mask);
  var blocks = [
    {column: 0, row: 0, expected: 22 / 3},
    {column: 2, row: 0, expected: 7.5},
    {column: 0, row: 2, expected: 25.5},
    {column: 2, row: 2, expected: noDataValue}
  ];
  var points = ee.FeatureCollection(blocks.map(function(block, index) {
    var longitude = nativeTransform[2] +
        (testColumn + block.column + 1) * nativeTransform[0];
    var latitude = nativeTransform[5] +
        (testRow + block.row + 1) * nativeTransform[4];
    return ee.Feature(ee.Geometry.Point([longitude, latitude]), {index: index});
  }));
  var nativePoints = ee.FeatureCollection([
    {column: 0, row: 0}, {column: 1, row: 0},
    {column: 0, row: 1}, {column: 1, row: 1}
  ].map(function(pixel) {
    var longitude = nativeTransform[2] +
        (testColumn + pixel.column + 0.5) * nativeTransform[0];
    var latitude = nativeTransform[5] +
        (testRow + pixel.row + 0.5) * nativeTransform[4];
    return ee.Feature(ee.Geometry.Point([longitude, latitude]), {
      index: pixel.row * 2 + pixel.column
    });
  }));
  var nativeNoData = ee.Image.constant(noDataValue).rename('ET').toFloat()
      .reproject(nativeProjection);
  function sampleNative(image) {
    return image.unmask({value: nativeNoData, sameFootprint: false}).sampleRegions({
      collection: nativePoints,
      properties: ['index'],
      projection: nativeProjection
    }).sort('index').aggregate_array('ET');
  }
  var outputSamples = aggregateNativeBlocks(testImage)
      .unmask({value: outputNoData, sameFootprint: false})
      .sampleRegions({
        collection: points,
        properties: ['index'],
        projection: ee.Projection('EPSG:4326', targetTransform)
      }).sort('index').aggregate_array('ET');
  ee.Dictionary({
    nativePixels: sampleNative(testImage),
    nativeNeighborhoodMeans: sampleNative(nativeBlockMeans(testImage)),
    outputSamples: outputSamples
  }).evaluate(function(result, error) {
    var values = result && result.outputSamples;
    if (error || !values || values.length !== blocks.length ||
        values.some(function(value, index) {
          return typeof value !== 'number' || !isFinite(value) ||
              Math.abs(value - blocks[index].expected) > 1e-5;
        })) {
      throw new Error('2x2 aggregation preflight failed: ' +
          (error || JSON.stringify(result)));
    }
    print('2x2 aggregation and mask preflight passed.');
    checkPMLSamples();
  });
}

function checkPMLSamples() {
  var sampleLocations = [
    {coordinates: [-98, 38], location: 'Kansas'},
    {coordinates: [-171.466, 87.866], location: 'Arctic west'},
    {coordinates: [120.8, 87.866], location: 'Arctic east'},
    {coordinates: [-179.995, -59.995], location: 'Southern boundary west'},
    {coordinates: [177.06, -59.995], location: 'Southern boundary east'}
  ];
  var points = ee.FeatureCollection(sampleLocations.map(function(sample) {
    return ee.Feature(ee.Geometry.Point(sample.coordinates), {
      location: sample.location,
      outsideNative: sample.coordinates[1] < nativeSouth ? 1 : 0
    });
  }));
  monthlyClimatology(1)
      .unmask({value: outputNoData, sameFootprint: false})
      .sampleRegions({
        collection: points,
        properties: ['location', 'outsideNative'],
        projection: ee.Projection('EPSG:4326', targetTransform)
      }).evaluate(function(result, error) {
        if (error || !result || !result.features ||
            result.features.length !== sampleLocations.length ||
            result.features.some(function(feature) {
              var properties = feature.properties;
              return !properties || typeof properties.ET !== 'number' ||
                  !isFinite(properties.ET) ||
                  (properties.location === 'Kansas' && properties.ET === noDataValue) ||
                  (properties.outsideNative === 1 && properties.ET !== noDataValue);
            })) {
          throw new Error('PML sample preflight failed: ' + (error || JSON.stringify(result)));
        }
        print('PML sample preflight passed:', result);
        if (runReferenceChecks) {
          checkReferenceClimatology();
        } else {
          print('Independent reference checks are disabled.');
          createExports();
        }
      });
}

function checkReferenceClimatology() {
  if (!Array.isArray(referencePoint) || referencePoint.length !== 2 ||
      referencePoint.some(function(value) {
        return typeof value !== 'number' || !isFinite(value);
      }) || referencePoint[0] < -180 || referencePoint[0] >= 180 ||
      referencePoint[1] <= -60 || referencePoint[1] >= 90) {
    throw new Error('Reference point must be within the exported longitude/latitude domain.');
  }
  if (!Array.isArray(referenceMonths) || referenceMonths.length === 0 ||
      referenceMonths.some(function(month) {
        return typeof month !== 'number' || Math.floor(month) !== month ||
            month < 1 || month > 12;
      })) {
    throw new Error('Reference months must be integers from 1 through 12.');
  }

  var column = Math.floor((referencePoint[0] + 180) / pixelDegrees);
  var row = Math.floor((90 - referencePoint[1]) / pixelDegrees);
  var west = -180 + column * pixelDegrees;
  var north = 90 - row * pixelDegrees;
  var block = ee.Geometry.Rectangle(
      [west, north - pixelDegrees, west + pixelDegrees, north], 'EPSG:4326', false);
  var center = [west + pixelDegrees / 2, north - pixelDegrees / 2];
  var centerPoint = ee.Geometry.Point(center);
  var checks = {};
  var expectedDays = {};

  referenceMonths.forEach(function(month) {
    var days = 0;
    for (var year = startYear; year <= endYear; year++) {
      days += (Date.UTC(year, month, 1) - Date.UTC(year, month - 1, 1)) / 86400000;
    }
    expectedDays[month] = days;

    // January needs no preceding December composite: PML composites end at year-end.
    var firstMonth = month === 1 ? 1 : month - 1;
    var reference = dataset.filter(ee.Filter.calendarRange(firstMonth, month, 'month'))
        .map(function(image) {
          var start = ee.Date(image.get('system:time_start'));
          var year = ee.Number(start.get('year'));
          var monthStart = ee.Date.fromYMD(year, month, 1);
          var monthEnd = monthStart.advance(1, 'month');
          var endOfYear = ee.Date.fromYMD(year.add(1), 1, 1);
          var end = start.advance(8, 'day').millis().min(endOfYear.millis());
          var overlap = end.min(monthEnd.millis())
              .subtract(start.millis().max(monthStart.millis()))
              .divide(86400000).max(0);
          var rate = image.select('ET').multiply(0.01);
          return rate.multiply(overlap).rename('ET')
              .addBands(rate.multiply(0).add(overlap).rename('valid_days'))
              .toFloat();
        }).sum().setDefaultProjection(nativeProjection);

    var coverage = reference.select('valid_days').reduceRegion({
      reducer: ee.Reducer.minMax().combine({
        reducer2: ee.Reducer.count(),
        sharedInputs: true
      }),
      geometry: block,
      crs: nativeProjection,
      maxPixels: 16
    });
    var referenceValue = reference.select('ET').divide(yearCount).reduceRegion({
      reducer: ee.Reducer.mean(),
      geometry: block,
      crs: nativeProjection,
      maxPixels: 16
    }).get('ET');
    var actualValue = monthlyClimatology(month).reduceRegion({
      reducer: ee.Reducer.first(),
      geometry: centerPoint,
      crs: 'EPSG:4326',
      crsTransform: targetTransform,
      maxPixels: 4
    }).get('ET');
    checks[month] = ee.Dictionary({
      coverage: coverage,
      expectedDays: days,
      referenceMmPerMonth: referenceValue,
      climatologyMmPerMonth: actualValue
    });
  });

  ee.Dictionary(checks).evaluate(function(result, error) {
    if (error || !result) {
      throw new Error('Reference climatology preflight failed: ' + error);
    }
    referenceMonths.forEach(function(month) {
      var check = result[month];
      var coverage = check && check.coverage;
      if (!coverage || coverage.valid_days_count !== 4 ||
          coverage.valid_days_min !== expectedDays[month] ||
          coverage.valid_days_max !== expectedDays[month]) {
        throw new Error('Reference month ' + month +
            ' requires all four native pixels to have complete coverage; ' +
            'choose a different referencePoint. Results: ' + JSON.stringify(check));
      }
      var expected = check.referenceMmPerMonth;
      var actual = check.climatologyMmPerMonth;
      if (typeof expected !== 'number' || !isFinite(expected) ||
          typeof actual !== 'number' || !isFinite(actual) ||
          Math.abs(expected - actual) > 0.01) {
        throw new Error('Reference climatology mismatch for month ' + month +
            ' (tolerance 0.01 mm/month): ' + JSON.stringify(check));
      }
    });
    print('Independent reference checks passed at:', center);
    print('Reference and climatology results (mm/month):', result);
    createExports();
  });
}

function validateNativeGrid() {
  ee.Image(dataset.first()).evaluate(function(info, error) {
    if (error) {
      throw new Error('Could not read PML raster metadata: ' + error);
    }
    var bands = info && info.bands;
    var band = bands && bands.filter(function(candidate) {
      return candidate.id === 'ET';
    })[0];
    if (!band || !Array.isArray(band.dimensions) || band.dimensions.length !== 2 ||
        band.dimensions.some(function(value) {
          return typeof value !== 'number' || !isFinite(value) ||
              value <= 0 || Math.floor(value) !== value;
        }) || band.crs !== 'EPSG:4326' || !Array.isArray(band.crs_transform) ||
        band.crs_transform.length !== 6 || band.crs_transform.some(function(value) {
          return typeof value !== 'number' || !isFinite(value);
        })) {
      throw new Error('PML ET must have valid raster dimensions and an EPSG:4326 transform.');
    }
    var origin = band.origin === undefined ? [0, 0] : band.origin;
    if (!Array.isArray(origin) || origin.length !== 2 || origin.some(function(value) {
      return typeof value !== 'number' || !isFinite(value) || Math.floor(value) !== value;
    })) {
      throw new Error('PML ET has an invalid pixel-origin offset.');
    }
    nativeTransform = band.crs_transform;
    function closeTo(value, expected) {
      return Math.abs(value - expected) < 1e-10;
    }
    var columnOffset = (targetTransform[2] - nativeTransform[2]) / pixelDegrees;
    var rowOffset = (targetTransform[5] - nativeTransform[5]) / -pixelDegrees;
    if (!closeTo(nativeTransform[0], pixelDegrees / 2) ||
        !closeTo(nativeTransform[4], -pixelDegrees / 2) ||
        !closeTo(nativeTransform[1], 0) || !closeTo(nativeTransform[3], 0) ||
        !closeTo(columnOffset, Math.round(columnOffset)) ||
        !closeTo(rowOffset, Math.round(rowOffset))) {
      throw new Error('2x2 aggregation requires an aligned, north-up ' +
          '15-arcsecond EPSG:4326 PML grid.');
    }
    nativeProjection = ee.Projection(band.crs, nativeTransform);
    var shiftedTransform = nativeTransform.slice();
    shiftedTransform[2] += nativeTransform[0] / 2;
    shiftedTransform[5] += nativeTransform[4] / 2;
    blockCenterProjection = ee.Projection(band.crs, shiftedTransform);
    nativePixelBounds = [
      origin[0], origin[1],
      origin[0] + band.dimensions[0], origin[1] + band.dimensions[1]
    ];
    var west = nativeTransform[2] + nativePixelBounds[0] * nativeTransform[0];
    var east = nativeTransform[2] + nativePixelBounds[2] * nativeTransform[0];
    var north = nativeTransform[5] + nativePixelBounds[1] * nativeTransform[4];
    nativeSouth = nativeTransform[5] + nativePixelBounds[3] * nativeTransform[4];
    if (west < -180 - 1e-10 || east > 180 + 1e-10 ||
        nativeSouth < -90 - 1e-10 || north > 90 + 1e-10 ||
        west >= east || nativeSouth >= north) {
      throw new Error('PML native raster bounds must lie within the global EPSG:4326 grid.');
    }
    west = Math.max(-180, west);
    east = Math.min(180, east);
    nativeSouth = Math.max(-90, nativeSouth);
    north = Math.min(90, north);
    nativeExtent = ee.Geometry.BBox(west, nativeSouth, east, north);
    // Keep a target-pixel halo so partially covered edge blocks are preserved.
    outputDataExtent = ee.Geometry.BBox(
        Math.max(-180, west - pixelDegrees), Math.max(-90, nativeSouth - pixelDegrees),
        Math.min(180, east + pixelDegrees), Math.min(90, north + pixelDegrees));
    print('PML ET native pixel bounds:', nativePixelBounds);
    print('PML ET native geographic bounds:', [west, nativeSouth, east, north]);
    checkAggregation();
  });
}

// Check the complete source cadence before creating export tasks.
dataset.aggregate_array('system:time_start').evaluate(function(times, error) {
  if (error || !times) {
    throw new Error('Could not read PML composite dates: ' + error);
  }
  times.sort(function(a, b) { return a - b; });
  var expected = [];
  for (var year = startYear; year <= endYear; year++) {
    var yearStart = Date.UTC(year, 0, 1);
    var nextYearStart = Date.UTC(year + 1, 0, 1);
    for (var time = yearStart; time < nextYearStart; time += 8 * 86400000) {
      expected.push(time);
    }
  }
  if (times.length !== expected.length || times.some(function(time, index) {
    return time !== expected[index];
  })) {
    throw new Error('PML composite dates are missing, duplicated, or do not follow the ' +
        'expected 8-day calendar; no exports were created.');
  }
  validateNativeGrid();
});
