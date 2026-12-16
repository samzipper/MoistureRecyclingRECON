// Run in the Earth Engine Code Editor; start the CSV exports from the Tasks tab.
// Multi-year ET-P is averaged per pixel before ExtraET and positive-area calculations.
// Annual periods require 12 valid months; multi-year means require valid data in every year.
var startYear = 2008;
var endYear = 2017;
var precipitationSource = 'TerraClimate'; // 'MSWEP' or 'TerraClimate'
var ETsource = 'PML';
var driveFolder = 'ETgw_01_GlobalExtraET-MultiYrAvg';
var applyLandCoverMask = true;
var runMode = 'global'; // 'global' or 'bbox'
// Set all four coordinates for bbox mode; intersecting ERA cells are exported whole.
var boundingBox = {
  minLongitude: null,
  minLatitude: null,
  maxLongitude: null,
  maxLatitude: null
};

var startDate = ee.Date.fromYMD(startYear, 1, 1);
var endDate = ee.Date.fromYMD(endYear + 1, 1, 1);
var yearCount = endYear - startYear + 1;
var years = ee.List.sequence(startYear, endYear);
var months = ee.List.sequence(1, 12);
var volumeBands = ['ET_m3', 'P_m3', 'ExtraET_m3', 'ExtraETcrop_m3', 'ExtraETnoncrop_m3'];
var reducedBands = volumeBands.concat(['ETPpositiveArea_m2']);
var outputBands = volumeBands.concat(['ETPpositive_pct']);

var dataset = ee.ImageCollection('projects/pml_evapotranspiration/PML/OUTPUT/PML_V22a')
    .filterDate(startDate.advance(-8, 'day'), endDate)
    .select('ET');
var etProjection = ee.Image(dataset.first()).projection();
var eraGrid = ee.FeatureCollection('projects/ee-samzipper/assets/ERA5_grid_Global-NoSouthPole');

function gridForRun() {
  if (runMode === 'global') {
    return eraGrid;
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
  var region = ee.Geometry.Rectangle([
    boundingBox.minLongitude,
    boundingBox.minLatitude,
    boundingBox.maxLongitude,
    boundingBox.maxLatitude
  ], null, false);
  return eraGrid.filterBounds(region);
}

var exportGrid = gridForRun();
var landCover = ee.ImageCollection('MODIS/061/MCD12Q1')
    .filterDate(startDate, endDate)
    .select('LC_Type1')
    .sort('system:time_start');

var mswepStartYear = 2001;
var mswepEndYear = 2024;
var precipitation;
if (precipitationSource === 'MSWEP') {
  if (startYear < mswepStartYear || endYear > mswepEndYear) {
    throw new Error('MSWEP stack covers 2001 through 2024.');
  }
  precipitation = ee.Image('projects/ee-samzipper/assets/MSWEPv316test_Stack_mmd_scale');
} else if (precipitationSource === 'TerraClimate') {
  precipitation = ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE')
      .filterDate(startDate, endDate)
      .select('pr')
      .sort('system:time_start');
} else {
  throw new Error('Unknown precipitation source: ' + precipitationSource);
}

function monthlyMeanET(year, month) {
  var monthStart = ee.Date.fromYMD(year, month, 1);
  var monthEnd = monthStart.advance(1, 'month');
  var daysInMonth = monthEnd.difference(monthStart, 'day');
  var integrated = dataset.filterDate(monthStart.advance(-8, 'day'), monthEnd)
      .map(function(image) {
        var compositeStart = ee.Date(image.get('system:time_start'));
        var nextYear = ee.Date.fromYMD(ee.Number(compositeStart.get('year')).add(1), 1, 1);
        var compositeEnd = compositeStart.advance(8, 'day').millis().min(nextYear.millis());
        var overlapDays = compositeEnd.min(monthEnd.millis())
            .subtract(compositeStart.millis().max(monthStart.millis()))
            .divide(86400000).max(0);
        var rate = image.select('ET').multiply(0.01);
        return rate.multiply(overlapDays)
            .addBands(rate.multiply(0).add(overlapDays).rename('valid_days'))
            .toFloat();
      }).sum();

  return integrated.select('ET').divide(daysInMonth)
      .updateMask(integrated.select('valid_days').eq(daysInMonth))
      .setDefaultProjection(etProjection)
      .toFloat();
}

function landCoverForYear(year) {
  var yearStart = ee.Date.fromYMD(year, 1, 1);
  return ee.Image(landCover.filterDate(yearStart, yearStart.advance(1, 'year')).first())
      .reproject(etProjection);
}

function monthlyMeanPrecipitation(year, month) {
  year = ee.Number(year);
  month = ee.Number(month);
  var monthStart = ee.Date.fromYMD(year, month, 1);
  var monthEnd = monthStart.advance(1, 'month');
  if (precipitationSource === 'MSWEP') {
    var bandIndex = year.subtract(mswepStartYear).multiply(12).add(month.subtract(1));
    return precipitation.select(ee.List([bandIndex])).multiply(0.01);
  }
  return ee.Image(precipitation.filterDate(monthStart, monthEnd).first())
      .divide(monthEnd.difference(monthStart, 'day'));
}

function monthlyDepthsForYear(year) {
  year = ee.Number(year);
  var landCoverYear = landCoverForYear(year);
  var includedLand = landCoverYear.neq(13).and(landCoverYear.neq(15))
      .and(landCoverYear.neq(16)).and(landCoverYear.neq(17));
  return ee.ImageCollection.fromImages(months.map(function(month) {
    month = ee.Number(month);
    var monthStart = ee.Date.fromYMD(year, month, 1);
    var days = monthStart.advance(1, 'month').difference(monthStart, 'day');
    var etRate = monthlyMeanET(year, month);
    var pRate = monthlyMeanPrecipitation(year, month);
    var et = etRate.multiply(days).rename('ET').setDefaultProjection(etProjection)
        .reproject(etProjection);
    var p = pRate.multiply(days).rename('P').setDefaultProjection(etProjection)
        .reproject(etProjection);
    // Keep the individual-year script's order of operations and data masks.
    var etMinusP = etRate.subtract(pRate).multiply(days).rename('ET_minus_P')
        .setDefaultProjection(etProjection).reproject(etProjection);
    if (applyLandCoverMask) {
      etMinusP = etMinusP.updateMask(includedLand);
    }
    return ee.Image.constant(0).rename('footprint')
        .addBands(et).addBands(p).addBands(etMinusP)
        .select(['ET', 'P', 'ET_minus_P'])
        .set({year: year, month: month});
  }));
}

function completeAnnualDepths(monthly) {
  // ET, P, and ET-P each require 12 valid months independently at each pixel.
  return monthly.sum()
      .updateMask(monthly.count().eq(12))
      .setDefaultProjection(etProjection)
      .reproject(etProjection);
}

function depthsForYear(year, month) {
  year = ee.Number(year);
  var monthly = monthlyDepthsForYear(year);
  return month === null
      ? completeAnnualDepths(monthly)
      : ee.Image(monthly.filter(ee.Filter.eq('month', month)).first());
}

function meanDepthsForPeriod(month) {
  var depthsByYear = ee.ImageCollection.fromImages(years.map(function(year) {
    return depthsForYear(year, month);
  }));
  return depthsByYear.mean()
      .updateMask(depthsByYear.count().eq(yearCount))
      .setDefaultProjection(etProjection)
      .reproject(etProjection);
}

function meanCropFraction() {
  var cropByYear = ee.ImageCollection.fromImages(years.map(function(year) {
    return landCoverForYear(year).eq(12).rename('crop_fraction').toFloat();
  }));
  return cropByYear.mean()
      .updateMask(cropByYear.count().eq(yearCount))
      .setDefaultProjection(etProjection)
      .reproject(etProjection);
}

function volumesForPeriod(month, cropFraction) {
  var depths = meanDepthsForPeriod(month);
  var meanETP = depths.select('ET_minus_P');
  var pixelArea = ee.Image.pixelArea();
  var extraVolume = meanETP.max(0).multiply(pixelArea).divide(1000);
  var positiveETPArea = meanETP.gt(0).multiply(pixelArea)
      .rename('ETPpositiveArea_m2');
  return ee.Image.constant(0).rename('footprint')
      .addBands(depths.select('ET').multiply(pixelArea).divide(1000).rename('ET_m3'))
      .addBands(depths.select('P').multiply(pixelArea).divide(1000).rename('P_m3'))
      .addBands(extraVolume.rename('ExtraET_m3'))
      .addBands(extraVolume.multiply(cropFraction).rename('ExtraETcrop_m3'))
      .addBands(extraVolume.multiply(ee.Image.constant(1).subtract(cropFraction))
          .rename('ExtraETnoncrop_m3'))
      .addBands(positiveETPArea)
      .select(reducedBands);
}

function createExports() {
  etProjection.evaluate(function(projection, error) {
    if (error || !projection) {
      throw new Error('Could not read the PML grid; no exports created: ' + error);
    }
    if (!projection.crs || !Array.isArray(projection.transform) ||
        projection.transform.length !== 6) {
      throw new Error('PML projection is missing its CRS or six-element transform; no exports created.');
    }
    var cropFraction = meanCropFraction();
    function exportPeriod(month) {
      var periodVolumes = volumesForPeriod(month, cropFraction);
      var totals = periodVolumes.reduceRegions({
        collection: exportGrid,
        reducer: ee.Reducer.sum(),
        crs: projection.crs,
        crsTransform: projection.transform,
        tileScale: 4
      });
      var output = totals.map(function(feature) {
        feature = ee.Feature(feature);
        var cellArea = feature.geometry().area();
        var positiveArea = feature.get('ETPpositiveArea_m2');
        var positivePercent = ee.Algorithms.If(
            ee.Algorithms.IsEqual(positiveArea, null),
            null,
            ee.Algorithms.If(cellArea.gt(0),
                ee.Number(positiveArea).divide(cellArea).multiply(100), null));
        return feature.set('ETPpositive_pct', positivePercent);
      });
      var name = 'ExtraET_ERAgrid_' + ETsource + '-' + precipitationSource +
          '_avg' + startYear + '-' + endYear;
      if (runMode === 'bbox') {
        name += '_bbox';
      }
      if (month !== null) {
        name += '_' + ('0' + month).slice(-2);
      }
      Export.table.toDrive({
        collection: output,
        description: name,
        folder: driveFolder,
        fileNamePrefix: name,
        fileFormat: 'CSV',
        selectors: ['cellid'].concat(outputBands)
      });
    }
    exportPeriod(null);
    for (var month = 1; month <= 12; month++) {
      exportPeriod(month);
    }
    print('Created one annual and 12 monthly multi-year average CSV tasks.');
  });
}

function validateLandCover(callback) {
  landCover.aggregate_array('system:time_start').evaluate(function(times, error) {
    if (error) {
      throw new Error('Could not read MODIS land-cover dates: ' + error);
    }
    if (!times || times.length !== yearCount) {
      throw new Error('Expected one MODIS land-cover image for each year of the analysis.');
    }
    times.forEach(function(time, index) {
      if (time !== Date.UTC(startYear + index, 0, 1)) {
        throw new Error('Missing, duplicate, or unexpected MODIS land-cover year at index ' + index);
      }
    });
    callback();
  });
}

if (precipitationSource === 'MSWEP') {
  precipitation.bandNames().evaluate(function(bandNames, error) {
    if (error) {
      throw new Error('Could not read the MSWEP stack: ' + error);
    }
    var expectedBands = (mswepEndYear - mswepStartYear + 1) * 12;
    if (!bandNames || bandNames.length !== expectedBands) {
      throw new Error('Expected ' + expectedBands + ' monthly MSWEP bands.');
    }
    if (/^\d{4}_\d{2}$/.test(bandNames[0])) {
      bandNames.forEach(function(name, index) {
        var year = mswepStartYear + Math.floor(index / 12);
        var month = ('0' + (index % 12 + 1)).slice(-2);
        if (name !== year + '_' + month) {
          throw new Error('Unexpected MSWEP band at index ' + index + ': ' + name);
        }
      });
    }
    print('MSWEP band order (verify January 2001 through December 2024):', bandNames);
    validateLandCover(createExports);
  });
} else {
  precipitation.aggregate_array('system:time_start').evaluate(function(times, error) {
    if (error) {
      throw new Error('Could not read TerraClimate dates: ' + error);
    }
    if (!times || times.length !== yearCount * 12) {
      throw new Error('Expected one TerraClimate image for each month of the analysis.');
    }
    times.forEach(function(time, index) {
      var expected = Date.UTC(startYear + Math.floor(index / 12), index % 12, 1);
      if (time !== expected) {
        throw new Error('Missing, duplicate, or unexpected TerraClimate date at index ' + index);
      }
    });
    validateLandCover(createExports);
  });
}
