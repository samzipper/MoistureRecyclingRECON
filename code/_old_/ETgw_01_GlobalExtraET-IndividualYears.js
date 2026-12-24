// Run in the Earth Engine Code Editor.
var startYear = 2001;
var endYear = 2001;
var precipitationSource = 'TerraClimate'; // 'MSWEP' or 'TerraClimate'
var ETsource = 'PML'; // 'PML'
var driveFolder = 'ETgw_01_GlobalExtraET';
var applyLandCoverMask = true; // Set to true to restore the land-cover exclusions.
var startDate = ee.Date.fromYMD(startYear, 1, 1);
var endDate = ee.Date.fromYMD(endYear + 1, 1, 1);
var dataset = ee.ImageCollection('projects/pml_evapotranspiration/PML/OUTPUT/PML_V22a')
    .filterDate(startDate.advance(-8, 'day'), endDate)
    .select('ET');
var etProjection = ee.Image(dataset.first()).projection();
var eraGrid = ee.FeatureCollection('projects/ee-samzipper/assets/ERA5_grid_Global-NoSouthPole');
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
var years = ee.List.sequence(startYear, endYear);
var months = ee.List.sequence(1, 12);
var yearCount = endYear - startYear + 1;

function monthlyMeanET(year, month) {
  var monthStart = ee.Date.fromYMD(year, month, 1);
  var monthEnd = monthStart.advance(1, 'month');
  var daysInMonth = monthEnd.difference(monthStart, 'day');
  var integrated = dataset
      .filterDate(monthStart.advance(-8, 'day'), monthEnd)
      .map(function(image) {
        var compositeStart = ee.Date(image.get('system:time_start'));
        // The last 8-day composite of each year ends on January 1.
        var nextYear = ee.Date.fromYMD(ee.Number(compositeStart.get('year')).add(1), 1, 1);
        var compositeEnd = compositeStart.advance(8, 'day').millis()
            .min(nextYear.millis());
        var overlapDays = compositeEnd.min(monthEnd.millis())
            .subtract(compositeStart.millis().max(monthStart.millis()))
            .divide(86400000).max(0);
        var rate = image.select('ET').multiply(0.01);
        var depth = rate.multiply(overlapDays);
        var validDays = rate.multiply(0).add(overlapDays).rename('valid_days');
        // Normalize band types before reduction because overlap days vary.
        return depth.addBands(validDays).toFloat();
      })
      .sum();

  // Require complete temporal coverage at each pixel; do not fill missing ET.
  return integrated.select('ET').divide(daysInMonth)
      .updateMask(integrated.select('valid_days').eq(daysInMonth))
      .setDefaultProjection(etProjection)
      .toFloat()
      .set({
        'system:time_start': monthStart.millis(),
        year: year,
        month: month,
        units: 'mm/day'
      });
}

function landCoverForYear(year) {
  var yearStart = ee.Date.fromYMD(year, 1, 1);
  // Reproject categorical classes with the default nearest-neighbor method.
  return ee.Image(landCover.filterDate(yearStart, yearStart.advance(1, 'year')).first())
      .reproject(etProjection);
}

function monthlyETForYear(year) {
  year = ee.Number(year);
  return ee.ImageCollection.fromImages(months.map(function(month) {
    month = ee.Number(month);
    var monthStart = ee.Date.fromYMD(year, month, 1);
    var daysInMonth = monthStart.advance(1, 'month').difference(monthStart, 'day');
    return monthlyMeanET(year, month).multiply(daysInMonth)
        .setDefaultProjection(etProjection)
        .reproject(etProjection)
        .set({year: year, month: month});
  }));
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
  // TerraClimate pr is a monthly total in mm; convert it to mm/day.
  return ee.Image(precipitation.filterDate(monthStart, monthEnd).first())
      .divide(monthEnd.difference(monthStart, 'day'));
}

function monthlyPrecipitationForYear(year) {
  year = ee.Number(year);
  return ee.ImageCollection.fromImages(months.map(function(month) {
    month = ee.Number(month);
    var monthStart = ee.Date.fromYMD(year, month, 1);
    var daysInMonth = monthStart.advance(1, 'month').difference(monthStart, 'day');
    return monthlyMeanPrecipitation(year, month).multiply(daysInMonth)
        .rename('P')
        .setDefaultProjection(etProjection)
        .reproject(etProjection)
        .set({year: year, month: month});
  }));
}

function monthlyETminusPForYear(year) {
  year = ee.Number(year);
  var includedLand;
  if (applyLandCoverMask) {
    var landCoverYear = landCoverForYear(year);
    includedLand = landCoverYear.neq(13).and(landCoverYear.neq(15))
        .and(landCoverYear.neq(16)).and(landCoverYear.neq(17));
  }
  return ee.ImageCollection.fromImages(months.map(function(month) {
    month = ee.Number(month);
    var monthStart = ee.Date.fromYMD(year, month, 1);
    var daysInMonth = monthStart.advance(1, 'month').difference(monthStart, 'day');
    var monthlyP = monthlyMeanPrecipitation(year, month);
    var etMinusP = monthlyMeanET(year, month).subtract(monthlyP)
        .multiply(daysInMonth)
        .rename('ET_minus_P')
        .setDefaultProjection(etProjection)
        .reproject(etProjection);
    if (applyLandCoverMask) {
      etMinusP = etMinusP.updateMask(includedLand);
    }
    return etMinusP.set({year: year, month: month});
  }));
}

function showAverageAnnualETminusP() {
  var annualETminusP = ee.ImageCollection.fromImages(years.map(function(year) {
    year = ee.Number(year);
    var monthlyETminusP = monthlyETminusPForYear(year);
    // Exclude incomplete years rather than treating missing months as zero.
    return monthlyETminusP.sum()
        .updateMask(monthlyETminusP.count().eq(12))
        .setDefaultProjection(etProjection)
        .reproject(etProjection)
        .set('year', year);
  }));

  // Require every year for a consistent averaging period.
  var averageAnnualETminusP = annualETminusP.mean()
      .updateMask(annualETminusP.count().eq(yearCount))
      .setDefaultProjection(etProjection)
      .set('units', 'mm/year');

  var extraET = averageAnnualETminusP.max(0).rename('ExtraET');

  var visualization = {
    min: 0,
    max: 1500,
    palette: ['ffffff', 'ef8a62', 'b2182b']
  };
  print('Precipitation source', precipitationSource);
  print('PML grid', etProjection);
  print('Average annual ET - P (mm/year)', averageAnnualETminusP);
  print('ExtraET from average annual ET - P (mm/year)', extraET);
  Map.setCenter(0.0, 15.0, 2);
  Map.addLayer(extraET.clipToCollection(eraGrid), visualization,
      'ExtraET from average annual ET - P, ' + startYear + '-' + endYear +
      ' (' + precipitationSource + ', mm/year)');

  etProjection.evaluate(function(projection, error) {
    if (error || !projection) {
      throw new Error('Could not read the PML grid; no exports created: ' + error);
    }
    function exportExtraET(etMinusP, et, p, crop, name) {
      var volume = etMinusP.max(0).multiply(ee.Image.pixelArea()).divide(1000);
      // Retain a global footprint while preserving each data band's own mask.
      var volumes = ee.Image.constant(0).rename('footprint')
          .addBands(et.multiply(ee.Image.pixelArea()).divide(1000).rename('ET_m3'))
          .addBands(p.multiply(ee.Image.pixelArea()).divide(1000).rename('P_m3'))
          .addBands(volume.rename('ExtraET_m3'))
          .addBands(volume.multiply(crop).rename('ExtraETcrop_m3'))
          .addBands(volume.multiply(crop.not()).rename('ExtraETnoncrop_m3'))
          .select(['ET_m3', 'P_m3', 'ExtraET_m3', 'ExtraETcrop_m3', 'ExtraETnoncrop_m3']);
      var totals = volumes.reduceRegions({
        collection: eraGrid,
        reducer: ee.Reducer.sum(),
        crs: projection.crs,
        crsTransform: projection.transform,
        tileScale: 4
      });
      Export.table.toDrive({
        collection: totals,
        description: name,
        folder: driveFolder,
        fileNamePrefix: name,
        fileFormat: 'CSV',
        selectors: ['cellid', 'ET_m3', 'P_m3', 'ExtraET_m3', 'ExtraETcrop_m3', 'ExtraETnoncrop_m3']
      });
    }
    for (var year = startYear; year <= endYear; year++) {
      var crop = landCoverForYear(year).eq(12);
      var name = 'ExtraET_ERAgrid_' + ETsource + '-' + precipitationSource + '_' + year;
      var annual = ee.Image(annualETminusP.filter(ee.Filter.eq('year', year)).first());
      var monthlyET = monthlyETForYear(year);
      var annualET = monthlyET.sum()
          .updateMask(monthlyET.count().eq(12))
          .setDefaultProjection(etProjection)
          .reproject(etProjection);
      var monthlyP = monthlyPrecipitationForYear(year);
      var annualP = monthlyP.sum()
          .updateMask(monthlyP.count().eq(12))
          .setDefaultProjection(etProjection)
          .reproject(etProjection);
      exportExtraET(annual, annualET, annualP, crop, name);

      var monthly = monthlyETminusPForYear(year);
      for (var month = 1; month <= 12; month++) {
        var monthLabel = ('0' + month).slice(-2);
        var monthlyImage = ee.Image(monthly.filter(ee.Filter.eq('month', month)).first());
        var monthlyETImage = ee.Image(monthlyET.filter(ee.Filter.eq('month', month)).first());
        var monthlyPImage = ee.Image(monthlyP.filter(ee.Filter.eq('month', month)).first());
        exportExtraET(monthlyImage, monthlyETImage, monthlyPImage, crop, name + '_' + monthLabel);
      }
    }
    print('Created ' + yearCount + ' annual and ' + (yearCount * 12) +
        ' monthly ExtraET CSV tasks. Start them from the Tasks tab.');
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
  // The stack bands must be in chronological order: January 2001 through December 2024.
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
    validateLandCover(showAverageAnnualETminusP);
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
    validateLandCover(showAverageAnnualETminusP);
  });
}