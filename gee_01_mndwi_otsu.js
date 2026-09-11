// Xói mòn - bồi lấp Sông Hồng bằng MNDWI + Otsu.
// Cùng cửa sổ mùa khô 01/11 năm trước–30/04 năm quan sát cho mọi năm.

var AOI = ee.Geometry.Polygon([[
  [105.77526102118938, 21.08431505170729],
  [105.81842208066162, 21.075150586458154],
  [105.84567448670863, 21.047851622823185],
  [105.85468670763623, 21.032550949605323],
  [105.85939956568824, 21.010737141799723],
  [105.87038589215699, 20.997676346284905],
  [105.89682174022518, 20.98365274770861],
  [105.91888022382773, 21.003926440153514],
  [105.88164152615860, 21.026192014637896],
  [105.87435722922942, 21.062795012606742],
  [105.85724057546255, 21.097793252379360],
  [105.82376661203600, 21.114688584818140],
  [105.77535811107933, 21.110124632486098]
]]);

// 11 mốc năm tạo thành 10 giai đoạn biến động: 2016-2017 ... 2025-2026.
var YEARS = [2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025, 2026];
// Năm quan sát là năm kết thúc mùa khô: 11/(year - 1) đến hết 04/year.
var SEASONS = [
  {key: 'dry', label: 'Mùa khô 11-04', startMonth: 11, endMonth: 5, crossYear: true}
];
var CLEAR_THRESHOLD = 0.60;
var SCALE = 10;
var STATS_SCALE = 20;
var MIN_CONNECTED_PIXELS = 8;
var MIN_VALID_OBSERVATIONS = 2;
var s2 = ee.ImageCollection('COPERNICUS/S2_HARMONIZED');
var cs = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');

function composite(year, season) {
  var startYear = season.crossYear ? year - 1 : year;
  var start = ee.Date.fromYMD(startYear, season.startMonth, 1);
  var end = ee.Date.fromYMD(year, season.endMonth, 1);
  var col = s2.filterBounds(AOI).filterDate(start, end)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 80));
  if (season.key === 'wet') {
    // Mùa mưa: dùng Cloud Score Plus để lọc mây theo từng pixel.
    col = col.linkCollection(cs, ['cs_cdf']).map(function(img) {
      var clear = img.select('cs_cdf').gte(CLEAR_THRESHOLD);
      return img.updateMask(clear)
        .select(['B2', 'B3', 'B4', 'B8', 'B11', 'B12'])
        .multiply(0.0001)
        .copyProperties(img, ['system:time_start']);
    });
  } else {
    // Mùa khô: không dùng mặt nạ pixel để tránh tạo các mảng khuyết.
    col = col.map(function(img) {
      return img.select(['B2', 'B3', 'B4', 'B8', 'B11', 'B12'])
        .multiply(0.0001)
        .copyProperties(img, ['system:time_start']);
    });
  }
  var acquisitionDates = ee.List(col.aggregate_array('system:time_start'))
    .map(function(time) { return ee.Date(time).format('dd/MM/YYYY'); })
    .distinct().sort();
  var validCount = col.select('B3').count();
  var result = col.median().updateMask(validCount.gte(MIN_VALID_OBSERVATIONS))
    .clip(AOI).set({source_image_count: col.size(), source_dates: acquisitionDates});
  Map.addLayer(result, {
    bands: ['B4', 'B3', 'B2'], min: 0.02, max: 0.30, gamma: 1.15
  }, 'RGB ' + season.label + ' ' + year, false);
  return result;
}

function otsu(histogram) {
  var h = ee.Dictionary(histogram);
  var counts = ee.Array(h.get('histogram'));
  var means = ee.Array(h.get('bucketMeans'));
  var size = means.length().get([0]);
  var total = counts.reduce(ee.Reducer.sum(), [0]).get([0]);
  var sum = means.multiply(counts).reduce(ee.Reducer.sum(), [0]).get([0]);
  var mean = ee.Number(sum).divide(total);
  var bss = ee.List.sequence(1, ee.Number(size).subtract(1)).map(function(i) {
    i = ee.Number(i);
    var aCounts = counts.slice(0, 0, i);
    var aCount = aCounts.reduce(ee.Reducer.sum(), [0]).get([0]);
    var aMeans = means.slice(0, 0, i);
    var aMean = aMeans.multiply(aCounts).reduce(ee.Reducer.sum(), [0]).get([0])
      .divide(aCount);
    var bCount = ee.Number(total).subtract(aCount);
    var bMean = ee.Number(sum).subtract(ee.Number(aCount).multiply(aMean))
      .divide(bCount);
    return ee.Number(aCount).multiply(ee.Number(aMean).subtract(mean).pow(2))
      .add(bCount.multiply(ee.Number(bMean).subtract(mean).pow(2)));
  });
  // bss có n-1 điểm chia, nên danh sách ngưỡng cũng phải có n-1 phần tử.
  var candidateMeans = means.slice(0, 0, ee.Number(size).subtract(1)).toList();
  return ee.Number(candidateMeans.sort(bss).get(-1));
}

function waterForObservation(year, season) {
  var img = composite(year, season);
  var index = img
    .normalizedDifference(['B3', 'B11']).rename('MNDWI');
  var histogram = index.reduceRegion({
    reducer: ee.Reducer.histogram({maxBuckets: 256, minBucketWidth: 0.002}),
    geometry: AOI, scale: STATS_SCALE, bestEffort: true,
    maxPixels: 1e9, tileScale: 4
  }).get('MNDWI');
  var threshold = ee.Number(ee.Algorithms.If(histogram, otsu(histogram), 0));
  var raw = index.gt(threshold);
  var water = raw.updateMask(raw).connectedPixelCount(100, true)
    .gte(MIN_CONNECTED_PIXELS).unmask(0).updateMask(index.mask())
    .rename('water').toByte();
  return water.set({year: year, season: season.key,
    season_label: season.label, threshold: threshold,
    source_image_count: img.get('source_image_count'),
    source_dates: img.get('source_dates')});
}

var watersBySeason = SEASONS.map(function(season) {
  return YEARS.map(function(year) { return waterForObservation(year, season); });
});
var areaKm2 = ee.Image.pixelArea().divide(1e6).rename('area');
var rows = [];

for (var s = 0; s < SEASONS.length; s++) {
 for (var i = 0; i < YEARS.length - 1; i++) {
  var season = SEASONS[s];
  var y1 = YEARS[i], y2 = YEARS[i + 1];
  var w1 = ee.Image(watersBySeason[s][i]);
  var w2 = ee.Image(watersBySeason[s][i + 1]);
  // Đất -> nước = xói mòn; nước -> đất = bồi lấp.
  var erosion = w1.eq(0).and(w2.eq(1)).selfMask().rename('erosion');
  var accretion = w1.eq(1).and(w2.eq(0)).selfMask().rename('accretion');
  var changeClass = erosion.unmask(0)
    .add(accretion.unmask(0).multiply(2)).selfMask().rename('change');
  var areaStats = ee.Image.cat([
    areaKm2.updateMask(erosion).rename('erosion'),
    areaKm2.updateMask(accretion).rename('accretion'),
    areaKm2.updateMask(w1.eq(1)).rename('start_water')
  ]).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: AOI, scale: STATS_SCALE,
    maxPixels: 1e9, tileScale: 4
  });
  var eArea = ee.Number(areaStats.get('erosion', 0));
  var aArea = ee.Number(areaStats.get('accretion', 0));
  var startWaterArea = ee.Number(areaStats.get('start_water', 0)).max(1e-6);
  var intervalYears = y2 - y1;
  var erosionRate = ee.Number(eArea).divide(intervalYears);
  var accretionRate = ee.Number(aArea).divide(intervalYears);
  var erosionPercent = ee.Number(eArea).divide(startWaterArea)
    .multiply(100).divide(intervalYears);
  var accretionPercent = ee.Number(aArea).divide(startWaterArea)
    .multiply(100).divide(intervalYears);
  rows.push(ee.Feature(null, {
    period: y1 + '-' + y2,
    period_label: season.label + ' ' + y1 + '-' + y2,
    season: season.key,
    season_label: season.label,
    erosion_km2: eArea,
    accretion_km2: aArea,
    net_accretion_km2: ee.Number(aArea).subtract(eArea),
    erosion_rate_km2_per_year: erosionRate,
    accretion_rate_km2_per_year: accretionRate,
    erosion_percent_per_year: erosionPercent,
    accretion_percent_per_year: accretionPercent
  }));
  Map.addLayer(changeClass, {min: 1, max: 2, palette: ['ff0000', '00aa00']},
    'Biến động MNDWI ' + y1 + '-' + y2 + ' (đỏ: xói, xanh: bồi)', false);
 }
}

var thresholdRows = [];
for (var ts = 0; ts < SEASONS.length; ts++) {
  for (var ty = 0; ty < YEARS.length; ty++) {
    var tw = ee.Image(watersBySeason[ts][ty]);
    var twArea = areaKm2.updateMask(tw.eq(1)).reduceRegion({
      reducer: ee.Reducer.sum(), geometry: AOI, scale: STATS_SCALE,
      maxPixels: 1e9, tileScale: 4
    }).get('area');
    thresholdRows.push(ee.Feature(null, {year: tw.get('year'),
      observation_label: SEASONS[ts].label + ' ' + YEARS[ty],
      season: tw.get('season'), season_label: tw.get('season_label'),
      source_image_count: tw.get('source_image_count'),
      source_dates: tw.get('source_dates'), threshold: tw.get('threshold'),
      water_area_km2: twArea}));
  }
}
var thresholds = ee.FeatureCollection(thresholdRows);
var waterAreaChart = ui.Chart.feature.byFeature(
  thresholds, 'observation_label', ['water_area_km2']
).setChartType('LineChart').setOptions({
  title: 'Diện tích mặt nước mùa mưa 2016-2026 (MNDWI)',
  hAxis: {title: 'Mốc quan sát', slantedText: true, slantedTextAngle: 45},
  vAxis: {title: 'Diện tích nước (km²)'},
  colors: ['#0066ff'], pointSize: 4, lineWidth: 2,
  legend: {position: 'none'}
});
print(waterAreaChart);
var summary = ee.FeatureCollection(rows);
print('Tỷ lệ xói mòn, bồi lấp MNDWI (%/năm; so với diện tích nước đầu kỳ)',
  summary.select(['period_label', 'erosion_percent_per_year',
    'accretion_percent_per_year']));
var rateChart = ui.Chart.feature.byFeature(
  summary, 'period_label',
  ['erosion_rate_km2_per_year', 'accretion_rate_km2_per_year']
).setChartType('ColumnChart').setOptions({
  title: 'Tốc độ xói mòn và bồi lấp MNDWI',
  hAxis: {title: 'Giai đoạn'},
  vAxis: {title: 'Diện tích trung bình (km²/năm)'},
  colors: ['#ff0000', '#00aa00'],
  series: {0: {labelInLegend: 'Xói mòn'}, 1: {labelInLegend: 'Bồi lấp'}}
});
print(rateChart);
print('Ngày ảnh nguồn, số ảnh, ngưỡng Otsu và diện tích nước từng năm', thresholds);
print('Diện tích MNDWI + Otsu (km²)', summary);
// Bảng chú giải màu hiển thị trên bản đồ.
function addLegend() {
  var legend = ui.Panel({
    style: {position: 'bottom-left', padding: '8px 12px'}
  });
  legend.add(ui.Label({
    value: 'CHÚ GIẢI MÀU',
    style: {fontWeight: 'bold', fontSize: '14px', margin: '0 0 6px 0'}
  }));
  function row(color, label) {
    return ui.Panel({
      widgets: [
        ui.Label({style: {
          backgroundColor: color, padding: '8px', margin: '0 8px 4px 0'
        }}),
        ui.Label({value: label, style: {margin: '0 0 4px 0'}})
      ],
      layout: ui.Panel.Layout.Flow('horizontal')
    });
  }
  legend.add(row('#0066ff', 'Nước (MNDWI)'));
  legend.add(row('#ff0000', 'Xói mòn: đất thành nước'));
  legend.add(row('#00aa00', 'Bồi lấp: nước thành đất'));
  legend.add(row('#ffff00', 'Ranh giới khu vực AOI'));
  Map.add(legend);
}

Map.centerObject(AOI, 13);
Map.addLayer(AOI, {color: 'yellow'}, 'AOI', false);
SEASONS.forEach(function(season, sIndex) {
 YEARS.forEach(function(y, j) {
  Map.addLayer(ee.Image(watersBySeason[sIndex][j]).selfMask(), {palette: ['0066ff']},
    'Nước MNDWI ' + y, false);
 });
});
addLegend();
Export.table.toDrive({
  collection: summary,
  description: 'MNDWI_Otsu_mua_mua_2016_2026',
  fileFormat: 'CSV'
});
