// So sánh kết quả MNDWI+Otsu và AWEIsh+Otsu.
// Lớp 1: chỉ MNDWI; lớp 2: chỉ AWEI; lớp 3: hai phương pháp đồng thuận.
var AOI=ee.Geometry.Polygon([[
 [105.77526102118938,21.08431505170729],[105.81842208066162,21.075150586458154],
 [105.84567448670863,21.047851622823185],[105.85468670763623,21.032550949605323],
 [105.85939956568824,21.010737141799723],[105.87038589215699,20.997676346284905],
 [105.89682174022518,20.98365274770861],[105.91888022382773,21.003926440153514],
 [105.8816415261586,21.026192014637896],[105.87435722922942,21.062795012606742],
 [105.85724057546255,21.09779325237936],[105.823766612036,21.11468858481814],
 [105.77535811107933,21.110124632486098]
]]);
// 11 mốc năm tạo thành 10 giai đoạn biến động: 2016-2017 ... 2025-2026.
var YEARS=[2016,2017,2018,2019,2020,2021,2022,2023,2024,2025,2026];
// Năm quan sát là năm kết thúc mùa khô: 11/(year - 1) đến hết 04/year.
var SEASONS=[
 {key:'dry', label:'Mùa khô 11-04', startMonth:11, endMonth:5, crossYear:true}
];
var SCALE=10,CLEAR_THRESHOLD=0.60,MIN_CONNECTED_PIXELS=8;
var STATS_SCALE=30;
var MIN_VALID_OBSERVATIONS=2;
var s2=ee.ImageCollection('COPERNICUS/S2_HARMONIZED');
var cs=ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
function composite(y,season){
 var startYear=season.crossYear ? y-1 : y;
 var c=s2.filterBounds(AOI)
  .filterDate(ee.Date.fromYMD(startYear,season.startMonth,1),ee.Date.fromYMD(y,season.endMonth,1))
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE',80));
 if(season.key==='wet'){
  // Mùa mưa: dùng Cloud Score Plus để lọc mây theo từng pixel.
  c=c.linkCollection(cs,['cs_cdf']).map(function(x){
   var clear=x.select('cs_cdf').gte(CLEAR_THRESHOLD);
   return x.updateMask(clear)
   .select(['B2','B3','B4','B8','B11','B12']).multiply(0.0001)
   .copyProperties(x,['system:time_start']);});
 }else{
  // Mùa khô: không dùng mặt nạ pixel để tránh tạo các mảng khuyết.
  c=c.map(function(x){
   return x.select(['B2','B3','B4','B8','B11','B12']).multiply(0.0001)
   .copyProperties(x,['system:time_start']);});
 }
 var acquisitionDates=ee.List(c.aggregate_array('system:time_start'))
  .map(function(time){return ee.Date(time).format('dd/MM/YYYY');})
  .distinct().sort();
 var validCount=c.select('B3').count();
 var result=c.median().updateMask(validCount.gte(MIN_VALID_OBSERVATIONS))
  .clip(AOI).set({source_image_count:c.size(),source_dates:acquisitionDates});
 Map.addLayer(result,{
  bands:['B4','B3','B2'],min:0.02,max:0.30,gamma:1.15
 },'RGB '+season.label+' '+y,false);
 return result;
}
function otsu(x){
 var h=ee.Dictionary(x),c=ee.Array(h.get('histogram')),m=ee.Array(h.get('bucketMeans'));
 var n=m.length().get([0]),t=c.reduce(ee.Reducer.sum(),[0]).get([0]);
 var s=m.multiply(c).reduce(ee.Reducer.sum(),[0]).get([0]),mu=ee.Number(s).divide(t);
 var b=ee.List.sequence(1,ee.Number(n).subtract(1)).map(function(i){
  i=ee.Number(i); var ac=c.slice(0,0,i),an=ac.reduce(ee.Reducer.sum(),[0]).get([0]);
  var am=m.slice(0,0,i).multiply(ac).reduce(ee.Reducer.sum(),[0]).get([0]).divide(an);
  var bn=ee.Number(t).subtract(an),bm=ee.Number(s).subtract(ee.Number(an).multiply(am)).divide(bn);
  return ee.Number(an).multiply(ee.Number(am).subtract(mu).pow(2))
   .add(bn.multiply(ee.Number(bm).subtract(mu).pow(2)));
 });
 var candidateMeans=m.slice(0,0,ee.Number(n).subtract(1)).toList();
 return ee.Number(candidateMeans.sort(b).get(-1));
}
function classify(index,threshold,y){
 var th=ee.Number(threshold),raw=index.gt(th);
 return raw.updateMask(raw).connectedPixelCount(100,true).gte(MIN_CONNECTED_PIXELS)
  .unmask(0).updateMask(index.mask()).rename('water').toByte()
  .set({year:y,threshold:th});
}
function products(y,season){
 var img=composite(y,season);
 var m=img.normalizedDifference(['B3','B11']).rename('MNDWI');
 var a=img.expression('b+2.5*g-1.5*(n+s1)-0.25*s2',{
  b:img.select('B2'),g:img.select('B3'),n:img.select('B8'),
  s1:img.select('B11'),s2:img.select('B12')}).rename('AWEI');
 var histograms=ee.Image.cat([m,a]).reduceRegion({
  reducer:ee.Reducer.histogram({maxBuckets:128,minBucketWidth:0.004}),
  geometry:AOI,scale:STATS_SCALE,bestEffort:true,maxPixels:1e9,tileScale:8
 });
 var mh=histograms.get('MNDWI');
 var ah=histograms.get('AWEI');
 var mt=ee.Number(ee.Algorithms.If(mh,otsu(mh),0));
 var at=ee.Number(ee.Algorithms.If(ah,otsu(ah),0));
 return {m:classify(m,mt,y).set({season:season.key,season_label:season.label,
   source_image_count:img.get('source_image_count'),source_dates:img.get('source_dates')}),
  a:classify(a,at,y).set({season:season.key,season_label:season.label,
   source_image_count:img.get('source_image_count'),source_dates:img.get('source_dates')})};
}

var productsBySeason=SEASONS.map(function(season){
 return YEARS.map(function(year){return products(year,season);});
});
var area=ee.Image.pixelArea().divide(1e6).rename('area');
var rows=[];
for(var s=0;s<SEASONS.length;s++){
 for(var i=0;i<YEARS.length-1;i++){
 var season=SEASONS[s];
 var y1=YEARS[i],y2=YEARS[i+1];
 var p1=productsBySeason[s][i],p2=productsBySeason[s][i+1];
 var me=ee.Image(p1.m).eq(0).and(ee.Image(p2.m).eq(1));
 var ma=ee.Image(p1.m).eq(1).and(ee.Image(p2.m).eq(0));
 var ae=ee.Image(p1.a).eq(0).and(ee.Image(p2.a).eq(1));
 var aa=ee.Image(p1.a).eq(1).and(ee.Image(p2.a).eq(0));
 var eClass=me.toByte().add(ae.toByte().multiply(2));
 var aClass=ma.toByte().add(aa.toByte().multiply(2));
 var agreeErosion=me.and(ae);
 var agreeAccretion=ma.and(aa);
 var anyChange=eClass.gt(0).or(aClass.gt(0));
 var disagreement=anyChange.and(agreeErosion.not()).and(agreeAccretion.not());
 var comparisonClass=ee.Image(0)
  .where(agreeErosion,1).where(agreeAccretion,2).where(disagreement,3)
  .selfMask().rename('comparison');
 var areaStats=ee.Image.cat([
  area.updateMask(me).rename('mndwi_erosion'),
  area.updateMask(ma).rename('mndwi_accretion'),
  area.updateMask(ae).rename('awei_erosion'),
  area.updateMask(aa).rename('awei_accretion'),
  area.updateMask(me.and(ae)).rename('erosion_agreement'),
  area.updateMask(ma.and(aa)).rename('accretion_agreement'),
  area.updateMask(ee.Image(p1.m).eq(1)).rename('mndwi_start_water'),
  area.updateMask(ee.Image(p1.a).eq(1)).rename('awei_start_water'),
  area.updateMask(ee.Image(p2.m).eq(1)).rename('mndwi_end_water'),
  area.updateMask(ee.Image(p2.a).eq(1)).rename('awei_end_water')
 ]).reduceRegion({reducer:ee.Reducer.sum(),geometry:AOI,
  scale:STATS_SCALE,maxPixels:1e9,tileScale:4});
 var meA=ee.Number(areaStats.get('mndwi_erosion',0));
 var maA=ee.Number(areaStats.get('mndwi_accretion',0));
 var aeA=ee.Number(areaStats.get('awei_erosion',0));
 var aaA=ee.Number(areaStats.get('awei_accretion',0));
 var intervalYears=y2-y1;
 var mStartWater=ee.Number(areaStats.get('mndwi_start_water',0)).max(1e-6);
 var aStartWater=ee.Number(areaStats.get('awei_start_water',0)).max(1e-6);
 rows.push(ee.Feature(null,{period:y1+'-'+y2,
  period_label:season.label+' '+y1+'-'+y2,season:season.key,
  season_label:season.label,
  start_source_image_count:ee.Image(p1.m).get('source_image_count'),
  start_source_dates:ee.Image(p1.m).get('source_dates'),
  end_source_image_count:ee.Image(p2.m).get('source_image_count'),
  end_source_dates:ee.Image(p2.m).get('source_dates'),
  start_mndwi_threshold:ee.Image(p1.m).get('threshold'),
  end_mndwi_threshold:ee.Image(p2.m).get('threshold'),
  start_awei_threshold:ee.Image(p1.a).get('threshold'),
  end_awei_threshold:ee.Image(p2.a).get('threshold'),
  mndwi_start_water_km2:mStartWater,
  mndwi_end_water_km2:areaStats.get('mndwi_end_water',0),
  awei_start_water_km2:aStartWater,
  awei_end_water_km2:areaStats.get('awei_end_water',0),
  mndwi_erosion_km2:meA,
  awei_erosion_km2:aeA,erosion_difference_mndwi_minus_awei_km2:ee.Number(meA).subtract(aeA),
  erosion_agreement_km2:areaStats.get('erosion_agreement',0),mndwi_accretion_km2:maA,
  awei_accretion_km2:aaA,accretion_difference_mndwi_minus_awei_km2:ee.Number(maA).subtract(aaA),
  accretion_agreement_km2:areaStats.get('accretion_agreement',0),
  mndwi_erosion_rate_km2_per_year:ee.Number(meA).divide(intervalYears),
  mndwi_accretion_rate_km2_per_year:ee.Number(maA).divide(intervalYears),
  awei_erosion_rate_km2_per_year:ee.Number(aeA).divide(intervalYears),
  awei_accretion_rate_km2_per_year:ee.Number(aaA).divide(intervalYears),
  mndwi_erosion_percent_per_year:ee.Number(meA).divide(mStartWater).multiply(100).divide(intervalYears),
  mndwi_accretion_percent_per_year:ee.Number(maA).divide(mStartWater).multiply(100).divide(intervalYears),
  awei_erosion_percent_per_year:ee.Number(aeA).divide(aStartWater).multiply(100).divide(intervalYears),
  awei_accretion_percent_per_year:ee.Number(aaA).divide(aStartWater).multiply(100).divide(intervalYears)}));
 Map.addLayer(comparisonClass,{min:1,max:3,palette:['ff0000','00aa00','ffff00']},
  'So sánh MNDWI-AWEI '+y1+'-'+y2,false);
 }
}
var comparison=ee.FeatureCollection(rows);
var rateChart=ui.Chart.feature.byFeature(comparison,'period_label',[
 'mndwi_erosion_rate_km2_per_year','awei_erosion_rate_km2_per_year',
 'mndwi_accretion_rate_km2_per_year','awei_accretion_rate_km2_per_year'])
 .setChartType('ColumnChart').setOptions({
  title:'Tốc độ xói mòn và bồi lấp: MNDWI so với AWEI',
  hAxis:{title:'Giai đoạn',slantedText:true,slantedTextAngle:45},
  vAxis:{title:'Diện tích trung bình (km²/năm)'},
  colors:['#cc0000','#ff6666','#006600','#66cc66'],
  series:{0:{labelInLegend:'Xói mòn MNDWI'},1:{labelInLegend:'Xói mòn AWEI'},
   2:{labelInLegend:'Bồi lấp MNDWI'},3:{labelInLegend:'Bồi lấp AWEI'}}
 });
print('Bảng so sánh đầy đủ: ngày ảnh, ngưỡng, diện tích, tốc độ và phần trăm',
 comparison);
print(ui.Button({
 label:'Tạo biểu đồ tốc độ sau khi bảng đã tải xong',
 onClick:function(){print(rateChart);}
}));
// Bảng chú giải màu cho các lớp so sánh.
function addLegend(){
 var legend=ui.Panel({style:{position:'bottom-left',padding:'8px 12px'}});
 legend.add(ui.Label({value:'CHÚ GIẢI MÀU',style:{
  fontWeight:'bold',fontSize:'14px',margin:'0 0 6px 0'}}));
 function row(color,label){
  return ui.Panel({widgets:[
   ui.Label({style:{backgroundColor:color,padding:'8px',margin:'0 8px 4px 0'}}),
   ui.Label({value:label,style:{margin:'0 0 4px 0'}})
  ],layout:ui.Panel.Layout.Flow('horizontal')});
 }
 legend.add(row('#ff0000','Cả hai đồng thuận: xói mòn'));
 legend.add(row('#00aa00','Cả hai đồng thuận: bồi lấp'));
 legend.add(row('#ffff00','Hai phương pháp không đồng thuận'));
 Map.add(legend);
}

Map.centerObject(AOI,13);
addLegend();
Export.table.toDrive({collection:comparison,
 description:'So_sanh_MNDWI_AWEI_mua_mua_2016_2026',fileFormat:'CSV'});
