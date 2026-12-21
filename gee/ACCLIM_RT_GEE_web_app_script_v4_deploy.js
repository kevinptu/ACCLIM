var ACCLIM_PARAMS = {
kndvi_sigma: 0.15,
annualKNDVIGPP: false,
gppKNDSmoothPasses: 10,
gppKNDSmoothDays: 3,
wdrvi_alpha: 0.5,
WDRVImin: -0.33,
WDRVImax: 1,
kndviSigmaMode: 'MANUAL',
GE_scale: 0.1,
blend_exp: 1,
fiparMethod: 'NDVI_SEASONAL',
fexp: 1,
fge_exp: 1,
fitVIMinP05: false,
fitNDVIminGE: false,
fgreenSource: 'FAPAR_LOCAL_PEAKS',
localPeakSmoothingIterations: 21,
localPeakWindowDays: 21,
localPeakMinValleyDepth: 0,
localPeakValleyMode: 'ABSOLUTE',
localPeakRelativeDepth: 0.15,
fgreen_exp_fapar: 1,
fgreen_exp_fipar: 0.5,
fapar_ge_min: 0,
fabs: 0.8,
mSR: 0.1,
faparMethod: 'EVI2',
fitEVI2maxFixed: false,
useSharedFPAR: false,
fitEVI2: false,
k: 0.5,
CUEplant:       0.5,
carbonToBiomass: 2.1276,
fANPP_intercept: 0.171,
fANPP_slope:    0.0129,
tc_sm:          30,
tc:             7,
fDtrans_exp: 0,
fDgpp_exp: 0,
GPPmean2GPPmax: 0.67,
Oi:             20900,
QRC3:           12,
QRC4:           16.67,
EVI2min:        0.05,
powerFixedEVI2: true,
EVI2exp: 1,
EVI2max:        0.83,
fresp:          0.1,
PT_coef:        1.26,
rho_air:        1.292,
Cp_air:         1010,
gamma_psy:      0.066,
cicaC4:         0.4,
C4frac_a:       -4.04,
C4frac_b:       5.99,
fcold_slope:    0.1,
fcold_T0:       -100,
tau_base:       2600,
tau_q10:        0.57,
magnus_a:       17.502,
magnus_b:       240.97,
magnus_es0:     0.61121,
sb:             5.67e-8,
em_v:           0.97,
em_nv:          0.92,
ndvi_min_fipar: 0,
ndvi_max_fipar: 1,
ndvi_exp_fapar: 1.5,
color_exp_fapar: 1.5,
ndvi_min_fapar: 0,
ndvi_max_fapar: 1,
ndvi_exp_fipar: 1.5
};
var DATASETS = {
RAP_COVER:    'projects/rap-data-365417/assets/vegetation-cover-v3',
TERRACLIMATE: 'IDAHO_EPSCOR/TERRACLIMATE',
MODIS_VI:     'MODIS/061/MOD13Q1'
};
var MVP_CONSTANTS = {
ca_daily: 400,
Pdaily:   101.325,
viSmoothWindow:     5,
viSmoothIterations: 20
};
var DEFAULTS = {
lat:       38.41,
lon:       -120.63,
startDate: '2023-01-01',
endDate:   '2024-12-31',
sampleScale: 1000
};
function magnusVP(T) {
T = modelEE.Number(T);
var p = ACCLIM_PARAMS;
return modelEE.Number(p.magnus_es0).multiply(
T.multiply(p.magnus_a).divide(T.add(p.magnus_b)).exp()
);
}
function astronomicalDaylength(latDeg, doy) {
var lat_rad = ee.Number(latDeg).multiply(Math.PI / 180);
var doy_n = ee.Number(doy);
var delta = doy_n.subtract(81).multiply(2 * Math.PI / 365).sin().multiply(0.4093);
var cos_h0 = lat_rad.tan().multiply(-1).multiply(delta.tan());
cos_h0 = cos_h0.max(-1).min(1);
var h_hours = cos_h0.acos().multiply(2).multiply(12).divide(Math.PI);
return h_hours.max(0.5).min(23.5);
}
function doyFromDate(date) {
var d = ee.Date(date);
var jan1 = ee.Date.fromYMD(d.get('year'), 1, 1);
return d.difference(jan1, 'day').add(1);
}
function dailyDateList(startDate, endDate) {
var start = ee.Date(startDate);
var end = ee.Date(endDate);
var nDays = end.difference(start, 'day').add(1);
return ee.List.sequence(0, nDays.subtract(1)).map(function(i) {
return start.advance(ee.Number(i), 'day');
});
}
function smoothMovingAverage(values, windowDays, iterations) {
var halfWindow = Math.floor(windowDays / 2);
function listMean(list) {
list = ee.List(list);
var sum = ee.Number(list.iterate(function(v, acc) {
return ee.Number(acc).add(ee.Number(v));
}, ee.Number(0)));
return sum.divide(list.size());
}
function onePass(prevList) {
prevList = ee.List(prevList);
var n = prevList.size();
return ee.List.sequence(0, n.subtract(1)).map(function(i) {
i = ee.Number(i);
var start = i.subtract(halfWindow).max(0);
var end = i.add(halfWindow).min(n.subtract(1)).add(1);
var window = prevList.slice(start, end);
return listMean(window);
});
}
return ee.List(
ee.List.sequence(1, iterations).iterate(function(_, prev) {
return onePass(prev);
}, ee.List(values))
);
}
function co2ForDate(date) {
return ee.Number(MVP_CONSTANTS.ca_daily);
}
function fetchTerraClimate(geom, startDate, endDate, scale) {
var pad = 31;
var startPadded = ee.Date(startDate).advance(-pad, 'day');
var endPadded   = ee.Date(endDate).advance(pad, 'day');
var ic = ee.ImageCollection(DATASETS.TERRACLIMATE)
.filterDate(startPadded, endPadded)
.filterBounds(geom);
return ic.map(function(img) {
var d = ee.Date(img.get('system:time_start'));
var s = img.select(['tmmn', 'tmmx', 'srad', 'vap', 'pr']).reduceRegion({
reducer: ee.Reducer.mean(),
geometry: geom,
scale: scale,
bestEffort: true,
maxPixels: 1e10
});
var Tmin     = ee.Number(s.get('tmmn')).multiply(0.1);
var Tmax     = ee.Number(s.get('tmmx')).multiply(0.1);
var SWRdaily = ee.Number(s.get('srad')).multiply(0.1);
var ea       = ee.Number(s.get('vap')).multiply(0.001);
return ee.Feature(geom, {
date:         d.format('YYYY-MM-dd'),
millis:       d.millis(),
year:         d.get('year'),
month:        d.get('month'),
Tmin:         Tmin,
Tmax:         Tmax,
SWRdaily:     SWRdaily,
ea:           ea,
precip:       s.get('pr'),
period_days:  d.advance(1, 'month').difference(d, 'day')
});
});
}
function fetchModisVI(geom, startDate, endDate, scale) {
var pad = 32;
var startPadded = ee.Date(startDate).advance(-pad, 'day');
var endPadded   = ee.Date(endDate).advance(pad, 'day');
var ic = ee.ImageCollection(DATASETS.MODIS_VI)
.filterDate(startPadded, endPadded)
.filterBounds(geom);
var sampled = ic.map(function(img) {
var d = ee.Date(img.get('system:time_start'));
var s = img.select(['NDVI', 'sur_refl_b01', 'sur_refl_b02']).reduceRegion({
reducer: ee.Reducer.mean(),
geometry: geom,
scale: scale,
bestEffort: true,
maxPixels: 1e10
});
return ee.Feature(geom, s).set({date: d.format('YYYY-MM-dd'), millis: d.millis()});
}).filter(ee.Filter.notNull(['NDVI', 'sur_refl_b01', 'sur_refl_b02']));
return sampled.map(function(sample) {
var s = ee.Feature(sample).toDictionary();
var ndvi = ee.Number(s.get('NDVI')).divide(10000);
var red  = ee.Number(s.get('sur_refl_b01')).divide(10000).max(0.0001);
var nir  = ee.Number(s.get('sur_refl_b02')).divide(10000).max(0.0001);
var evi2 = nir.subtract(red).multiply(2.5)
.divide(nir.add(red.multiply(2.4)).add(1))
.max(0).min(1);
return ee.Feature(geom, {
date:   s.get('date'),
millis: s.get('millis'),
NDVI:   ndvi,
EVI2:   evi2,
red:    red,
nir:    nir
});
});
}
function interpolateSparseToDaily(sparseFC, dailyDates, propName) {
var sorted = sparseFC.sort('millis');
return dailyDates.map(function(d) {
d = ee.Date(d);
var t = d.millis();
var beforeFC = sorted.filter(ee.Filter.lte('millis', t)).sort('millis', false);
var afterFC  = sorted.filter(ee.Filter.gt('millis', t)).sort('millis', true);
var hasBefore = beforeFC.size().gt(0);
var hasAfter  = afterFC.size().gt(0);
var prev = ee.Feature(ee.Algorithms.If(hasBefore, beforeFC.first(), afterFC.first()));
var next = ee.Feature(ee.Algorithms.If(hasAfter,  afterFC.first(),  beforeFC.first()));
var t0 = ee.Number(prev.get('millis'));
var t1 = ee.Number(next.get('millis'));
var v0 = ee.Number(prev.get(propName));
var v1 = ee.Number(next.get(propName));
var dtSpan = t1.subtract(t0);
var frac = ee.Number(ee.Algorithms.If(dtSpan.gt(0),
ee.Number(t).subtract(t0).divide(dtSpan),
0));
var v = v0.add(v1.subtract(v0).multiply(frac));
return ee.Dictionary({
date:   d.format('YYYY-MM-dd'),
millis: t,
value:  v
});
});
}
function aggregateModisToMonth(modisFC, monthStart, monthEnd) {
var inMonth = modisFC.filter(ee.Filter.and(
ee.Filter.gte('millis', monthStart.millis()),
ee.Filter.lt('millis', monthEnd.millis())
));
var midMillis = monthStart.millis().add(monthEnd.millis()).divide(2);
var fallback = modisFC.map(function(f) {
return f.set('distFromMid', f.getNumber('millis').subtract(midMillis).abs());
}).sort('distFromMid').first();
var hasObs = inMonth.size().gt(0);
var EVI2 = ee.Number(ee.Algorithms.If(hasObs,
inMonth.aggregate_mean('EVI2'),
ee.Feature(fallback).getNumber('EVI2')));
var NDVI = ee.Number(ee.Algorithms.If(hasObs,
inMonth.aggregate_mean('NDVI'),
ee.Feature(fallback).getNumber('NDVI')));
var red  = ee.Number(ee.Algorithms.If(hasObs,
inMonth.aggregate_mean('red'),
ee.Feature(fallback).getNumber('red')));
var nir  = ee.Number(ee.Algorithms.If(hasObs,
inMonth.aggregate_mean('nir'),
ee.Feature(fallback).getNumber('nir')));
return ee.Feature(null, {
EVI2: EVI2, NDVI: NDVI, red: red, nir: nir
});
}
function griddedDaytimeRn(swrDaily, daylength, tday, ea, albedo, emSurface, p, periodSeconds, daylightSeconds) {
var kelvin = tday.add(273.15);
var seconds=periodSeconds===undefined?modelEE.Number(86400):modelEE.Number(periodSeconds);
var light=daylightSeconds===undefined?daylength.multiply(3600):modelEE.Number(daylightSeconds);
var swDay=swrDaily.multiply(seconds).divide(light);
var emAirDay = modelEE.Number(10).multiply(ea).divide(kelvin).pow(1 / 7).multiply(1.31);
return modelEE.Number(1).subtract(albedo).multiply(swDay)
.add(kelvin.pow(4).multiply(p.sb).multiply(emAirDay.subtract(emSurface)));
}
var WEATHER_SOURCES = {
TERRACLIMATE: {label:'TerraClimate (global/4.6km/monthly/1958-2024)', id:'IDAHO_EPSCOR/TERRACLIMATE', daily:false, scale:4638},
ERA5: {label:'ERA5-Land (global/11km/daily/1950-2026)', id:'ECMWF/ERA5_LAND/DAILY_AGGR', daily:true, scale:11132},
GRIDMET: {label:'GRIDMET (contiguous US/4km/daily/1979-2026)', id:'IDAHO_EPSCOR/GRIDMET', daily:true, scale:4638}
};
var SATELLITE_SOURCES = {
LANDSAT8: {label:'Landsat (global/30m/8-day/1984-2026)', ids:['LANDSAT/COMPOSITES/C02/T1_L2_8DAY'], days:8, scale:30, gap:32, kind:'landsat'},
LANDSAT32: {label:'Landsat (global/30m/32-day/1984-2026)', ids:['LANDSAT/COMPOSITES/C02/T1_L2_32DAY'], days:32, scale:30, gap:64, kind:'landsat'},
HLS: {label:'HLS (global/30m/daily/2013-2026)', ids:['NASA/HLS/HLSL30/v002','NASA/HLS/HLSS30/v002'], days:1, scale:30, gap:32, kind:'hls'},
MODIS1: {label:'MODIS (global/250m/daily/2000-2026)', ids:['MODIS/061/MOD09GQ','MODIS/061/MYD09GQ'], days:1, scale:250, gap:32, kind:'gq'},
MODIS8: {label:'MODIS (global/250m/8-day/2000-2026)', ids:['MODIS/061/MOD09Q1','MODIS/061/MYD09Q1'], days:8, scale:250, gap:32, kind:'q1'},
MODIS16: {label:'MODIS (global/250m/16-day/2000-2026)', ids:['MODIS/061/MOD13Q1','MODIS/061/MYD13Q1'], days:16, scale:250, gap:48, kind:'vi'}
};
function withPeriodTiming(f) {
var seconds=modelEE.Number(modelEE.Algorithms.If(modelEE.Algorithms.IsEqual(f.get('period_seconds'),null),
f.getNumber('period_days').multiply(86400),f.get('period_seconds')));
var light=modelEE.Number(modelEE.Algorithms.If(modelEE.Algorithms.IsEqual(f.get('daylight_seconds'),null),
seconds.multiply(f.getNumber('daylength')).divide(24),f.get('daylight_seconds')));
return f.set({period_seconds:seconds,daylight_seconds:light,period_days:seconds.divide(86400),
period_start_millis:f.get('millis'),period_end_millis:f.getNumber('millis').add(seconds.multiply(1000)),
period_end_exclusive:modelEE.Date(f.getNumber('millis').add(seconds.multiply(1000))).format('YYYY-MM-dd'),
flux_time_basis:'daytime mean',period_time_units:'seconds'});
}
function nativePeriodSeconds(r) {
if(carbonFinite(r.period_seconds))return r.period_seconds;
if(carbonFinite(r.period_days))return r.period_days*86400;
var d=new Date(carbonDateMillis(r.date));
return r.model_cadence==='daily'?86400:(Date.UTC(d.getUTCFullYear(),d.getUTCMonth()+1,1)-d.getTime())/1000;
}
function nativeDaylightSeconds(r) {
return carbonFinite(r.daylight_seconds)?r.daylight_seconds:nativePeriodSeconds(r)*r.daylength/24;
}
function periodCarbonByDay(rows,start,end) {
var byDay={},previousEnd=-Infinity;
rows.slice().sort(function(a,b){return (carbonFinite(a.period_start_millis)?a.period_start_millis:carbonDateMillis(a.date))-
(carbonFinite(b.period_start_millis)?b.period_start_millis:carbonDateMillis(b.date));}).forEach(function(r) {
var a=carbonFinite(r.period_start_millis)?r.period_start_millis:carbonDateMillis(r.date);
var seconds=nativePeriodSeconds(r),light=nativeDaylightSeconds(r),b=a+seconds*1000;
if(!(seconds>0))throw new Error('Weather period must have a positive duration: '+r.date);
if(a<previousEnd)throw new Error('Overlapping weather periods: '+r.date);
previousEnd=b;
var valid=carbonFinite(r.PredGPPmean)&&r.PredGPPmean>=0&&carbonFinite(light)&&light>=0&&light<=seconds;
var mass=valid?r.PredGPPmean*light*12e-6:null;
var first=Math.max(start,Math.floor(a/86400000)*86400000),last=Math.min(end,b-1);
for(var t=first;t<=last;t+=86400000) {
var overlap=Math.max(0,Math.min(b,t+86400000)-Math.max(a,t))/1000;
if(!overlap)continue;
var key=carbonDateString(t);
if(!byDay[key])byDay[key]={gpp:0,validSeconds:0,coveredSeconds:0,weather_source:r.weather_source||'gridded',mode:'native_daily'};
var day=byDay[key];day.coveredSeconds+=overlap;
if(valid){day.gpp+=mass*overlap/seconds;day.validSeconds+=overlap;}
if(seconds!==86400||a!==t)day.mode='allocated_from_weather_period';
if(day.weather_source!==(r.weather_source||'gridded'))day.weather_source='mixed';
}
});
Object.keys(byDay).forEach(function(k){if(Math.abs(byDay[k].validSeconds-86400)>1e-6)byDay[k].gpp=null;});
return byDay;
}
function modelYearNumber(date,latitude) {
date=modelEE.Date(date);
return date.get('year').subtract(modelEE.Number(latitude).lt(0).and(date.get('month').lt(6)));
}
function rowModelYear(row) {
return modelYearStart(String(row.date),row.latitude<0).slice(0,4);
}
function selectedTimestepPeriods(start,end,cadence,southern) {
if(['daily','weekly','monthly'].indexOf(cadence)<0)throw new Error('Choose Daily, Weekly or Monthly.');
var a=carbonDateMillis(start),stop=carbonDateMillis(end)+86400000,out=[];
if(!isFinite(a)||!isFinite(stop)||stop<=a||(stop-a)/86400000>40000)throw new Error('Invalid timestep date range.');
while(a<stop) {
var d=new Date(a),y=d.getUTCFullYear(),b;
if(cadence==='monthly')b=Date.UTC(y,d.getUTCMonth()+1,1);
else if(cadence==='weekly'){
var anchor=carbonDateMillis(modelYearStart(carbonDateString(a),southern));
var next=Date.UTC(new Date(anchor).getUTCFullYear()+1,southern?5:0,1);
b=Math.min(anchor+(Math.floor((a-anchor)/604800000)+1)*604800000,next);
}
else b=a+86400000;
b=Math.min(b,stop);
out.push({date:carbonDateString(a),millis:a,year:y,month:d.getUTCMonth()+1,
period_days:(b-a)/86400000,period_seconds:(b-a)/1000,period_start_millis:a,period_end_millis:b,
period_end_exclusive:carbonDateString(b),model_cadence:cadence});
a=b;
}
return out;
}
function aggregateWeatherPeriods(rows,periods,sourceCadence,intervalMinutes,rnMethod) {
var isothermal = rnMethod !== 'TOWER_FLUX';
var requiredFields = ['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','precip'].concat(isothermal ? [] : ['Rndaily']);
var requiredCounts = ['ta','sw','ea','pa','rain'].concat(isothermal ? [] : ['rn']);
if (intervalMinutes && isothermal) rows = rows.map(function(row) {
return mergeParams(row, {complete: requiredFields.every(function(k){return carbonFinite(row[k]);}) && requiredCounts.every(function(k){return row.counts && row.counts[k] === row.expected;})});
});
var source=rows.map(function(r){var a=carbonDateMillis(r.date||r.month+'-01');
var seconds=carbonFinite(r.period_seconds)?r.period_seconds:carbonFinite(r.period_days)?r.period_days*86400:
sourceCadence==='monthly'?(Date.UTC(new Date(a).getUTCFullYear(),new Date(a).getUTCMonth()+1,1)-a)/1000:86400;
return {r:r,a:a,b:a+seconds*1000,seconds:seconds};}).sort(function(a,b){return a.a-b.a;});
source.forEach(function(s,i){if(!(s.seconds>0)||!isFinite(s.a)||(i&&s.a<source[i-1].b))throw new Error('Invalid or overlapping source weather periods.');});
return periods.map(function(period){
var a=period.millis,b=period.period_end_millis,seconds=period.period_seconds;
var parts=source.filter(function(s){return s.a<b&&s.b>a;}).map(function(s){return {s:s,w:(Math.min(b,s.b)-Math.max(a,s.a))/1000};});
var r=mergeParams(parts.length?parts[0].s.r:{},period),covered=parts.reduce(function(n,p){return n+p.w;},0);
['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','precip','Rndaily'].forEach(function(k){
r[k]=Math.abs(covered-seconds)<0.01&&parts.every(function(p){return carbonFinite(p.s.r[k]);})?
parts.reduce(function(n,p){return n+p.s.r[k]*p.w/(k==='precip'?p.s.seconds:seconds);},0):null;
});
r.humidity_tmin_days=carbonFinite(r.ea)?parts.reduce(function(n,p){
return n+(p.s.r.ea_from_tmin?p.w/86400:0);
},0):0;
r.weather_source_cadence=sourceCadence;
r.weather_temporally_allocated_pct=100*parts.reduce(function(n,p){return n+(p.s.seconds>seconds?p.w:0);},0)/seconds;
r.weather_temporal_method=r.weather_temporally_allocated_pct?'coarser source means held constant; precipitation allocated by duration':'duration-weighted means; precipitation summed';
r.weather_missing_pct=100*(1-parts.reduce(function(n,p){return n+(p.s.r.complete===false||!['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','precip'].every(function(k){return carbonFinite(p.s.r[k]);})?0:p.w);},0)/seconds);
r.weather_missing_day_pct=r.weather_missing_pct;
if(intervalMinutes){
r.expected=seconds/(60*intervalMinutes);r.counts={};
['ta','sw','ea','pa','rain','rn'].forEach(function(k){r.counts[k]=parts.reduce(function(n,p){return n+((p.s.r.counts&&p.s.r.counts[k])||0)*p.w/p.s.seconds;},0);});
r.complete=Math.abs(covered-seconds)<0.01&&parts.every(function(p){return p.s.r.complete===true;})&&
requiredCounts.every(function(k){return Math.abs(r.counts[k]-r.expected)<0.01;})&&
requiredFields.every(function(k){return carbonFinite(r[k]);});
}
return r;
});
}
function fillTowerWeather(plan,grid,key) {
var fields=['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily'];
plan.records.forEach(function(entry,i){
var row=entry.data, fills=[];
fields.forEach(function(k){
if(!carbonFinite(row[k])&&carbonFinite(grid[i][k])){row[k]=grid[i][k];fills.push(k);}
});
if(!carbonFinite(row.precip)&&carbonFinite(grid[i].precip)){row.precip=grid[i].precip;fills.push('precip');}
row.weather_fill_fields=fills.join(', ');
row.weather_fill_source=fills.length?key:'';
entry.valid=fields.every(function(k){return carbonFinite(row[k]);})&&
row.Tmin<=row.Tdaily&&row.Tdaily<=row.Tmax&&row.ea>=0&&row.Pdaily>0;
});
}
function selectedTowerWeatherPlan(tower,start,end,cadence,rnMethod,humidityFallback) {
if(!tower||!tower.weather||tower.weather.version!==2)throw new Error('Reprocess the source CSV/ZIP with the current importer for tower weather.');
var w=tower.weather,source=w.daily||w.periods||w.months,sourceCadence=w.daily?'daily':w.periods?(w.cadence||'daily'):'monthly';
if(!Array.isArray(source)||!source.length)throw new Error('No tower weather available.');
if(tower.intervalMinutes!==30&&tower.intervalMinutes!==60)throw new Error('Unsupported tower interval.');
if(humidityFallback==='TMIN'&&sourceCadence==='daily')source=source.map(function(row){
if(carbonFinite(row.ea)||!carbonFinite(row.Tmin))return row;
var p=ACCLIM_PARAMS,t=row.Tmin;
return mergeParams(row,{ea:p.magnus_es0*Math.exp(p.magnus_a*t/(t+p.magnus_b)),ea_from_tmin:true});
});
var rows=aggregateWeatherPeriods(source,selectedTimestepPeriods(start,end,cadence,tower.latitude<0),sourceCadence,tower.intervalMinutes,rnMethod);
var plan={cadence:cadence,records:[],segments:[],missing:[],rejected:[],byMonth:{},source:w.source||{}},segment=null;
rows.forEach(function(r){var valid=r.complete&&r.Tmin<=r.Tdaily&&r.Tdaily<=r.Tmax&&r.ea>=0&&r.Pdaily>0&&r.precip>=0;
plan.records.push({data:r,valid:valid});
if(valid){if(!segment){segment=[];plan.segments.push(segment);}segment.push(r);}
else{segment=null;plan.missing.push(r.date);plan.rejected.push(r.date+': incomplete '+cadence+' tower weather');}
});
(w.months||[]).forEach(function(r){plan.byMonth[r.month]={data:r,valid:r.complete===true};});
return plan;
}
function sourceCalendar(start, end, daily) {
start = ee.Date(start); end = ee.Date(end);
if (!daily) start = ee.Date(start.format('YYYY-MM-01'));
var unit = daily ? 'day' : 'month';
return ee.FeatureCollection(ee.List.sequence(0, end.difference(start, unit).floor()).map(function(i) {
var d = start.advance(i, unit), next = d.advance(1, unit);
return ee.Feature(null, {date:d.format('YYYY-MM-dd'), millis:d.millis(), year:d.get('year'), month:d.get('month'),
period_days:next.difference(d,'day'),period_seconds:next.difference(d,'second'),
period_start_millis:d.millis(),period_end_millis:next.millis(), model_cadence:daily?'daily':'monthly'});
}));
}
function sampleWeather(geom, start, end, key) {
var spec = WEATHER_SOURCES[key];
if (!spec) throw new Error('Unknown weather source: '+key);
var names = key==='TERRACLIMATE' ? ['tmmn','tmmx','srad','vap','pr'] : key==='GRIDMET' ?
['tmmn','tmmx','srad','rmax','pr'] : ['temperature_2m_min','temperature_2m_max','temperature_2m',
'dewpoint_temperature_2m','surface_solar_radiation_downwards_sum','total_precipitation_sum','surface_pressure'];
var images = ee.ImageCollection(spec.id).filterBounds(geom).filterDate(start,ee.Date(end).advance(1,'day'));
return sourceCalendar(start,end,spec.daily).map(function(row) {
var date=ee.Date(row.get('millis'));
var matches=images.filterDate(date,date.advance(1,'day'));
var blank=ee.Image.constant(ee.List.repeat(0,names.length)).rename(names).updateMask(ee.Image.constant(0));
var img=ee.Image(ee.Algorithms.If(matches.size(),matches.first(),blank));
var s=ee.Feature(null,img.select(names).reduceRegion({reducer:ee.Reducer.mean(),geometry:geom,
scale:spec.scale,maxPixels:1e10,tileScale:4}));
function number(name, factor, offset) {
return ee.Algorithms.If(ee.Algorithms.IsEqual(s.get(name),null),null,
ee.Number(s.get(name)).multiply(factor===undefined?1:factor).add(offset||0));
}
var lo=key==='ERA5'?'temperature_2m_min':'tmmn', hi=key==='ERA5'?'temperature_2m_max':'tmmx';
var tmin=number(lo,key==='TERRACLIMATE'?0.1:1,key==='TERRACLIMATE'?0:-273.15);
var tmax=number(hi,key==='TERRACLIMATE'?0.1:1,key==='TERRACLIMATE'?0:-273.15);
var ea=key==='TERRACLIMATE'?number('vap',0.001): key==='GRIDMET'?
ee.Algorithms.If(s.toDictionary(['tmmn','rmax']).size().eq(2),magnusVP(ee.Number(tmin)).multiply(ee.Number(s.get('rmax'))).divide(100),null):
ee.Algorithms.If(ee.Algorithms.IsEqual(s.get('dewpoint_temperature_2m'),null),null,magnusVP(ee.Number(s.get('dewpoint_temperature_2m')).subtract(273.15)));
var tmean=key==='ERA5'?number('temperature_2m',1,-273.15):
ee.Algorithms.If(s.toDictionary([lo,hi]).size().eq(2),ee.Number(tmin).add(ee.Number(tmax)).divide(2),null);
var rain=key==='ERA5'?number('total_precipitation_sum',1000):number('pr');
rain=ee.Algorithms.If(ee.Algorithms.IsEqual(rain,null),null,ee.Algorithms.If(ee.Number(rain).gte(0),rain,null));
return row.setGeometry(geom).set({Tmin:tmin,Tmax:tmax,Tdaily:tmean,ea:ea,
SWRdaily:key==='ERA5'?number('surface_solar_radiation_downwards_sum',1/86400):number('srad',key==='TERRACLIMATE'?0.1:1),
precip:rain,
Pdaily:key==='ERA5'?number('surface_pressure',0.001):MVP_CONSTANTS.Pdaily,
weather_source:key,weather_dataset:spec.id,weather_scale_m:spec.scale,
weather_gapfill_provenance:'supplied product values retained; original observation gaps not supplied by catalog',
weather_source_missing_pct:null});
});
}
function clearModisState(state) {
return state.bitwiseAnd(3).eq(0).and(state.bitwiseAnd(4).eq(0))
.and(state.bitwiseAnd(3<<8).eq(0)).and(state.bitwiseAnd((1<<10)|(1<<12)|(1<<13)|(1<<15)).eq(0));
}
function satelliteImages(geom,start,end,key,landOnly,includeRGB) {
var spec=SATELLITE_SOURCES[key], merged=ee.ImageCollection([]);
if (!spec) throw new Error('Unknown satellite source: '+key);
spec.ids.forEach(function(id) {
var images=ee.ImageCollection(id).filterBounds(geom).filterDate(start,end);
if(spec.kind==='gq') {
var qa=ee.ImageCollection(id.replace('09GQ','09GA')).filterDate(start,end);
images=ee.ImageCollection(ee.Join.saveFirst('cloudQA').apply(images,qa,
ee.Filter.equals({leftField:'system:time_start',rightField:'system:time_start'})))
.filter(ee.Filter.notNull(['cloudQA']));
}
images=images.map(function(img) {
img=img.clip(geom.buffer(spec.scale*2));
var d=ee.Date(ee.Date(img.get('system:time_start')).format('YYYY-MM-dd'));
var dateDay=ee.Image.constant(d.millis().divide(86400000));
var sampleDay=d;
var red,nir,green,blue,mask=ee.Image.constant(1);
if(spec.kind==='landsat') {
red=img.select('red');nir=img.select('nir');
if(includeRGB!==false){green=img.select('green');blue=img.select('blue');}
dateDay=dateDay.add(spec.days/2);
sampleDay=d.advance(spec.days/2,'day');
} else if(spec.kind==='hls') {
red=img.select('B4');nir=img.select(id.indexOf('HLSS30')>=0?'B8A':'B5');
if(includeRGB!==false){green=img.select('B3');blue=img.select('B2');}
var fm=img.select('Fmask');mask=fm.bitwiseAnd(30).eq(0).and(fm.rightShift(6).bitwiseAnd(3).lt(3));
} else {
red=img.select('sur_refl_b01').multiply(0.0001);nir=img.select('sur_refl_b02').multiply(0.0001);
if(spec.kind==='vi') {
var qa=img.select('DetailedQA');
mask=img.select('SummaryQA').eq(0).and(qa.bitwiseAnd((1<<8)|(1<<10)|(1<<14)|(1<<15)).eq(0));
var jan=ee.Date.fromYMD(d.get('year'),1,1);
dateDay=img.select('DayOfYear').subtract(1).add(jan.millis().divide(86400000));
} else {
var qc=img.select(spec.kind==='gq'?'QC_250m':'QA');
mask=qc.bitwiseAnd(3).eq(0).and(qc.rightShift(4).bitwiseAnd(255).eq(0));
var state=spec.kind==='gq'?ee.Image(img.get('cloudQA')).select('state_1km'):img.select('State');
mask=mask.and(clearModisState(state));
if(spec.kind==='q1') {
var nextYear=ee.Date.fromYMD(d.get('year').add(1),1,1);
dateDay=dateDay.add(nextYear.difference(d,'day').min(8).divide(2).floor());
sampleDay=d.advance(nextYear.difference(d,'day').min(8).divide(2).floor(),'day');
}
}
}
if(landOnly){
if(spec.kind==='hls')mask=mask.and(fm.bitwiseAnd(32).eq(0));
else if(spec.kind==='vi')mask=mask.and(qa.rightShift(11).bitwiseAnd(7).eq(1));
else if(spec.kind!=='landsat')mask=mask.and(state.rightShift(3).bitwiseAnd(7).eq(1));
else mask=mask.and(ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').unmask(0).lt(90));
}
mask=mask.and(red.gte(0)).and(nir.gte(0)).and(red.lte(1)).and(nir.lte(1)).and(red.add(nir).gt(0));
var ge=ee.Image.constant(0).rename('GE').updateMask(ee.Image.constant(0));
var nge=ge.rename('NGE'), gcc=ge.rename('GCC');
if (green && blue) {
var rgbMask=green.gte(0).and(green.lte(1)).and(blue.gte(0)).and(blue.lte(1));
ge=green.multiply(2).subtract(red).subtract(blue).rename('GE').updateMask(rgbMask);
nge=normalizedGreenExcess(red,green,blue).updateMask(rgbMask);
gcc=greenChromaticCoordinate(red,green,blue).updateMask(rgbMask);
}
return red.rename('red').addBands(nir.rename('nir')).addBands(ge).addBands(nge).addBands(gcc).addBands(dateDay.rename('observation_day'))
.updateMask(mask).set({'system:time_start':img.get('system:time_start'),sample_millis:sampleDay.millis()});
});
merged=merged.merge(images);
});
return merged;
}
function addSpatialKNDVI(img,region,scale) {
var red=img.select('red'), nir=img.select('nir');
var distance=nir.subtract(red).abs().rename('sigma');
var result=distance.reduceRegion({reducer:ee.Reducer.mean().unweighted(),geometry:region,
crs:red.projection(),scale:scale,maxPixels:1e9,tileScale:4});
var sigma=ee.Number(ee.Algorithms.If(result.get('sigma'),result.get('sigma'),0));
return addSigmaKNDVI(img,ee.Image.constant(sigma));
}
function addSigmaKNDVI(img,bandwidth) {
var red=img.select('red'), nir=img.select('nir');
var sigmaBand=red.multiply(0).add(bandwidth).rename('kndvi_sigma')
.updateMask(bandwidth.gt(0)).updateMask(nir.mask());
var index=nir.subtract(red).divide(sigmaBand.multiply(2)).pow(2).tanh().rename('kNDVI');
return img.addBands(index).addBands(sigmaBand);
}
function temporalKNDVISigma(geom,key,start,end) {
var a=ee.Date(start), b=ee.Date(end).advance(1,'day');
var images=satelliteImages(geom,a.advance(-SATELLITE_SOURCES[key].days,'day'),b,key,true);
var distances=images.map(function(img){
var day=img.select('observation_day');
return img.select('nir').subtract(img.select('red')).abs().rename('sigma')
.updateMask(day.gte(a.millis().divide(86400000)).and(day.lt(b.millis().divide(86400000))));
});
var empty=ee.Image.constant(0).rename('sigma').selfMask();
return distances.merge(ee.ImageCollection([empty])).mean();
}
function sampledKNDVI(method) {
return method==='KNDVI_SPATIAL'||method==='KNDVI_TEMPORAL';
}
function sampleCompositeDays(img,bands,geom,scale,tileScale,startDay,count) {
var dateBand=img.select('observation_day');
var first=startDay.millis().divide(86400000);
var day=dateBand.updateMask(dateBand.gte(first).and(dateBand.lt(first.add(count)))).toInt();
var selected=img.select(bands);
var values=selected.unmask(0), weights=selected.mask().unmask(0);
var sums=values.multiply(weights).addBands(weights).addBands(day).reduceRegion({
reducer:ee.Reducer.sum().repeat(2*bands.length).group(2*bands.length,'day'),
geometry:geom,scale:scale,maxPixels:1e10,tileScale:tileScale||4
});
return ee.List(sums.get('groups',ee.List([]))).map(function(item) {
var group=ee.Dictionary(item), sum=ee.List(group.get('sum'));
var millis=group.getNumber('day').multiply(86400000);
var fields={date:ee.Date(millis).format('YYYY-MM-dd'),millis:millis};
bands.forEach(function(band,i){
var weight=ee.Number(sum.get(i+bands.length));
fields[band]=ee.Algorithms.If(weight.gt(0),ee.Number(sum.get(i)).divide(weight),null);
});
return ee.Feature(null,fields);
});
}
function sampleSatellite(geom,start,end,key,unpadded,sigmaRegion,timeSigma,includeRGB,tileScale) {
var spec=SATELLITE_SOURCES[key], pad=spec.gap+32;
var a=ee.Date(start).advance(unpadded?0:-pad,'day'), b=ee.Date(end).advance(unpadded?0:pad,'day');
var images=satelliteImages(sigmaRegion?sigmaRegion.union(geom,1):geom,a,b.advance(1,'day'),key,!!(sigmaRegion||timeSigma),includeRGB);
if(sigmaRegion)images=images.map(function(img){return addSpatialKNDVI(img,sigmaRegion,spec.scale);});
if(timeSigma)images=images.map(function(img){return addSigmaKNDVI(img,timeSigma);});
var sampleBands=['red','nir'];
if (includeRGB!==false) sampleBands.push('GE');
if (sigmaRegion||timeSigma) sampleBands.push('kNDVI','kndvi_sigma');
var sampled=ee.FeatureCollection(images.toList(images.size().max(1)).map(function(item) {
var img=ee.Image(item),startDay=ee.Date(img.get('sample_millis'));
var count=spec.kind==='vi'?ee.Date.fromYMD(startDay.get('year').add(1),1,1).difference(startDay,'day').min(16):ee.Number(1);
return sampleCompositeDays(img,sampleBands,geom,spec.scale,tileScale,startDay,count);
}).flatten()).filter(ee.Filter.notNull(['red','nir']));
var observed=sampled.distinct(['millis']).map(function(f) {
var same=sampled.filter(ee.Filter.eq('millis',f.get('millis')));
if(sigmaRegion||timeSigma)f=f.set({kNDVI:same.aggregate_mean('kNDVI'),kndvi_sigma:same.aggregate_mean('kndvi_sigma')});
if (includeRGB!==false) f=f.set({GE:same.aggregate_mean('GE'),GE_observation_count:same.filter(ee.Filter.notNull(['GE'])).size()});
return f.set({red:same.aggregate_mean('red'),nir:same.aggregate_mean('nir'),satellite_observation_count:same.size()});
});
return observed;
}
function alignedSatellite(geom,start,end,key,observations) {
var spec=SATELLITE_SOURCES[key],observed=observations||sampleSatellite(geom,start,end,key);
var safe=ee.Feature(null,{millis:0,red:0,nir:0});
return sourceCalendar(start,end,true).map(function(f) {
var t=f.getNumber('millis');
var left=observed.filter(ee.Filter.lte('millis',t)).sort('millis',false);
var right=observed.filter(ee.Filter.gte('millis',t)).sort('millis');
var l=ee.Feature(ee.Algorithms.If(left.size(),left.first(),safe));
var r=ee.Feature(ee.Algorithms.If(right.size(),right.first(),safe));
var span=r.getNumber('millis').subtract(l.getNumber('millis')).divide(86400000);
var valid=left.size().gt(0).and(right.size().gt(0)).and(span.lte(spec.gap));
var w=t.subtract(l.getNumber('millis')).divide(r.getNumber('millis').subtract(l.getNumber('millis')).max(1));
var red=l.getNumber('red').add(r.getNumber('red').subtract(l.getNumber('red')).multiply(w));
var nir=l.getNumber('nir').add(r.getNumber('nir').subtract(l.getNumber('nir')).multiply(w));
var same=l.getNumber('millis').eq(t).and(valid);
var geValid=valid.and(l.toDictionary(['GE']).size().eq(1)).and(r.toDictionary(['GE']).size().eq(1));
var geLeft=ee.Number(ee.Algorithms.If(geValid,l.get('GE'),0)),geRight=ee.Number(ee.Algorithms.If(geValid,r.get('GE'),0));
return f.set({GE:ee.Algorithms.If(geValid,geLeft.add(geRight.subtract(geLeft).multiply(w)),null),GE_available_pct:ee.Algorithms.If(geValid,100,0),red:ee.Algorithms.If(valid,red,null),nir:ee.Algorithms.If(valid,nir,null),
NDVI:ee.Algorithms.If(valid,nir.subtract(red).divide(nir.add(red).max(1e-12)),null),
EVI2:ee.Algorithms.If(valid,nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(1)).max(0).min(1),null),
satellite_status:ee.Algorithms.If(valid,ee.Algorithms.If(same,'observed','interpolated'),'unavailable'),
satellite_missing_pct:ee.Algorithms.If(same,0,100),satellite_unavailable_pct:ee.Algorithms.If(valid,0,100),
satellite_gap_days:ee.Algorithms.If(valid,span,null),
satellite_left_date:ee.Algorithms.If(valid,ee.Date(l.get('millis')).format('YYYY-MM-dd'),null),
satellite_right_date:ee.Algorithms.If(valid,ee.Date(r.get('millis')).format('YYYY-MM-dd'),null),
satellite_date_basis:spec.kind==='vi'?'pixel observation date':spec.days===1?'observation date':'composite midpoint',
satellite_source:key,satellite_scale_m:spec.scale,satellite_max_gap_days:spec.gap});
});
}
function fixedSigmaKNDVI(red,nir,sigma) {
var kernel=Math.exp(-0.5*Math.pow((nir-red)/sigma,2));
return (1-kernel)/(1+kernel);
}
function fitFixedSigmaKNDVI(rows,sigma,index) {
if(!carbonFinite(sigma)||sigma<=0)throw new Error('kNDVI sigma must be finite and positive.');
var pairs=rows.filter(function(r){
return r.model_valid&&carbonFinite(r[index])&&carbonFinite(r.red)&&carbonFinite(r.nir);
}).map(function(r){return {x:r[index],y:fixedSigmaKNDVI(r.red,r.nir,sigma)};});
var n=pairs.length;
var x=pairs.reduce(function(sum,r){return sum+r.x;},0)/n;
var y=pairs.reduce(function(sum,r){return sum+r.y;},0)/n;
var xx=0,xy=0;
pairs.forEach(function(r){var dx=r.x-x;xx+=dx*dx;xy+=dx*(r.y-y);});
if(n<3||xx<=1e-14)throw new Error('Fitting '+index+' to kNDVI requires at least three valid paired periods with varying '+index+'.');
var slope=xy/xx;
return index==='NDVI'?{m_abs_kNDVI_2:slope,b_abs_kNDVI_2:y-slope*x,kndviNDVIFitCount:n}:
{m_abs_kNDVI:slope,b_abs_kNDVI:y-slope*x,kndviEVI2FitCount:n};
}
function fitScaledGE(rows, manualMin, manualMax, preferredSpan, index) {
index = index || 'GE';
if(!rows.length)return null;
var fixedMin=carbonFinite(manualMin), fixedMax=carbonFinite(manualMax);
if(fixedMin&&fixedMax)return manualMax>manualMin?{minimum:manualMin,maximum:manualMax}:null;
var meanGE=0, meanTarget=0;
rows.forEach(function(row){
meanGE+=row[index]/rows.length;
meanTarget+=(row.NDVI+row.EVI2)/(2*rows.length);
});
var anchorGE=fixedMin?manualMin:fixedMax?manualMax:meanGE;
var anchorTarget=fixedMin?0:fixedMax?1:meanTarget;
var sumXX=0, sumXY=0;
rows.forEach(function(row){
var x=row[index]-anchorGE, y=(row.NDVI+row.EVI2)/2-anchorTarget;
sumXX+=x*x;sumXY+=x*y;
});
var slope=sumXX?sumXY/sumXX:(index==='GE'?1/preferredSpan:null);
if(!carbonFinite(slope)||slope<=0)return null;
var minimum=fixedMin?manualMin:anchorGE-anchorTarget/slope;
var maximum=fixedMax?manualMax:anchorGE+(1-anchorTarget)/slope;
return carbonFinite(minimum)&&carbonFinite(maximum)&&maximum>minimum?
{minimum:minimum,maximum:maximum}:null;
}
function fiparFitIndex(p) {
return ['GCC','NGE'].indexOf(p.fiparFitIndex)>=0 ? p.fiparFitIndex : 'GE';
}
function usesGEForFIPAR(p) {
return p.fiparMethod==='NDVI_BLEND'||(p.fiparMethod==='GE_BOUNDED' && fiparFitIndex(p)==='GE');
}
function summarizeSatellitePeriods(periods,aligned,monthly,useKernel) {
var byDay={}, result={};
var core=['red','nir','NDVI','EVI2'];
var spectral=useKernel?core.concat(['kNDVI','kndvi_sigma']):core;
aligned.forEach(function(row){byDay[row.millis]=row;});
periods.forEach(function(period){
var rows=[];
for(var i=0;i<period.period_days;i++){
var row=byDay[period.millis+i*86400000];
if(row)rows.push(row);
}
var valid=rows.filter(function(row){return core.every(function(key){return carbonFinite(row[key]);});});
var props={}, fields=spectral.concat(['GE','GE_available_pct']);
fields.forEach(function(key){
var median=monthly&&spectral.indexOf(key)>=0;
var values=(median?valid:rows).map(function(row){return row[key];}).filter(carbonFinite);
if(values.length)props[key]=median?RT.median(values):values.reduce(function(a,b){return a+b;},0)/values.length;
});
var first=rows[0]||{}, last=rows[rows.length-1]||{};
var gaps=rows.map(function(row){return row.satellite_gap_days;}).filter(carbonFinite);
var usable=monthly?valid.length>0:valid.length===period.period_days;
var missing=100*(1-valid.length/period.period_days);
result[period.date]={
props:props, usable:usable?1:0,
kernelDays:rows.filter(function(row){return carbonFinite(row.kNDVI);}).length,
diagnostics:{
satellite_valid_days:valid.length, satellite_missing_pct:missing, satellite_unavailable_pct:missing,
satellite_unobserved_pct:100*(1-valid.filter(function(row){return row.satellite_status==='observed';}).length/period.period_days),
satellite_status:!usable?'unavailable':valid.length<period.period_days?'partial':
rows.some(function(row){return row.satellite_missing_pct>0;})?'interpolated':'observed',
satellite_date_basis:first.satellite_date_basis||null,
satellite_left_date:first.satellite_left_date||null,
satellite_right_date:last.satellite_right_date||null,
satellite_gap_days:gaps.length?Math.max.apply(null,gaps):null
}
};
});
return result;
}
function modelTowerWeatherFeature(entry,geom) {
var r=entry.data;
var counts=['ta','sw','ea','pa','rain','rn'];
var available=counts.reduce(function(sum,k){return sum+(r.counts&&carbonFinite(r.counts[k])?r.counts[k]:0);},0);
return towerWeatherFeature(r,geom).set({tower_weather_valid:entry.valid?1:0,
weather_source_missing_pct:r.expected?100*(1-available/(counts.length*r.expected)):100,
weather_fill_fields:r.weather_fill_fields||'',weather_fill_source:r.weather_fill_source||'',humidity_tmin_days:r.humidity_tmin_days||0});
}
function assembleSelectedForcing(geom,start,end,config) {
config=config||{};
var key=config.weatherSource||'TERRACLIMATE', sat=config.satelliteSource||'MODIS16';
var cadence=config.timestep||(config.weatherPlan?config.weatherPlan.cadence:(WEATHER_SOURCES[key].daily?'daily':'monthly'));
var daily=cadence==='daily';
var cal=config.weatherPlan?ee.FeatureCollection(config.weatherPlan.records.map(function(e){return towerWeatherFeature(e.data,geom);})):config.periodCalendar||sourceCalendar(start,end,daily);
var first=ee.Date(cal.aggregate_min('millis'));
var last=ee.Feature(cal.sort('millis',false).first());
var lastDate=ee.Date(last.get('millis')).advance(last.getNumber('period_days').subtract(1),'day');
var weather;
if(config.weatherPlan) {
if(!config.weatherByDate)weather=ee.FeatureCollection(config.weatherPlan.records.map(function(entry){
return modelTowerWeatherFeature(entry,geom);
}));
} else if(!config.weatherByDate)weather=config.sampledWeather||sampleWeather(geom,first,lastDate,key);
var satellite=config.satelliteSummaries?null:config.alignedSatellite||alignedSatellite(geom,first,lastDate,sat,config.sampledSatellite), p=mergeParams(ACCLIM_PARAMS,config.modelParams||{});
var lat=ee.Number(geom.centroid({maxError:1}).coordinates().get(1));
var raw=cal.map(function(f) {
var t=f.getNumber('millis'), days=f.getNumber('period_days');
var matches=config.weatherByDate?null:weather.filter(ee.Filter.eq('millis',t));
var wf=config.weatherByDate?ee.Feature(null,ee.Dictionary(config.weatherByDate.get(f.getString('date'),ee.Dictionary({})))):
ee.Feature(ee.Algorithms.If(matches.size(),matches.first(),ee.Feature(null,{})));
var summary=config.satelliteSummaries?ee.Dictionary(config.satelliteSummaries.get(f.getString('date'))):null;
var vi=!summary&&satellite.filter(ee.Filter.gte('millis',t)).filter(ee.Filter.lt('millis',t.add(days.multiply(86400000))));
var valid=!summary&&vi.filter(ee.Filter.notNull(['red','nir','NDVI','EVI2']));
var monthly = cadence === 'monthly';
var usableSatellite = summary?summary.getNumber('usable'):monthly?valid.size().gt(0):valid.size().eq(days);
var props=ee.Dictionary({});
var fields=['red','nir','NDVI','EVI2','GE','GE_available_pct','satellite_missing_pct','satellite_unavailable_pct'];
if(sampledKNDVI(p.faparMethod))fields=fields.concat(['kNDVI','kndvi_sigma']);
if(summary)props=ee.Dictionary(summary.get('props'));
else fields.forEach(function(k){
var isReflectanceOrIndex = ['red','nir','NDVI','EVI2','kNDVI','kndvi_sigma'].indexOf(k) >= 0;
var mean = monthly && isReflectanceOrIndex
? valid.reduceColumns(ee.Reducer.median(), [k]).get('median')
: vi.aggregate_mean(k);
props=ee.Dictionary(ee.Algorithms.If(ee.Algorithms.IsEqual(mean,null),props,props.set(k,mean)));
});
if (config.gePeriods) {
var geMatches = config.gePeriods.filter(ee.Filter.eq('date', f.get('date')));
var geMatch = ee.Feature(ee.Algorithms.If(geMatches.size(), geMatches.first(), ee.Feature(null, {})));
var geValue = geMatch.get('GE');
var gePrime = geMatch.get('GE_normalized');
var gccPrime = geMatch.get('GCC_prime');
var nge = geMatch.get('NGE');
props = ee.Dictionary(ee.Algorithms.If(ee.Algorithms.IsEqual(nge, null), props, props.set('NGE', nge)));
var gcc = geMatch.get('GCC');
props = ee.Dictionary(ee.Algorithms.If(ee.Algorithms.IsEqual(gcc, null), props, props.set('GCC', gcc)));
props = ee.Dictionary(ee.Algorithms.If(ee.Algorithms.IsEqual(gccPrime, null), props, props.set('GCC_prime', gccPrime)));
props = ee.Dictionary(ee.Algorithms.If(ee.Algorithms.IsEqual(gePrime, null), props, props.set('GE_normalized', gePrime)));
props = props.select(props.keys().remove('GE'));
props = ee.Dictionary(ee.Algorithms.If(ee.Algorithms.IsEqual(geValue, null), props, props.set('GE', geValue)));
}
if(config.rtPeriods) props=props.combine(ee.Dictionary(config.rtPeriods.get(f.getString('date'),ee.Dictionary({}))),true);
var dl=ee.Number(ee.List.sequence(0,days.subtract(1)).map(function(i){
return astronomicalDaylength(lat,doyFromDate(ee.Date(t).advance(i,'day')));
}).reduce(ee.Reducer.mean()));
var complete=wf.toDictionary(['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily']).size().eq(6).and(usableSatellite).and(dl.gt(0));
if(sampledKNDVI(p.faparMethod)){
var kernelDays=summary?summary.getNumber('kernelDays'):vi.filter(ee.Filter.notNull(['kNDVI'])).size();
complete=complete.and(monthly?kernelDays.gt(0):kernelDays.eq(days));
}
if(p.faparMethod==='SIMPLE_RATIO')complete=complete.and(ee.Number(props.get('red',0)).gt(0));
if(p.usePeriodChlRefit) complete=complete.and(ee.Number(ee.Algorithms.If(props.contains('rt_refit_lai'),1,0)));
if(p.useRTSoilEVI2min) {
var soilMinimum=ee.Number(props.get('rt_soil_evi2',p.EVI2max));
complete=complete.and(soilMinimum.lt(p.EVI2max));
}
if(p.faparMethod==='RT_CHL'||p.faparMethod==='RT_LEAF') complete=complete.and(ee.Number(ee.Algorithms.If(props.contains('FAPAR_leaf'),1,0)));
if(p.faparMethod==='PROSAIL' || p.fiparMethod==='PROSAIL') complete=complete.and(ee.Number(ee.Algorithms.If(props.contains('rt_fipar_daylight'),1,0)));
if(p.fiparMethod==='GE_BOUNDED') complete=complete.and(ee.Number(ee.Algorithms.If(props.contains(fiparFitIndex(p)),1,0)));
else if(usesGEForFIPAR(p) && p.fge_exp>0) complete=complete.and(ee.Number(ee.Algorithms.If(props.contains('GE'),1,0)));
if(config.weatherPlan)complete=complete.and(ee.Number(ee.Algorithms.If(ee.Algorithms.IsEqual(wf.get('tower_weather_valid'),null),0,wf.get('tower_weather_valid'))).eq(1));
return f.setGeometry(geom).set(wf.toDictionary()).set(props).set({
latitude:lat,daylength:dl,daylight_seconds:dl.multiply(3600).multiply(days),
doy:doyFromDate(ee.Date(t)),dt:days,ca_daily:co2ForDate(ee.Date(t)),
model_cadence:cadence,weather_source:config.weatherPlan?'tower':key,
model_valid:complete,weather_missing_pct:ee.Number(7).subtract(wf.toDictionary(['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','precip']).size()).multiply(100/7),
precipitation_missing_pct:ee.Algorithms.If(ee.Algorithms.IsEqual(wf.get('precip'),null),100,0),
satellite_source:sat,satellite_scale_m:SATELLITE_SOURCES[sat].scale,
satellite_aggregation:monthly?'median of available daily values after gap filling':'mean with complete daily coverage',
satellite_max_gap_days:SATELLITE_SOURCES[sat].gap
}).set(summary?ee.Dictionary(summary.get('diagnostics')):{
satellite_valid_days:valid.size(),
satellite_missing_pct:ee.Number(1).subtract(valid.size().divide(days)).multiply(100),
satellite_unavailable_pct:ee.Number(1).subtract(valid.size().divide(days)).multiply(100),
satellite_unobserved_pct:ee.Number(1).subtract(valid.filter(ee.Filter.eq('satellite_status','observed')).size().divide(days)).multiply(100),
satellite_date_basis:ee.Feature(vi.first()).get('satellite_date_basis'),
satellite_status:ee.Algorithms.If(usableSatellite,ee.Algorithms.If(valid.size().lt(days),'partial',ee.Algorithms.If(vi.aggregate_sum('satellite_missing_pct'),'interpolated','observed')),'unavailable'),
satellite_gap_days:vi.aggregate_max('satellite_gap_days'),satellite_left_date:ee.Feature(vi.sort('millis').first()).get('satellite_left_date'),
satellite_right_date:ee.Feature(vi.sort('millis',false).first()).get('satellite_right_date')});
});
if(p.fiparMethod==='GE_BOUNDED') {
var fields = [fiparFitIndex(p),'NDVI','EVI2'];
if(config.collectGEBounds) return raw.filter(ee.Filter.neq('satellite_status','unavailable'))
.filter(ee.Filter.notNull(fields)).select(fields);
if(!carbonFinite(p.ge_min_fipar)||!carbonFinite(p.ge_max_fipar)||p.ge_max_fipar<=p.ge_min_fipar)
throw new Error('Scaled '+fiparFitIndex(p)+' FIPAR requires fitted bounds or a maximum greater than the minimum.');
}
var validRows=raw.filter(ee.Filter.eq('model_valid',1));
var warmSigma=p.kndviSigmaMode==='WARM_ALBEDO';
var resolvedSigma;
if(warmSigma){
var warm=validRows.filter(ee.Filter.gt('Tdaily',0)).filter(ee.Filter.notNull(['red','nir']))
.map(function(f){return f.set('_warm_albedo',f.getNumber('red').add(f.getNumber('nir')).divide(2));});
resolvedSigma=ee.Number(ee.Algorithms.If(warm.size(),warm.aggregate_mean('_warm_albedo'),0));
p.kndvi_sigma=ee.Number(ee.Algorithms.If(resolvedSigma.gt(0),resolvedSigma,p.kndvi_sigma));
}
var ready=validRows.map(function(f) {
if(warmSigma)f=f.set('_warm_albedo_sigma',resolvedSigma);
var tday=f.getNumber('Tmax').multiply(0.75).add(f.getNumber('Tmin').multiply(0.25));
var ea=f.getNumber('ea'), albedo=f.getNumber('red').add(f.getNumber('nir')).divide(2).max(0).min(1);
var fipar=p.fiparMethod==='PROSAIL' ? f.getNumber('rt_fipar_daylight') : computeFIPAR(f.getNumber('NDVI'),p,f.get('GE'),f.get('rt_soil_ndvi'),f.getNumber('EVI2'),f.get('GCC'),f.get('NGE'),f.getNumber('red'),f.getNumber('nir'));
var em=fipar.multiply(p.em_v).add(ee.Number(1).subtract(fipar).multiply(p.em_nv));
var kelvin=f.getNumber('Tdaily').add(273.15);
var rn=ee.Number(1).subtract(albedo).multiply(f.getNumber('SWRdaily')).add(kelvin.pow(4).multiply(p.sb)
.multiply(ea.multiply(10).divide(kelvin).pow(1/7).multiply(1.31).subtract(em)));
var towerRn=config.weatherPlan&&p.rnMethod==='TOWER_FLUX'?
f.toDictionary(['Rndaily']).size().gt(0):ee.Number(0);
rn=ee.Number(ee.Algorithms.If(towerRn,f.get('Rndaily'),rn));
if(p.fiparMethod==='GE_BOUNDED') {
f=f.set({FIPAR_GEmin:p.ge_min_fipar,FIPAR_GEmax:p.ge_max_fipar});
}
if(p.fiparMethod==='NDVI_EVI2_MEAN') {
f=f.set('FIPAR_outside_unit_interval',fipar.lt(0).or(fipar.gt(1)));
}
return f.set({rn_method:ee.Algorithms.If(towerRn,'TOWER_FLUX','ISOTHERMAL'),weather_energy_basis:ee.Algorithms.If(towerRn,'LE_CORR + H_CORR','ACCLIM isothermal Rn'),Tday:tday,albedo:albedo,FIPAR:fipar,Rndaily:rn,
Rnday:ee.Algorithms.If(towerRn,rn.multiply(f.getNumber('period_seconds')).divide(f.getNumber('daylight_seconds')),
griddedDaytimeRn(f.getNumber('SWRdaily'),f.getNumber('daylength'),tday,ea,albedo,em,p,f.getNumber('period_seconds'),f.getNumber('daylight_seconds'))),
esTday:magnusVP(tday),VPDdaily:magnusVP(tday).subtract(ea).max(0)});
});
return ready.merge(raw.filter(ee.Filter.eq('model_valid',0))).sort('millis');
}
function bridgeBucketForcing(baseline) {
var prepared=baseline.map(function(f) {
var valid=f.toDictionary(['PT_dry_soil','daylength']).size().eq(2);
var demand=f.getNumber('PT_dry_soil');
return f.set({_bucket_rain:ee.Algorithms.If(ee.Algorithms.IsEqual(f.get('precip'),null),null,f.getNumber('precip').divide(f.getNumber('period_seconds'))),
_bucket_demand:ee.Algorithms.If(valid,demand.max(0).multiply(f.getNumber('daylight_seconds')).divide(f.getNumber('period_seconds')).divide(2450000),null),
_bucket_surface:ee.Algorithms.If(valid,0,null)});
});
var fields=['_bucket_rain','_bucket_demand','_bucket_surface','PT_dry_soil','PT_mean','FIPAR','fwet_mean','fSM_mean',
'PredLEsday_mean','PredLEday_mean','PredLEcday_mean','PredLEiday_mean'];
return prepared.map(function(f) {
var missing=f.toDictionary(fields).size().lt(fields.length).or(ee.Number(ee.Algorithms.If(ee.Algorithms.IsEqual(f.get('bucket_forcing_missing_pct'),null),0,f.get('bucket_forcing_missing_pct'))).gt(0)), filled=f;
fields.slice(1).forEach(function(k) {
var valid=prepared.filter(ee.Filter.notNull([k]));
var left=valid.filter(ee.Filter.lte('millis',f.get('millis'))).sort('millis',false);
var right=valid.filter(ee.Filter.gte('millis',f.get('millis'))).sort('millis');
var safe=ee.Feature(null,{millis:0}).set(k,0);
var l=ee.Feature(ee.Algorithms.If(left.size(),left.first(),safe)),r=ee.Feature(ee.Algorithms.If(right.size(),right.first(),safe));
var w=f.getNumber('millis').subtract(l.getNumber('millis')).divide(r.getNumber('millis').subtract(l.getNumber('millis')).max(1));
var value=l.getNumber(k).add(r.getNumber(k).subtract(l.getNumber(k)).multiply(w));
filled=filled.set(k,ee.Algorithms.If(ee.Algorithms.IsEqual(f.get(k),null),
ee.Algorithms.If(left.size().gt(0).and(right.size().gt(0)),value,null),f.get(k)));
});
return filled.set({precip:ee.Algorithms.If(ee.Algorithms.IsEqual(filled.get('_bucket_rain'),null),null,
filled.getNumber('_bucket_rain').multiply(f.getNumber('period_seconds'))),
bucket_forcing_missing_pct:ee.Algorithms.If(missing,100,0),
bucket_forcing_status:ee.Algorithms.If(ee.Algorithms.IsEqual(f.get('_bucket_rain'),null),'missing_precipitation',ee.Algorithms.If(missing,
ee.Algorithms.If(filled.toDictionary(fields).size().eq(fields.length),'interpolated','unavailable'),'supplied')),
bucket_fit_observed:ee.Algorithms.If(missing,0,1)});
});
}
function assembleForcing(geom, startDate, endDate, config) {
config = config || {};
var scale = config.scale || DEFAULTS.sampleScale;
var p = ACCLIM_PARAMS;
var centroidCoords = geom.centroid({maxError: 1}).coordinates();
var latDeg = ee.Number(centroidCoords.get(1));
var towerRows = config.towerWeatherRows;
var terra = (towerRows ? ee.FeatureCollection(towerRows.map(function(row){return towerWeatherFeature(row,geom);})) : fetchTerraClimate(geom, startDate, endDate, scale))
.filter(ee.Filter.and(
ee.Filter.gte('millis', ee.Date(startDate).millis()),
ee.Filter.lte('millis', ee.Date(endDate).millis())
))
.sort('millis');
var modis = config.modis || fetchModisVI(geom, startDate, endDate, scale);
var enriched = terra.map(function(f) {
var monthStart = ee.Date(f.getString('date'));
var monthEnd   = monthStart.advance(1, 'month');
var Tmin     = f.getNumber('Tmin');
var Tmax     = f.getNumber('Tmax');
var SWRdaily = f.getNumber('SWRdaily');
var ea       = f.getNumber('ea');
var midMonth = monthStart.advance(15, 'day');
var doy = doyFromDate(midMonth);
var dl  = astronomicalDaylength(latDeg, doy);
var Tdaily = towerRows ? f.getNumber('Tdaily') : Tmin.add(Tmax).divide(2);
var Tday   = Tmax.add(Tmax.add(Tmin).multiply(0.5)).divide(2);
var esTday = magnusVP(Tday);
var VPDdaily = esTday.subtract(ea).max(0);
var vi = aggregateModisToMonth(modis, monthStart, monthEnd);
var EVI2 = vi.getNumber('EVI2');
var NDVI = vi.getNumber('NDVI');
var red  = vi.getNumber('red');
var nir  = vi.getNumber('nir');
var albedo = red.add(nir).divide(2).max(0).min(1);
var FIPAR = computeFIPAR(NDVI, p,vi.get('GE'),null,EVI2,vi.get('GCC'),vi.get('NGE'),red,nir);
var em_sur = FIPAR.multiply(p.em_v)
.add(ee.Number(1).subtract(FIPAR).multiply(p.em_nv));
var em_air = ee.Number(10).multiply(ea).divide(Tdaily.add(273.15))
.pow(1 / 7).multiply(1.31);
var T_K4 = Tdaily.add(273.15).pow(4);
var Rndaily = ee.Number(1).subtract(albedo).multiply(SWRdaily)
.add(T_K4.multiply(p.sb).multiply(em_air.subtract(em_sur)));
if (towerRows && p.rnMethod === 'TOWER_FLUX') Rndaily = f.getNumber('Rndaily');
var Rnday = towerRows && p.rnMethod === 'TOWER_FLUX' ? Rndaily.multiply(ee.Number(24).divide(dl))
: griddedDaytimeRn(SWRdaily, dl, Tday, ea, albedo, em_sur, p);
return f.set({
rn_method:p.rnMethod,weather_energy_basis:towerRows && p.rnMethod === 'TOWER_FLUX' ? 'LE_CORR + H_CORR' : 'ACCLIM isothermal Rn',
weather_source: towerRows ? 'tower' : 'gridded',
doy:       doy,
daylength: dl,
Tdaily:    Tdaily,
Tday:      Tday,
esTday:    esTday,
VPDdaily:  VPDdaily,
EVI2:      EVI2,
NDVI:      NDVI,
red:       red,
nir:       nir,
albedo:    albedo,
FIPAR: FIPAR,
Rndaily:   Rndaily,
Rnday:     Rnday,
Pdaily:    towerRows ? f.getNumber('Pdaily') : MVP_CONSTANTS.Pdaily,
ca_daily:  co2ForDate(monthStart)
});
});
var sorted = enriched.sort('millis');
var sortedList = sorted.toList(sorted.size().max(1));
var dayMs = 86400000;
var withDt = ee.FeatureCollection(
ee.List.sequence(0, sortedList.size().subtract(1)).slice(0,sortedList.size()).map(function(i) {
i = ee.Number(i);
var f = ee.Feature(sortedList.get(i));
var prevMillis = ee.Number(ee.Algorithms.If(
i.gt(0),
ee.Feature(sortedList.get(i.subtract(1).max(0))).getNumber('millis'),
f.getNumber('millis').subtract(dayMs * 30)
));
var dt = f.getNumber('millis').subtract(prevMillis).divide(dayMs);
return f.set('dt', dt);
})
);
return ee.FeatureCollection(ee.Algorithms.If(modis.size().gt(0), withDt, ee.FeatureCollection([])));
}
function computeInitialState(forcingList, params) {
var initialSeconds=(params.initialization_days===undefined?5:params.initialization_days)*86400;
if(!(initialSeconds>0&&isFinite(initialSeconds)))throw new Error('Initialization window must be positive.');
var seedStart=modelEE.Feature(forcingList.get(0)).getNumber('period_start_millis');
var seedEnd=seedStart.add(initialSeconds*1000);
var first5=modelEE.FeatureCollection(forcingList).filter(modelEE.Filter.lt('period_start_millis',seedEnd)).map(function(f){
return f.set('_seed_seconds',f.getNumber('period_end_millis').min(seedEnd)
.subtract(f.getNumber('period_start_millis')).max(0).divide(1000));
});
var first5_with_par = first5.map(function(f) {
var swr = f.getNumber('SWRdaily');
var dl = f.getNumber('daylength');
var par=swr.multiply(2.2).multiply(f.getNumber('period_seconds')).divide(f.getNumber('daylight_seconds'));
var Tmin = f.getNumber('Tmin');
var Tmax = f.getNumber('Tmax');
var Tday = Tmax.add(Tmax.add(Tmin).multiply(0.5)).divide(2);
var esTmin = magnusVP(Tmin);
var esTmax = magnusVP(Tmax);
var esTday = magnusVP(Tday);
var humidityPressure = f.getNumber('ea');
var VPDmax = esTmax.subtract(humidityPressure).max(0);
var VPDday = esTday.subtract(humidityPressure).max(0);
var RHmin = humidityPressure.divide(esTmax).max(0).min(1);
var Rnday = f.getNumber('Rnday');
return f.set({
Tday: Tday,
esTmin: esTmin, esTmax: esTmax, esTday: esTday,
VPDmax: VPDmax, VPDday: VPDday,
PARday: par, RHmin: RHmin, Rnday: Rnday
});
});
function seedMean(name) {
var weighted=first5_with_par.map(function(f){return f.set('_seed_value',f.getNumber(name).multiply(f.getNumber('_seed_seconds')));});
return modelEE.Number(weighted.aggregate_sum('_seed_value')).divide(modelEE.Number(weighted.aggregate_sum('_seed_seconds')));
}
var Pmean0      = seedMean('Pdaily').multiply(1000);
var ca_mean0    = seedMean('ca_daily');
var Tday_mean0  = seedMean('Tday');
var Tmin_mean0  = seedMean('Tmin');
var Tmax_mean0  = seedMean('Tmax');
var esTday_mean0 = seedMean('esTday');
var esTmax_mean0 = seedMean('esTmax');
var VPDday_mean0 = seedMean('VPDday');
var VPDmax_mean0 = seedMean('VPDmax');
var PARday_mean0 = seedMean('PARday');
var Rnday_mean0  = seedMean('Rnday');
var RHmin_mean0  = seedMean('RHmin');
return modelEE.Dictionary({
Pmean:        Pmean0,
ca_mean:      ca_mean0,
Tday_mean:    Tday_mean0,
Tmin_mean:    Tmin_mean0,
Tmax_mean:    Tmax_mean0,
esTday_mean:  esTday_mean0,
esTmax_mean:  esTmax_mean0,
VPDday_mean:  VPDday_mean0,
VPDmax_mean:  VPDmax_mean0,
PARday_mean:  PARday_mean0,
Rnday_mean:   Rnday_mean0,
RHmin_mean:   RHmin_mean0,
RHmin_sm_mean: RHmin_mean0,
VPDmax_sm_mean: VPDmax_mean0,
dt:           1,
step:         0,
history:      modelEE.List([])
});
}
function fiparNDVIPower(base, ndvi, p) {
var n=modelEE.Number(base);
if(p.fiparExponentMode!=='ONE_PLUS_NDVI')return n.pow(p.ndvi_exp_fipar);
return modelEE.Number(modelEE.Algorithms.If(n.gt(0),n.pow(modelEE.Number(ndvi).add(1)),0));
}
function usesDedicatedFIPARNDVIBounds(method) {
return method === 'NDVI' || method === 'NDVI_SEASONAL' || method === 'NDVI_RT_SOIL' || method === 'KNDVI_NDVI_MEAN';
}
function scaledWDRVI(red,nir,p) {
var weightedNIR=modelEE.Number(nir).multiply(p.wdrvi_alpha);
red=modelEE.Number(red);
var denominator=weightedNIR.add(red);
var valid=denominator.gt(0);
var index=weightedNIR.subtract(red).divide(modelEE.Number(modelEE.Algorithms.If(valid,denominator,1)));
return modelEE.Number(modelEE.Algorithms.If(valid,index.subtract(p.WDRVImin)
.divide(p.WDRVImax-p.WDRVImin).max(0).min(1),0));
}
function validateWDRVI(p) {
if(p.faparMethod!=='WDRVI'&&p.fiparMethod!=='WDRVI')return;
if(!carbonFinite(p.wdrvi_alpha)||p.wdrvi_alpha<=0||p.wdrvi_alpha>1||
!carbonFinite(p.WDRVImin)||!carbonFinite(p.WDRVImax)||p.WDRVImax<=p.WDRVImin)
throw new Error('WDRVI requires 0 < alpha ≤ 1 and finite bounds with WDRVImax > WDRVImin.');
}
function scaleEVI2(evi2, minimum, maximum) {
return modelEE.Number(evi2).subtract(minimum).divide(modelEE.Number(maximum).subtract(minimum)).max(0).min(1);
}
function computeFIPAR(ndvi, p, ge, soilNDVI, evi2, gcc, nge, red, nir) {
if(p.fiparMethod==='EVI2_FIXED_POWER')return scaleEVI2(evi2,p.EVI2min,p.EVI2max).pow(p.EVI2exp);
if(p.fiparMethod==='WDRVI')return scaledWDRVI(red,nir,p);
if(usesFixedKNDVIFIPAR(p.fiparMethod)){
var kndvi=modelFixedSigmaKNDVI(red,nir,p.kndvi_sigma);
return p.fiparMethod==='KNDVI_NDVI_MEAN'?kndvi.add(scaledNDVIFIPAR(ndvi,p)).multiply(0.5):kndvi;
}
if(p.fiparMethod==='GE_BOUNDED') {
var indexValue={GE:ge,GCC:gcc,NGE:nge}[fiparFitIndex(p)];
return modelEE.Number(indexValue).subtract(p.ge_min_fipar).divide(p.ge_max_fipar-p.ge_min_fipar);
}
if(p.fiparMethod==='NDVI_EVI2_MEAN')return modelEE.Number(ndvi).add(modelEE.Number(evi2)).divide(2);
if (p.fiparMethod === 'RT_NDVI') return modelEE.Number(ndvi).multiply(p.m_cover).add(p.b_cover).max(0).min(1);
if (p.fiparMethod === 'NDVI_BLEND') {
var n = modelEE.Number(ndvi).max(0);
var fge = greenExcessMultiplier(ge, p);
var w = ndviBlendWeight(n, p);
return w.multiply(fiparNDVIPower(n,ndvi,p)).add(modelEE.Number(1).subtract(w).multiply(fge));
}
return scaledNDVIFIPAR(ndvi,p);
}
function scaledNDVIFIPAR(ndvi,p) {
var scaled = modelEE.Number(ndvi).subtract(p.ndvi_min_fipar)
.divide(p.ndvi_max_fipar - p.ndvi_min_fipar).max(0).min(1);
return fiparNDVIPower(scaled,ndvi,p);
}
function limitFAPAR(base, multiplier) {
return base.multiply(multiplier === undefined ? 1 : multiplier)
.max(0).min(1);
}
function greennessWeightedFAPAR(instant,p) {
var base=basePhotosyntheticFAPAR(instant,p);
return usesFAPARGreenness(p.faparMethod)?base.multiply(modelEE.Number(instant.get('fgreen_fapar'))):base;
}
function photosyntheticFAPAR(instant, p) {
return limitFAPAR(greennessWeightedFAPAR(instant,p), p.faparAnnualMultiplier);
}
function scaledNDVIFAPAR(ndvi, p) {
var scaled = modelEE.Number(ndvi).subtract(p.ndvi_min_fapar)
.divide(p.ndvi_max_fapar - p.ndvi_min_fapar).max(0).min(1);
if (p.faparExponentMode !== 'ONE_PLUS_NDVI') return scaled.pow(p.ndvi_exp_fapar);
return modelEE.Number(modelEE.Algorithms.If(scaled.gt(0), scaled.pow(modelEE.Number(ndvi).add(1)), 0));
}
function usesDirectFIPARGreenness(p) {
return p.faparMethod === 'FIPAR' && !p.fitVIMinP05 && !p.fitNDVIminGE;
}
function directFIPARFAPAR(interception, p) {
return modelEE.Number(interception).multiply(directFIPARMultiplier(p)).pow(p.fexp);
}
function usesFixedKNDVIFIPAR(method) {
return method==='KNDVI'||method==='KNDVI_NDVI_MEAN';
}
function usesFixedKNDVISigma(method) {
return usesFixedKNDVIFIPAR(method)||method==='KNDVI_NDVI_BLEND';
}
function needsKNDVISigma(method) {
return usesFixedKNDVISigma(method)||method==='EVI2_KNDVI_FIT'||method==='NDVI_KNDVI_FIT';
}
function usesFAPARGreenness(method) {
return usesFixedKNDVISigma(method)||method==='SIMPLE_RATIO'||method==='WDRVI'||method==='EVI2';
}
function modelFixedSigmaKNDVI(red,nir,sigma) {
var distance=modelEE.Number(nir).subtract(red).divide(sigma);
var kernel=distance.pow(2).multiply(-0.5).exp();
return modelEE.Number(1).subtract(kernel).divide(kernel.add(1));
}
function basePhotosyntheticFAPAR(instant, p) {
if(p.faparMethod==='WDRVI')return scaledWDRVI(instant.get('red'),instant.get('nir'),p).multiply(p.fabs);
if(p.faparMethod==='KNDVI_NDVI_SIGMA'){
var kernel=modelEE.Number(instant.get('NDVI')).pow(2).multiply(-2).exp();
return modelEE.Number(1).subtract(kernel).divide(kernel.add(1));
}
if(p.faparMethod==='NDVI_KNDVI_FIT'){
return modelEE.Number(instant.get('NDVI')).multiply(p.m_abs_kNDVI_2).add(p.b_abs_kNDVI_2);
}
if(p.faparMethod==='EVI2_KNDVI_FIT'){
return modelEE.Number(instant.get('EVI2')).multiply(p.m_abs_kNDVI).add(p.b_abs_kNDVI);
}
if(p.faparMethod==='SIMPLE_RATIO'){
var red=modelEE.Number(instant.get('red'));
var denominator=modelEE.Number(modelEE.Algorithms.If(red.gt(0),red,1));
return modelEE.Number(instant.get('nir')).divide(denominator).multiply(p.mSR).multiply(p.fabs);
}
if(p.faparMethod==='KNDVI_SPATIAL'||p.faparMethod==='KNDVI_TEMPORAL')return modelEE.Number(instant.get('kNDVI')).pow(p.fexp);
if (usesFixedKNDVISigma(p.faparMethod)) {
var kndvi=modelFixedSigmaKNDVI(instant.get('red'),instant.get('nir'),p.kndvi_sigma);
if(p.faparMethod==='KNDVI_NDVI_MEAN')return kndvi.add(scaledNDVIFAPAR(instant.get('NDVI'),p)).multiply(0.5).multiply(p.fabs);
if(p.faparMethod==='KNDVI_NDVI_BLEND'){
var ndvi=modelEE.Number(instant.get('NDVI'));
var weight=ndviBlendWeight(ndvi,p);
return modelEE.Number(1).subtract(weight).multiply(kndvi).add(weight.multiply(scaledNDVIFAPAR(ndvi,p))).multiply(p.fabs);
}
return kndvi.multiply(p.fabs);
}
if (p.faparMethod === 'RT_CHL_NDVI') return modelEE.Number(instant.get('NDVI')).multiply(p.m_abs_ndvi).add(p.b_abs_ndvi).max(0).min(1);
if (p.faparMethod === 'RT_CHL_EVI2') return modelEE.Number(instant.get('EVI2')).multiply(p.m_abs_evi2).add(p.b_abs_evi2).max(0).min(1);
if (p.faparMethod === 'RT_CHL') return modelEE.Number(instant.get('FAPAR_chl'));
if (p.faparMethod === 'RT_LEAF') return modelEE.Number(instant.get('FAPAR_leaf'));
if (p.faparMethod === 'PROSAIL') return modelEE.Number(instant.get('rt_fipar_daylight'));
if (p.faparMethod === 'NIRV') {
return modelEE.Number(instant.get('nir')).multiply(modelEE.Number(instant.get('NDVI'))).max(0).pow(p.fexp);
}
if (p.faparMethod === 'NDVI_RED_EXP') {
var red = modelEE.Number(instant.get('red'));
var exponent = red.multiply(0.5).add(modelEE.Number(1).subtract(red).multiply(2));
return modelEE.Number(instant.get('NDVI')).max(0).pow(exponent).pow(p.fexp);
}
if (p.faparMethod === 'NDVI_GE_OFFSET') {
return modelEE.Number(instant.get('NDVI')).max(0).pow(p.ndvi_exp_fapar).subtract(p.ndvi_min_fapar).max(0).pow(p.fexp);
}
if (p.faparMethod === 'GE_NDVI_MIN') {
var geForMinimum = p.fge_exp === 0 ? 0 : instant.get('GE');
var fgeForMinimum = greenExcessMultiplier(geForMinimum, p);
return fgeForMinimum.min(modelEE.Number(instant.get('NDVI')).max(0).pow(p.ndvi_exp_fapar)).pow(p.fexp);
}
if (p.faparMethod === 'NGE_ANNUAL_NDVI') {
var ndviPeak = modelEE.Number(instant.get('NDVI_max_year')).max(0).pow(p.color_exp_fapar);
return modelEE.Number(instant.get('NGE')).multiply(ndviPeak).divide(modelEE.Number(instant.get('NGE_max_year')));
}
if (p.faparMethod === 'GCC_PRIME_ANNUAL_NDVI') {
var ndviPeak = modelEE.Number(instant.get('NDVI_max_year')).max(0).pow(p.color_exp_fapar);
return modelEE.Number(instant.get('GCC_prime')).multiply(ndviPeak);
}
if (p.faparMethod === 'FGE_ANNUAL_NDVI' || p.faparMethod === 'NDVI_BLEND_ANNUAL_FGE') {
var geForOffset = p.fge_exp === 0 ? 0 : instant.get('GE');
var adjustedFge = signedGreenExcessMultiplier(geForOffset, p).add(modelEE.Number(instant.get('b_fge')));
if (p.faparMethod === 'FGE_ANNUAL_NDVI') return adjustedFge;
var colorNDVI = modelEE.Number(instant.get('NDVI')).max(0);
var colorWeight = ndviBlendWeight(colorNDVI, p);
return colorWeight.multiply(colorNDVI.pow(p.ndvi_exp_fapar))
.add(modelEE.Number(1).subtract(colorWeight).multiply(adjustedFge));
}
if (p.faparMethod === 'FGE' || p.faparMethod === 'NDVI_BLEND') {
var ge = p.fge_exp === 0 ? 0 : instant.get('GE');
var fge = greenExcessMultiplier(ge, p);
if (p.faparMethod === 'NDVI_BLEND') {
var ndvi = modelEE.Number(instant.get('NDVI')).max(0);
var w = ndviBlendWeight(ndvi, p);
return w.multiply(ndvi.pow(p.ndvi_exp_fapar)).add(modelEE.Number(1).subtract(w).multiply(fge)).pow(p.fexp);
}
return fge.pow(p.fexp);
}
if (p.faparMethod === 'FIPAR_ANNUAL_GE')return modelEE.Number(instant.get('FIPAR_NDVI')).multiply(modelEE.Number(instant.get('FAPAR_GEprime')));
if (p.faparMethod === 'FIPAR_SEASONAL' || usesDirectFIPARGreenness(p)) return modelEE.Number(instant.get('FAPAR_seasonal_base'));
if (p.faparMethod === 'FIPAR') {
var originalFIPAR = instant.get('FIPAR_before_constraint');
if (p.fitVIMinP05 || p.fitNDVIminGE) {
originalFIPAR = scaledNDVIFAPAR(instant.get('NDVI'), p);
}
return directFIPARFAPAR(originalFIPAR, p);
}
if (p.faparMethod === 'NDVI') {
return scaledNDVIFAPAR(instant.get('NDVI'), p).pow(p.fexp);
}
var FAPAR_in = modelEE.Number(instant.get('EVI2'));
var FAPAR = modelEE.Number(instant.get('NDVI')).pow(2);
if (p.faparMethod === 'EVI2' && !p.fitEVI2) {
var minimum = modelEE.Number(p.useRTSoilEVI2min ? instant.get('rt_soil_evi2') : p.EVI2min);
FAPAR = scaleEVI2(FAPAR_in,minimum,p.EVI2max);
if (p.powerFixedEVI2) FAPAR = FAPAR.pow(p.EVI2exp);
} else if (p.faparMethod === 'EVI2') {
var fitRange = modelEE.Number(modelEE.Algorithms.If(p.faparFit.valid, p.faparFit.max.subtract(p.faparFit.min), 1));
var scaledEVI2 = FAPAR_in.subtract(p.faparFit.min)
.divide(fitRange).max(0).min(1);
FAPAR = modelEE.Number(modelEE.Algorithms.If(p.faparFit.valid, scaledEVI2, FAPAR));
}
var base=FAPAR.pow(p.fexp);
return p.faparMethod==='EVI2'?base.multiply(p.fabs):base;
}
function ndviBlendWeight(ndvi, p) {
if (typeof p.blend_exp !== 'number' || !isFinite(p.blend_exp) || p.blend_exp < 0) {
throw new Error('blend_exp must be finite and nonnegative.');
}
return modelEE.Number(ndvi).max(0).pow(p.blend_exp);
}
function directFIPARMultiplier(p) {
if (p.fitNDVIminGE || p.fitVIMinP05 || p.fabs === undefined) return 1;
return p.fabs;
}
function rtBlendedChlorophyllTarget(period, alignedByDay, fge, p) {
var values=[];
for(var t=period.millis;t<period.period_end_millis;t+=86400000) {
var row=alignedByDay[t];
if(row && ['red','nir','NDVI','EVI2'].every(function(key){return carbonFinite(row[key]);}))values.push(row.NDVI);
}
var monthly=period.model_cadence==='monthly';
if(!values.length || (!monthly && values.length!==period.period_days))return null;
var ndvi=monthly?RT.median(values):values.reduce(function(sum,value){return sum+value;},0)/values.length;
return numericNDVIFgeBlend(ndvi,fge,p);
}
function numericNDVIFgeBlend(ndvi,fge,p) {
ndvi=Math.max(0,ndvi);
var weight=Math.pow(ndvi,p.blend_exp);
return weight*Math.pow(ndvi,p.ndvi_exp_fapar)+(1-weight)*fge;
}
function rtSpectralBlend(red,nir,blue,green,p) {
var sum=red+nir;
var ndvi=sum>0?(nir-red)/sum:0;
return numericNDVIFgeBlend(ndvi,numericFge(2*green-red-blue,p),p);
}
function usesAnnualFgeOffset(method) {
return method === 'FGE_ANNUAL_NDVI' || method === 'NDVI_BLEND_ANNUAL_FGE';
}
function signedGreenExcessMultiplier(ge,p) {
if(p.fge_exp===0)return modelEE.Number(1);
var scaled=modelEE.Number(ge).divide(p.GE_scale);
var magnitude=scaled.abs().pow(p.fge_exp);
return modelEE.Number(modelEE.Algorithms.If(scaled.lt(0),magnitude.multiply(-1),magnitude));
}
function numericFge(ge,p) {
return p.fge_exp===0?1:Math.pow(Math.max(0,Math.min(1,ge/p.GE_scale)),p.fge_exp);
}
function greenExcessMultiplier(ge,p) {
if(p.fge_exp===0)return modelEE.Number(1);
return modelEE.Number(ge).divide(p.GE_scale).max(0).min(1).pow(p.fge_exp);
}
function computeDiagnostics(running, instant, params) {
var p = params;
var Tday_mean   = modelEE.Number(running.get('Tday_mean'));
var Tmax_mean   = modelEE.Number(running.get('Tmax_mean'));
var esTday_mean = modelEE.Number(running.get('esTday_mean'));
var esTmax_mean = modelEE.Number(running.get('esTmax_mean'));
var VPDday_mean = modelEE.Number(running.get('VPDday_mean'));
var VPDmax_mean = modelEE.Number(running.get('VPDmax_mean'));
var PARday_mean = modelEE.Number(running.get('PARday_mean'));
var Rnday_mean  = modelEE.Number(running.get('Rnday_mean'));
var RHmin_mean  = modelEE.Number(running.get('RHmin_mean'));
var Pmean       = modelEE.Number(running.get('Pmean'));
var ca_mean     = modelEE.Number(running.get('ca_mean'));
var FAPAR_in = modelEE.Number(instant.get('EVI2'));
var fcold_mean = modelEE.Number(1).divide(
modelEE.Number(1).add(
modelEE.Number(p.fcold_T0).subtract(Tday_mean).multiply(p.fcold_slope).exp()
)
);
var tau_mean = modelEE.Number(p.tau_base).multiply(
modelEE.Number(p.tau_q10).pow(Tday_mean.subtract(25).divide(10))
);
var gamma_star_mean = modelEE.Number(p.Oi).divide(tau_mean.multiply(2));
var s_mean = esTday_mean.multiply(p.magnus_a).multiply(p.magnus_b)
.divide(Tday_mean.add(p.magnus_b).pow(2));
var FIPAR = modelEE.Number(instant.get('FIPAR'));
var baseFAPAR = greennessWeightedFAPAR(instant,p);
var FAPAR = limitFAPAR(baseFAPAR,p.faparAnnualMultiplier);
var vpdResponse = modelEE.Number(1).divide(VPDday_mean.max(1));
var seasonalRatio = modelEE.Number(instant.get('seasonal_ratio', 1));
var fDgpp = p.fDgpp_exp === 0 ? modelEE.Number(1) : vpdResponse.pow(p.fDgpp_exp);
var fDtrans = p.fDtrans_exp === 0 ? modelEE.Number(1) : vpdResponse.pow(p.fDtrans_exp);
var greenReference = seasonalCapture(p) ? modelEE.Number(instant.get('fgreen_reference')) :
canopyGreennessReference(seasonalRatio, instant.get('GCC_prime'), p);
var fgreenFAPAR = seasonalCapture(p) ? modelEE.Number(instant.get('fgreen_fapar')) :
canopyGreenness(greenReference, p.fgreen_exp_fapar);
var fgreenFIPAR = seasonalCapture(p) ? modelEE.Number(instant.get('fgreen_fipar')) :
canopyGreenness(greenReference, p.fgreen_exp_fipar);
var gppFactor = fDgpp;
var transpirationFactor = fDtrans.multiply(fgreenFIPAR);
var validTransRatio = transpirationFactor.gt(0);
var carbonWaterFactor = modelEE.Number(modelEE.Algorithms.If(validTransRatio,
gppFactor.divide(modelEE.Number(modelEE.Algorithms.If(validTransRatio, transpirationFactor, 1))), 1));
var faparFiparValid = FIPAR.gt(1e-9);
var faparFiparRatio = (p.useSharedFPAR || (p.faparAnnualMultiplier === undefined && p.faparMethod === 'FIPAR' && (!usesDirectFIPARGreenness(p) || p.fgreen_exp_fapar === 0) && p.fexp === 1 && directFIPARMultiplier(p) === 1)) ? modelEE.Number(1) : FAPAR.divide(FIPAR.max(1e-9));
var zCoef = modelEE.Number(1.5).multiply(p.GPPmean2GPPmax).multiply(2500).multiply(18)
.divide(modelEE.Number(p.QRC3).multiply(p.PT_coef).multiply(modelEE.Number(1).add(p.fresp)));
var zMet = zCoef.multiply(
s_mean.add(p.gamma_psy).multiply(VPDday_mean).multiply(PARday_mean).multiply(1000)
).divide(s_mean.multiply(Rnday_mean).multiply(Pmean));
var zC3 = zMet.multiply(faparFiparRatio).multiply(carbonWaterFactor);
var gamma_ppm = gamma_star_mean.multiply(1e6).divide(Pmean);
var bC3 = gamma_ppm.multiply(2).add(zC3).subtract(ca_mean);
var cC3 = gamma_ppm.multiply(zC3.multiply(-1).subtract(ca_mean.multiply(2)));
var disc = bC3.pow(2).subtract(cC3.multiply(4)).max(0);
var ciC3_ppm = bC3.multiply(-1).add(disc.sqrt()).divide(2);
var cicaC3_mean = ciC3_ppm.divide(ca_mean);
var cicaC4_mean = modelEE.Number(p.cicaC4);
var piC3_mean = cicaC3_mean.multiply(ca_mean).multiply(Pmean).divide(1e6);
var piC4_mean = cicaC4_mean.multiply(ca_mean).multiply(Pmean).divide(1e6);
var QYC3_mean = fcold_mean.multiply(modelEE.Number(1).divide(p.QRC3))
.multiply(piC3_mean.subtract(gamma_star_mean))
.divide(piC3_mean.add(gamma_star_mean.multiply(2)));
var QYC4_mean = fcold_mean.multiply(modelEE.Number(1).divide(p.QRC4));
var FAPARmax=modelEE.Number(modelEE.Algorithms.If(instant.contains('FAPARmax'),instant.get('FAPARmax'),FAPAR));
var fge=usesAnnualFgeOffset(p.faparMethod) ? signedGreenExcessMultiplier(instant.get('GE',0),p) :
greenExcessMultiplier(instant.get('GE',0),p);
var GPPmax_C3 = QYC3_mean.multiply(FAPAR).multiply(PARday_mean).multiply(gppFactor);
var GPPmax_C4 = QYC4_mean.multiply(FAPAR).multiply(PARday_mean).multiply(gppFactor);
var GPPday_mean_C3 = GPPmax_C3.multiply(p.GPPmean2GPPmax);
var GPPday_mean_C4 = GPPmax_C4.multiply(p.GPPmean2GPPmax);
var ratio = GPPmax_C4.divide(GPPmax_C3.max(1e-9));
var C4frac = modelEE.Number(1).divide(
modelEE.Number(1).add(
ratio.multiply(p.C4frac_a).add(p.C4frac_b).exp()
)
);
C4frac = modelEE.Number(0);
var GPPmax = modelEE.Number(1).subtract(C4frac).multiply(GPPmax_C3)
.add(C4frac.multiply(GPPmax_C4));
var laiValid = FAPAR.gte(0).and(FAPAR.lt(1));
var safeFAPAR = modelEE.Number(modelEE.Algorithms.If(laiValid, FAPAR, 0));
var laiValue = modelEE.Number(1).subtract(safeFAPAR).log().multiply(-1).divide(p.k);
var LAI = modelEE.Algorithms.If(laiValid, laiValue, null);
var Amax = modelEE.Algorithms.If(laiValid.and(FAPAR.gt(0)),
GPPmax.multiply(0.9).divide(modelEE.Number(modelEE.Algorithms.If(laiValue.gt(0), laiValue, 1))), null);
var PredGPPmean = modelEE.Number(1).subtract(C4frac).multiply(GPPday_mean_C3)
.add(C4frac.multiply(GPPday_mean_C4));
var cica_mean = modelEE.Number(1).subtract(C4frac).multiply(cicaC3_mean)
.add(C4frac.multiply(cicaC4_mean));
function pathwayConductance(gpp, cica) {
var gradient = ca_mean.multiply(modelEE.Number(1).subtract(cica));
var valid = ca_mean.gt(0).and(cica.gte(0)).and(cica.lt(1)).and(gpp.gte(0));
var value = gpp.multiply(1.6 * 0.9)
.divide(modelEE.Number(modelEE.Algorithms.If(valid, gradient, 1)));
return {valid: valid, value: value};
}
var gs3 = pathwayConductance(GPPday_mean_C3, cicaC3_mean);
var gs4 = pathwayConductance(GPPday_mean_C4, cicaC4_mean);
var gsValid = gs3.valid.or(C4frac.eq(1)).and(gs4.valid.or(C4frac.eq(0)));
var gsValue = gs3.value.multiply(modelEE.Number(1).subtract(C4frac)).add(gs4.value.multiply(C4frac));
var gs = modelEE.Algorithms.If(gsValid, gsValue, null);
var temperatureK = Tday_mean.add(273.15);
var rsValid = gsValid.and(gsValue.gt(0)).and(Pmean.gt(0)).and(temperatureK.gt(0));
var rs = modelEE.Algorithms.If(rsValid, Pmean.divide(
modelEE.Number(modelEE.Algorithms.If(rsValid, temperatureK.multiply(8.314462618).multiply(gsValue), 1))), null);
var s_ratio_mean = s_mean.divide(s_mean.add(p.gamma_psy));
var fwet_mean = RHmin_mean.pow(10);
var fSM_mean = modelEE.Number(running.get('RHmin_sm_mean'))
.pow(modelEE.Number(running.get('VPDmax_sm_mean')));
var PT_mean = modelEE.Number(p.PT_coef).multiply(s_ratio_mean).multiply(Rnday_mean);
var FIPAR_energy = FIPAR;
var dryPT = PT_mean.multiply(modelEE.Number(1).subtract(fwet_mean));
var PT_dry_soil = dryPT.multiply(modelEE.Number(1).subtract(FIPAR_energy));
var PredLEcday_mean = dryPT.multiply(FIPAR_energy)
.multiply(fcold_mean).multiply(transpirationFactor);
var PredLEsday_mean = PT_dry_soil.multiply(fSM_mean);
var wetPT = PT_mean.multiply(fwet_mean);
var PredLEi_canopy_day_mean = wetPT.multiply(FIPAR_energy);
var PredLEi_soil_day_mean = wetPT.multiply(modelEE.Number(1).subtract(FIPAR_energy));
var PredLEiday_mean = PredLEi_canopy_day_mean.add(PredLEi_soil_day_mean);
var PredLEday_mean = PredLEcday_mean.add(PredLEsday_mean).add(PredLEiday_mean);
return modelEE.Dictionary({
fcold_mean:       fcold_mean,
tau_mean:         tau_mean,
gamma_star_mean:  gamma_star_mean,
s_mean:           s_mean,
zC3:              zC3,
T_multiplier: transpirationFactor, GPP_multiplier: gppFactor,
zMet: zMet, carbon_water_factor: carbonWaterFactor, seasonal_ratio: seasonalRatio,
fDgpp: fDgpp, fDtrans: fDtrans, fgreen: fgreenFIPAR,
fgreen_fapar: fgreenFAPAR, fgreen_fipar: fgreenFIPAR,
fgreen_source: p.fgreenSource, fgreen_reference: greenReference,
fDgpp_exp: p.fDgpp_exp, fDtrans_exp: p.fDtrans_exp,
fgreen_exp: p.fgreen_exp_fipar,
fgreen_exp_fapar: p.fgreen_exp_fapar, fgreen_exp_fipar: p.fgreen_exp_fipar,
ci_T_multiplier_valid: validTransRatio,
FAPAR_FIPAR_ratio: faparFiparRatio,
FAPAR_FIPAR_valid: faparFiparValid,
bC3:              bC3,
cC3:              cC3,
ciC3_ppm:        ciC3_ppm,
gamma_ppm:       gamma_ppm,
cicaC3_mean:      cicaC3_mean,
cicaC4_mean:      cicaC4_mean,
cica_mean:        cica_mean,
gs_C3: modelEE.Algorithms.If(gs3.valid, gs3.value, null),
gs_C4: modelEE.Algorithms.If(gs4.valid, gs4.value, null),
gs: gs, gs_units: 'mol H2O/m2 ground/s',
rs: rs, rs_units: 's/m',
piC3_mean:        piC3_mean,
piC4_mean:        piC4_mean,
QYC3_mean:        QYC3_mean,
QYC4_mean:        QYC4_mean,
FAPAR_annual_multiplier:p.faparAnnualMultiplier===undefined?1:p.faparAnnualMultiplier,
FAPAR:            FAPAR, FAPAR_base:baseFAPAR, fexp:p.fexp, blend_exp:p.blend_exp,
FAPARmax: FAPARmax, fM: fgreenFIPAR,
fge:modelEE.Algorithms.If(instant.contains('GE'),fge,p.fge_exp===0?1:null), fge_exp:p.fge_exp, GE_for_GPP:modelEE.Algorithms.If(instant.contains('GE'),instant.get('GE',0),null),
FIPAR:            FIPAR, FIPAR_method:p.fiparMethod,
FPAR_mode: p.useSharedFPAR ? 'shared FAPAR' : 'separate FAPAR/FIPAR',
GPPmax_C3:        GPPmax_C3,
GPPmax_C4:        GPPmax_C4,
GPPday_mean_C3:   GPPday_mean_C3,
GPPday_mean_C4:   GPPday_mean_C4,
C4frac:           C4frac,
PredGPPmean:      PredGPPmean,
GPPmax:           GPPmax,
LAI: LAI, Amax: Amax, k: p.k,
LAI_units: 'm2 leaf/m2 ground', Amax_units: 'umol CO2/m2 leaf/s',
s_ratio_mean:     s_ratio_mean,
fwet_mean:        fwet_mean,
fSM_mean:         fSM_mean,
PT_mean:          PT_mean,
FIPAR_energy:     FIPAR_energy,
PT_dry_soil:      PT_dry_soil,
PredLEcday_mean:  PredLEcday_mean,
PredLEiday_mean:  PredLEiday_mean,
PredLEi_canopy_day_mean: PredLEi_canopy_day_mean,
PredLEi_soil_day_mean: PredLEi_soil_day_mean,
PredLEsday_mean:  PredLEsday_mean,
PredLEday_mean:   PredLEday_mean
});
}
function seasonalFAPARState(fapar,latitude,periodEnd,state) {
var season=modelYearNumber(modelEE.Date(periodEnd).advance(-1,'second'),latitude);
var reset=modelEE.Number(state.get('step')).eq(0).or(season.neq(modelEE.Number(modelEE.Algorithms.If(state.contains('FAPAR_season'),state.get('FAPAR_season'),season))));
var previous=modelEE.Number(modelEE.Algorithms.If(state.contains('FAPARmax'),state.get('FAPARmax'),fapar));
var maximum=modelEE.Number(modelEE.Algorithms.If(reset,fapar,previous.max(fapar)));
var ratio=modelEE.Number(modelEE.Algorithms.If(maximum.gt(0),modelEE.Number(fapar).divide(modelEE.Number(modelEE.Algorithms.If(maximum.gt(0),maximum,1))),0));
return modelEE.Dictionary({FAPARmax:maximum,seasonal_ratio:ratio,FAPAR_season:season,FAPARmax_reset:reset});
}
function acclimStep(currentFeat, prevState, params) {
var state = modelEE.Dictionary(prevState);
var f = modelEE.Feature(currentFeat);
var yearKey=modelYearNumber(f.get('millis'),f.get('latitude')).format('%04d');
var p = params.annualFAPARMultipliers ? mergeParams(params,{faparAnnualMultiplier:modelEE.Number(modelEE.Dictionary(params.annualFAPARMultipliers).get(yearKey,1))}) : params;
var Tmin = f.getNumber('Tmin');
var Tmax = f.getNumber('Tmax');
var Tdaily = f.getNumber('Tdaily');
var SWRdaily = f.getNumber('SWRdaily');
var Pdaily = f.getNumber('Pdaily');
var Rndaily = f.getNumber('Rndaily');
var ca_daily = f.getNumber('ca_daily');
var EVI2 = f.getNumber('EVI2');
var NDVI = f.getNumber('NDVI');
var dl = f.getNumber('daylength');
var doy = f.getNumber('doy');
var Tday = Tmax.add(Tmax.add(Tmin).multiply(0.5)).divide(2);
var esTmin = magnusVP(Tmin);
var esTmax = magnusVP(Tmax);
var esTday = magnusVP(Tday);
var humidityPressure = f.getNumber('ea');
var VPDmax = esTmax.subtract(humidityPressure).max(0);
var VPDday = esTday.subtract(humidityPressure).max(0);
var PARday=SWRdaily.multiply(2.2).multiply(f.getNumber('period_seconds')).divide(f.getNumber('daylight_seconds'));
var Rnday = f.getNumber('Rnday');
var RHmin = humidityPressure.divide(esTmax).max(0).min(1);
var step=modelEE.Number(state.get('step')),isFirst=step.eq(0),lowLight=PARday.lt(10);
var elapsedSeconds=f.getNumber('elapsed_seconds'),dt=elapsedSeconds.divide(86400);
var w=elapsedSeconds.multiply(-1).divide(modelEE.Number(p.tc).multiply(86400)).exp();
var w_sm=elapsedSeconds.multiply(-1).divide(modelEE.Number(p.tc_sm).multiply(86400)).exp();
function updateMean(prevKey, todayVal, weight) {
weight = weight === undefined ? w : weight;
var prev = modelEE.Number(state.get(prevKey));
return modelEE.Number(modelEE.Algorithms.If(
isFirst, prev,
modelEE.Algorithms.If(
lowLight, prev,
weight.multiply(prev).add(modelEE.Number(1).subtract(weight).multiply(todayVal))
)
));
}
var Pmean       = updateMean('Pmean',       Pdaily.multiply(1000));
var ca_mean     = updateMean('ca_mean',     ca_daily);
var Tday_mean   = updateMean('Tday_mean',   Tday);
var Tmin_mean   = updateMean('Tmin_mean',   Tmin);
var Tmax_mean   = updateMean('Tmax_mean',   Tmax);
var esTday_mean = updateMean('esTday_mean', esTday);
var esTmax_mean = updateMean('esTmax_mean', esTmax);
var VPDday_mean = updateMean('VPDday_mean', VPDday);
var VPDmax_mean = updateMean('VPDmax_mean', VPDmax);
var PARday_mean = updateMean('PARday_mean', PARday);
var Rnday_mean  = updateMean('Rnday_mean',  Rnday);
var RHmin_mean  = updateMean('RHmin_mean',  RHmin);
var RHmin_sm_mean = updateMean('RHmin_sm_mean', RHmin, w_sm);
var VPDmax_sm_mean = updateMean('VPDmax_sm_mean', VPDmax, w_sm);
var runningNow = modelEE.Dictionary({
Pmean: Pmean, ca_mean: ca_mean, Tday_mean: Tday_mean,
Tmin_mean: Tmin_mean, Tmax_mean: Tmax_mean, esTmax_mean: esTmax_mean, esTday_mean: esTday_mean,
VPDday_mean: VPDday_mean, VPDmax_mean: VPDmax_mean,
PARday_mean: PARday_mean, Rnday_mean: Rnday_mean,
RHmin_mean: RHmin_mean,
RHmin_sm_mean: RHmin_sm_mean, VPDmax_sm_mean: VPDmax_sm_mean
});
var instant = modelEE.Dictionary({rt_soil_evi2:f.get('rt_soil_evi2'),kNDVI:f.get('kNDVI'),FAPAR_leaf:f.get('FAPAR_leaf'),FAPAR_chl:f.get('FAPAR_chl'),rt_fipar_daylight:f.get('rt_fipar_daylight'), EVI2: EVI2, NDVI: NDVI, red:f.get('red'),nir:f.get('nir'),FIPAR: f.getNumber('FIPAR'),FIPAR_NDVI:f.get('FIPAR_NDVI'),FAPAR_GEprime:f.get('FAPAR_GEprime'),FIPAR_before_constraint:f.get('FIPAR_before_constraint'),FAPAR_seasonal_base:f.get('FAPAR_seasonal_base'),fgreen_fapar:f.get('fgreen_fapar'),fgreen_fipar:f.get('fgreen_fipar'),fgreen_reference:f.get('fgreen_reference'),GCC_prime:f.get('GCC_prime'),NDVI_max_year:f.get('NDVI_max_year'),NGE:f.get('NGE'),NGE_max_year:f.get('NGE_max_year'),b_fge:f.get('b_fge'),GE:f.get('GE'),GE_normalized:f.get('GE_normalized')});
var latitude=modelEE.Number(modelEE.Algorithms.If(f.propertyNames().contains('latitude'),f.get('latitude'),
f.geometry().centroid(1).coordinates().get(1)));
var seasonal=seasonalCapture(p)?f.toDictionary(['FAPARmax','seasonal_ratio','FAPAR_season','FAPARmax_reset']):
seasonalFAPARState(photosyntheticFAPAR(instant,p),latitude,f.getNumber('period_end_millis'),state);
instant=instant.combine(seasonal);
var diag = computeDiagnostics(runningNow, instant, p);
var outProps = modelEE.Dictionary({
date: f.getString('date'),
millis: f.getNumber('millis'),
doy: doy,
latitude:latitude,FAPAR_season:seasonal.get('FAPAR_season'),FAPARmax_reset:seasonal.get('FAPARmax_reset'),
weather_source: f.get('weather_source'), weather_status: f.get('weather_status'),
rn_method:f.get('rn_method'), weather_energy_basis: f.get('weather_energy_basis'), weather_expected_intervals: f.get('weather_expected_intervals'), ea: f.get('ea'),
Tmin: Tmin, Tmax: Tmax, Tdaily: Tdaily, Tday: Tday,
SWRdaily: SWRdaily, Pdaily: Pdaily, Rndaily: Rndaily,
precip: f.get('precip'), period_days: f.get('period_days'),
ca_daily: ca_daily, EVI2: EVI2, NDVI: NDVI, daylength: dl,
FIPAR_NDVI: f.get('FIPAR_NDVI'),
NDVI_max_year: f.get('NDVI_max_year'), GCC_prime_max_year: f.get('GCC_prime_max_year'), NGE_max_year: f.get('NGE_max_year'), fge_max_year: f.get('fge_max_year'), b_fge: f.get('b_fge'),
esTmin: esTmin, esTmax: esTmax, esTday: esTday,
VPDmax: VPDmax, VPDday: VPDday, PARday: PARday, Rnday: Rnday, RHmin: RHmin,
RHmax: humidityPressure.divide(esTmin).max(0).min(1), VPDmin: esTmin.subtract(humidityPressure).max(0),
dt: dt, w: w, w_sm: w_sm, tc: p.tc, tc_sm: p.tc_sm,
initialization_seconds:modelEE.Number(p.initialization_days===undefined?5:p.initialization_days).multiply(86400)
}).combine(runningNow).combine(diag);
var GPPperiod=modelEE.Number(diag.get('PredGPPmean')).multiply(f.getNumber('daylight_seconds')).multiply(12e-6);
var GPPdaily=GPPperiod.multiply(86400).divide(f.getNumber('period_seconds'));
outProps = outProps.combine(modelEE.Dictionary({
GPPdaily: GPPdaily, NPPdaily: GPPdaily.multiply(p.CUEplant), CUEplant: p.CUEplant,
GPP_period_gC_m2:GPPperiod,NPP_period_gC_m2:GPPperiod.multiply(p.CUEplant),
carbon_integration:'daytime mean flux multiplied by daylight seconds'
}));
var outFeat = modelEE.Feature(f.geometry(), f.toDictionary().combine(outProps, true));
return modelEE.Dictionary({
Pmean: Pmean, ca_mean: ca_mean, Tday_mean: Tday_mean,
Tmin_mean: Tmin_mean, Tmax_mean: Tmax_mean, esTmax_mean: esTmax_mean, esTday_mean: esTday_mean,
VPDday_mean: VPDday_mean, VPDmax_mean: VPDmax_mean,
PARday_mean: PARday_mean, Rnday_mean: Rnday_mean,
RHmin_mean: RHmin_mean,
RHmin_sm_mean: RHmin_sm_mean, VPDmax_sm_mean: VPDmax_sm_mean,
dt: dt,
FAPARmax:seasonal.get('FAPARmax'),FAPAR_season:seasonal.get('FAPAR_season'),
step: step.add(1),
history: modelEE.List(state.get('history')).add(outFeat)
});
}
var SOIL_BUCKET = {initial: 100, minimum: 1, maximum: 2000, gridSize: 25};
function soilBucketPeriod(sm, capacity, precip, potentialMM) {
sm = ee.Number(sm); capacity = ee.Number(capacity);
precip = ee.Number(precip); potentialMM = ee.Number(potentialMM);
var q = potentialMM.divide(capacity);
var surplus = precip.subtract(potentialMM);
var gapOverSurplus = capacity.subtract(sm).max(0).divide(surplus.max(1e-12));
var x = q.multiply(gapOverSurplus);
var logRatio = ee.Number(ee.Algorithms.If(x.lt(1e-5),
ee.Number(1).subtract(x.divide(2)).add(x.pow(2).divide(3)),
x.add(1).log().divide(x.max(1e-30))));
var t = ee.Number(ee.Algorithms.If(surplus.gt(0), gapOverSurplus.multiply(logRatio).min(1), 1));
var z = q.multiply(t);
var decay = z.multiply(-1).exp();
var phi = ee.Number(ee.Algorithms.If(z.lt(1e-4),
ee.Number(1).subtract(z.divide(2)).add(z.pow(2).divide(6)).subtract(z.pow(3).divide(24)),
ee.Number(1).subtract(decay).divide(z.max(1e-30))));
var psi = ee.Number(ee.Algorithms.If(z.lt(1e-4),
ee.Number(0.5).subtract(z.divide(6)).add(z.pow(2).divide(24)).subtract(z.pow(3).divide(120)),
ee.Number(1).subtract(phi).divide(z.max(1e-30))));
var meanSM = sm.multiply(t).multiply(phi).add(precip.multiply(t.pow(2)).multiply(psi))
.add(capacity.multiply(ee.Number(1).subtract(t))).max(0).min(capacity);
var fraction = meanSM.divide(capacity);
var evaporation = potentialMM.multiply(fraction);
var overflow = surplus.max(0).multiply(ee.Number(1).subtract(t));
var endSM = sm.add(precip).subtract(evaporation).subtract(overflow).max(0).min(capacity);
return ee.Dictionary({meanSM: meanSM, fraction: fraction,
evaporation: evaporation, overflow: overflow, endSM: endSM});
}
function soilBucketTrajectory(rows, capacity, keepHistory) {
capacity = ee.Number(capacity);
return ee.Dictionary(ee.List(rows).iterate(function(item, previous) {
var r = ee.Feature(item), st = ee.Dictionary(previous);
var sm = ee.Number(st.get('SM'));
var pr = r.getNumber('precip');
var days = r.getNumber('period_days');
var seconds=r.getNumber('period_seconds');
var conversion=r.getNumber('daylight_seconds').divide(2450000);
var potential = r.getNumber('PT_dry_soil');
var surfaceLE = r.getNumber('_bucket_surface');
var potentialMM = r.getNumber('_bucket_demand').multiply(seconds);
var period = soilBucketPeriod(sm, capacity, pr, potentialMM);
var fraction = ee.Number(period.get('fraction'));
var soilMM = ee.Number(period.get('evaporation'));
var soilLE = potential.multiply(fraction);
var totalLE = surfaceLE.add(soilLE);
var overflow = ee.Number(period.get('overflow'));
var nextSM = ee.Number(period.get('endSM'));
var error = totalLE.subtract(r.getNumber('PredLEsday_mean'));
var weight = ee.Number(ee.Algorithms.If(potential.gt(0).and(r.getNumber('bucket_fit_observed').eq(1)), seconds, 0));
var out = r.set({SM: sm, SM_mean: period.get('meanSM'), SM_end: nextSM, SMmax: capacity,
fSM_start: sm.divide(capacity),
SM_units: 'mm effective evaporative storage', fSM_mean: fraction,
fSM_RHVPD: r.get('fSM_mean'), PredLEsday_RHVPD: r.get('PredLEsday_mean'),
PredLEday_RHVPD: r.get('PredLEday_mean'),
PredLEs_surface_mean: surfaceLE, PredLEs_soil_mean: soilLE,
Esoil_period: soilMM, Esurface_period: surfaceLE.multiply(conversion),
bucket_overflow: overflow, bucket_water_limited: potentialMM.gt(0).and(fraction.lt(1)),
SM_integration: 'analytic period mean; uniform precipitation within period',
PredLEsday_mean: totalLE,
PredLEday_mean: r.getNumber('PredLEcday_mean').add(r.getNumber('PredLEiday_mean')).add(totalLE)});
return ee.Dictionary({SM: nextSM,
sse: ee.Number(st.get('sse')).add(error.pow(2).multiply(weight)),
weight: ee.Number(st.get('weight')).add(weight),
history: keepHistory ? ee.List(st.get('history')).add(out) : ee.List([])});
}, ee.Dictionary({SM: capacity, sse: 0, weight: 0, history: ee.List([])})));
}
function fitSoilBucket(baseline, options) {
var cfg = mergeParams(SOIL_BUCKET, options || {});
if (!(cfg.minimum > 0 && cfg.maximum > cfg.minimum && cfg.initial >= cfg.minimum &&
cfg.initial <= cfg.maximum && cfg.gridSize >= 3 && cfg.gridSize % 1 === 0))
throw new Error('Invalid soil bucket capacity search settings.');
baseline = bridgeBucketForcing(baseline.map(withPeriodTiming).sort('millis'));
var checked = baseline.map(function(f) {
var required = ['precip', 'period_days', 'daylength', 'fwet_mean', 'PT_mean',
'FIPAR', 'fSM_mean', 'PredLEsday_mean', 'PredLEday_mean', 'PredLEcday_mean', 'PredLEiday_mean', '_bucket_demand', '_bucket_surface'];
var complete = f.toDictionary(required).size().eq(required.length);
var d = ee.Dictionary.fromLists(required, ee.List.repeat(-9999, required.length))
.combine(f.toDictionary(required));
var valid = complete.and(ee.Number(d.get('precip')).gte(0))
.and(ee.Number(d.get('period_days')).gt(0))
.and(ee.Number(d.get('daylength')).gt(0)).and(ee.Number(d.get('daylength')).lte(24))
.and(ee.Number(d.get('fwet_mean')).gte(0)).and(ee.Number(d.get('fwet_mean')).lte(1))
.and(ee.Number(d.get('FIPAR')).gte(0)).and(ee.Number(d.get('FIPAR')).lte(1))
.and(ee.Number(d.get('fSM_mean')).gte(0)).and(ee.Number(d.get('fSM_mean')).lte(1));
return f.set('_bucket_valid', valid);
});
var validRows = checked.filter(ee.Filter.eq('_bucket_valid', 1));
var n = validRows.size();
var first = ee.Date(ee.Algorithms.If(n,validRows.aggregate_min('millis'),0));
var lastRow = ee.Feature(ee.Algorithms.If(n,validRows.sort('millis',false).first(),ee.Feature(null,{millis:0,period_days:0})));
var last = ee.Date(lastRow.get('millis')).advance(lastRow.getNumber('period_days'),'day');
var duration = ee.Number(validRows.aggregate_sum('period_days'));
var contiguous=last.difference(first,'second').subtract(duration.multiply(86400)).abs().lt(1e-6);
var eligible = duration.gte(365).and(contiguous);
var missingDays = baseline.map(function(f){return f.set('_missing_days',f.getNumber('period_seconds').multiply(f.getNumber('bucket_forcing_missing_pct')).divide(100));}).aggregate_sum('_missing_days');
var missingPct = ee.Number(missingDays).divide(ee.Number(baseline.aggregate_sum('period_seconds')).max(1e-9)).multiply(100);
var rows = validRows.toList(validRows.size().max(1));
var scoringRows=validRows.select(['precip','period_days','period_seconds','daylight_seconds','daylength','fwet_mean','PT_mean','FIPAR','PT_dry_soil','PredLEsday_mean','_bucket_surface','_bucket_demand','bucket_fit_observed']).toList(validRows.size().max(1));
function score(cap) {
cap = ee.Number(cap);
var trajectory = soilBucketTrajectory(scoringRows, cap, false);
return ee.Feature(null, {capacity: cap,
mse: ee.Number(trajectory.get('sse')).divide(ee.Number(trajectory.get('weight')).max(1))});
}
var logMin = Math.log(cfg.minimum), logMax = Math.log(cfg.maximum);
var step = (logMax - logMin) / (cfg.gridSize - 1);
var candidates = ee.List.sequence(0, cfg.gridSize - 1).map(function(i) {
return ee.Number(i).multiply(step).add(logMin).exp();
});
var initialScore = score(cfg.initial);
var coarse = ee.FeatureCollection(candidates.map(score));
var coarseBest = ee.Feature(coarse.sort('mse').first());
var best = ee.Feature(ee.Algorithms.If(initialScore.getNumber('mse').lte(coarseBest.getNumber('mse')),
initialScore, coarseBest));
var spread = ee.Number(coarse.aggregate_max('mse')).subtract(coarse.aggregate_min('mse'));
for (var pass = 0; pass < 3; pass++) {
var center = best.getNumber('capacity').log();
var refined = ee.List.sequence(-4, 4).map(function(i) {
return ee.Number(i).multiply(step / 4).add(center).max(logMin).min(logMax).exp();
});
var challenger = ee.Feature(ee.FeatureCollection(refined.map(score)).sort('mse').first());
best = ee.Feature(ee.Algorithms.If(challenger.getNumber('mse').lt(best.getNumber('mse')), challenger, best));
step /= 4;
}
var fitted = soilBucketTrajectory(rows, best.getNumber('capacity'), true);
var informative = spread.gt(1e-8).and(ee.Number(fitted.get('weight')).gt(0));
var fullRows = validRows.map(function(f) {
var loss = f.getNumber('PT_dry_soil').max(0)
.multiply(f.getNumber('daylength')).multiply(3600).multiply(f.getNumber('period_days')).divide(2450000);
return f.set('_always_full', f.getNumber('precip').gte(loss));
}).filter(ee.Filter.eq('_always_full', 1));
var allFull = eligible.and(fullRows.size().eq(n));
var apply = eligible.and(informative).and(allFull.eq(0));
var boundary = best.getNumber('capacity').lte(cfg.minimum * 1.001)
.or(best.getNumber('capacity').gte(cfg.maximum / 1.001));
var status = ee.String(ee.Algorithms.If(allFull, 'unconstrained_full_bucket', ee.Algorithms.If(eligible,
ee.Algorithms.If(informative, ee.Algorithms.If(boundary, 'fitted_at_search_boundary', 'fitted'),
'baseline_unidentifiable_capacity'), 'baseline_requires_complete_contiguous_year')));
var fallback = validRows.map(function(f) {
var fullLE = f.getNumber('PT_dry_soil');
return f.set({fSM_RHVPD: f.get('fSM_mean'), PredLEsday_RHVPD: f.get('PredLEsday_mean'),
PredLEday_RHVPD: f.get('PredLEday_mean'),
fSM_mean: ee.Algorithms.If(allFull, 1, f.get('fSM_mean')),
fSM_start: ee.Algorithms.If(allFull, 1, null),
PredLEsday_mean: ee.Algorithms.If(allFull, fullLE, f.get('PredLEsday_mean')),
PredLEday_mean: ee.Algorithms.If(allFull, fullLE.add(f.getNumber('PredLEcday_mean'))
.add(f.getNumber('PredLEiday_mean')), f.get('PredLEday_mean'))});
});
return ee.FeatureCollection(ee.Algorithms.If(apply, ee.FeatureCollection(ee.List(fitted.get('history'))), fallback)).merge(checked.filter(ee.Filter.eq('_bucket_valid',0))).sort('millis')
.map(function(f) { return f.set({SM_fit_status:ee.Algorithms.If(ee.Algorithms.IsEqual(f.get('precip'),null),'baseline_missing_precipitation',status),
SM_fit_RMSE: ee.Algorithms.If(apply, best.getNumber('mse').sqrt(), null),
SM_initial_guess: cfg.initial, SM_search_min: cfg.minimum, SM_search_max: cfg.maximum,
SM_initialization: 'full at first bracketed forcing; no spin-up', precip_units: 'mm/period', bucket_record_missing_pct: missingPct}); });
}
function fitETBucket(nearSurface, options) {
nearSurface = nearSurface.sort('millis');
var proxy = nearSurface.map(function(f) {
var properties = f.toDictionary(['date', 'millis', 'precip', 'period_days','period_seconds','daylight_seconds',
'daylength', 'fwet_mean', 'PT_mean', 'fSM_mean','model_valid','bucket_forcing_missing_pct','bucket_fit_observed']);
return ee.Feature(null, properties.combine(ee.Dictionary({FIPAR: 0,
PT_dry_soil: f.getNumber('PT_mean').multiply(ee.Number(1).subtract(f.getNumber('fwet_mean'))),
PredLEsday_mean: f.get('PredLEday_RHVPD'),
PredLEday_mean: f.get('PredLEday_RHVPD'),
PredLEcday_mean: 0, PredLEiday_mean: 0})));
});
var fitted = fitSoilBucket(proxy, options);
var pairs = nearSurface.toList(nearSurface.size().max(1)).zip(fitted.toList(fitted.size().max(1)));
return ee.FeatureCollection(pairs.map(function(pair) {
pair = ee.List(pair);
var original = ee.Feature(pair.get(0)), et = ee.Feature(pair.get(1));
var hasFit = ee.Algorithms.If(ee.Algorithms.IsEqual(et.get('SMmax'), null), false, true);
function fittedValue(name) { return ee.Algorithms.If(hasFit, et.get(name), null); }
var full = ee.Algorithms.IsEqual(et.get('SM_fit_status'), 'unconstrained_full_bucket');
function moistureValue(name) { return ee.Algorithms.If(full, et.get(name), fittedValue(name)); }
return original.set({SM_et: fittedValue('SM'), SM_et_mean: fittedValue('SM_mean'),
SM_et_end: fittedValue('SM_end'), SMmax_et: fittedValue('SMmax'),
fSM_et_mean: moistureValue('fSM_mean'), fSM_et_start: moistureValue('fSM_start'),
PredLE_ETeffective: moistureValue('PredLEsday_mean'),
PredLE_ETreference: original.get('PredLEday_RHVPD'),
ETbucket_period: fittedValue('Esoil_period'), ETsurface_period: fittedValue('Esurface_period'),
ETbucket_overflow: fittedValue('bucket_overflow'),
SM_et_fit_status: et.get('SM_fit_status'), SM_et_fit_RMSE: et.get('SM_fit_RMSE'),
SM_et_initial_guess: et.get('SM_initial_guess'), SM_et_search_min: et.get('SM_search_min'),
SM_et_search_max: et.get('SM_search_max'), SM_et_initialization: et.get('SM_initialization'),
SM_et_integration: fittedValue('SM_integration'),
SM_et_units: 'mm effective ET storage', ETbucket_period_units: 'mm/period'});
}));
}
function effectiveDepthFields(row, sandPercent) {
var valid = carbonFinite(sandPercent) && sandPercent >= 0 && sandPercent <= 100;
var awc = valid ? (18.57 - 0.14 * sandPercent) / 100 : null;
var result = {sand_0_30cm_pct: valid ? sandPercent : null, AWC_fraction: awc,
AWC_pct_vol: valid ? awc * 100 : null};
[['SMmax', 'effective_soil_evaporation_depth_cm'],
['SMmax_et', 'effective_root_depth_et_cm']].forEach(function(pair) {
result[pair[1]] = valid && carbonFinite(row[pair[0]]) && row[pair[0]] > 0 ?
row[pair[0]] / awc / 10 : null;
});
return result;
}
function transpirationSourceDepth(rows) {
var tSum = 0, etSum = 0, eSum = 0, depthMoment = 0;
var valid = rows.length > 0;
var excluded = 0, included = 0;
rows.forEach(function(r) {
var t = r.PredLEcday_mean, e = r.PredLEsday_RHVPD;
var et = r.PredLE_ETreference;
var zET = r.effective_root_depth_et_cm;
var zE = r.effective_soil_evaporation_depth_cm;
if ([t, e, et].every(carbonFinite) && t <= 0 && e <= 0 && et <= 0) {
excluded++; return;
}
var values = [t, e, et, r.daylength, r.period_days, zET, zE];
if (!values.every(carbonFinite) || t < 0 || e < 0 || et < t + e - 1e-8 ||
r.daylength <= 0 || r.period_days <= 0 || zET < 0 || zE < 0) {
valid = false; return;
}
included++;
var factor = r.daylength * 3600 * r.period_days / 2450000;
tSum += t * factor; eSum += e * factor; etSum += et * factor;
depthMoment += (zET * et - zE * e) * factor;
});
var depth = valid && tSum > 0 && etSum > 0 ? depthMoment / tSum : null;
return {
root_depth_periods_included: included,
root_depth_periods_non_evaporating: excluded,
effective_root_depth_t_cm: carbonFinite(depth) && depth >= 0 ? depth : null,
root_depth_T_fraction: valid && etSum > 0 ? tSum / etSum : null,
root_depth_E_fraction: valid && etSum > 0 ? eSum / etSum : null
};
}
function depthChartLabel(info, field, label) {
return label + ': ' + (carbonFinite(info[field]) ? (info[field] / 100).toFixed(2) + ' m (' + (info[field] / 30.48).toFixed(2) + ' ft)' : 'unavailable');
}
function bucketR2(rows, predicted, reference) {
var pairs = rows.filter(function(r) { return carbonFinite(r[predicted]) && carbonFinite(r[reference]); });
if (pairs.length < 3) return null;
var mx = 0, my = 0;
pairs.forEach(function(r) { mx += r[predicted] / pairs.length; my += r[reference] / pairs.length; });
var xx = 0, yy = 0, xy = 0;
pairs.forEach(function(r) { var x = r[predicted] - mx, y = r[reference] - my; xx += x*x; yy += y*y; xy += x*y; });
return xx > 0 && yy > 0 ? Math.max(0, Math.min(1, (xy / Math.sqrt(xx) / Math.sqrt(yy)) * (xy / Math.sqrt(xx) / Math.sqrt(yy)))) : null;
}
function soilChartFooter(info, field) {
var texture = ['sand', 'silt', 'clay'].map(function(name) {
var pct = info[name + '_0_30cm_pct'];
return name + ' ' + (carbonFinite(pct) ? pct.toFixed(1) + '%' : 'unavailable');
}).join(', ');
return ui.Label({value: 'SoilGrids (0–30 cm): ' + texture + '\nAWC: ' +
(carbonFinite(info.AWC_pct_vol) ? info.AWC_pct_vol.toFixed(2) + '%vol' : 'unavailable') + '\n' +
'r² (bucket vs ACCLIM): ' + (carbonFinite(info[field]) ? info[field].toFixed(2) : 'unavailable'),
style: {fontSize: '11px', color: '#666', whiteSpace: 'pre-wrap'}});
}
function addETMoistureCharts(output, info, regionName) {
if (carbonFinite(info.SMmax_et)) {
addResultChart(ui.Chart.feature.byFeature(output, 'date', ['SM_et_mean', 'SMmax_et', 'precip'])
.setChartType('ComboChart')
.setSeriesNames(['SM,ET mean', 'SMmax,ET', 'precip'])
.setOptions({title: regionChartTitle('Soil Moisture - Root Zone', regionName) + '\n' + depthChartLabel(info, 'effective_root_depth_t_cm', 'effective_root_depth_t_cm'),
chartArea: {top: 110}, hAxis: {title: 'Date'},
vAxes: {0: {title: 'Extractable soil moisture (mm)', viewWindow: {min: 0}},
1: {title: 'Precipitation (mm)', viewWindow: {min: 0},
gridlines: {color: 'transparent'}, minorGridlines: {color: 'transparent'}}},
seriesType: 'line',
series: {0: {targetAxisIndex: 0, color: '#7B1FA2'},
1: {targetAxisIndex: 0, color: '#757575', lineDashStyle: [4, 4]},
2: {targetAxisIndex: 1, type: 'bars', color: '#64B5F6'}},
lineWidth: 1.5, pointSize: 0}));
}
if (carbonFinite(info.SMmax_et)) addChartNote(soilChartFooter(info, 'SM_et_r2'));
}
function addPotentialFluxDiagnostics(f, p, ee) {
var pt = f.getNumber('PT_mean'), fipar = f.getNumber('FIPAR');
var le = f.getNumber('PredLEday_mean'), t = f.getNumber('PredLEcday_mean');
var e = f.getNumber('PredLEsday_mean');
var pet = pt.multiply(2).subtract(le);
var tpot = pt.multiply(fipar).multiply(2).subtract(t);
var epot = pt.multiply(ee.Number(1).subtract(fipar)).multiply(2).subtract(e);
function ratio(actual, potential) {
var valid = potential.gt(0);
return ee.Algorithms.If(valid, actual.divide(ee.Number(ee.Algorithms.If(valid, potential, 1))), null);
}
var slope = f.getNumber('s_mean'), rn = f.getNumber('Rnday');
var numerator = f.getNumber('VPDday_mean').multiply(p.rho_air).multiply(p.Cp_air);
function aerodynamicResistance(potential, fraction) {
var denominator = potential.multiply(slope.add(p.gamma_psy))
.subtract(slope.multiply(rn).multiply(fraction));
var valid = denominator.neq(0);
return ee.Algorithms.If(valid, numerator.divide(ee.Number(ee.Algorithms.If(valid, denominator, 1))), null);
}
return f.set({PET_mean: pet, Tpot_mean: tpot, Epot_mean: epot,
ra: aerodynamicResistance(pet, ee.Number(1)),
rac: aerodynamicResistance(tpot, fipar),
ras: aerodynamicResistance(epot, ee.Number(1).subtract(fipar)),
aerodynamic_resistance_units: 's/m',
Omega_surface: ratio(le, pet), Omega_canopy: ratio(t, tpot), Omega_soil: ratio(e, epot),
potential_LE_units: 'W/m2 (mean daytime)', Omega_units: 'dimensionless'});
}
function addTemperatureDiagnostics(f, p, ee) {
var air = f.getNumber('Tday_mean'), rn = f.getNumber('Rnday_mean');
var fipar = f.getNumber('FIPAR');
function temperature(resistanceKey, fraction, leKey) {
var resistance = f.get(resistanceKey);
var missing = ee.Algorithms.IsEqual(resistance, null);
var safeResistance = ee.Number(ee.Algorithms.If(missing, 0, resistance));
var value = air.add(safeResistance.multiply(rn.multiply(fraction).subtract(f.getNumber(leKey)))
.divide(p.rho_air * p.Cp_air));
return ee.Algorithms.If(missing, null, value);
}
var surface = temperature('ra', ee.Number(1), 'PredLEday_mean');
var missingSurface = ee.Algorithms.IsEqual(surface, null);
var maximum = ee.Number(ee.Algorithms.If(missingSurface, 0, surface)).multiply(1.33)
.subtract(f.getNumber('Tmin_mean').multiply(0.33));
return f.set({Tsurface_mean: surface,
Tcanopy_mean: temperature('rac', fipar, 'PredLEcday_mean'),
Tsoil_mean: temperature('ras', ee.Number(1).subtract(fipar), 'PredLEsday_mean'),
Tsurface_max: ee.Algorithms.If(missingSurface, null, maximum),
surface_temperature_units: 'degrees C'});
}
function fitEVI2FAPAR(forcingFC, params) {
var p = mergeParams(ACCLIM_PARAMS, params || {});
var fields = ['NDVI', 'EVI2'];
var useModelFIPAR=['GE_BOUNDED','NDVI_EVI2_MEAN','WDRVI','EVI2_FIXED_POWER'].indexOf(p.fiparMethod)>=0||usesFixedKNDVIFIPAR(p.fiparMethod);
if(useModelFIPAR)fields.push('FIPAR');
var pairs = forcingFC.filter(modelEE.Filter.notNull(fields))
.filter(modelEE.Filter.gte('NDVI', -1)).filter(modelEE.Filter.lte('NDVI', 1))
.map(function(f) { return f.set('FIPAR_fit_target', useModelFIPAR ? f.getNumber('FIPAR') : p.fiparMethod==='PROSAIL' ? f.getNumber('rt_fipar_daylight') : computeFIPAR(f.getNumber('NDVI'), p,f.get('GE'))); });
var fit = modelEE.Dictionary(pairs.reduceColumns(modelEE.Reducer.linearFit(), ['EVI2', 'FIPAR_fit_target']));
var a = modelEE.Number(modelEE.Algorithms.If(modelEE.Algorithms.IsEqual(fit.get('offset'), null), 0, fit.get('offset')));
var b = modelEE.Number(modelEE.Algorithms.If(modelEE.Algorithms.IsEqual(fit.get('scale'), null), 0, fit.get('scale')));
var valid = pairs.size().gte(3).and(b.gt(1e-8));
var safeB = modelEE.Number(modelEE.Algorithms.If(valid, b, 1));
return {a: a, b: b, valid: valid, count: pairs.size(),
min: a.multiply(-1).divide(safeB), max: modelEE.Number(1).subtract(a).divide(safeB)};
}
function fixedUpperEVI2Fit(fit) {
var upper = modelEE.Number(0.6);
return {a: fit.a, b: fit.b, count: fit.count, min: fit.min, max: upper,
valid: modelEE.Number(fit.valid).and(upper.subtract(fit.min).gt(1e-9))};
}
function seasonalCapture(p) {
return p.faparMethod==='FIPAR_SEASONAL'||p.fiparMethod==='NDVI_SEASONAL'||
usesDirectFIPARGreenness(p)||usesFAPARGreenness(p.faparMethod)||p.fgreenSource==='FAPAR_OVER_FIPAR'||p.fgreenSource==='FAPAR_SEASON_PEAK'||p.fgreenSource==='FAPAR_LOCAL_PEAKS';
}
function mergeGreennessParams(overrides) {
var supplied = overrides || {};
var params = mergeParams(ACCLIM_PARAMS, supplied);
if (supplied.fgreen_exp !== undefined) {
if (supplied.fgreen_exp_fapar === undefined) params.fgreen_exp_fapar = supplied.fgreen_exp;
if (supplied.fgreen_exp_fipar === undefined) params.fgreen_exp_fipar = supplied.fgreen_exp;
}
return params;
}
function canopyGreennessReference(seasonalRatio, gccPrime, p) {
if (p.fgreenSource !== 'GCC_PRIME') return modelEE.Number(seasonalRatio);
return modelEE.Number(modelEE.Algorithms.If(modelEE.Algorithms.IsEqual(gccPrime, null), 1, gccPrime))
.max(0).min(1);
}
function absorptionInterceptionRatio(fapar, fipar) {
var positive = fipar.gt(0);
var denominator = modelEE.Number(modelEE.Algorithms.If(positive, fipar, 1));
return modelEE.Number(modelEE.Algorithms.If(positive, fapar.divide(denominator), 0)).max(0).min(1);
}
function canopyGreenness(seasonalRatio, exponent) {
return exponent === 0 ? modelEE.Number(1) : modelEE.Number(seasonalRatio).pow(exponent);
}
function localPeakValleyResets(values, minDepth, relative) {
// For each point, find the highest shoulder before encountering a lower value.
function shoulders(start,step){
var stack=[], heights=[];
for(var i=start;i>=0&&i<values.length;i+=step){
var value=values[i], high=value;
while(stack.length&&stack[stack.length-1].value>=value){
high=Math.max(high,stack.pop().high);
}
stack.push({value:value,high:high});
heights[i]=high;
}
return heights;
}
var left=shoulders(0,1), right=shoulders(values.length-1,-1);
var forward=[], backward=[];
for(var first=0;first<values.length;){
var last=first, bottom=values[first];
while(last+1<values.length&&values[last+1]===bottom)last++;
var shoulder=Math.min(left[first],right[last]);
if(first>0&&last+1<values.length&&values[first-1]>bottom&&values[last+1]>bottom&&
shoulder-bottom+1e-12>=minDepth*(relative?shoulder:1)){
forward[last+1]=true;
backward[first-1]=true;
}
first=last+1;
}
return {forward:forward,backward:backward};
}
function smoothDailyCurve(anchors, first, last, iterations, windowDays) {
var day=86400000, values=[], right=0;
for(var t=first;t<=last;t+=day){
while(right<anchors.length-1 && anchors[right].time<t)right++;
var a=anchors[Math.max(0,right-1)], b=anchors[right];
var fraction=a===b?0:Math.max(0,Math.min(1,(t-a.time)/(b.time-a.time)));
values.push(a.value+fraction*(b.value-a.value));
}
var interpolated=values; var radius=Math.floor(windowDays/2);
for(var pass=0;radius>0&&pass<iterations;pass++){
var next=values.slice();
var left=0, right=0, sum=values[0];
for(var i=1;i<values.length-1;i++){
var start=Math.max(0,i-radius), end=Math.min(values.length-1,i+radius);
while(right<end)sum+=values[++right];
while(left<start)sum-=values[left++];
var mean=sum/(end-start+1);
next[i]=Math.abs(mean-values[i])<1e-12?values[i]:mean;
}
values=next;
}
return {interpolated:interpolated,smoothed:values};
}
function localPeakDailyGreenness(anchors, first, last, iterations, windowDays, minValleyDepth, relativeValleyDepth) {
var curve=smoothDailyCurve(anchors,first,last,iterations,windowDays),values=curve.smoothed;
var resets=localPeakValleyResets(values,minValleyDepth,relativeValleyDepth);
function direction(start,step,reset){
var ratios=[], peak=0;
for(var i=start;i>=0&&i<values.length;i+=step){
var x=values[i];
peak=i===start||reset[i]?x:Math.max(peak,x);
ratios[i]=peak>0?Math.max(0,Math.min(1,curve.interpolated[i]/peak)):0;
}
return ratios;
}
return {forward:direction(0,1,resets.forward),backward:direction(values.length-1,-1,resets.backward),interpolated:curve.interpolated,smoothed:values};
}
function applyAnnualKNDVIGPP(rows,observations,p) {
var years={}, day=86400000;
var valid=rows.filter(function(r){return carbonFinite(r.PredGPPmean);});
valid.forEach(function(r){
var year=rowModelYear(r);
if(!years[year])years[year]={rows:[],anchors:[]};
years[year].rows.push(r);
});
var southern=valid.length&&valid[0].latitude<0;
observations.forEach(function(r){
var group=years[modelYearStart(carbonDateString(r.millis),southern).slice(0,4)];
if(group&&carbonFinite(r.red)&&carbonFinite(r.nir))
group.anchors.push({time:r.millis,value:fixedSigmaKNDVI(r.red,r.nir,p.kndvi_sigma)});
});
Object.keys(years).forEach(function(year){
var group=years[year], a=group.anchors;
if(!a.length)throw new Error('Annual kNDVI GPP requires satellite observations in model year '+year+'.');
var first=a[0].time, last=a[a.length-1].time;
var smoothed=smoothDailyCurve(a,first,last,p.gppKNDSmoothPasses,p.gppKNDSmoothDays).smoothed;
var peak=0, index=0;
smoothed.forEach(function(x,i){if(x>peak){peak=x;index=i;}});
if(!(peak>0))throw new Error('Annual kNDVI GPP requires positive peak kNDVI in model year '+year+'.');
var time=first+index*day;
var reference=group.rows.filter(function(r){return r.period_start_millis<=time&&time<r.period_end_millis;})[0];
if(!reference)throw new Error('No valid GPP period contains the kNDVI peak on '+carbonDateString(time)+'.');
var peakGPP=reference.PredGPPmean;
group.rows.forEach(function(r){
var kndvi=fixedSigmaKNDVI(r.red,r.nir,p.kndvi_sigma);
r.GPP_physiology=r.PredGPPmean;
r.GPP_kNDVI=kndvi;
r.GPP_kNDVImax=peak;
r.GPP_kNDVI_peak_date=carbonDateString(time);
r.GPPmax=peakGPP;
r.PredGPPmean=peakGPP*kndvi/peak;
r.GPP_period_gC_m2=r.PredGPPmean*r.daylight_seconds*12e-6;
r.GPPdaily=r.GPP_period_gC_m2*86400/r.period_seconds;
r.NPP_period_gC_m2=r.GPP_period_gC_m2*p.CUEplant;
r.NPPdaily=r.GPPdaily*p.CUEplant;
});
});
return rows;
}
function seasonalCaptureForcing(list,p) {
var seasonalFAPAR=p.faparMethod==='FIPAR_SEASONAL';
var directFAPAR=usesDirectFIPARGreenness(p);
function baseFAPAR(f,raw) {
if (seasonalFAPAR) return scaledNDVIFAPAR(f.getNumber('NDVI'),p).multiply(p.fabs);
if (directFAPAR) return directFIPARFAPAR(raw,p);
f=f.set('FIPAR_before_constraint',raw);
if((fullSeason||localPeaks)&&p.faparMethod==='FIPAR_ANNUAL_GE')f=f.set('FIPAR_NDVI',raw);
return basePhotosyntheticFAPAR(f,p);
}
function latitudeOf(f) {
return modelEE.Number(modelEE.Algorithms.If(f.propertyNames().contains('latitude'),f.get('latitude'),
f.geometry().centroid(1).coordinates().get(1)));
}
var fullSeason=p.fgreenSource==='FAPAR_SEASON_PEAK', localPeaks=p.fgreenSource==='FAPAR_LOCAL_PEAKS', peaks;
if(localPeaks && list.items){
var day=86400000, anchors=[], fallback=[], periods=[], cursor=0;
var observed=modelEE.localPeakObservations||[];
var directColor=usesGEForFIPAR(p)||p.fiparMethod==='GE_BOUNDED'||/GE|GCC/.test(p.faparMethod);
var periodFAPAR=directColor||p.faparMethod==='RT_CHL'||p.faparMethod==='RT_LEAF'||
p.faparMethod==='PROSAIL'||(directFAPAR&&p.fiparMethod==='PROSAIL');
list.items.forEach(function(f){
var start=+f.getNumber('period_start_millis'), end=+f.getNumber('period_end_millis');
var midpoint=start+Math.floor((end-start-day)/(2*day))*day;
var period={feature:f,time:midpoint};
periods.push(period);
var base=+limitFAPAR(baseFAPAR(f,f.getNumber('FIPAR')));
if(isFinite(base))fallback.push({time:midpoint,value:base});
while(cursor<observed.length&&observed[cursor].millis<end){
var obs=observed[cursor++];
if(periodFAPAR||obs.millis<start||!isFinite(obs.NDVI))continue;
if(p.faparMethod==='SIMPLE_RATIO'&&obs.red<=0||sampledKNDVI(p.faparMethod)&&!carbonFinite(obs.kNDVI))continue;
var satellite=f.set({NDVI:obs.NDVI,EVI2:obs.EVI2,red:obs.red,nir:obs.nir,kNDVI:obs.kNDVI});
var raw=p.fiparMethod==='PROSAIL'?f.getNumber('FIPAR'):
computeFIPAR(obs.NDVI,p,f.get('GE'),f.get('rt_soil_ndvi'),obs.EVI2,f.get('GCC'),f.get('NGE'),obs.red,obs.nir);
var value=+limitFAPAR(baseFAPAR(satellite,raw));
if(isFinite(value))anchors.push({time:obs.millis,value:value});
}
});
if(!periods.length)return list;
if(!anchors.length)anchors=fallback;
if(!anchors.length)throw new Error('Local peaks require valid unweighted FAPAR.');
var first=anchors[0].time;
var last=anchors[anchors.length-1].time;
var relative=p.localPeakValleyMode==='RELATIVE';
var depth=relative?p.localPeakRelativeDepth:p.localPeakMinValleyDepth;
var ratios=localPeakDailyGreenness(anchors,first,last,p.localPeakSmoothingIterations,p.localPeakWindowDays,depth,relative);
periods.forEach(function(period){
var i=(Math.max(first,Math.min(last,period.time))-first)/day;
period.feature=period.feature.set({fgreen_for:ratios.forward[i],fgreen_bac:ratios.backward[i],local_peak_fapar_interpolated:ratios.interpolated[i],local_peak_fapar_smoothed:ratios.smoothed[i]});
});
list=modelEE.List(periods.map(function(period){return period.feature;}));
}
else if(localPeaks){
function peakPass(input,ratioKey){
var result=modelEE.Dictionary(input.iterate(function(item,previous){
var f=modelEE.Feature(item), state=modelEE.Dictionary(previous);
var value=f.getNumber('_local_peak_fapar'),count=modelEE.Number(state.get('count'));
var last=modelEE.Number(state.get('last')), earlier=modelEE.Number(state.get('earlier'));
var trough=count.gte(2).and(value.gt(last)).and(last.lt(earlier));
var reset=count.eq(0).or(trough);
var peak=modelEE.Number(modelEE.Algorithms.If(reset,value,modelEE.Number(state.get('peak')).max(value)));
return modelEE.Dictionary({count:count.add(1),last:value,earlier:last,peak:peak,
rows:modelEE.List(state.get('rows')).add(f.set(ratioKey,absorptionInterceptionRatio(value,peak)))});
},modelEE.Dictionary({count:0,last:0,earlier:0,peak:0,rows:modelEE.List([])})));
return modelEE.List(result.get('rows'));
}
var prepared=list.map(function(item){
var f=modelEE.Feature(item);
return f.set('_local_peak_fapar',limitFAPAR(baseFAPAR(f,f.getNumber('FIPAR'))));
});
list=peakPass(peakPass(prepared,'fgreen_for').reverse(),'fgreen_bac').reverse();
}
if(fullSeason){
var observed=modelEE.FeatureCollection(list.map(function(item){
var f=modelEE.Feature(item);
var year=modelYearNumber(modelEE.Date(f.get('period_end_millis')).advance(-1,'second'),latitudeOf(f));
return modelEE.Feature(null,{year:year,unweighted_FAPAR:limitFAPAR(baseFAPAR(f,f.getNumber('FIPAR')))});
}));
var years=observed.aggregate_array('year').distinct();
peaks=modelEE.Dictionary.fromLists(years.map(function(year){return modelEE.Number(year).format('%04d');}),
years.map(function(year){return observed.filter(modelEE.Filter.eq('year',year)).aggregate_max('unweighted_FAPAR');}));
}
var result=modelEE.Dictionary(list.iterate(function(item,prev){
var f=modelEE.Feature(item), state=modelEE.Dictionary(prev), raw=f.getNumber('FIPAR');
var latitude=latitudeOf(f), base=baseFAPAR(f,raw);
var unweightedFAPAR = limitFAPAR(base);
var season=seasonalFAPARState(unweightedFAPAR,latitude,f.getNumber('period_end_millis'),state);
if(fullSeason){
var peak=modelEE.Number(peaks.get(modelEE.Number(season.get('FAPAR_season')).format('%04d')));
season=season.set('FAPARmax',peak).set('seasonal_ratio',absorptionInterceptionRatio(unweightedFAPAR,peak));
}
var ratio = localPeaks ? f.getNumber('fgreen_for').multiply(f.getNumber('fgreen_bac')) :
p.fgreenSource === 'FAPAR_OVER_FIPAR' ? absorptionInterceptionRatio(unweightedFAPAR, raw) :
canopyGreennessReference(season.get('seasonal_ratio'), f.get('GCC_prime'), p);
if(localPeaks)season=season.set('seasonal_ratio',ratio);
var greenFAPAR = canopyGreenness(ratio, p.fgreen_exp_fapar);
var greenFIPAR = canopyGreenness(ratio, p.fgreen_exp_fipar);
f = f.set(season).set({fgreen_fapar: greenFAPAR, fgreen_fipar: greenFIPAR, fgreen_reference: ratio});
if (seasonalFAPAR) f = f.set('FAPAR_seasonal_base', base.multiply(greenFAPAR));
if (directFAPAR) f = f.set('FAPAR_seasonal_base', directFIPARFAPAR(raw,p).multiply(greenFAPAR));
return season.set('step',1).set('rows',modelEE.List(state.get('rows')).add(applyFIPARConstraint(f,p)));
},modelEE.Dictionary({step:0,rows:modelEE.List([])})));
return modelEE.List(result.get('rows'));
}
function applyFIPARConstraint(f, p, intercepted) {
var rawFIPAR = f.getNumber('FIPAR');
var year=modelYearNumber(f.get('millis'),f.get('latitude')).format('%04d');
var multiplier=p.annualFAPARMultipliers?modelEE.Number(modelEE.Dictionary(p.annualFAPARMultipliers).get(year,1)):p.faparAnnualMultiplier;
var candidate=intercepted===undefined?rawFIPAR:intercepted;
f=f.set({FIPAR_NDVI:rawFIPAR,FIPAR_before_constraint:candidate});
var fapar=limitFAPAR(greennessWeightedFAPAR(f,p),multiplier);
var fipar = p.useSharedFPAR ? fapar : candidate.max(fapar);
var emSurface = fipar.multiply(p.em_v).add(modelEE.Number(1).subtract(fipar).multiply(p.em_nv));
var kelvin = f.getNumber('Tdaily').add(273.15);
var emAir = modelEE.Number(10).multiply(f.getNumber('ea')).divide(kelvin).pow(1 / 7).multiply(1.31);
var rnDaily = modelEE.Number(1).subtract(f.getNumber('albedo')).multiply(f.getNumber('SWRdaily'))
.add(kelvin.pow(4).multiply(p.sb).multiply(emAir.subtract(emSurface)));
var rnDay = griddedDaytimeRn(f.getNumber('SWRdaily'), f.getNumber('daylength'),
f.getNumber('Tday'), f.getNumber('ea'), f.getNumber('albedo'), emSurface, p, f.get('period_seconds'), f.get('daylight_seconds'));
var keepEnergy=modelEE.Algorithms.If(modelEE.Algorithms.IsEqual(f.get('rn_method'),'ISOTHERMAL'),fipar.eq(rawFIPAR),true);
return f.set({FIPAR_NDVI: rawFIPAR, FIPAR: fipar,
Rndaily: modelEE.Algorithms.If(keepEnergy, f.get('Rndaily'), rnDaily),
Rnday: modelEE.Algorithms.If(keepEnergy, f.get('Rnday'), rnDay)});
}
function addAnnualNDVIOffset(forcing, p) {
var observed = forcing.filter(modelEE.Filter.notNull(['NDVI'])).map(function(f) {
var latitude = modelEE.Number(modelEE.Algorithms.If(f.propertyNames().contains('latitude'), f.get('latitude'),
f.geometry().centroid(1).coordinates().get(1)));
var year = modelYearNumber(modelEE.Date(f.get('period_end_millis')).advance(-1,'second'), latitude);
if (p.faparMethod !== 'FGE_ANNUAL_NDVI' && p.faparMethod !== 'NDVI_BLEND_ANNUAL_FGE') return f.set('_fge_model_year', year);
var ge = f.get('GE');
var missingGE = modelEE.Algorithms.IsEqual(ge, null);
var fge = signedGreenExcessMultiplier(modelEE.Algorithms.If(missingGE, 0, ge), p);
return f.set({_fge_model_year: year,
_fge_for_annual_max: p.fge_exp === 0 ? fge : modelEE.Algorithms.If(missingGE, null, fge)});
});
var years = observed.aggregate_array('_fge_model_year').distinct();
var keys = years.map(function(year) { return modelEE.Number(year).format('%04d'); });
var maxima = modelEE.Dictionary.fromLists(keys, years.map(function(year) {
return observed.filter(modelEE.Filter.eq('_fge_model_year',year)).aggregate_max('NDVI');
}));
if (p.faparMethod === 'GCC_PRIME_ANNUAL_NDVI') {
return observed.map(function(f) {
var key = modelEE.Number(f.get('_fge_model_year')).format('%04d');
return f.set({NDVI_max_year:maxima.get(key), GCC_prime_max_year:1});
});
}
if (p.faparMethod === 'NGE_ANNUAL_NDVI') {
var ngeMaxima = modelEE.Dictionary.fromLists(keys, years.map(function(year) {
return observed.filter(modelEE.Filter.eq('_fge_model_year',year)).aggregate_max('NGE');
}));
return observed.map(function(f) {
var key = modelEE.Number(f.get('_fge_model_year')).format('%04d');
return f.set({NDVI_max_year:maxima.get(key), NGE_max_year:ngeMaxima.get(key)});
});
}
var fgeMaxima = modelEE.Dictionary.fromLists(keys, years.map(function(year) {
return observed.filter(modelEE.Filter.eq('_fge_model_year',year)).aggregate_max('_fge_for_annual_max');
}));
return observed.map(function(f) {
var ndviMax = modelEE.Number(maxima.get(modelEE.Number(f.get('_fge_model_year')).format('%04d')));
var fgeMaxValue = fgeMaxima.get(modelEE.Number(f.get('_fge_model_year')).format('%04d'));
var fgeMax = modelEE.Number(modelEE.Algorithms.If(modelEE.Algorithms.IsEqual(fgeMaxValue, null), 0, fgeMaxValue));
return f.set({NDVI_max_year:ndviMax, fge_max_year:fgeMaxValue,
b_fge:ndviMax.max(0).pow(p.color_exp_fapar).subtract(fgeMax)});
});
}
var modelEE=ee;
function browserPhysiology(rows,params,latitude,localPeakObservations) {
var geometry={centroid:function(){return {coordinates:function(){return list([0,latitude]);}};}};
function value(x){return x instanceof Num?x.n:x;}
function truth(x){return !!value(x);}
function Num(x){this.n=x==null?NaN:Number(x);}
Num.prototype.valueOf=function(){return this.n;};
Num.prototype.toString=function(){return String(this.n);};
Num.prototype.format=function(){return ('0000'+this.n).slice(-4);};
function num(x){return new Num(x);}
var operations={
add:function(a,b){return a+b;},subtract:function(a,b){return a-b;},multiply:function(a,b){return a*b;},
divide:function(a,b){return a/b;},pow:Math.pow,min:Math.min,max:Math.max,atan2:Math.atan2,
gt:function(a,b){return a>b;},gte:function(a,b){return a>=b;},lt:function(a,b){return a<b;},
lte:function(a,b){return a<=b;},eq:function(a,b){return a===b;},neq:function(a,b){return a!==b;},
and:function(a,b){return !!(a&&b);},or:function(a,b){return !!(a||b);}
};
Object.keys(operations).forEach(function(k){Num.prototype[k]=function(x){return num(operations[k](this.n,Number(x)));};});
'abs exp log sqrt floor round sin cos tan acos asin atan'.split(' ').forEach(function(k){
Num.prototype[k]=function(){return num(Math[k](this.n));};
});
Num.prototype.not=function(){return num(!this.n);};
Num.prototype.clamp=function(a,b){return this.max(a).min(b);};
function list(xs){
if(xs&&xs.items)return xs;
var items=xs||[];
return {items:items,get:function(i){return items[Number(i)];},size:function(){return num(items.length);},
map:function(f){return list(items.map(f));},reverse:function(){return list(items.slice().reverse());},slice:function(a,b){return list(items.slice(Number(a),Number(b)));},
contains:function(x){return items.map(value).indexOf(value(x))>=0;},
add:function(x){items.push(x);return this;},
distinct:function(){var seen={};return list(items.filter(function(x){var key=String(x);if(seen[key])return false;seen[key]=true;return true;}));},
iterate:function(f,seed){return items.reduce(function(state,x){return f(x,state);},seed);}
};
}
list.sequence=function(a,b){var xs=[];for(var i=Number(a);i<=Number(b);i++)xs.push(num(i));return list(xs);};
function dict(x){
if(x&&x.props)return x;
var props=x||{};
return {props:props,get:function(k,fallback){return props[k]==null?(fallback===undefined?null:fallback):props[k];},
contains:function(k){return props[k]!=null;},size:function(){return num(Object.keys(props).filter(function(k){return props[k]!=null;}).length);},
set:function(k,v){var next=mergeParams(props,{});next[k]=v;return dict(next);},
combine:function(other,overwrite){
var a=props,b=dict(other).props;
var next={};
function copy(obj){Object.keys(obj).forEach(function(k){if(obj[k]!=null)next[k]=obj[k];});}
if(overwrite===false){copy(b);copy(a);}else{copy(a);copy(b);}
return dict(next);
}};
}
dict.fromLists=function(keys,values){var props={};keys.items.forEach(function(k,i){props[k]=values.items[i];});return dict(props);};
function feature(geom,x){
if(geom&&geom.getNumber)return geom;
var props=dict(x).props;
return {get:function(k){return props[k]==null?null:props[k];},getNumber:function(k){return num(this.get(k));},
getString:function(k){return String(this.get(k));},geometry:function(){return geom||geometry;},
propertyNames:function(){return list(Object.keys(props));},
set:function(k,v){return feature(geom,typeof k==='string'?dict(props).set(k,v):dict(props).combine(k));},
toDictionary:function(keys){var picked={};(keys||Object.keys(props)).forEach(function(k){if(props[k]!=null)picked[k]=props[k];});return dict(picked);}
};
}
function collection(xs){
var items=list(xs).items;
function values(k){return items.map(function(f){return f.get(k);}).filter(function(v){return v!=null;});}
return {
map:function(f){return collection(items.map(f));},filter:function(f){return collection(items.filter(f));},
merge:function(other){return collection(items.concat(other.toList().items));},
sort:function(k){return collection(items.slice().sort(function(a,b){return Number(a.get(k))-Number(b.get(k));}));},
toList:function(){return list(items);},size:function(){return num(items.length);},
aggregate_array:function(k){return list(values(k));},
aggregate_max:function(k){var xs=values(k);return xs.length?num(Math.max.apply(null,xs)):null;},
aggregate_sum:function(k){return num(values(k).reduce(function(a,b){return a+Number(b);},0));},
reduceColumns:function(reducer,keys){
var points=items.map(function(f){return keys.map(function(k){return f.get(k);});})
.filter(function(pair){return pair.every(function(x){return x!=null&&isFinite(Number(x));});});
var n=points.length;
if(!n)return dict({});
var x=0,y=0,xx=0,xy=0;
points.forEach(function(pair){x+=Number(pair[0])/n;y+=Number(pair[1])/n;});
points.forEach(function(pair){var dx=pair[0]-x;xx+=dx*dx;xy+=dx*(pair[1]-y);});
if(!xx)return dict({});
var slope=xy/xx;
return dict({scale:slope,offset:y-slope*x});
}
};
}
function date(x){
if(x&&x.timestamp!==undefined)return x;
var timestamp=typeof x==='string'?Date.parse(x):Number(x), d=new Date(timestamp);
return {timestamp:timestamp,get:function(k){return num(k==='year'?d.getUTCFullYear():d.getUTCMonth()+1);},
advance:function(n,unit){if(unit!=='second')throw Error('Unexpected physiology date unit '+unit);return date(timestamp+Number(n)*1000);},
format:function(){return d.toISOString().slice(0,10);},valueOf:function(){return timestamp;}};
}
function filter(f){f.not=function(){return filter(function(row){return !f(row);});};return f;}
var scalar={Number:num,Feature:feature,FeatureCollection:collection,List:list,Dictionary:dict,Date:date,
Algorithms:{If:function(test,a,b){return truth(test)?a:b;},IsEqual:function(a,b){return value(a)===value(b);}},
Reducer:{linearFit:function(){return 'linearFit';}},Filter:{
notNull:function(keys){return filter(function(f){return keys.every(function(k){return f.get(k)!=null;});});}
}};
Object.keys({eq:1,neq:1,lt:1,lte:1,gt:1,gte:1}).forEach(function(k){
scalar.Filter[k]=function(key,x){return filter(function(f){
var a=f.get(key);return k==='neq'&&a==null?false:a!=null&&operations[k](+a,+x);
});};
});
var server=modelEE;
try {
scalar.localPeakObservations=localPeakObservations;
modelEE=scalar;
var input=collection(rows.map(function(row){return feature(geometry,row);}));
var baseline=runACCLIM(input,mergeParams(params,{deferBuckets:true}));
var fit=null;
if(params.faparMethod==='EVI2'&&params.fitEVI2){
fit=fitEVI2FAPAR(baseline.filter(scalar.Filter.notNull(['PredGPPmean'])),params);
if(params.fitEVI2maxFixed)fit=fixedUpperEVI2Fit(fit);
Object.keys(fit).forEach(function(k){fit[k]=value(fit[k]);});
}
return {fit:fit,rows:baseline.toList().items.map(function(f){
var out={}, props=f.toDictionary().props;
Object.keys(props).forEach(function(k){var x=value(props[k]);out[k]=typeof x==='number'&&!isFinite(x)?null:x;});
return out;
})};
} finally {modelEE=server;}
}
function runACCLIM(forcingFC, params) {
var p = mergeGreennessParams(params);
validateWDRVI(p);
if(p.fiparMethod==='EVI2_FIXED_POWER'&&
(!carbonFinite(p.EVI2min)||!carbonFinite(p.EVI2max)||p.EVI2max<=p.EVI2min||!carbonFinite(p.EVI2exp)||p.EVI2exp<0))
throw new Error('Scaled EVI2 FIPAR requires finite bounds with EVI2max > EVI2min and a nonnegative EVI2exp.');
if (!carbonFinite(p.color_exp_fapar) || p.color_exp_fapar < 0) {
throw new Error('color_exp_fapar must be finite and nonnegative.');
}
if(typeof p.fexp!=='number'||!isFinite(p.fexp)||p.fexp<0)throw new Error('fexp must be finite and nonnegative.');
if(typeof p.fge_exp!=='number'||!isFinite(p.fge_exp)||p.fge_exp<0)throw new Error('fge_exp must be finite and nonnegative.');
if (usesDedicatedFIPARNDVIBounds(p.fiparMethod) &&
(!carbonFinite(p.ndvi_min_fipar) || !carbonFinite(p.ndvi_max_fipar) || p.ndvi_max_fipar <= p.ndvi_min_fipar ||
(p.fiparExponentMode !== 'ONE_PLUS_NDVI' && (!carbonFinite(p.ndvi_exp_fipar) || p.ndvi_exp_fipar < 0)))) {
throw new Error('Scaled NDVI FIPAR requires finite bounds with ndvi_max_fipar > ndvi_min_fipar and a nonnegative exponent.');
}
if ((p.faparMethod === 'NDVI' || p.faparMethod === 'FIPAR_SEASONAL' || p.faparMethod === 'KNDVI_NDVI_BLEND' || p.faparMethod === 'KNDVI_NDVI_MEAN') &&
(!carbonFinite(p.ndvi_min_fapar) || !carbonFinite(p.ndvi_max_fapar) || p.ndvi_max_fapar <= p.ndvi_min_fapar ||
!carbonFinite(p.ndvi_exp_fapar) || p.ndvi_exp_fapar < 0)) {
throw new Error('Scaled NDVI FAPAR requires finite bounds with ndvi_max_fapar > ndvi_min_fapar and a nonnegative exponent.');
}
forcingFC=forcingFC.map(withPeriodTiming);
if((p.faparMethod==='FGE' || p.faparMethod==='FGE_ANNUAL_NDVI' || p.faparMethod==='NDVI_BLEND_ANNUAL_FGE' || p.faparMethod==='GE_NDVI_MIN' || p.faparMethod==='NDVI_BLEND' || usesGEForFIPAR(p)) && p.fge_exp>0)forcingFC=forcingFC.map(function(f){
var hasGE=f.toDictionary(['GE']).size().gt(0);
return f.set({model_valid:modelEE.Algorithms.If(hasGE,f.get('model_valid'),0),GE_missing_for_GPP:hasGE.not()});
});
if ((needsKNDVISigma(p.faparMethod)||usesFixedKNDVIFIPAR(p.fiparMethod)) && !(typeof p.kndvi_sigma==='number' && isFinite(p.kndvi_sigma) && p.kndvi_sigma>0))
throw new Error('kNDVI sigma must be finite and positive.');
if(p.faparMethod==='SIMPLE_RATIO'&&(!carbonFinite(p.mSR)||p.mSR<0))throw new Error('mSR must be finite and nonnegative.');
if(p.faparMethod==='EVI2_KNDVI_FIT'&&(!carbonFinite(p.m_abs_kNDVI)||!carbonFinite(p.b_abs_kNDVI)))
throw new Error('EVI2 fitted to kNDVI requires fitted slope and intercept.');
if(p.faparMethod==='NDVI_KNDVI_FIT'&&(!carbonFinite(p.m_abs_kNDVI_2)||!carbonFinite(p.b_abs_kNDVI_2)))
throw new Error('NDVI fitted to kNDVI requires fitted slope and intercept.');
var bands = {WDRVI:['red','nir'], NDVI_KNDVI_FIT:['red','nir'], EVI2_KNDVI_FIT:['red','nir'], SIMPLE_RATIO:['red','nir'], NIRV:['nir'], NDVI_RED_EXP:['red'], KNDVI:['red','nir'], KNDVI_NDVI_BLEND:['red','nir'], KNDVI_NDVI_MEAN:['red','nir'], GCC_PRIME_ANNUAL_NDVI:['GCC_prime'], NGE_ANNUAL_NDVI:['NGE']}[p.faparMethod];
if (bands) forcingFC = forcingFC.map(function(f) {
var available = f.toDictionary(bands).size().eq(bands.length);
if(p.faparMethod==='SIMPLE_RATIO')available=available.and(f.getNumber('red').gt(0));
return f.set('model_valid', modelEE.Algorithms.If(available, f.get('model_valid'), 0));
});
var missingForcing = forcingFC.filter(modelEE.Filter.eq('model_valid',0));
if (['FGE_ANNUAL_NDVI','GCC_PRIME_ANNUAL_NDVI','NGE_ANNUAL_NDVI','NDVI_BLEND_ANNUAL_FGE'].indexOf(p.faparMethod)>=0)
forcingFC = addAnnualNDVIOffset(forcingFC, p);
if (p.faparMethod === 'NGE_ANNUAL_NDVI') {
var hasPositiveNGE = modelEE.Filter.gt('NGE_max_year',0);
var invalidNGEYear = forcingFC.filter(modelEE.Filter.neq('model_valid',0))
.filter(hasPositiveNGE.not()).map(function(f) { return f.set('model_valid',0); });
missingForcing = missingForcing.merge(invalidNGEYear);
forcingFC = forcingFC.filter(hasPositiveNGE);
}
if (bands) forcingFC = forcingFC.filter(modelEE.Filter.notNull(bands));
if(p.faparMethod==='SIMPLE_RATIO')forcingFC=forcingFC.filter(modelEE.Filter.gt('red',0));
forcingFC = forcingFC.filter(modelEE.Filter.notNull(['Tmin','Tmax','SWRdaily','ea','NDVI','EVI2','Rnday']));
if((p.faparMethod==='FGE' || p.faparMethod==='FGE_ANNUAL_NDVI' || p.faparMethod==='NDVI_BLEND_ANNUAL_FGE' || p.faparMethod==='GE_NDVI_MIN' || p.faparMethod==='NDVI_BLEND' || usesGEForFIPAR(p)) && p.fge_exp>0)forcingFC=forcingFC.filter(modelEE.Filter.notNull(['GE']));
if(p.faparMethod==='FIPAR_ANNUAL_GE')forcingFC=forcingFC.filter(modelEE.Filter.notNull(['FAPAR_GEprime']));
if (p.faparMethod !== 'FIPAR_SEASONAL' && p.faparMethod !== 'FIPAR_ANNUAL_GE' && p.faparMethod !== 'NDVI' && p.faparMethod !== 'EVI2' && p.faparMethod !== 'FIPAR' && p.faparMethod !== 'FGE' && p.faparMethod !== 'FGE_ANNUAL_NDVI' && p.faparMethod !== 'NDVI_BLEND_ANNUAL_FGE' && p.faparMethod !== 'GCC_PRIME_ANNUAL_NDVI' && p.faparMethod !== 'NGE_ANNUAL_NDVI' && p.faparMethod !== 'NDVI_BLEND' && p.faparMethod !== 'GE_NDVI_MIN' && p.faparMethod !== 'NDVI_GE_OFFSET' && p.faparMethod !== 'NIRV' && p.faparMethod !== 'KNDVI_NDVI_SIGMA' && p.faparMethod !== 'EVI2_KNDVI_FIT' && p.faparMethod !== 'NDVI_KNDVI_FIT' && p.faparMethod !== 'SIMPLE_RATIO' && p.faparMethod !== 'WDRVI' && p.faparMethod !== 'NDVI_RED_EXP' && p.faparMethod !== 'PROSAIL' && !usesFixedKNDVISigma(p.faparMethod) && !sampledKNDVI(p.faparMethod) && !rtAbsorptionMethod(p.faparMethod)) throw new Error('Unknown FAPAR method.');
if (p.faparMethod === 'EVI2' && p.fitEVI2 && !p.faparFit) p.faparFit = fitEVI2FAPAR(forcingFC, p);
if (p.faparMethod === 'EVI2' && p.fitEVI2 && p.fitEVI2maxFixed) p.faparFit = fixedUpperEVI2Fit(p.faparFit);
if (p.faparMethod === 'EVI2' && !p.fitEVI2 &&
(!isFinite(p.EVI2max) || (!p.useRTSoilEVI2min && (!isFinite(p.EVI2min) || p.EVI2max <= p.EVI2min)))) {
throw new Error('Fixed EVI2 bounds must be finite with EVI2max > EVI2min.');
}
['fDgpp_exp','fDtrans_exp','fgreen_exp_fapar','fgreen_exp_fipar'].forEach(function(key) {
if (typeof p[key] !== 'number' || !isFinite(p[key]) || p[key] < 0) throw new Error(key + ' must be finite and nonnegative.');
});
if (typeof p.k !== 'number' || !isFinite(p.k) || p.k <= 0) throw new Error('k must be a positive finite number.');
if (typeof p.tc_sm !== 'number' || !isFinite(p.tc_sm) || p.tc_sm <= 0) throw new Error('tc_sm must be positive and finite.');
if(p.faparMethod==='FIPAR_SEASONAL' && !(p.fabs>=0 && p.fabs<=1))throw new Error('For the canopy greenness method, fabs must be between 0 and 1.');
if(p.useSharedFPAR && (p.faparMethod==='FIPAR_SEASONAL'||p.fiparMethod==='NDVI_SEASONAL'))throw new Error('Canopy greenness methods require separate FAPAR and FIPAR.');
if(!seasonalCapture(p))forcingFC=forcingFC.map(function(f) { return applyFIPARConstraint(f, p); });
var ordered = forcingFC.sort('millis').toList(forcingFC.size().max(1));
var forcingList = modelEE.List.sequence(0,ordered.size().subtract(1)).slice(0,ordered.size()).map(function(i) {
i=modelEE.Number(i);var f=modelEE.Feature(ordered.get(i));
var previous=modelEE.Feature(ordered.get(i.subtract(1).max(0)));
var elapsed=modelEE.Number(modelEE.Algorithms.If(i.eq(0),f.get('period_seconds'),
f.getNumber('period_end_millis').subtract(previous.getNumber('period_end_millis')).divide(1000)));
return f.set({dt:elapsed.divide(86400),elapsed_seconds:elapsed});
});
if(seasonalCapture(p))forcingList=seasonalCaptureForcing(forcingList,p);
var initial = computeInitialState(forcingList, p);
var finalState = modelEE.Dictionary(modelEE.Algorithms.If(forcingList.size().gt(0), forcingList.iterate(function(curr, prev) {
return acclimStep(curr, prev, p);
}, initial), modelEE.Dictionary({history:modelEE.List([])})));
var baseline = modelEE.FeatureCollection(modelEE.List(finalState.get('history'))).merge(missingForcing).sort('millis');
if (p.deferBuckets) return baseline;
return finishACCLIM(baseline,p);
}
var missingFluxFields=['date','millis','period_days','daylength','period_seconds','daylight_seconds','period_start_millis','period_end_millis','period_end_exclusive','elapsed_seconds','model_cadence','model_valid','weather_source',
'weather_missing_pct','weather_dataset','weather_scale_m','weather_source_missing_pct','weather_gapfill_provenance',
'weather_source_cadence','weather_temporally_allocated_pct','weather_temporal_method','weather_missing_day_pct',
'precipitation_missing_pct','satellite_source','satellite_scale_m','satellite_missing_pct','satellite_unavailable_pct','satellite_unobserved_pct','satellite_valid_days','satellite_aggregation','satellite_status',
'satellite_date_basis','satellite_gap_days','satellite_left_date','satellite_right_date','satellite_max_gap_days',
'Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','NDVI','EVI2','red','nir','GE','GE_available_pct',
'FAPAR_leaf','FAPAR_chl','rt_diffuse_par_fraction','rt_abs_observed_days','rt_abs_interpolated_days','rt_abs_missing_pct','rt_fipar_daylight','rt_fcover','rt_observed_days','rt_interpolated_days','rt_missing_pct','precip','precip_units','fSM_mean','fSM_et_mean'];
function finalFluxDiagnostics(f,p,ee) {
f = f.set('FAPAR_method_requested', p.faparMethod);
if (p.faparMethod === 'EVI2' && !p.fitEVI2) {
f = f.set({FAPAR_method: 'EVI2', FAPAR_fit_status: p.useRTSoilEVI2min ? 'PROSAIL soil minimum by period' : 'fixed bounds',
FAPAR_EVI2min: p.useRTSoilEVI2min ? f.get('rt_soil_evi2') : p.EVI2min, FAPAR_EVI2max: p.EVI2max,
FAPAR_EVI2exp_used: p.powerFixedEVI2 ? p.EVI2exp : 1});
} else if (p.faparMethod === 'EVI2') {
f = f.set({FAPAR_method: ee.Algorithms.If(p.faparFit.valid, 'EVI2', 'NDVI'),
FAPAR_fit_status: ee.Algorithms.If(p.faparFit.valid, p.fitEVI2maxFixed ? 'fitted minimum; fixed maximum 0.6' : 'fitted', 'NDVI fallback: invalid fit or endpoint range'),
FAPAR_fit_target: 'FIPAR',
FAPAR_fit_n: p.faparFit.count,
FAPAR_fit_a: p.faparFit.a, FAPAR_fit_b: p.faparFit.b,
FAPAR_EVI2min: ee.Algorithms.If(p.faparFit.valid, p.faparFit.min, null),
FAPAR_EVI2max: ee.Algorithms.If(p.faparFit.valid, p.faparFit.max, null)});
} else if(p.faparMethod==='NDVI_KNDVI_FIT') {
f=f.set({FAPAR_method:p.faparMethod,FAPAR_fit_status:'fitted',FAPAR_fit_target:'kNDVI (fixed sigma)',
FAPAR_fit_n:p.kndviNDVIFitCount,FAPAR_fit_a:p.b_abs_kNDVI_2,FAPAR_fit_b:p.m_abs_kNDVI_2});
} else if(p.faparMethod==='EVI2_KNDVI_FIT') {
f=f.set({FAPAR_method:p.faparMethod,FAPAR_fit_status:'fitted',FAPAR_fit_target:'kNDVI (fixed sigma)',
FAPAR_fit_n:p.kndviEVI2FitCount,FAPAR_fit_a:p.b_abs_kNDVI,FAPAR_fit_b:p.m_abs_kNDVI});
} else { f = f.set({FAPAR_method: p.faparMethod, FAPAR_fit_status: 'not requested'}); }
f = addPotentialFluxDiagnostics(f, p, ee);
f = addTemperatureDiagnostics(f, p, ee);
var periodFactor=f.getNumber('daylight_seconds').divide(2450000);
var factor=periodFactor.multiply(86400).divide(f.getNumber('period_seconds'));
var transpirationMol = f.getNumber('PredLEcday_mean').divide(2450000 * 0.018);
var netCarbonMmol = f.getNumber('PredGPPmean').multiply(0.9).divide(1000);
var validWUE = transpirationMol.gt(0).and(netCarbonMmol.gte(0));
var wue = ee.Algorithms.If(validWUE, netCarbonMmol.divide(
ee.Number(ee.Algorithms.If(validWUE, transpirationMol, 1))), null);
return f.set({
Tair: f.get('Tdaily'), Tair_F: f.getNumber('Tdaily').multiply(1.8).add(32),
VPD_kPa: f.get('VPDday_mean'), WUE: wue,
transpiration_mol_m2_s: transpirationMol, WUE_units: 'mmol CO2/mol H2O',
ET_period_mm:f.getNumber('PredLEday_mean').multiply(periodFactor),
T_period_mm:f.getNumber('PredLEcday_mean').multiply(periodFactor),
E_period_mm:f.getNumber('PredLEsday_mean').multiply(periodFactor),
I_period_mm:f.getNumber('PredLEiday_mean').multiply(periodFactor),
ET_mm_day: f.getNumber('PredLEday_mean').multiply(factor),
T_mm_day: f.getNumber('PredLEcday_mean').multiply(factor),
E_mm_day: f.getNumber('PredLEsday_mean').multiply(factor),
I_mm_day: f.getNumber('PredLEiday_mean').multiply(factor)
});
}
function finishFluxRows(rows,params) {
function number(value) {
return {
valueOf:function(){return value;},
add:function(other){return number(value+Number(other));},
subtract:function(other){return number(value-Number(other));},
multiply:function(other){return number(value*Number(other));},
divide:function(other){return number(value/Number(other));},
gt:function(other){return number(value>Number(other)?1:0);},
gte:function(other){return number(value>=Number(other)?1:0);},
and:function(other){return number(value&&Number(other)?1:0);},
neq:function(other){return value!==Number(other);}
};
}
var scalar={Number:function(value){return number(Number(value));},Algorithms:{
If:function(test,yes,no){return Number(test)?yes:no;},
IsEqual:function(a,b){return a===b;}
}};
var p=mergeParams(ACCLIM_PARAMS,params);
return rows.map(function(input){
var row=mergeParams(input,{});
if(!carbonFinite(row.PredGPPmean)){
if(Number(row.model_valid)!==0)return null;
Object.keys(row).forEach(function(key){
if(missingFluxFields.indexOf(key)<0&&!/^(SM|bucket_)/.test(key))delete row[key];
});
return row;
}
var feature={
get:function(key){return row[key]==null?null:row[key];},
getNumber:function(key){return number(row[key]==null?NaN:Number(row[key]));},
set:function(key,value){
var fields=typeof key==='string'?{}:key;
if(typeof key==='string')fields[key]=value;
Object.keys(fields).forEach(function(name){
var item=fields[name];
row[name]=item!=null&&typeof item==='object'?Number(item):item;
if(typeof row[name]==='number'&&!isFinite(row[name]))row[name]=null;
});
return feature;
}
};
finalFluxDiagnostics(feature,p,scalar);
return row;
}).filter(function(row){return row!==null;});
}
function finishACCLIM(baseline, params) {
var p=mergeParams(ACCLIM_PARAMS,params||{});
if(p.faparMethod==='EVI2' && p.fitEVI2 && !p.faparFit) {
p.faparFit=fitEVI2FAPAR(baseline.filter(ee.Filter.notNull(['PredGPPmean'])),p);
if(p.fitEVI2maxFixed)p.faparFit=fixedUpperEVI2Fit(p.faparFit);
}
var nearSurface = p.fittedBuckets ? null : fitSoilBucket(baseline, p.soilBucket);
var bucketOutput = p.fittedBuckets || fitETBucket(nearSurface, p.etBucket);
var missingOutput = bucketOutput.filter(ee.Filter.eq('model_valid',0)).map(function(f) {
var keep=f.propertyNames().filter(ee.Filter.stringStartsWith('item','SM'))
.cat(f.propertyNames().filter(ee.Filter.stringStartsWith('item','bucket_')))
.cat(missingFluxFields);
return ee.Feature(f.geometry(),f.toDictionary(keep));
});
return bucketOutput.filter(ee.Filter.notNull(['PredGPPmean'])).map(function(f) {
return finalFluxDiagnostics(f,p,ee);
}).merge(missingOutput).sort('millis');
}
function mergeParams(base, overrides) {
var out = {};
Object.keys(base || {}).forEach(function(k) { out[k] = base[k]; });
Object.keys(overrides || {}).forEach(function(k) { out[k] = overrides[k]; });
return out;
}
function attachMonthlyLST(output, geom, start, end) {
var source = ee.ImageCollection('MODIS/061/MOD11A1');
var projection = ee.Image(source.first()).select('LST_Day_1km').projection();
var collection = source.filterDate(start, end).filterBounds(geom).map(function(img) {
var raw = img.select('LST_Day_1km');
var good = img.select('QC_Day').bitwiseAnd(3).eq(0).and(raw.gt(0));
return raw.multiply(0.02).subtract(273.15).updateMask(good).rename('LST')
.copyProperties(img, ['system:time_start']);
});
var area = geom.area(1);
var scale = ee.Number(ee.Algorithms.If(area.gt(0),
projection.nominalScale().min(area.sqrt().divide(20).max(1)), projection.nominalScale()));
return output.map(function(f) {
var month = ee.Date(f.getString('date'));
var images = collection.filterDate(month, month.advance(f.getNumber('period_days'), 'day'));
var empty = ee.Image.constant(0).rename('LST').updateMask(ee.Image.constant(0));
var safe = images.merge(ee.ImageCollection.fromImages([empty]));
var monthly = safe.mean().rename('LST').addBands(safe.count().rename('LST_valid_days'));
var values = monthly.reduceRegion({reducer: ee.Reducer.mean(), geometry: geom,
crs: projection, scale: scale, maxPixels: 1e8, tileScale: 4});
return f.set({LST: values.get('LST'), LST_valid_days: values.get('LST_valid_days'),
LST_image_count: images.size(), LST_units: 'degrees C', LST_source: 'MODIS/061/MOD11A1 LST_Day_1km',
LST_sampling: 'Selected-period mean of good-quality daily daytime LST; valid days averaged over AOI'});
});
}
function attachMonthlyAquaLST(output, geom, start, end) {
var source = ee.ImageCollection('MODIS/061/MYD11A1');
var projection = ee.Image(source.first()).select('LST_Day_1km').projection();
var collection = source.filterDate(start, end).filterBounds(geom).map(function(img) {
var raw = img.select('LST_Day_1km');
var good = img.select('QC_Day').bitwiseAnd(3).eq(0).and(raw.gt(0));
return raw.multiply(0.02).subtract(273.15).updateMask(good).rename('Aqua_LST')
.copyProperties(img, ['system:time_start']);
});
var area = geom.area(1);
var scale = ee.Number(ee.Algorithms.If(area.gt(0),
projection.nominalScale().min(area.sqrt().divide(20).max(1)), projection.nominalScale()));
return output.map(function(f) {
var month = ee.Date(f.getString('date'));
var images = collection.filterDate(month, month.advance(f.getNumber('period_days'), 'day'));
var empty = ee.Image.constant(0).rename('Aqua_LST').updateMask(ee.Image.constant(0));
var safe = images.merge(ee.ImageCollection.fromImages([empty]));
var monthly = safe.mean().rename('Aqua_LST').addBands(safe.count().rename('Aqua_LST_valid_days'));
var values = monthly.reduceRegion({reducer: ee.Reducer.mean(), geometry: geom,
crs: projection, scale: scale, maxPixels: 1e8, tileScale: 4});
return f.set({Aqua_LST: values.get('Aqua_LST'), Aqua_LST_valid_days: values.get('Aqua_LST_valid_days'),
Aqua_LST_image_count: images.size(), Aqua_LST_units: 'degrees C', Aqua_LST_source: 'MODIS/061/MYD11A1 LST_Day_1km',
Aqua_LST_sampling: 'Selected-period mean of good-quality daily daytime LST; valid days averaged over AOI'});
});
}
function attachLandsatLST(output, geom, start, end) {
var scenes = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
.merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
.filterBounds(geom).filterDate(start, end).filter(ee.Filter.eq('PROCESSING_LEVEL', 'L2SP'));
var area = geom.area(1);
var samplingScale = ee.Number(ee.Algorithms.If(area.gt(0), area.sqrt().divide(20).max(1).min(30), 30));
var sampled = scenes.map(function(image) {
var clear = image.select('QA_PIXEL').bitwiseAnd(63).eq(0)
.and(image.select('QA_RADSAT').bitwiseAnd(1 << 11).eq(0));
var raw = image.select('ST_B10');
var lst = raw.multiply(0.00341802).add(149.0).subtract(273.15)
.updateMask(clear.and(raw.gt(0))).rename('Landsat_LST');
var mean = lst.reduceRegion({reducer: ee.Reducer.mean(), geometry: geom,
crs: raw.projection(), scale: samplingScale, maxPixels: 1e8, tileScale: 4}).get('Landsat_LST');
return image.set('_AOI_LST', mean);
});
return output.map(function(f) {
var month = ee.Date(f.getString('date'));
var candidates = sampled.filterDate(month, month.advance(1, 'month'));
var valid = candidates.filter(ee.Filter.notNull(['_AOI_LST']));
return f.set({Landsat_LST: ee.Algorithms.If(valid.size().gt(0), valid.aggregate_mean('_AOI_LST'), null),
Landsat_LST_scene_count: valid.size(), Landsat_LST_candidate_count: candidates.size(),
Landsat_LST_units: 'degrees C', Landsat_LST_source: 'Landsat 8/9 Collection 2 Tier 1 Level 2 ST_B10',
Landsat_LST_sampling: 'Monthly mean of quality-screened scene AOI means; 30 m grid, native thermal 100 m'});
});
}
function historicalVIWindow(start) {
var end=carbonDateMillis(start),d=new Date(end),year=d.getUTCFullYear()-10;
var first=Date.UTC(year,d.getUTCMonth(),d.getUTCDate());
if(new Date(first).getUTCMonth()!==d.getUTCMonth())first=Date.UTC(year,d.getUTCMonth()+1,0);
return {start:carbonDateString(first),end:carbonDateString(end-86400000),stop:end};
}
function historicalVIMinima(rows,start,params) {
var window=historicalVIWindow(start),first=carbonDateMillis(window.start),groups={};
rows.forEach(function(r){
if(!carbonFinite(r.millis)||r.millis<first||r.millis>=window.stop||!carbonFinite(r.red)||!carbonFinite(r.nir)||r.red<0||r.nir<0||r.red>1||r.nir>1||r.red+r.nir<=0)return;
var k=String(r.millis);if(!groups[k])groups[k]={millis:r.millis,red:0,nir:0,n:0};
groups[k].red+=r.red;groups[k].nir+=r.nir;groups[k].n++;
});
var values=Object.keys(groups).map(function(k){var g=groups[k],r=g.red/g.n,n=g.nir/g.n;
return {millis:g.millis,ndvi:(n-r)/(n+r),evi2:2.5*(n-r)/(n+2.4*r+1)};
}).sort(function(a,b){return a.millis-b.millis;});
if(values.length<3)throw new Error('Ten-year percentile baseline requires at least three valid historical observation dates. Choose a later start date or another satellite source.');
function p05(field){var v=values.map(function(r){return r[field];}).sort(function(a,b){return a-b;}),i=.05*(v.length-1),j=Math.floor(i);return v[j]+(v[Math.ceil(i)]-v[j])*(i-j);}
var ndvi=p05('ndvi'),evi2=p05('evi2');
if(ndvi>=params.ndvi_max_fapar)throw new Error('Historical NDVI fifth percentile must be below NDVImax.');
return {ndvi:ndvi,evi2:evi2,n:values.length,start:window.start,end:window.end,
first:carbonDateString(values[0].millis),last:carbonDateString(values[values.length-1].millis)};
}
function fetchHistoricalVIMinima(geom,start,key,params,request,done) {
var window=historicalVIWindow(start),cursor=carbonDateMillis(window.start)-32*86400000,all=[];
function batch(){
if(request!==UI._requestId)return;
try{
if(cursor>=window.stop){done(historicalVIMinima(all,start,params));return;}
var next=Math.min(cursor+90*86400000,window.stop),a=carbonDateString(cursor),b=carbonDateString(next-86400000);
setStatus('Sampling ten-year vegetation-index baseline: '+a+' to '+b+'...');
var fc=sampleSatellite(geom,a,b,key,true);
fc.toList(fc.size().max(1)).map(function(f){return ee.Feature(f).toDictionary();}).evaluate(function(rows,error){
if(request!==UI._requestId)return;
if(error){done(null,error);return;}all=all.concat(rows||[]);cursor=next;batch();
});
}catch(error){done(null,error.message);}
}
batch();
}
var recentInputBundles = [];
var sessionInputStore = {
get:function(key) {
for (var i=0;i<recentInputBundles.length;i++) {
if (recentInputBundles[i].key===key) return recentInputBundles[i].bundle;
}
return null;
},
put:function(key,bundle) {
recentInputBundles=recentInputBundles.filter(function(item){return item.key!==key;});
recentInputBundles.push({key:key,bundle:bundle});
if (recentInputBundles.length>5) recentInputBundles.shift();
}
};
var RT_LEAF = {"rho":[0.0625896963911335,0.06202388870234529,0.06153597796090371,0.0611113551360732,0.06074170463782174,0.06043424261372378,0.06017215571707808,0.059977556992232214,0.05979697518626102,0.05964384057629166,0.059464169266544895,0.05927388999524043,0.05902263173689722,0.058704407156019156,0.0582947065985025,0.05779627119596954,0.05720186413486978,0.056486668666981016,0.055700191351999474,0.054823037104860826,0.0539039530606307,0.052939127459364646,0.05195835094703228,0.05098354709222833,0.050022093976397446,0.04908603145425414,0.04820812132472298,0.04741468702119819,0.046678413192517317,0.04605843895493955,0.045495770730433725,0.0450274333622101,0.044588090683059654,0.04418506838154737,0.04376721723402183,0.04333428966211632,0.04286219621618144,0.04234431045504196,0.04178700870839548,0.04119506662037898,0.04058487682761451,0.03996103721911245,0.03936903516208812,0.03879441316205869,0.03828219121447477,0.03781826883843458,0.03739731733013242,0.03706794115372812,0.03677434100016923,0.0365523748634502,0.036352019518955815,0.4419675291509636,0.4419599918128174,0.4419492246041353,0.4419446486890788,0.4419398036991777,0.4419290374107764,0.4419258076199554,0.44188930365644075,0.44187450362504066,0.44187584904411686,0.4418693911024509,0.44186104985581254,0.4418562066865009,0.44185405419868634,0.4418470587487745,0.4418325303994726,0.44183010909481163,0.4417968352082262,0.44178231026565906,0.4417766619181345,0.4417734343516311,0.4417629450651276,0.44172644053182236,0.44171971806135313,0.44170546705682073,0.4416912169122524,0.44168234461510714,0.44167858071096294,0.4416764299355298,0.4416659451858067,0.44164417065451594,0.4416350313260488,0.4415971909466057,0.44157945413661015,0.4415670929053522,0.44155526972441816,0.04159378506408183,0.04163427663388071,0.04167421324607004,0.04171788304187814,0.04174618270290114,0.04179073447704395,0.041826648896204216,0.04187044227195488,0.0419121153308867,0.04193614764920659,0.04197378637928496,0.04200881950438531,0.04203525344614043,0.042047731313081795,0.042073603774751854,0.0420852762257605,0.042106657909383005,0.04212899788982792,0.04216541353899907,0.04218863833284687,0.042225034462374876,0.15268887990075136,0.15239922507156933,0.1521294176313603,0.15184306652461804,0.1515279066252393,0.15116642253378543,0.1507182475782843,0.15021137961381512,0.14953035109946836,0.1487529314799307,0.14781677419521486,0.14674897003203605,0.1455247693236163,0.14415573945568372,0.14266736751817222,0.14108127647060548,0.13933616118598566,0.13747222994253205,0.13546344963055879,0.13333800665334003,0.1310332508941515],"tau":[0.05123347951585097,0.05047239418041808,0.04982068247863875,0.04925834502642028,0.04877417065064444,0.048379512074061874,0.04805035937328354,0.047791716617632755,0.047581325467070314,0.04738300238943259,0.04717307437890459,0.046918871963291926,0.04660144932268637,0.046155153259127515,0.04559834130719383,0.0448775350656202,0.04400774917996745,0.04294839740895938,0.04177131197242107,0.04044317189869365,0.03903572105565749,0.03753988652519439,0.03599983729109728,0.03442150753587642,0.032870729055173964,0.03133942642446945,0.029883386312195195,0.028523205694879122,0.027270535590735886,0.026178183946982847,0.025202106871682027,0.02435724254834073,0.023584076739956262,0.02284194151139271,0.02209237926123047,0.02127781765690792,0.02040641058352095,0.019405150432256615,0.018337664668817293,0.017150498636146868,0.015927884114876778,0.014615042183395759,0.013333208337050333,0.012080620551148282,0.01089888123218498,0.009791511549737876,0.008783422568998339,0.00794053641526767,0.007198751321097137,0.006593586763541768,0.006067960860071246,0.47382915359944644,0.47382145608477455,0.4738104600509623,0.4738057868846835,0.47380083892254754,0.47378984380566,0.47378654536594406,0.47382203152133745,0.4738069158576984,0.4738082899707533,0.4738016942977375,0.4737931751471601,0.4737882286782981,0.47378603027945715,0.47377888561821857,0.4737640473660736,0.4737615744106243,0.47380037491039145,0.47378553909042825,0.47377976984527265,0.4737764731941909,0.4737657593817154,0.47380127725037435,0.47379441040229187,0.47377985331496747,0.473765297084547,0.4737562342040988,0.4737523894460736,0.47375019246832656,0.47373948248132675,0.47371724014424244,0.4737079044507195,0.47374207054686834,0.4737239513661494,0.4737113236313029,0.47369924553175496,0.0032973607153272745,0.0034997982839167097,0.003696997944042151,0.0038634667295318384,0.004021514362735787,0.00418625226492219,0.004361856806974282,0.004520461086458863,0.004671534837623741,0.004809294544054061,0.004946732457953509,0.005076053771947086,0.005181617581782665,0.0052848756429387305,0.005387728344487938,0.00548776434642319,0.0055778743228834995,0.005670021179487249,0.005797751080431665,0.005925116092285783,0.006051150607843319,0.15119895761447885,0.1510416998217938,0.15086667689792402,0.15071259384010052,0.15048798489711343,0.15025188325576883,0.14992122656779058,0.1494871816760271,0.14890186510916928,0.14817144084927336,0.14730528060780315,0.1462932399313808,0.14510742994044848,0.14375953397715524,0.1422765432591323,0.14068133537373162,0.13890517711572956,0.13699111913014786,0.13490883684774527,0.13268803419391176,0.1302568050541244],"lidf":[0.018624621096667782,0.01926721219784622,0.020582745805722245,0.02263420000333073,0.025521564202268546,0.02938720659490064,0.03441893557919243,0.04084070738727483,0.04886538547152547,0.0585532050175378,0.06949362034336437,0.08034136286927757,0.08874789320807291,0.09261736167203649,0.09196705668043492,0.0888580555091335,0.08560546372702504,0.0836734026343885]};
function rtDecodePAR(encoded) {
var alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';
var values = new Array(encoded.length / 3);
for (var i = 0; i < values.length; i++) {
var offset = 3 * i;
values[i] = alphabet.indexOf(encoded.charAt(offset)) * 4096 +
alphabet.indexOf(encoded.charAt(offset + 1)) * 64 + alphabet.indexOf(encoded.charAt(offset + 2));
}
return values;
}
var RT_PAR = {mu: [0.0001,0.01,0.025,0.05,0.075,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,1.0],
direct: rtDecodePAR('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'),
diffuse: rtDecodePAR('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')};
function rtAbsorptionMethod(method) {
return method === 'RT_CHL' || method === 'RT_LEAF' || rtAbsIndex(method)!==null;
}
function rtAbsorptionResponse(histogram, background) {
var mu = RT_PAR.mu, size = mu.length;
var values = [];
for (var i=0; i<2*size+2; i++) values.push(0);
var brightness = Math.max(0, Math.min(4, 10*background));
var lo = Math.floor(brightness), hi = Math.min(4, lo+1), fraction = brightness-lo;
var count=histogram.reduce(function(a,b){return a+b;},0);
histogram.forEach(function(n,lai) {
if (!n) return;
var weight=n/(count*100000);
for (var j=0;j<values.length;j++) {
var diffuse=j>=2*size;
var stride=diffuse?2:2*size, band=diffuse?j-2*size:j;
var table=diffuse?RT_PAR.diffuse:RT_PAR.direct;
var low=table[(lai*5+lo)*stride+band], high=table[(lai*5+hi)*stride+band];
values[j]+=weight*(low+(high-low)*fraction);
}
});
return values;
}
function rtSunCosines(latitude, millis) {
var day=1+(millis-Date.UTC(new Date(millis).getUTCFullYear(),0,1))/86400000;
var dec=.409*Math.sin(2*Math.PI*day/365-1.39), lat=latitude*Math.PI/180;
var a=Math.sin(lat)*Math.sin(dec), b=Math.cos(lat)*Math.cos(dec);
var sunset=Math.acos(Math.max(-1,Math.min(1,-a/Math.max(1e-12,b))));
if (!sunset) return null;
var points=[];
for(var i=0;i<16;i++) points.push(Math.max(0,a+b*Math.cos(sunset*(i+.5)/16)));
return points;
}
function rtDayAbsorption(response, latitude, millis, points) {
points=points||rtSunCosines(latitude,millis);
if(!points)return null;
var grid=RT_PAR.mu, result=[0,0,response[2*grid.length],response[2*grid.length+1]], sum=0;
for(var i=0;i<points.length;i++) {
var mu=points[i],h=1;
while(h<grid.length-1 && grid[h]<mu)h++;
var w=Math.max(0,Math.min(1,(mu-grid[h-1])/(grid[h]-grid[h-1])));
for(var c=0;c<2;c++) result[c]+=mu*((1-w)*response[2*(h-1)+c]+w*response[2*h+c]);
sum+=mu;
}
if(!sum)return null;
result[0]/=sum; result[1]/=sum;
return result;
}
function rtDayInterception(lai,points,sky) {
if(!points)return null;
if(lai===0)return 0;
function intercepted(mu){return 1-Math.exp(-.5*lai/mu);}
var beam=0, light=0, diffuse=0;
for(var i=0;i<points.length;i++){
beam+=points[i]*intercepted(points[i]);light+=points[i];
}
for(var j=0;j<64;j++){
var mu=(j+.5)/64;
diffuse+=2*mu*intercepted(mu)/64;
}
return light ? (1-sky)*beam/light+sky*diffuse : null;
}
function rtMeanInterception(histogram,points,sky) {
var total=0, pixels=0;
histogram.forEach(function(count,index){
if(count){
total+=count*rtDayInterception(index/10,points,sky);
pixels+=count;
}
});
return total/pixels;
}
function rtAbsorptionPeriods(obs, periods, latitude, sky, radiation, alignedByDay, evi2Max, jointTargets, relativeGE, includeNDVI, boundFIPAR) {
var sorted=obs.slice().sort(function(a,b){return a.millis-b.millis;});
var curves=sorted.map(function(d){return rtAbsorptionResponse(d.lai_histogram,d.background_red);});
var j=0, output={}, relativePeriods=[];
periods.forEach(function(period){
var totals=[0,0,0,0], energy=0, intercepted=0, observed=0, filled=0;
var soilRed=0, soilNir=0, soilIndex=0, soilNDVI=0, soilNDVIWeight=0;
var refitDays=[], periodEVI2=[], periodNDVI=[], reflectanceDays=[];
for(var t=period.millis;t<period.period_end_millis;t+=86400000){
if(alignedByDay) {
var vi=alignedByDay[t];
if(vi && ['red','nir','NDVI','EVI2'].every(function(key){return carbonFinite(vi[key]);})) {
periodEVI2.push(vi.EVI2);
if(boundFIPAR)periodNDVI.push(vi.NDVI);
}
}
while(j<sorted.length && sorted[j].millis<t)j++;
var exact=j<sorted.length && sorted[j].millis===t;
if(!exact && (!j || j===sorted.length || sorted[j].millis-sorted[j-1].millis>32*86400000))continue;
var curve=curves[j];
if(!exact){
var w=(t-sorted[j-1].millis)/(sorted[j].millis-sorted[j-1].millis);
curve=curves[j-1].map(function(v,k){return v+w*(curves[j][k]-v);});
}
var q=radiation[t], day=rtDayAbsorption(curve,latitude,t);
if(typeof q!=='number'|| !isFinite(q)||q<0)continue;
if(exact)observed++;else filled++;
if(!day)continue;
for(var k=0;k<4;k++)totals[k]+=q*day[k];
var points=rtSunCosines(latitude,t);
var value=rtMeanInterception(sorted[j].lai_histogram,points,sky);
if(!exact)value=w*value+(1-w)*rtMeanInterception(sorted[j-1].lai_histogram,points,sky);
intercepted+=q*value;
var red=sorted[j].background_red, nir=sorted[j].background_nir;
if(!exact){
red=sorted[j-1].background_red+w*(red-sorted[j-1].background_red);
nir=sorted[j-1].background_nir+w*(nir-sorted[j-1].background_nir);
}
if((alignedByDay || jointTargets || relativeGE) && q>0)refitDays.push({millis:t,red:red,radiation:q,points:points});
var left=exact?sorted[j]:sorted[j-1], right=sorted[j];
if(q>0 && left.pixel && right.pixel)reflectanceDays.push({left:left,right:right,fraction:exact?0:w,radiation:q});
soilRed+=q*red;
soilNir+=q*nir;
soilIndex+=q*soilEVI2(red,nir);
if(red+nir>0) {
soilNDVI+=q*(nir-red)/(nir+red);
soilNDVIWeight+=q;
}
energy+=q;
}
var row={rt_abs_observed_days:observed,rt_abs_interpolated_days:filled,
rt_abs_missing_pct:100*(1-(observed+filled)/period.period_days),rt_diffuse_par_fraction:sky};
if(energy>0 && (period.model_cadence==='monthly'||observed+filled===period.period_days)){
var v=totals.map(function(n){return n/energy;});
row.rt_fipar_daylight=intercepted/energy;
row.rt_soil_red=soilRed/energy;
row.rt_soil_nir=soilNir/energy;
row.rt_soil_evi2=soilIndex/energy;
if(soilNDVIWeight>0)row.rt_soil_ndvi=soilNDVI/soilNDVIWeight;
row.rt_leaf_direct=v[0];row.rt_chl_direct=v[1];row.rt_leaf_diffuse=v[2];row.rt_chl_diffuse=v[3];
row.FAPAR_leaf=(1-sky)*v[0]+sky*v[2];row.FAPAR_chl=(1-sky)*v[1]+sky*v[3];
if(relativeGE && carbonFinite(relativeGE[period.date]) && reflectanceDays.length) {
relativePeriods.push({row:row,ge:relativeGE[period.date],days:refitDays,energy:energy,
reflectanceDays:reflectanceDays,candidates:rtChlorophyllCandidates(refitDays,latitude,sky,energy,reflectanceDays)});
}
if(jointTargets && carbonFinite(jointTargets[period.date]) && reflectanceDays.length) {
row=mergeParams(row,rtRefitPeriodChlorophyll(refitDays,latitude,sky,energy,jointTargets[period.date],reflectanceDays,includeNDVI));
}
if(alignedByDay && periodEVI2.length && (period.model_cadence==='monthly'||periodEVI2.length===period.period_days)) {
var evi2=period.model_cadence==='monthly'?RT.median(periodEVI2):
periodEVI2.reduce(function(sum,value){return sum+value;},0)/periodEVI2.length;
if(boundFIPAR) {
var ndvi=period.model_cadence==='monthly'?RT.median(periodNDVI):
periodNDVI.reduce(function(sum,value){return sum+value;},0)/periodNDVI.length;
row.rt_fipar_lower=evi2;
row.rt_fipar_upper=ndvi;
var fit=reflectanceDays.length && rtFitBoundedFIPAR(refitDays,latitude,sky,energy,reflectanceDays,evi2,ndvi);
if(fit)row=mergeParams(row,fit);
} else {
var target=rtChlorophyllTarget(evi2,row.rt_soil_evi2,evi2Max);
if(target!==null)row=mergeParams(row,rtRefitPeriodChlorophyll(refitDays,latitude,sky,energy,target));
}
}
if(reflectanceDays.length && ((!alignedByDay && !jointTargets && !relativeGE) || carbonFinite(row.rt_refit_lai))) {
row=mergeParams(row,rtPeriodReflectance(reflectanceDays,row.rt_refit_lai));
}
}
output[period.date]=row;
});
if(relativeGE)rtFitRelativeGE(relativePeriods,sky);
return output;
}
function rtAbsIndex(method) {
if(method==='RT_CHL_NDVI')return 'ndvi';
if(method==='RT_CHL_EVI2')return 'evi2';
return null;
}
function rtSinglePixelHistogram(laiIndex) {
var lower=Math.floor(laiIndex), upper=Math.min(80,lower+1);
var fraction=laiIndex-lower, histogram=[];
histogram[lower]=1-fraction;
if(upper>lower)histogram[upper]=fraction;
return histogram;
}
function rtIndexBins(pixels,covers) {
var bins={};
pixels.forEach(function(p,i){
if(p.red+p.nir<=0)return;
var lai=Math.min(80,-20*Math.log(1-covers[i]));
var bin=bins[lai] || (bins[lai]={n:0,ndvi:0,ndvi_sq:0,evi2:0,evi2_sq:0});
var ndvi=(p.nir-p.red)/(p.nir+p.red);
var evi2=Math.max(0,Math.min(1,2.5*(p.nir-p.red)/(1+p.nir+2.4*p.red)));
bin.n++;bin.ndvi+=ndvi;bin.ndvi_sq+=ndvi*ndvi;bin.evi2+=evi2;bin.evi2_sq+=evi2*evi2;
});
return bins;
}
function rtFitDaylightLine(obs,first,last,sky,index,interception) {
var moments=[];
obs.forEach(function(day){
if(day.millis<first || day.millis>last)return;
var points=rtSunCosines(day.latitude,day.millis);
if(!points)return;
var sx=0,sy=0,sxx=0,sxy=0,n=0;
Object.keys(day.index_bins).forEach(function(lai){
var bin=day.index_bins[lai], y;
if(interception)y=rtDayInterception(Number(lai)/10,points,sky);
else {
var hist=rtSinglePixelHistogram(Number(lai));
var response=rtAbsorptionResponse(hist,day.background_red);
var terms=rtDayAbsorption(response,day.latitude,day.millis);
y=(1-sky)*terms[1]+sky*terms[3];
}
n+=bin.n;sx+=bin[index];sxx+=bin[index+'_sq'];sy+=bin.n*y;sxy+=bin[index]*y;
});
if(n)moments.push({x:sx/n,y:sy/n,xx:sxx/n,xy:sxy/n,n:n});
});
return rtEqualDateLine(moments);
}
var RT_SOIL_OBJECTIVE = 'RED_NIR_NDVI';
var RT_DEFAULT_OBJECTIVE = 'RED_NIR_NDVI_FGE';
var RT_NEAR_BEST_TOLERANCE = 0.001;
var RT = (function () {
var PI = Math.PI, RAD = PI / 180;
var soilGrid = [];
for (var r = 1; r <= 40; r++) {
for (var n = r; n <= 50; n++) soilGrid.push([r, n]);
}
var soilScales = [1, 1, 0.7320135672036566, 0.8526282035286075];
var bandCounts = [51, 36, 21, 21];
var bandNames = ['red', 'nir', 'blue', 'green'];
function median(values) {
var a = values.slice().sort(function (x, y) { return x - y; });
var m = Math.floor(a.length / 2);
return a.length % 2 ? a[m] : (a[m - 1] + a[m]) / 2;
}
function geometry(sun, view, azimuth) {
var cs = Math.cos(sun * RAD), co = Math.cos(view * RAD);
var ss = Math.sin(sun * RAD), so = Math.sin(view * RAD);
var psi = azimuth * RAD;
var ks = 0, ko = 0, bf = 0, sob = 0, sof = 0;
for (var i = 0; i < 18; i++) {
var leaf = (i * 5 + 2.5) * RAD;
var cl = Math.cos(leaf), sl = Math.sin(leaf);
var a = cs * cl, b = co * cl, c = ss * sl, d = so * sl;
var bs = Math.abs(c) > 1e-6 ? -a / c : 5;
var bo = Math.abs(d) > 1e-6 ? -b / d : 5;
var ts = Math.abs(bs) < 1 ? Math.acos(bs) : PI;
var to = Math.abs(bo) < 1 ? Math.acos(bo) : PI;
var ds = Math.abs(bs) < 1 ? c : a;
var dv = Math.abs(bo) < 1 ? d : b;
var chiS = 2 / PI * ((ts - PI / 2) * a + Math.sin(ts) * c);
var chiO = 2 / PI * ((to - PI / 2) * b + Math.sin(to) * d);
var turns = [psi, Math.abs(ts - to), PI - Math.abs(ts + to - PI)];
turns.sort(function (x, y) { return x - y; });
var t1 = 2 * a * b + c * d * Math.cos(psi);
var t2 = turns[1] > 0 ?
Math.sin(turns[1]) * (2 * ds * dv + c * d * Math.cos(turns[0]) * Math.cos(turns[2])) : 0;
var fr = Math.max(0, ((PI - turns[1]) * t1 + t2) / (2 * PI * PI));
var ft = Math.max(0, (-turns[1] * t1 + t2) / (2 * PI * PI));
var weight = RT_LEAF.lidf[i];
ks += weight * chiS / cs;
ko += weight * chiO / co;
bf += weight * cl * cl;
sob += weight * fr * PI / (cs * co);
sof += weight * ft * PI / (cs * co);
}
var tanS = Math.tan(sun * RAD), tanO = Math.tan(view * RAD);
var distance = Math.sqrt(Math.max(0, tanS * tanS + tanO * tanO - 2 * tanS * tanO * Math.cos(psi)));
return {ks: ks, ko: ko, bf: bf, sob: sob, sof: sof, distance: distance};
}
function j1(k, m, lai) {
var delta = (k - m) * lai;
if (Math.abs(delta) > .001) return (Math.exp(-m * lai) - Math.exp(-k * lai)) / (k - m);
return .5 * lai * (Math.exp(-k * lai) + Math.exp(-m * lai)) * (1 - delta * delta / 12);
}
function j2(k, m, lai) { return (1 - Math.exp(-(k + m) * lai)) / (k + m); }
function hotspot(g, lai) {
var alpha = g.distance / .05 * 2 / (g.ks + g.ko);
var direct = Math.exp(-g.ks * lai);
if (alpha === 0) return [direct, (1 - direct) / (g.ks * lai)];
var hot = lai * Math.sqrt(g.ko * g.ks);
var interval = (1 - Math.exp(-alpha)) * .05;
var x1 = 0, y1 = 0, f1 = 1, integral = 0;
for (var i = 1; i <= 20; i++) {
var x2 = i < 20 ? -Math.log(1 - i * interval) / alpha : 1;
var y2 = -(g.ko + g.ks) * lai * x2 + hot * (1 - Math.exp(-alpha * x2)) / alpha;
var f2 = Math.exp(y2);
integral += y2 === y1 ? f1 * (x2 - x1) : (f2 - f1) * (x2 - x1) / (y2 - y1);
x1 = x2; y1 = y2; f1 = f2;
}
return [f1, integral];
}
function zeroArray(length) {
var values = new Array(length);
for (var i = 0; i < length; i++) values[i] = 0;
return values;
}
function spectrum(g, lai, redNirOnly, soil) {
var bands=redNirOnly?2:bandCounts.length;
var result = zeroArray(50*bands);
if (lai === 0) {
for(var bandIndex=0;bandIndex<bands;bandIndex++) {
var start=soil?(bandIndex===1?soil[1]:soil[0])-1:0;
var stop=soil?start+1:50;
for(var z=start;z<stop;z++)result[bandIndex*50+z]=(z+1)/100*soilScales[bandIndex];
}
return result;
}
var ks = g.ks, ko = g.ko, bf = g.bf;
var tss = Math.exp(-ks * lai), too = Math.exp(-ko * lai);
var hot = hotspot(g, lai);
var zint = j2(ks, ko, lai);
var band = 0, end = bandCounts[0];
var first=soil?soil[0]-1:0, last=soil?first+1:50;
for (var w = 0; w < RT_LEAF.rho.length; w++) {
if (w === end) {
band++;
if (band * 50 === result.length) break;
end += bandCounts[band];
first=soil?(band===1?soil[1]:soil[0])-1:0;
last=soil?first+1:50;
}
var rho = RT_LEAF.rho[w], tau = RT_LEAF.tau[w];
var sb = .5 * ((ks + bf) * rho + (ks - bf) * tau);
var sf = .5 * ((ks - bf) * rho + (ks + bf) * tau);
var vb = .5 * ((ko + bf) * rho + (ko - bf) * tau);
var vf = .5 * ((ko - bf) * rho + (ko + bf) * tau);
var sigb = Math.max(1e-36, .5 * ((1 + bf) * rho + (1 - bf) * tau));
var sigf = .5 * ((1 - bf) * rho + (1 + bf) * tau);
var att = 1 - sigf, m = Math.sqrt(att * att - sigb * sigb);
var e1 = Math.exp(-m * lai), e2 = e1 * e1;
var ri = (att - m) / sigb, ri2 = ri * ri, re = ri * e1;
var den = 1 - ri2 * e2;
var j1s = j1(ks, m, lai), j2s = j2(ks, m, lai);
var j1o = j1(ko, m, lai), j2o = j2(ko, m, lai);
var ps = (sf + sb * ri) * j1s, qs = (sf * ri + sb) * j2s;
var pv = (vf + vb * ri) * j1o, qv = (vf * ri + vb) * j2o;
var rdd = ri * (1 - e2) / den;
var tsd = (ps - re * qs) / den;
var tdo = (pv - re * qv) / den;
var rdo = (qv - re * pv) / den;
var g1 = (zint - j1s * too) / (ko + m);
var g2 = (zint - j1o * tss) / (ks + m);
var multiple = ((vf * ri + vb) * g1 * (sf + sb * ri) +
(vf + vb * ri) * g2 * (sf * ri + sb) - (rdo * qs + tdo * ps) * ri) / (1 - ri2);
var rso = (g.sob * rho + g.sof * tau) * lai * hot[1] + multiple;
var offset = band * 50;
var count = bandCounts[band];
for (var b = first; b < last; b++) {
var background = (b + 1) / 100 * soilScales[band];
var interaction = background * ((tss + tsd) * tdo + (tsd + tss * background * rdd) * too) /
(1 - background * rdd);
result[offset + b] += (rso + hot[0] * background + interaction) / count;
}
}
return result;
}
function valid(p, mode) {
var observedBands = rtUsesRedNirOnly(mode) ? bandNames.slice(0, 2) : bandNames;
return observedBands.concat(['solar_zenith', 'view_zenith', 'relative_azimuth']).every(function (k) {
return typeof p[k] === 'number' && isFinite(p[k]);
}) && observedBands.every(function (k) { return p[k] >= 0 && p[k] <= 1; }) &&
p.solar_zenith >= 0 && p.solar_zenith < 90 &&
p.view_zenith >= 0 && p.view_zenith < 90 &&
p.relative_azimuth >= 0 && p.relative_azimuth <= 180;
}
function indexTerm(red,nir,mode) {
if(mode==='BRF'||mode==='RED_NIR'||mode==='RED_NIR_GE'||mode==='RED_NIR_SPECTRAL_BLEND')return null;
var sum=red+nir;
if(mode==='NDVI' && sum===0)return null;
var den=mode==='NDVI'?sum:1+nir+2.4*red;
var gain=mode==='NDVI'?1:2.5;
var dRed=mode==='NDVI'?-2*nir:-2.5*(1+3.4*nir);
var dNir=mode==='NDVI'?2*red:2.5*(1+3.4*red);
return {observed:gain*(nir-red)/den, scale:den*den/Math.sqrt(dRed*dRed+dNir*dNir)};
}
function createFit(pixels,mode,background,faparCurve,evi2Max,blendParams) {
var soils = background ?
[[Math.round(100 * background.background_red), Math.round(100 * background.background_nir)]] : soilGrid;
mode=mode||RT_SOIL_OBJECTIVE;
if(['BRF','NDVI','EVI2','RED_NIR','RED_NIR_NDVI','RED_NIR_GE','RED_NIR_GE_NDVI','RED_NIR_SPECTRAL_BLEND','RED_NIR_FAPAR'].indexOf(mode)<0)throw new Error('Unknown PROSAIL fitting objective.');
var redNirOnly = rtUsesRedNirOnly(mode);
var observedBands = redNirOnly ? bandNames.slice(0, 2) : bandNames;
var useFAPAR = mode === 'RED_NIR_FAPAR';
var useSpectralBlend = mode === 'RED_NIR_SPECTRAL_BLEND';
if(useSpectralBlend) {
blendParams=blendParams||ACCLIM_PARAMS;
if(!(blendParams.GE_scale>0) || !carbonFinite(blendParams.GE_scale) ||
!['blend_exp','ndvi_exp_fapar','fge_exp'].every(function(key){
return carbonFinite(blendParams[key]) && blendParams[key]>=0;
}))throw new Error('Spectral blend requires a positive GE_scale and finite, nonnegative exponents.');
}
var useGENDVI = mode === 'RED_NIR_GE_NDVI';
var useGE = mode === 'RED_NIR_GE' || useGENDVI;
var objectiveWeight = useFAPAR ? 1 : useGENDVI ? 3.5 : (useGE || useSpectralBlend) ? 3 : observedBands.length;
var indexWeight = useGENDVI ? Math.sqrt(0.5) : 1;
if (useFAPAR && (!background || !faparCurve)) throw new Error('FAPAR fitting requires a fixed soil background and daylight chlorophyll absorption.');
var soilMinimum = useFAPAR ? soilEVI2(background.background_red, background.background_nir) : 0;
if(useFAPAR && !rtValidEVI2Range(soilMinimum,evi2Max))throw new Error('EVI2max must exceed the fitted soil EVI2 minimum.');
var indexMode = useFAPAR ? 'RED_NIR' : (mode === 'RED_NIR_NDVI' || useGENDVI) ? 'NDVI' : mode;
var bandCosts = observedBands.map(function () { return zeroArray(soils.length); });
var groups = {}, costs = zeroArray(soils.length);
var ndviCosts=zeroArray(soils.length), evi2Costs=zeroArray(soils.length), ndviCount=0;
var choices = pixels.map(function () { return new Array(soils.length); });
pixels.forEach(function (p, i) {
if (!valid(p, mode)) throw new Error('Invalid reflectance or geometry.');
var key = [p.solar_zenith, p.view_zenith, p.relative_azimuth].join(',');
if (!groups[key]) groups[key] = [];
groups[key].push(i);
});
var keys = Object.keys(groups), next = 0;
function step() {
var members = groups[keys[next]], p = pixels[members[0]];
var g = geometry(p.solar_zenith, p.view_zenith, p.relative_azimuth);
var lut = [];
for (var l = 0; l <= 80; l++) lut.push(spectrum(g, l / 10, redNirOnly, background?soils[0]:null));
members.forEach(function (index) {
var pixel = pixels[index], term=indexTerm(pixel.red,pixel.nir,indexMode);
var sum=pixel.red+pixel.nir;
var obsNDVI=sum>0?(pixel.nir-pixel.red)/sum:null;
var obsEVI2=2.5*(pixel.nir-pixel.red)/(1+pixel.nir+2.4*pixel.red);
var faparTarget = useFAPAR ? rtChlorophyllTarget(obsEVI2,soilMinimum,evi2Max) : 0;
var observedBlend=useSpectralBlend?rtSpectralBlend(pixel.red,pixel.nir,pixel.blue,pixel.green,blendParams):0;
if(sum>0)ndviCount++;
for (var s = 0; s < soils.length; s++) {
var redIndex = soils[s][0] - 1, nirIndex = soils[s][1] + 49;
var blueIndex = redIndex + 100, greenIndex = redIndex + 150;
var best = Infinity, selected = 0, selectedFraction = 0;
var prevR=0, prevN=0, prevB=0, prevG=0, prevExtra=0;
for (var a = 0; a <= 80; a++) {
var red=lut[a][redIndex], nir=lut[a][nirIndex];
var dr=useFAPAR?0:red-pixel.red, dn=useFAPAR?0:nir-pixel.nir;
var db=redNirOnly?0:lut[a][blueIndex]-pixel.blue;
var dg=redNirOnly?0:lut[a][greenIndex]-pixel.green;
var extra=useFAPAR?faparCurve[a]-faparTarget:0;
if(useGE) {
db=2*dg-dr-db;
dg=0;
}
if(useSpectralBlend) {
extra=rtSpectralBlend(red,nir,lut[a][blueIndex],lut[a][greenIndex],blendParams)-observedBlend;
db=0; dg=0;
}
if(term){
var predicted=indexMode==='NDVI'?(nir-red)/(nir+red):2.5*(nir-red)/(1+nir+2.4*red);
extra=(predicted-term.observed)*term.scale*indexWeight;
}
if(a===0){prevR=dr;prevN=dn;prevB=db;prevG=dg;prevExtra=extra;}
var deltaR=dr-prevR, deltaN=dn-prevN, deltaB=db-prevB, deltaG=dg-prevG, deltaExtra=extra-prevExtra;
var length=deltaR*deltaR+deltaN*deltaN+deltaB*deltaB+deltaG*deltaG+deltaExtra*deltaExtra;
var projection=-(prevR*deltaR+prevN*deltaN+prevB*deltaB+prevG*deltaG+prevExtra*deltaExtra);
var fraction=length>0?Math.max(0,Math.min(1,projection/length)):0;
var r=prevR+fraction*deltaR, n=prevN+fraction*deltaN, b=prevB+fraction*deltaB;
var gr=prevG+fraction*deltaG, x=prevExtra+fraction*deltaExtra;
var error=r*r+n*n+b*b+gr*gr+x*x;
if(error<best){best=error;selected=Math.max(0,a-1);selectedFraction=fraction;}
prevR=dr;prevN=dn;prevB=db;prevG=dg;prevExtra=extra;
}
var lower=lut[selected], upper=lut[selected+1];
var fitRed=lower[redIndex]+selectedFraction*(upper[redIndex]-lower[redIndex]);
var fitNir=lower[nirIndex]+selectedFraction*(upper[nirIndex]-lower[nirIndex]);
if(sum>0){
var deltaNDVI=(fitNir-fitRed)/(fitNir+fitRed)-obsNDVI;
ndviCosts[s]+=deltaNDVI*deltaNDVI;
}
var deltaEVI2=2.5*(fitNir-fitRed)/(1+fitNir+2.4*fitRed)-obsEVI2;
evi2Costs[s]+=deltaEVI2*deltaEVI2;
costs[s] += best;
var bandIndices = [redIndex, nirIndex, blueIndex, greenIndex];
for (var band = 0; band < observedBands.length; band++) {
var bandIndex=bandIndices[band];
var delta=lower[bandIndex]+selectedFraction*(upper[bandIndex]-lower[bandIndex])-pixel[observedBands[band]];
bandCosts[band][s] += delta * delta;
}
choices[index][s] = selected+selectedFraction;
}
});
next++;
return next === keys.length;
}
function brfRMSE(soilIndex) {
var total = 0;
for (var band = 0; band < bandCosts.length; band++) total += bandCosts[band][soilIndex];
return Math.sqrt(total / (observedBands.length * pixels.length));
}
function objectiveScore(soilIndex) {
return Math.sqrt(costs[soilIndex] / (objectiveWeight * pixels.length));
}
function coversForBackground(soilIndex) {
return choices.map(function (a) { return 1 - Math.exp(-.05 * a[soilIndex]); });
}
function finish(tolerance) {
var score = Array.prototype.map.call(costs, function (_, i) { return objectiveScore(i); });
var best=bestBackgroundIndex(), near=[];
var rmse=soils.map(function (_, i) { return brfRMSE(i); });
score.forEach(function(v,i){if(v<=score[best]+tolerance)near.push(i);});
var covers = coversForBackground(best);
var profile = soils.map(function (soil, i) {
return {background_red: soil[0] / 100, background_nir: soil[1] / 100,
objective: mode, objective_score: score[i], rmse: rmse[i], fcover: median(coversForBackground(i))};
});
var medians = near.map(function (i) { return profile[i].fcover; });
var records = pixels.map(function (p, i) {
var lo = 1, hi = 0;
near.forEach(function (s) {
var f = 1 - Math.exp(-.05 * choices[i][s]);
lo = Math.min(lo, f); hi = Math.max(hi, f);
});
return {date: p.date, x: p.x, y: p.y, red: p.red, nir: p.nir, blue: p.blue, green: p.green,
solar_zenith: p.solar_zenith, view_zenith: p.view_zenith, relative_azimuth: p.relative_azimuth,
lai: choices[i][best] / 10, fcover: covers[i], fcover_low: lo, fcover_high: hi};
});
return {fcover: median(covers), fcover_mean: covers.reduce(function (a, b) { return a + b; }, 0) / covers.length,
lai: median(choices.map(function (a) { return a[best] / 10; })),
objective:mode, objective_score:score[best], ndvi_rmse:ndviCount?Math.sqrt(ndviCosts[best]/ndviCount):null,
evi2_rmse:Math.sqrt(evi2Costs[best]/pixels.length), red_rmse:Math.sqrt(bandCosts[0][best]/pixels.length),
nir_rmse:Math.sqrt(bandCosts[1][best]/pixels.length), blue_rmse:redNirOnly ? null : Math.sqrt(bandCosts[2][best]/pixels.length),
green_rmse:redNirOnly ? null : Math.sqrt(bandCosts[3][best]/pixels.length), rmse: rmse[best], background_red: soils[best][0] / 100, background_nir: soils[best][1] / 100,
fcover_low: Math.min.apply(null, medians), fcover_high: Math.max.apply(null, medians),
near_backgrounds: near.length, pixels: pixels.length, geometries: keys.length,
profile: profile, records: records};
}
function bestBackgroundIndex() {
var best = 0;
for (var s = 1; s < costs.length; s++) if (costs[s] < costs[best]) best = s;
return best;
}
function higherCoverSolution(tolerance) {
var best = bestBackgroundIndex(), selected = best;
var covers = coversForBackground(best), cover = median(covers);
var limit = objectiveScore(best) + tolerance;
for (var i = 0; tolerance > 0 && i < soils.length; i++) {
if (i === best || objectiveScore(i) > limit) continue;
var candidateCovers = coversForBackground(i), candidateCover = median(candidateCovers);
if (candidateCover > cover || (candidateCover === cover && costs[i] < costs[selected])) {
selected = i;
covers = candidateCovers;
cover = candidateCover;
}
}
return {covers: covers, cover: cover, background_red: soils[selected][0] / 100,
background_nir: soils[selected][1] / 100, brf_rmse: brfRMSE(selected)};
}
return {step: step, finish: finish, higherCoverSolution: higherCoverSolution, geometries: keys.length};
}
function fitMixtureSoil(pixels,tolerance) {
function medianCover(candidate) {
return median(pixels.map(function(pixel){return rtLinearMixture(pixel,candidate).cover;}));
}
var candidates=soilGrid.map(function(pair){
var background={background_red:pair[0]/100,background_nir:pair[1]/100};
var squares=0;
for(var i=0;i<pixels.length;i++){
var fit=rtLinearMixture(pixels[i],background);
if(!fit)return null;
squares+=fit.brf_rmse*fit.brf_rmse;
}
background.rmse=Math.sqrt(squares/pixels.length);
return background;
}).filter(function(candidate){return candidate!==null;});
if(!candidates.length)return null;
var best=candidates.reduce(function(a,b){return a.rmse<=b.rmse?a:b;});
var selected=best, cover=medianCover(best);
var epsilon=1e-12;
candidates.forEach(function(candidate){
if(candidate===best || candidate.rmse>best.rmse+Math.max(tolerance,epsilon))return;
var value=medianCover(candidate);
if((tolerance>0 ? value>cover : value<cover) || (value===cover && candidate.rmse<selected.rmse)){
selected=candidate;
cover=value;
}
});
return selected;
}
return {createFit: createFit, fitMixtureSoil:fitMixtureSoil, valid: valid, geometry: geometry, spectrum: spectrum, median: median, indexTerm: indexTerm};
}());
function rtPeriodReflectance(days, refitLai) {
var totals=[0,0,0,0], energy=0, byObservation={};
function reflectance(observation) {
var key=observation.millis;
if(!byObservation[key]) {
var pixel=observation.pixel;
if(observation.mixture_brf){
byObservation[key]=[pixel.red,pixel.nir].concat(observation.mixture_brf);
return byObservation[key];
}
var lai=carbonFinite(refitLai)?refitLai:-2*Math.log(1-observation.cover);
if(!observation.rtGeometry)observation.rtGeometry=RT.geometry(pixel.solar_zenith,pixel.view_zenith,pixel.relative_azimuth);
var soil=[Math.round(100*observation.background_red),Math.round(100*observation.background_nir)];
var spectrum=RT.spectrum(observation.rtGeometry,lai,true,soil);
byObservation[key]=[pixel.red,pixel.nir,spectrum[soil[0]-1],spectrum[soil[1]+49]];
}
return byObservation[key];
}
days.forEach(function(day) {
var left=reflectance(day.left), right=reflectance(day.right);
for(var i=0;i<totals.length;i++)totals[i]+=day.radiation*(left[i]+day.fraction*(right[i]-left[i]));
energy+=day.radiation;
});
var result={rt_obs_red:totals[0]/energy,rt_obs_nir:totals[1]/energy,
rt_pred_red:totals[2]/energy,rt_pred_nir:totals[3]/energy};
result.rt_obs_evi2=Math.max(0,Math.min(1,soilEVI2(result.rt_obs_red,result.rt_obs_nir)));
result.rt_pred_evi2=Math.max(0,Math.min(1,soilEVI2(result.rt_pred_red,result.rt_pred_nir)));
var observedSum=result.rt_obs_nir+result.rt_obs_red, predictedSum=result.rt_pred_nir+result.rt_pred_red;
if(observedSum>0 && predictedSum>0){
result.rt_obs_ndvi=(result.rt_obs_nir-result.rt_obs_red)/observedSum;
result.rt_pred_ndvi=(result.rt_pred_nir-result.rt_pred_red)/predictedSum;
}
return result;
}
function rtValidEVI2Range(soilMinimum, evi2Max) {
return carbonFinite(evi2Max) && evi2Max > soilMinimum;
}
function rtChlorophyllTarget(evi2, soilMinimum, evi2Max) {
if(!rtValidEVI2Range(soilMinimum,evi2Max))return null;
var observed=Math.max(0,Math.min(1,evi2));
return Math.max(0,Math.min(1,(observed-soilMinimum)/(evi2Max-soilMinimum)));
}
function rtChlorophyllCandidates(days, latitude, sky, energy, reflectanceDays, includeNDVI, firstIndex, lastIndex) {
var candidates=[];
var first=firstIndex===undefined?0:firstIndex, last=lastIndex===undefined?80:lastIndex;
for(var index=first;index<=last;index++) {
var histogram=[];
histogram[index]=1;
var totals=[0,0,0,0];
days.forEach(function(day) {
var response=rtDayAbsorption(rtAbsorptionResponse(histogram,day.red),latitude,day.millis,day.points);
for(var i=0;i<4;i++)totals[i]+=day.radiation*response[i];
});
var values=totals.map(function(value){return value/energy;});
var residuals=[(1-sky)*values[1]+sky*values[3]];
if(reflectanceDays) {
var bands=rtPeriodReflectance(reflectanceDays,index/10);
residuals.push(bands.rt_pred_red-bands.rt_obs_red,bands.rt_pred_nir-bands.rt_obs_nir);
if(includeNDVI) {
var term=RT.indexTerm(bands.rt_obs_red,bands.rt_obs_nir,'NDVI');
if(term)residuals.push(Math.sqrt(0.5)*(bands.rt_pred_ndvi-term.observed)*term.scale);
}
}
candidates[index]={values:values,residuals:residuals};
}
return candidates;
}
function rtRefitPeriodChlorophyll(days, latitude, sky, energy, target, reflectanceDays, includeNDVI) {
var bestError=Infinity, bestValues, bestLai, previous;
rtChlorophyllCandidates(days,latitude,sky,energy,reflectanceDays,includeNDVI).forEach(function(candidate,index) {
var values=candidate.values, residuals=candidate.residuals.slice(), lai=index/10;
residuals[0]-=target;
var fittedValues=values, error;
if(previous) {
var delta=residuals.map(function(value,i){return value-previous.residuals[i];});
var length=0, projection=0;
delta.forEach(function(value,i){
length+=value*value;
projection-=previous.residuals[i]*value;
});
var fraction=length>0?Math.max(0,Math.min(1,projection/length)):0;
lai=(index-1+fraction)/10;
fittedValues=values.map(function(value,i){return previous.values[i]+fraction*(value-previous.values[i]);});
error=delta.reduce(function(sum,value,i){
var residual=previous.residuals[i]+fraction*value;
return sum+residual*residual;
},0);
} else {
error=residuals.reduce(function(sum,value){return sum+value*value;},0);
}
if(error<bestError) {
bestError=error;
bestValues=fittedValues;
bestLai=lai;
}
previous={values:values,residuals:residuals};
});
var result=rtChlorophyllResult(days,sky,energy,bestLai,bestValues);
result.FAPAR_chl_refit_target=target;
return result;
}
function rtPeriodInterception(days, sky, energy, lai) {
return days.reduce(function(sum,day) {
return sum+day.radiation*rtDayInterception(lai,day.points,sky);
},0)/energy;
}
function rtFitBoundedFIPAR(days, latitude, sky, energy, reflectanceDays, evi2, ndvi) {
var lower=evi2+1e-9, upper=ndvi-1e-9;
if(lower>upper || upper<0 || lower>rtPeriodInterception(days,sky,energy,8))return null;
function laiForInterception(target) {
var low=0, high=8;
for(var step=0;step<38;step++){
var mid=(low+high)/2;
if(rtPeriodInterception(days,sky,energy,mid)<target)low=mid;else high=mid;
}
return (low+high)/2;
}
var minIndex=lower<=0?0:10*laiForInterception(lower);
var maxIndex=upper>=rtPeriodInterception(days,sky,energy,8)?80:10*laiForInterception(upper);
var first=Math.min(79,Math.floor(minIndex)), last=Math.min(80,Math.floor(maxIndex)+1);
var candidates=rtChlorophyllCandidates(days,latitude,sky,energy,reflectanceDays,false,first,last), best;
for(var index=first;index<last;index++){
var left=candidates[index].residuals, right=candidates[index+1].residuals;
var dr=right[1]-left[1], dn=right[2]-left[2], length=dr*dr+dn*dn;
var fraction=length>0?-(left[1]*dr+left[2]*dn)/length:0;
fraction=Math.max(Math.max(0,minIndex-index),Math.min(Math.min(1,maxIndex-index),fraction));
var point=rtRelativeGECandidate(candidates,index+fraction);
if(!best || point.spectral<best.spectral)best=point;
}
return best?rtChlorophyllResult(days,sky,energy,best.index/10,best.values):null;
}
function rtChlorophyllResult(days, sky, energy, bestLai, bestValues) {
var interception=rtPeriodInterception(days,sky,energy,bestLai);
return {rt_refit_lai:bestLai,rt_fcover:1-Math.exp(-.5*bestLai),rt_fipar_daylight:interception,
FAPAR_chl:(1-sky)*bestValues[1]+sky*bestValues[3],
FAPAR_leaf:(1-sky)*bestValues[0]+sky*bestValues[2],
rt_leaf_direct:bestValues[0],rt_chl_direct:bestValues[1],rt_leaf_diffuse:bestValues[2],rt_chl_diffuse:bestValues[3]};
}
function rtRelativeGECandidate(candidates,index) {
var lo=Math.floor(index), hi=Math.min(80,lo+1), fraction=index-lo;
var left=candidates[lo], right=candidates[hi];
var values=left.values.map(function(v,i){return v+fraction*(right.values[i]-v);});
var r=left.residuals.map(function(v,i){return v+fraction*(right.residuals[i]-v);});
return {index:index,values:values,chl:r[0],spectral:r[1]*r[1]+r[2]*r[2]};
}
function rtFitRelativeGE(periods, sky) {
var n=periods.length;
if(n<3)return;
var mean=periods.reduce(function(sum,p){return sum+p.ge;},0)/n;
var geSquares=0, sum=0, squares=0, cross=0, spectral=0;
periods.forEach(function(p) {
p.centered=p.ge-mean;
geSquares+=p.centered*p.centered;
for(var i=0;i<=80;i++) {
var trial=rtRelativeGECandidate(p.candidates,i);
if(!p.fit || trial.spectral<p.fit.spectral)p.fit=trial;
}
sum+=p.fit.chl; squares+=p.fit.chl*p.fit.chl;
cross+=p.centered*p.fit.chl; spectral+=p.fit.spectral;
});
if(!(geSquares>1e-15))return;
var weight=Math.max(.0001,spectral/n);
function correlation(total,totalSquares,totalCross) {
var variance=totalSquares-total*total/n;
return variance>1e-15?Math.max(-1,Math.min(1,totalCross/Math.sqrt(variance*geSquares))):0;
}
for(var pass=0;pass<12;pass++) {
var improved=false;
periods.forEach(function(p) {
var old=p.fit;
var baseSum=sum-old.chl, baseSquares=squares-old.chl*old.chl, baseCross=cross-p.centered*old.chl;
function loss(point) {
return point.spectral/n-weight*correlation(baseSum+point.chl,
baseSquares+point.chl*point.chl,baseCross+p.centered*point.chl);
}
var best=old, bestLoss=loss(old);
function test(index) {
var candidate=rtRelativeGECandidate(p.candidates,index), score=loss(candidate);
if(score<bestLoss-1e-15){best=candidate;bestLoss=score;}
return score;
}
for(var i=0;i<=80;i++)test(i);
var low=Math.max(0,best.index-1), high=Math.min(80,best.index+1);
for(var step=0;step<18;step++){
var a=low+(high-low)/3, b=high-(high-low)/3;
if(test(a)<=test(b))high=b;else low=a;
}
if(best!==old) {
improved=true;
p.fit=best; sum=baseSum+best.chl; squares=baseSquares+best.chl*best.chl;
cross=baseCross+p.centered*best.chl;
}
});
if(!improved)break;
}
var r=correlation(sum,squares,cross);
periods.forEach(function(p) {
var lai=p.fit.index/10, result=rtChlorophyllResult(p.days,sky,p.energy,lai,p.fit.values);
result=mergeParams(result,rtPeriodReflectance(p.reflectanceDays,lai));
result.rt_relGE_correlation=r;
Object.keys(result).forEach(function(key){p.row[key]=result[key];});
});
}
function rtFAPARCurve(background, latitude, millis, sky) {
if (!rtSunCosines(latitude, millis)) return null;
var curve = [];
for (var lai = 0; lai <= 80; lai++) {
var histogram = [];
histogram[lai] = 1;
var response = rtAbsorptionResponse(histogram, background.background_red);
var day = rtDayAbsorption(response, latitude, millis);
if (!day) return null;
curve.push((1-sky)*day[1]+sky*day[3]);
}
return curve;
}
function rtLinearMixture(pixel,background) {
function canopy(absorptivity) {
var root=Math.sqrt(absorptivity);
return (1-root)/(1+root);
}
var red=background.background_red,nir=background.background_nir;
var dr=canopy(.85)-red,dn=canopy(.20)-nir;
var length=dr*dr+dn*dn;
if(length<1e-12)return null;
var cover=Math.max(0,Math.min(1,((pixel.red-red)*dr+(pixel.nir-nir)*dn)/length));
var predicted=[red+cover*dr,nir+cover*dn];
var errorRed=predicted[0]-pixel.red,errorNir=predicted[1]-pixel.nir;
return {cover:cover,background_red:red,background_nir:nir,mixture_brf:predicted,
brf_rmse:Math.sqrt((errorRed*errorRed+errorNir*errorNir)/2)};
}
function rtUsesRedNirOnly(mode) {
return mode === 'RED_NIR' || mode === 'RED_NIR_NDVI' || mode === 'RED_NIR_FAPAR' || mode === 'RED_NIR_LINEAR_MIXTURE';
}
function rtUsesGETarget(mode) {
return mode==='RED_NIR_FGE'||rtUsesBlendedGETarget(mode)||mode==='RED_NIR_REL_GE';
}
function rtUsesBlendedGETarget(mode) {
return mode==='RED_NIR_NDVI_FGE'||mode==='RED_NIR_NDVI_BLEND_FGE'||mode==='RED_NIR_REL_BLEND';
}
function rtObjectiveSelector(initial, diagnostics) {
var items=[{label:'Blue + Green + Red + NIR',value:'BRF'},{label:'Blue + Green + Red + NIR + NDVI',value:'NDVI'},
{label:'Blue + Green + Red + NIR + EVI2',value:'EVI2'}, {label:'Red + NIR',value:'RED_NIR'},
{label:'Red + NIR + NDVI',value:'RED_NIR_NDVI'}, {label:'Red + NIR + GE',value:'RED_NIR_GE'},
{label:'Red + NIR + GE + NDVI',value:'RED_NIR_GE_NDVI'},
{label:'Red + NIR + (w × NDVI^ndvi_exp_fapar + (1 − w) × fge) [spectral blend]',value:'RED_NIR_SPECTRAL_BLEND'},
{label:'Chlorophyll absorption (refit)',value:'RED_NIR_FAPAR'}];
if(!diagnostics) {
items.push({label:'Red + NIR linear mixture (soil and cover)',value:'RED_NIR_LINEAR_MIXTURE'});
items.push({label:'R + NIR + fge as FAPAR',value:'RED_NIR_FGE'});
items.push({label:'R + NIR + relGE as FAPAR',value:'RED_NIR_REL_GE'});
items.push({label:'Red + NIR (EVI2 < FIPAR < NDVI)',value:'RED_NIR_FIPAR_BOUNDS'});
items.push({label:'Red + NIR + (w × NDVI^ndvi_exp_fapar + (1 − w) × fge) as FAPAR',value:'RED_NIR_NDVI_FGE'});
items.push({label:'Red + NIR + (w × NDVI^ndvi_exp_fapar + (1 − w) × fge)',value:'RED_NIR_REL_BLEND'});
items.push({label:'Red + NIR + NDVI + (w × NDVI^ndvi_exp_fapar + (1 − w) × fge)',value:'RED_NIR_NDVI_BLEND_FGE'});
}
if(diagnostics && (!initial || rtUsesGETarget(initial) || initial==='RED_NIR_FIPAR_BOUNDS' || initial==='RED_NIR_LINEAR_MIXTURE'))initial=RT_SOIL_OBJECTIVE;
return ui.Select({items:items,value:initial||RT_DEFAULT_OBJECTIVE});
}
function rtSample(image, region, mode, point) {
var redNirOnly = rtUsesRedNirOnly(mode);
image = ee.Image(image);
var projection = image.select('sur_refl_b01').projection();
var state = image.select('StateQA'), quality = image.select('QA');
var clear = state.bitwiseAnd(7).eq(0)
.and(state.rightShift(3).bitwiseAnd(7).eq(1))
.and(state.bitwiseAnd((3 << 8) | (1 << 10) | (1 << 12) | (1 << 13) | (1 << 15)).eq(0))
.and(quality.bitwiseAnd((1 << (redNirOnly ? 10 : 18)) - 1).eq(0));
var bands = ['sur_refl_b01', 'sur_refl_b02', 'sur_refl_b03', 'sur_refl_b04'];
var names = ['red', 'nir', 'blue', 'green'];
var count = redNirOnly ? 2 : 4;
var reflectance = image.select(bands.slice(0, count), names.slice(0, count)).multiply(.0001);
var angles = image.select(['SolarZenith', 'ViewZenith', 'RelativeAzimuth'],
['solar_zenith', 'view_zenith', 'relative_azimuth']).multiply(.01);
angles = angles.addBands(angles.select('relative_azimuth').abs(), null, true);
var valid = reflectance.gte(0).and(reflectance.lte(1)).reduce(ee.Reducer.min())
.and(angles.select(['solar_zenith', 'view_zenith']).gte(0).reduce(ee.Reducer.min()))
.and(angles.select(['solar_zenith', 'view_zenith']).lt(90).reduce(ee.Reducer.min()))
.and(angles.select('relative_azimuth').lte(180));
var screened = reflectance.addBands(angles).addBands(image.select('DayOfYear').rename('doy'))
.addBands(ee.Image.pixelCoordinates(projection)).updateMask(clear.and(valid));
var box = screened.sample({region: region, projection: projection, geometries: false, tileScale: 4});
if (!point) return box;
return ee.Dictionary({box: box.toList(box.size().max(1)), target: screened.reduceRegion({
reducer: ee.Reducer.first(), geometry: point, crs: projection
})});
}
function rtBox(longitude, latitude, km) {
var zone = Math.min(60, Math.floor((longitude + 180) / 6) + 1);
var projection = ee.Projection('EPSG:' + ((latitude >= 0 ? 32600 : 32700) + zone));
return ee.Geometry.Point([longitude, latitude]).buffer(km * 500, ee.ErrorMargin(1, 'projected'), projection)
.bounds(ee.ErrorMargin(1, 'projected'), projection);
}
function rtISODate(text) {
if (!/^\d{4}-\d{2}-\d{2}$/.test(text)) return null;
var value = Date.parse(text + 'T00:00:00Z');
return isFinite(value) && new Date(value).toISOString().slice(0, 10) === text ? value : null;
}
function rtGroups(features, year, start, end, mode) {
var groups = {}, seen = {};
features.forEach(function (feature) {
var p = feature.properties;
var stamp = Date.UTC(year, 0, p.doy);
if (!RT.valid(p, mode) || !isFinite(p.doy) || p.doy < 1 || p.doy > 366 ||
stamp < start || stamp > end) return;
p.date = new Date(stamp).toISOString().slice(0, 10);
var key = p.date + '/' + p.x + '/' + p.y;
if (seen[key]) return;
seen[key] = true;
if (!groups[p.date]) groups[p.date] = [];
groups[p.date].push(p);
});
return groups;
}
function rtApp() {
var previous = ui.root.widgets().getJsArray().slice();
var map = ui.Map();
map.setCenter(-120.966, 38.4309, 11);
var panel = ui.Panel({style: {width: '470px', padding: '10px'}});
var charts = ui.Panel();
ui.root.clear();
ui.root.add(ui.SplitPanel(panel, map));
panel.add(ui.Button('Return to ACCLIM', function(){token++;ui.root.widgets().reset(previous);}));
panel.add(ui.Label('ACCLIM-RT', {fontSize: '22px', fontWeight: 'bold'}));
panel.add(ui.Label('Whole-pixel foliage cover from Aqua MODIS reflectance. Each observation date has a shared fitted background.'));
var source = ui.Select({items: ['Coordinates / map click', 'FeatureCollection asset center'],
value: 'Coordinates / map click'});
var lat = ui.Textbox({value: '38.4309'}), lon = ui.Textbox({value: '-120.966'});
var asset = ui.Textbox({placeholder: 'projects/.../assets/...'});
var start = ui.Textbox({value: '2012-05-01'}), end = ui.Textbox({value: '2012-05-08'});
var box = ui.Textbox({value: '10'});
var tolerance = ui.Textbox({value: String(RT_NEAR_BEST_TOLERANCE)});
function field(label, widget) { panel.add(ui.Label(label)); panel.add(widget); }
field('Location source', source);
field('Latitude', lat); field('Longitude', lon); field('Asset (accessible to app users)', asset);
field('Start date (YYYY-MM-DD)', start); field('End date, inclusive (YYYY-MM-DD)', end);
field('Box side (km)', box);
var objective=rtObjectiveSelector(typeof UI!=='undefined' && UI.rtObjective ? UI.rtObjective.getValue() : RT_DEFAULT_OBJECTIVE,true);
field('PROSAIL fitting objective',objective);
field('Near-best objective tolerance (BRF-equivalent)', tolerance);
panel.add(ui.Label('MYD09A1 retains selected acquisitions within each 8-day composite. The fit uses their actual dates and angles. Leaf properties are fixed; fcover = 1 âˆ’ exp(âˆ’0.5 Ã— LAI).'));
var status = ui.Label('Ready.');
var run = ui.Button('Run ACCLIM-RT'), cancel = ui.Button('Cancel');
panel.add(ui.Panel([run, cancel], ui.Panel.Layout.flow('horizontal')));
panel.add(status); panel.add(charts);
var token = 0, cacheKey = '', samples = {};
var fits = {}, summaries = [], selected = null;
map.onClick(function (point) {
lat.setValue(point.lat.toFixed(6)); lon.setValue(point.lon.toFixed(6));
source.setValue('Coordinates / map click');
});
cancel.onClick(function () {
token++; run.setDisabled(false); render(); status.setValue('Cancelled. Completed dates remain available.');
});
function download(label, rows, name, holder) {
if (!rows.length) return;
var link = ui.Label('', {color: '#1a73e8'});
var button = ui.Button(label);
holder.add(button); holder.add(link);
button.onClick(function () {
var active = token;
button.setDisabled(true);
link.setValue('Preparing CSV...');
var fields = {};
rows.forEach(function (row) { Object.keys(row).forEach(function (key) { fields[key] = true; }); });
ee.FeatureCollection(rows.map(function (r) { return ee.Feature(null, r); }))
.getDownloadURL('CSV', Object.keys(fields), name, function (url, error) {
if (active !== token) return;
button.setDisabled(false);
if (error || !url) { link.setValue('CSV export failed: ' + String(error)); return; }
link.setValue('Download CSV'); link.setUrl(url);
});
});
}
function timeTable(rows, fields) {
return {cols: [{label: 'Date', type: 'date'}].concat(fields.map(function (field) {
return {label: field, type: 'number'};
})), rows: rows.map(function (row) {
var date = row.date.split('-');
return {c: [{v: new Date(Number(date[0]), Number(date[1]) - 1, Number(date[2]))}]
.concat(fields.map(function (field) { return {v: row[field]}; }))};
})};
}
function render() {
charts.clear();
var complete = summaries.filter(function (r) { return r.status === 'fitted'; });
if (!complete.length) {
download('Download date status CSV', summaries, 'acclim_rt_dates', charts);
return;
}
complete.sort(function (a, b) { return a.date.localeCompare(b.date); });
charts.add(ui.Chart(timeTable(complete, ['fcover', 'fcover_low', 'fcover_high'])).setChartType('LineChart')
.setOptions({title: 'Foliage cover', hAxis: {title: 'Date', format: 'yyyy-MM-dd'},
vAxis: {title: 'Fraction', viewWindow: {min: 0, max: 1}}, pointSize: 3, lineWidth: 1}));
charts.add(ui.Chart(timeTable(complete, ['rmse'])).setChartType('LineChart')
.setOptions({title: 'Reflectance RMSE', hAxis: {title: 'Date', format: 'yyyy-MM-dd'}, pointSize: 3}));
charts.add(ui.Label('Cover bounds span near-best backgrounds. Coverage is the percentage of native box pixels observed on that actual date.'));
download('Download date summary CSV', summaries, 'acclim_rt_dates', charts);
var dates = complete.map(function (r) { return r.date; });
var details = ui.Panel();
var chooser = ui.Select({items: dates, value: selected && fits[selected] ? selected : dates[0],
onChange: showDate});
charts.add(ui.Label('Inspect date')); charts.add(chooser); charts.add(details);
function showDate(day) {
selected = day;
details.clear();
var fit = fits[day];
var profile = {cols: [{label: 'Median fcover', type: 'number'}, {label: 'RMSE', type: 'number'}],
rows: fit.profile.map(function (r) { return {c: [{v: r.fcover}, {v: r.rmse}]}; })};
details.add(ui.Chart(profile).setChartType('ScatterChart')
.setOptions({title: day + ' â€” RMSE vs median fcover',
hAxis: {title: 'Median fcover'}, vAxis: {title: 'Reflectance RMSE'}, pointSize: 2, legend: 'none'}));
details.add(ui.Label('Background red ' + fit.background_red.toFixed(2) +
', NIR ' + fit.background_nir.toFixed(2) + '; median LAI ' + fit.lai.toFixed(2) +
'; ' + fit.pixels + ' pixels, ' + fit.geometries + ' distinct geometries.'));
download('Download pixel fcover CSV', fit.records, 'acclim_rt_pixels_' + day, details);
download('Download RMSEâ€“fcover CSV', fit.profile, 'acclim_rt_profile_' + day, details);
}
showDate(chooser.getValue());
}
run.onClick(function () {
var first = rtISODate(start.getValue()), last = rtISODate(end.getValue());
var km = Number(box.getValue()), tol = Number(tolerance.getValue());
if (first === null || last === null || first > last || !box.getValue().trim() ||
!isFinite(km) || km <= 0 || !tolerance.getValue().trim() || !isFinite(tol) || tol < 0) {
status.setValue('Enter valid dates, a positive box size, and a nonnegative RMSE tolerance.'); return;
}
var fitMode=objective.getValue(), twoStage=fitMode==='RED_NIR_FAPAR';
var blendParams=mergeParams(ACCLIM_PARAMS,{});
if(fitMode==='RED_NIR_SPECTRAL_BLEND' && typeof UI!=='undefined' && UI.vegetationParameters) {
['GE_scale','blend_exp','ndvi_exp_fapar'].forEach(function(key) {
var text=(UI.vegetationParameters[key].getValue()||'').trim();
blendParams[key]=text?Number(text):NaN;
});
}
var skyText=twoStage && typeof UI!=='undefined' && UI.rtDiffuse ? (UI.rtDiffuse.getValue()||'').trim() : '0.5';
var sky=Number(skyText);
if(twoStage && (!skyText || !isFinite(sky) || sky<0 || sky>1)){
status.setValue('Enter a diffuse PAR photon fraction between 0 and 1.'); return;
}
var maxText=twoStage && typeof UI!=='undefined' && UI.vegetationParameters ?
UI.vegetationParameters.EVI2max.getValue().trim() : String(ACCLIM_PARAMS.EVI2max);
var evi2Max=Number(maxText);
if(twoStage && (!maxText || !carbonFinite(evi2Max))){
status.setValue('Enter a finite EVI2max.'); return;
}
var active = ++token;
run.setDisabled(true);
fits = {}; summaries = []; selected = null; charts.clear();
function fail(error) {
if (active !== token) return;
run.setDisabled(false); status.setValue('Error: ' + String(error)); render();
}
function begin(longitude, latitude) {
if (active !== token) return;
var region = rtBox(longitude, latitude, km);
map.layers().reset([ui.Map.Layer(region, {color: 'yellow'}, 'Analysis box')]);
map.centerObject(region);
var key = [longitude, latitude, km, first, last, rtUsesRedNirOnly(fitMode)].join('/');
if (cacheKey !== key) { samples = {}; cacheKey = key; }
var collection = ee.ImageCollection('MODIS/061/MYD09A1')
.filterDate(ee.Date(first).advance(-7, 'day'), ee.Date(last).advance(1, 'day'))
.filterBounds(region).sort('system:time_start');
status.setValue('Finding Aqua MODIS composites...');
collection.aggregate_array('system:id').evaluate(function (ids, error) {
if (active !== token) return;
if (error) { fail(error); return; }
if (!ids.length) { fail('No Aqua MODIS composites in the requested range. Records begin July 2002.'); return; }
var projection = ee.Image(ids[0]).select('sur_refl_b01').projection();
ee.Image.pixelCoordinates(projection).sample({region: region, projection: projection,
geometries: false, tileScale: 4}).size().evaluate(function (total, countError) {
if (active !== token) return;
if (countError) { fail(countError); return; }
if (!total) { fail('No native MODIS pixel centers in this box.'); return; }
var position = 0, failures = 0, empty = 0;
function nextComposite() {
if (active !== token) return;
if (position === ids.length) {
run.setDisabled(false); render();
status.setValue('Finished: ' + Object.keys(fits).length + ' fitted dates; ' +
empty + ' composites without usable dates; ' + failures + ' failed composites.');
return;
}
var id = ids[position++];
status.setValue('Loading composite ' + position + ' / ' + ids.length + '...');
function received(data, fetchError) {
if (active !== token) return;
if (fetchError) {
failures++;
summaries.push({date: id.split('/').pop().replace(/_/g, '-'), status: 'fetch_error',
error: String(fetchError)});
ui.util.setTimeout(nextComposite, 0); return;
}
samples[id] = data;
var year = Number(id.split('/').pop().slice(0, 4));
var grouped = rtGroups(data.features, year, first, last, fitMode);
var days = Object.keys(grouped).sort(), index = 0;
if (!days.length) empty++;
function nextDate() {
if (active !== token) return;
if (index === days.length) { render(); ui.util.setTimeout(nextComposite, 0); return; }
var day = days[index++], pixels = grouped[day];
if (pixels.length < 4) {
summaries.push({date: day, status: 'insufficient_pixels', pixels: pixels.length,
coverage_percent: 100 * pixels.length / total});
ui.util.setTimeout(nextDate, 0); return;
}
var fit = RT.createFit(pixels,twoStage?RT_SOIL_OBJECTIVE:fitMode,null,null,null,blendParams), progress = 0;
var refitting = false;
function advance() {
if (active !== token) return;
try {
var done = fit.step();
progress++;
status.setValue(day + ': geometry ' + progress + ' / ' + fit.geometries +
'; composite ' + position + ' / ' + ids.length);
if (!done) { ui.util.setTimeout(advance, 0); return; }
if (twoStage && !refitting) {
var background=fit.higherCoverSolution(tol);
if(!rtValidEVI2Range(soilEVI2(background.background_red,background.background_nir),evi2Max)){
summaries.push({date:day,status:'invalid_evi2_bounds',pixels:pixels.length});
ui.util.setTimeout(nextDate,0); return;
}
var curve=rtFAPARCurve(background,latitude,rtISODate(day),sky);
if(!curve){
summaries.push({date:day,status:'no_daylight',pixels:pixels.length});
ui.util.setTimeout(nextDate,0); return;
}
fit=RT.createFit(pixels,fitMode,background,curve,evi2Max);
refitting=true;
progress=0;
ui.util.setTimeout(advance,0); return;
}
var result = fit.finish(tol);
fits[day] = result;
summaries.push({date: day, status: 'fitted', fcover: result.fcover,
fcover_mean: result.fcover_mean, fcover_low: result.fcover_low,
fcover_high: result.fcover_high, lai: result.lai, rmse: result.rmse, objective:fitMode, objective_score:result.objective_score, red_rmse:result.red_rmse, nir_rmse:result.nir_rmse, blue_rmse:result.blue_rmse, green_rmse:result.green_rmse, ndvi_rmse:result.ndvi_rmse, evi2_rmse:result.evi2_rmse,
background_red: result.background_red, background_nir: result.background_nir,
pixels: result.pixels, geometries: result.geometries,
coverage_percent: 100 * result.pixels / total, near_backgrounds: result.near_backgrounds,
rmse_tolerance: tol, latitude: latitude, longitude: longitude, box_km: km,
source: 'MODIS/061/MYD09A1', composite: id.split('/').pop()});
ui.util.setTimeout(nextDate, 0);
} catch (fitError) { fail(fitError); }
}
ui.util.setTimeout(advance, 0);
}
nextDate();
}
if (samples[id]) received(samples[id]);
else rtSample(ee.Image(id), region, fitMode).evaluate(received);
}
nextComposite();
});
});
}
if (source.getValue() === 'FeatureCollection asset center') {
if (!asset.getValue().trim()) { fail('Enter an asset ID.'); return; }
ee.FeatureCollection(asset.getValue().trim()).geometry().centroid(1).coordinates().evaluate(function (xy, error) {
if (active !== token) return;
if (error) { fail(error); return; }
begin(xy[0], xy[1]);
});
} else {
var latitude = Number(lat.getValue()), longitude = Number(lon.getValue());
if (!lat.getValue().trim() || !lon.getValue().trim() || !isFinite(latitude) || !isFinite(longitude) ||
latitude < -80 || latitude > 84 || longitude < -180 || longitude > 180) {
fail('Enter longitude âˆ’180 to 180 and latitude âˆ’80 to 84 (UTM box).'); return;
}
begin(longitude, latitude);
}
});
}
function rtCoverPeriods(observations, periods, gapDays) {
var obs = observations.slice().sort(function(a,b){return a.millis-b.millis;});
var j = 0, result = {};
periods.forEach(function(period) {
var values = [], measured = 0;
for (var t = period.millis; t < period.period_end_millis; t += 86400000) {
while (j < obs.length && obs[j].millis < t) j++;
var right = obs[j], left = obs[j-1];
if (right && right.millis === t) { values.push(right.cover); measured++; }
else if (right && left && right.millis-left.millis <= gapDays*86400000) {
values.push(left.cover + (right.cover-left.cover)*(t-left.millis)/(right.millis-left.millis));
}
}
var entry = {rt_observed_days:measured, rt_interpolated_days:values.length-measured,
rt_missing_pct:100*(1-values.length/period.period_days)};
if (values.length && (period.model_cadence==='monthly' || values.length===period.period_days)) {
entry.rt_fcover = period.model_cadence==='monthly' ? RT.median(values) :
values.reduce(function(a,b){return a+b;},0)/values.length;
}
result[period.date]=entry;
});
return result;
}
function evaluateModelRequest(value,request,stage,done) {
var retries=0;
function evaluate() {
if(request!==UI._requestId)return;
value.evaluate(function(result,error) {
if(request!==UI._requestId)return;
var message=error && (error.message||String(error));
if(message && /failed to contact earth engine servers/i.test(message) && retries<2) {
retries++;
setStatus(stage+' — retrying Earth Engine ('+retries+' of 2)...');
ui.util.setTimeout(evaluate,1000*retries);
return;
}
done(result,message?stage+': '+message:null);
});
}
evaluate();
}
function sampleDateBatches(cursor,stop,batchDays,request,stage,sample,done) {
var day=86400000, pending=[], completed=[], active=0, ended=false;
var backoff=false, limit=5;
function pump() {
if(ended||backoff||request!==UI._requestId)return;
while(active<limit&&(pending.length||cursor<stop)) {
if(pending.length)launch(pending.shift());
else {
var end=Math.min(cursor+batchDays*day,stop);
var task={start:cursor,end:end};
cursor=end;
launch(task);
}
if(ended||backoff)return;
}
if(!active) {
ended=true;
var rows=[];
completed.sort(function(a,b){return a.start-b.start;}).forEach(function(batch){
batch.rows.forEach(function(row){rows.push(row);});
});
done(rows);
}
}
function launch(task) {
active++;
var first=carbonDateString(task.start), last=carbonDateString(task.end-day);
var label=stage+' '+first+' to '+last;
setStatus(label+'…');
function settle(rows,error) {
if(ended||request!==UI._requestId)return;
active--;
if(error) {
if(/too many concurrent aggregations|too many requests/i.test(error)&&limit>1) {
limit--;
pending.unshift(task);
if(!backoff) {
backoff=true;
ui.util.setTimeout(function(){backoff=false;pump();},1000);
}
} else if(/memory (capacity|limit) exceeded/i.test(error) && task.end-task.start>day) {
var middle=task.start+Math.floor((task.end-task.start)/day/2)*day;
pending.push({start:task.start,end:middle},{start:middle,end:task.end});
} else if(/memory (capacity|limit) exceeded/i.test(error) && !task.tileScale) {
task.tileScale=16;
pending.push(task);
} else {
ended=true;
done(null,error);
return;
}
} else completed.push({start:task.start,rows:rows||[]});
pump();
}
try {
var fc=sample(first,last,task.tileScale);
var values=fc.toList(fc.size().max(1)).map(function(f){return ee.Feature(f).toDictionary();});
evaluateModelRequest(values,request,label,settle);
} catch(error) {settle(null,error.message);}
}
pump();
}
function fetchRTCover(geom,start,end,km,mode,tolerance,sky,evi2Max,blendParams,request,done) {
var gap = SATELLITE_SOURCES.MODIS8.gap;
var first = carbonDateMillis(start)-gap*86400000, last = carbonDateMillis(end)+gap*86400000;
var observations = [];
evaluateModelRequest(geom.centroid(1).coordinates(),request,'Locating PROSAIL target pixel',function(xy,error) {
if(request!==UI._requestId)return;
if(error){done(null,error);return;}
var region = rtBox(xy[0],xy[1],km);
var collection = ee.ImageCollection('MODIS/061/MYD09A1').filterBounds(region)
.filterDate(ee.Date(first).advance(-7,'day'),ee.Date(last).advance(1,'day')).sort('system:time_start');
evaluateModelRequest(collection.aggregate_array('system:id'),request,'Listing PROSAIL composites',function(ids,error) {
if(request!==UI._requestId)return;
if(error){done(null,error);return;}
var index=0;
function nextImage() {
if(request!==UI._requestId)return;
if(index===ids.length){done(observations);return;}
var id=ids[index++];
setStatus('Retrieving PROSAIL fcover: composite '+index+' of '+ids.length);
evaluateModelRequest(rtSample(ee.Image(id),region,mode,ee.Geometry.Point(xy)),request,'Sampling PROSAIL composite '+id.split('/').pop(),function(data,error) {
if(request!==UI._requestId)return;
if(error){done(null,error);return;}
var year=Number(id.split('/').pop().slice(0,4));
var target=data.target;
if(!target || !RT.valid(target,mode)){nextImage();return;}
var targetGroups=rtGroups([{properties:target}],year,first,last,mode);
var date=Object.keys(targetGroups)[0];
if(!date){nextImage();return;}
var groups=rtGroups(data.box,year,first,last,mode);
var pixels=groups[date];
if(!pixels || pixels.length<4){nextImage();return;}
var twoStage=mode==='RED_NIR_FAPAR';
var mixture=mode==='RED_NIR_LINEAR_MIXTURE';
var soilFitMode=(rtUsesGETarget(mode)||mode==='RED_NIR_FIPAR_BOUNDS')?RT_SOIL_OBJECTIVE:mode;
var fit=mixture?null:RT.createFit(pixels,twoStage?RT_SOIL_OBJECTIVE:soilFitMode,null,null,null,blendParams);
setStatus('Fitting '+(mixture?'linear mixture':'PROSAIL')+' soil background for '+date+' ('+pixels.length+' pixels)');
function advance() {
if(request!==UI._requestId)return;
try {
if(fit&&!fit.step()){ui.util.setTimeout(advance,0);return;}
var background=mixture?RT.fitMixtureSoil(pixels,tolerance):fit.higherCoverSolution(tolerance);
if(!background){ui.util.setTimeout(nextImage,0);return;}
if(twoStage && !rtValidEVI2Range(soilEVI2(background.background_red,background.background_nir),evi2Max)){
ui.util.setTimeout(nextImage,0);return;
}
var curve=twoStage?rtFAPARCurve(background,xy[1],carbonDateMillis(date),sky):null;
if(twoStage && !curve){ui.util.setTimeout(nextImage,0);return;}
var solution;
if(mixture)solution=rtLinearMixture(target,background);
else {
var pointFit=RT.createFit([target],soilFitMode,background,curve,evi2Max,blendParams);
pointFit.step();
solution=pointFit.higherCoverSolution(0);
}
if(!solution){ui.util.setTimeout(nextImage,0);return;}
var histogram=rtSinglePixelHistogram(Math.min(80,-20*Math.log(1-solution.cover)));
observations.push({millis:carbonDateMillis(date),cover:solution.cover,
mixture_brf:solution.mixture_brf,
index_bins:rtIndexBins([target],[solution.cover]),lai_histogram:histogram,
background_red:solution.background_red,background_nir:solution.background_nir,
pixel:target,latitude:xy[1],brf_rmse:solution.brf_rmse});
ui.util.setTimeout(nextImage,0);
} catch(e){done(null,e.message);}
}
advance();
});
}
nextImage();
});
});
}
function rtEqualDateLine(moments) {
var sx=0, sy=0, sxx=0, sxy=0, dates=moments.length, pixels=0;
moments.forEach(function(d){
sx+=d.x; sy+=d.y; sxx+=d.xx; sxy+=d.xy; pixels+=d.n;
});
var variance=dates ? sxx/dates-Math.pow(sx/dates,2) : 0;
if(variance<=1e-12)return null;
var slope=(sxy/dates-(sx/dates)*(sy/dates))/variance;
return {slope:slope,intercept:(sy-slope*sx)/dates,dates:dates,pixels:pixels};
}
function annualFAPARMedian(values) {
if (!values.length) return null;
var sorted=values.slice().sort(function(a,b){return a-b;}),n=sorted.length;
return n%2 ? sorted[(n-1)/2] : (sorted[n/2-1]+sorted[n/2])/2;
}
function annualFAPARPredictions(rows, multipliers, p, c3Only) {
var groups={};
rows.slice().sort(function(a,b){return a.millis-b.millis;}).forEach(function(r) {
if (!carbonFinite(r.FAPAR) || !carbonFinite(r.PredGPPmean)) return;
var year=rowModelYear(r),m=multipliers[year]===undefined?1:multipliers[year];
var base=carbonFinite(r.FAPAR_base)?r.FAPAR_base:r.FAPAR;
var fapar=Math.min(Math.max(0,base*m),1);
var intercepted=carbonFinite(r.FIPAR_NDVI)?r.FIPAR_NDVI:r.FIPAR;
var fipar = Math.max(fapar, intercepted);
if (!(r.Tday>0) || !carbonFinite(r.cica_mean)) return;
if (!(fipar>1e-9) || !(r.ca_mean>0) || !carbonFinite(r.zMet) || !carbonFinite(r.gamma_ppm)) return;
var gppFactor=r.fDgpp;
var transFactor=r.T_multiplier;
if (!(transFactor>0)) return;
var z=r.zMet*(fapar/fipar)*gppFactor/transFactor;
var gamma=r.gamma_ppm,ca=r.ca_mean,b=2*gamma+z-ca,c=-gamma*(z+2*ca),disc=Math.sqrt(Math.max(0,b*b-4*c));
var ci=b>=0 ? (-2*c)/(disc+b) : (-b+disc)/2;
var cica=ci/ca,mixture=0;
if (!c3Only) {
var pi=ci*r.Pmean/1e6;
var q3=r.fcold_mean/p.QRC3*(pi-r.gamma_star_mean)/(pi+2*r.gamma_star_mean);
var q4=r.fcold_mean/p.QRC4;
var g3=q3*fapar*r.PARday_mean*gppFactor,g4=q4*fapar*r.PARday_mean*gppFactor;
mixture=1/(1+Math.exp(p.C4frac_a*(g4/Math.max(1e-9,g3))+p.C4frac_b));
}
var value=(1-mixture)*cica+mixture*p.cicaC4;
if (carbonFinite(value)) {if(!groups[year])groups[year]=[];groups[year].push(value);}
});
var out={};Object.keys(groups).forEach(function(y){out[y]={median:annualFAPARMedian(groups[y]),n:groups[y].length};});return out;
}
function solveAnnualFAPAR(rows,p,c3Only) {
var factors={},report={},years={};
rows.forEach(function(r){var y=rowModelYear(r);if(!/^\d{4}$/.test(y))return;
if(!years[y])years[y]=[];
if(r.Tday>0&&carbonFinite(r.cica_mean))years[y].push(r.cica_mean);
});
var keys=Object.keys(years).sort();keys.forEach(function(y){factors[y]=1;});
for(var sweep=0;sweep<12;sweep++) {
keys.forEach(function(y){
if(!years[y].length)return;
var candidates=[],best={factor:1,error:Infinity};
function evaluate(m){var trial=mergeParams(factors,{});trial[y]=m;var v=annualFAPARPredictions(rows,trial,p,c3Only)[y];
if(!v||v.n!==years[y].length)return null;
var error=v.median-0.7;if(Math.abs(error)<best.error)best={factor:m,error:Math.abs(error)};
return error;
}
for(var i=0;i<=48;i++){var m=Math.pow(10,-4+i/6),e=evaluate(m);if(e!==null)candidates.push({m:m,e:e});}
for(var j=1;j<candidates.length;j++)if(candidates[j-1].e*candidates[j].e<=0){
var lo=candidates[j-1].m,hi=candidates[j].m,left=candidates[j-1].e;
for(var k=0;k<45;k++){var mid=Math.sqrt(lo*hi),err=evaluate(mid);if(err===null)break;if(Math.abs(err)<1e-8)break;if(left*err<=0)hi=mid;else{lo=mid;left=err;}}
}
factors[y]=best.error<=1e-5?best.factor:1;
});
var result=annualFAPARPredictions(rows,factors,p,c3Only),all=true;
keys.forEach(function(y){if(years[y].length&&(!result[y]||Math.abs(result[y].median-0.7)>1e-5))all=false;});
if(all)break;
}
var predicted=annualFAPARPredictions(rows,factors,p,c3Only);
keys.forEach(function(y){var v=predicted[y],ok=years[y].length&&v&&v.n===years[y].length&&Math.abs(v.median-0.7)<=1e-5;
report[y]={multiplier:factors[y],before:annualFAPARMedian(years[y]),predicted:v?v.median:null,n:years[y].length,
status:!years[y].length?'no eligible dates':ok?'solved':'no solution within multiplier bounds; unchanged'};
});
keys.forEach(function(y){if(report[y].status!=='solved'){factors[y]=1;report[y].multiplier=1;}});
return {multipliers:factors,report:report};
}
function requiresColorDiagnostics(p, needsRT, rtObjective) {
var fapar=p.faparMethod;
var geFapar=['FGE','FGE_ANNUAL_NDVI','NDVI_BLEND_ANNUAL_FGE','GE_NDVI_MIN','NDVI_BLEND'].indexOf(fapar)>=0;
var objective=rtObjective||RT_DEFAULT_OBJECTIVE;
return !!(p.offsetGEByYear || p.fitNDVIminGE || p.fiparMethod==='GE_BOUNDED' ||
['NGE_ANNUAL_NDVI','GCC_PRIME_ANNUAL_NDVI','FIPAR_ANNUAL_GE'].indexOf(fapar)>=0 ||
(p.fgreenSource==='GCC_PRIME' && (p.fgreen_exp_fipar>0 ||
(p.fgreen_exp_fapar>0 && (fapar==='FIPAR_SEASONAL'||usesDirectFIPARGreenness(p))))) ||
(p.fge_exp>0 && (geFapar || usesGEForFIPAR(p))) ||
(needsRT && rtUsesGETarget(objective) && (p.fge_exp>0 || objective==='RED_NIR_REL_GE')));
}
function runForGeometryAsync(geom,start,end,params,config,done) {
var request=UI._requestId, cfg=mergeParams(config,{});
if(cfg.southern===undefined){
evaluateModelRequest(geom.centroid(1).coordinates(),request,'Determining model year',function(xy,error){
if(request!==UI._requestId)return;
if(error){done(null,error);return;}
cfg.southern=xy[1]<0; if(config){config.southern=cfg.southern;config.longitude=xy[0];}
runForGeometryAsync(geom,start,end,params,cfg,done);
});
return;
}
var overrides = params || {};
var useRTSoilEVI2 = overrides.useRTSoilEVI2min === true;
var autoEVI2 = !useRTSoilEVI2 && overrides.autoSoilEVI2min === true;
params=mergeGreennessParams(overrides);
var configuredParams=JSON.parse(JSON.stringify(params));
if (usesAnnualFgeOffset(params.faparMethod)) params.offsetGEByYear=false;
if(params.faparMethod==='NDVI_GE_OFFSET')params.fitNDVIminGE=true;
var gePeriods=[],ndviFit,historicalFit;
var annualFAPARCalibration=null,annualFAPARPass=false;
function complete(rows){
if(params.calibrateAnnualFAPAR && !annualFAPARPass) {
if(params.useSharedFPAR){done(null,'Annual FAPAR calibration requires separate FAPAR/FIPAR.');return;}
runTimingStage('Annual FAPAR calibration');
annualFAPARCalibration=solveAnnualFAPAR(rows,params,true);
annualFAPARPass=true;
params.annualFAPARMultipliers=annualFAPARCalibration.multipliers;
cfg.modelParams=params;
setStatus('Annual FAPAR multipliers fitted; rerunning the full model once...');
simulate();return;
}
if(annualFAPARCalibration) {
var achieved={};rows.forEach(function(r){if(r.Tday>0&&carbonFinite(r.cica_mean)){var y=rowModelYear(r);if(!achieved[y])achieved[y]=[];achieved[y].push(r.cica_mean);}});
rows=rows.map(function(r){var d=mergeParams(r,{}),y=rowModelYear(r),fit=annualFAPARCalibration.report[y];
if(fit){d.FAPAR_annual_multiplier=fit.multiplier;d.FAPAR_ci_ca_target=0.7;d.FAPAR_ci_ca_before=fit.before;d.FAPAR_ci_ca_after=annualFAPARMedian(achieved[y]||[]);d.FAPAR_ci_ca_n=fit.n;d.FAPAR_ci_ca_fit_status=fit.status;
if(fit.status==='solved'&&(!carbonFinite(d.FAPAR_ci_ca_after)||Math.abs(d.FAPAR_ci_ca_after-0.7)>1e-4))d.FAPAR_ci_ca_fit_status='rerun median differs from target';}
return d;
});
}
gePeriods=normalizeGE(gePeriods);
var eviFit=geLinearFit(gePeriods,'EVI2_GE'),ndviDiagnosticFit=geLinearFit(gePeriods,'NDVI_GE');
var byDate={};gePeriods.forEach(function(r){byDate[r.date]=r;});
var spec=geSourceSpec(cfg.satelliteSource||'MODIS16');
var enriched=rows.map(function(r){var d=mergeParams(r,byDate[r.date]||{GE:null,EVI2_GE:null,NDVI_GE:null,NGE:null,GCC_prime:sampleColor?1:null,GE_available_pct:0});
if(params.fiparMethod==='GE_BOUNDED') {
var index=fiparFitIndex(params);
d.FIPAR_fit_index=index;
d['FIPAR_'+index+'min']=params.ge_min_fipar;
d['FIPAR_'+index+'max']=params.ge_max_fipar;
if(index==='GE' && carbonFinite(d.GE))
d.GE_normalized=(d.GE-params.ge_min_fipar)/(params.ge_max_fipar-params.ge_min_fipar);
}
d.evi2_min_ge=eviFit?eviFit.intercept:null;d.ndvi_min_ge=ndviDiagnosticFit?ndviDiagnosticFit.intercept:null;
d.NIRv=carbonFinite(d.nir)&&carbonFinite(d.NDVI)?d.nir*d.NDVI:null;
if(params.fiparMethod==='RT_NDVI') {
d.m_cover=params.m_cover; d.b_cover=params.b_cover;
d.cover_fit_dates=params.cover_fit_dates; d.cover_fit_pixels=params.cover_fit_pixels;
}
var absIndex=rtAbsIndex(params.faparMethod);
if(absIndex){
d['m_abs_'+absIndex]=params['m_abs_'+absIndex];d['b_abs_'+absIndex]=params['b_abs_'+absIndex];
d.abs_fit_dates=params.abs_fit_dates;d.abs_fit_pixels=params.abs_fit_pixels;
}
if(absorptionObs){
d.rt_fit_objective=cfg.rtObjective||RT_DEFAULT_OBJECTIVE;
var rt=absorptionByDate[r.date];
if(rt && carbonFinite(rt.rt_soil_red) && carbonFinite(rt.rt_soil_nir)){
d.rt_soil_red=rt.rt_soil_red;
d.rt_soil_nir=rt.rt_soil_nir;
d.rt_soil_evi2=rt.rt_soil_evi2;
['rt_obs_red','rt_obs_nir','rt_pred_red','rt_pred_nir','rt_obs_ndvi','rt_pred_ndvi','rt_obs_evi2','rt_pred_evi2'].forEach(function(key){
if(carbonFinite(rt[key]))d[key]=rt[key];
});
if(carbonFinite(rt.rt_fipar_lower))d.rt_fipar_lower=rt.rt_fipar_lower;
if(carbonFinite(rt.rt_fipar_upper))d.rt_fipar_upper=rt.rt_fipar_upper;
if(carbonFinite(rt.rt_refit_lai)){
d.rt_refit_lai=rt.rt_refit_lai;
if(carbonFinite(rt.FAPAR_chl_refit_target))d.FAPAR_chl_refit_target=rt.FAPAR_chl_refit_target;
if(carbonFinite(rt.rt_relGE_correlation)) {
var key=cfg.rtObjective==='RED_NIR_REL_BLEND'?'rt_blend_correlation':'rt_relGE_correlation';
d[key]=rt.rt_relGE_correlation;
}
}
if(carbonFinite(rt.rt_soil_ndvi))d.rt_soil_ndvi=rt.rt_soil_ndvi;
}
}
if(params.faparMethod==='KNDVI_TEMPORAL'){
d.kndvi_reference_start=refStart; d.kndvi_reference_end=refEnd;
}
if(params.faparMethod==='KNDVI_SPATIAL')d.kndvi_radius_km=sigmaRadius;
if(carbonFinite(d.red)&&carbonFinite(d.nir))d.albedo_red_nir=(d.red+d.nir)/2;
if(!sampledKNDVI(params.faparMethod)&&carbonFinite(d.albedo_red_nir)&&params.kndvi_sigma>0){
if(params.faparMethod==='KNDVI_NDVI_SIGMA'&&carbonFinite(d.NDVI)){
d.kndvi_sigma=(d.nir+d.red)/2;
var ndviKernel=Math.exp(-2*d.NDVI*d.NDVI);
d.kNDVI=(1-ndviKernel)/(1+ndviKernel);
}else{
d.kNDVI=fixedSigmaKNDVI(d.red,d.nir,params.kndvi_sigma);
d.kndvi_sigma=params.kndvi_sigma;
}
}
d.fabs=params.fabs;
d.GE_scale=params.GE_scale;d.ndvi_exp_fapar=params.ndvi_exp_fapar;d.ndvi_exp_fipar=params.fiparExponentMode==='ONE_PLUS_NDVI'?(carbonFinite(d.NDVI)?1+d.NDVI:null):params.ndvi_exp_fipar;d.EVI2min_parameter=useRTSoilEVI2?(carbonFinite(d.rt_soil_evi2)?d.rt_soil_evi2:null):params.EVI2min;d.EVI2max_parameter=params.EVI2max;
if (usesAnnualFgeOffset(params.faparMethod)) {
d.fge=params.fge_exp===0?1:carbonFinite(d.GE)?
(d.GE<0?-1:1)*Math.pow(Math.abs(d.GE/params.GE_scale),params.fge_exp):null;
} else {
d.fge=(params.fge_exp===0||carbonFinite(d.GE))?numericFge(d.GE,params):null;
}
if (params.faparMethod === 'NDVI' || params.faparMethod === 'FIPAR_SEASONAL' || params.faparMethod === 'KNDVI_NDVI_BLEND' || params.faparMethod === 'KNDVI_NDVI_MEAN' ||
params.fitVIMinP05 || params.fitNDVIminGE) {
d.ndvi_min_fapar = params.ndvi_min_fapar;
d.ndvi_max_fapar = params.ndvi_max_fapar;
if (params.faparMethod !== 'NDVI_GE_OFFSET') {
d.ndvi_exp_fapar_used = params.faparExponentMode === 'ONE_PLUS_NDVI' ?
(carbonFinite(d.NDVI) ? 1+d.NDVI : null) : params.ndvi_exp_fapar;
}
d.ndvi_min_fapar_source = params.fitVIMinP05 ? '10-year observed fifth percentile' :
params.fitNDVIminGE ? 'NDVI at GE′=0' : 'configured';
}
if (usesDedicatedFIPARNDVIBounds(params.fiparMethod)) {
d.ndvi_min_fipar = params.ndvi_min_fipar;
d.ndvi_max_fipar = params.ndvi_max_fipar;
d.ndvi_max_used = params.ndvi_max_fipar;
}
if (usesDedicatedFIPARNDVIBounds(params.fiparMethod)) {
d.ndvi_min_used = params.ndvi_min_fipar;
d.ndvi_min_source = 'configured FIPAR NDVI minimum';
}
if(historicalFit){d.ndvi_min_p05=historicalFit.ndvi;d.evi2_min_p05=historicalFit.evi2;d.vi_baseline_n=historicalFit.n;d.vi_baseline_start=historicalFit.start;d.vi_baseline_end=historicalFit.end;d.vi_baseline_first_observation=historicalFit.first;d.vi_baseline_last_observation=historicalFit.last;}
if(ndviFit){d.ndvi_min_fit_n=ndviFit.n;d.ndvi_min_fit_slope=ndviFit.slope;d.ndvi_min_fit_r2=ndviFit.r2;
d.ndvi_min_fit_extrapolated=ndviFit.extrapolated;d.ndvi_min_fit_start=start;d.ndvi_min_fit_end=end;}
d.GE_missing_for_GPP=((params.faparMethod==='FGE' || params.faparMethod==='FGE_ANNUAL_NDVI' || params.faparMethod==='NDVI_BLEND_ANNUAL_FGE' || params.faparMethod==='GE_NDVI_MIN' || params.faparMethod==='NDVI_BLEND' || usesGEForFIPAR(params)) && params.fge_exp>0)&&!carbonFinite(d.GE);d.fge_exp=params.fge_exp;
if(params.faparMethod==='FIPAR_ANNUAL_GE')d.GE_missing_for_GPP=!carbonFinite(d.FAPAR_GEprime);
d.GE_source=spec.label;d.GE_scale_m=spec.scale;d.GE_status=carbonFinite(d.GE)?'available':'unavailable';return d;
});
var appliedSettings={
model:params,
modelYearStart:cfg.southern?'June 1':'January 1',
reusedSampledInputs:!!saved,
sampledColorDiagnostics:!!sampleColor,
historicalVegetationFit:historicalFit,
ndviFit:ndviFit,
annualFAPARCalibration:annualFAPARCalibration && annualFAPARCalibration.report
};
done(cfg.returnRows?enriched:ee.FeatureCollection(enriched.map(function(r){return ee.Feature(geom,r);})).sort('millis'),
null, {configured:configuredParams, applied:appliedSettings, fitRows:runSettingsFitRows(enriched)});
}
function materialize(fc,stage,next,onError) {
var values=fc.toList(fc.size().max(1)).map(function(f){return ee.Feature(f).toDictionary();});
evaluateModelRequest(values,request,stage,function(rows,error) {
if(request!==UI._requestId)return;
if(error){if(onError)onError(error);else done(null,error);return;}
try {next(rows,ee.FeatureCollection(rows.map(function(r){return ee.Feature(geom,r);})));
} catch(error) {done(null,error.message);}
});
}
var geBoundsResolved=false;
function simulate() {
if(params.fiparMethod==='GE_BOUNDED' && !geBoundsResolved) {
var index=fiparFitIndex(params);
runTimingStage('Fitting FIPAR index bounds');
setStatus('Fitting scaled '+index+' to the NDVI and EVI2 midpoint...');
var calibration=assembleSelectedForcing(geom,start,end,mergeParams(cfg,{collectGEBounds:true}));
materialize(calibration,'Collecting paired '+index+', EVI2 and NDVI for FIPAR',function(rows){
var fit=fitScaledGE(rows,params.ge_min_fipar,params.ge_max_fipar,params.GE_scale,index);
if(!fit){done(null,'Scaled '+index+' requires paired data and a positive fitted slope or ordered manual bounds.');return;}
params.ge_min_fipar=fit.minimum;params.ge_max_fipar=fit.maximum;
cfg.modelParams=params;
geBoundsResolved=true;
simulate();
});
return;
}
runTimingStage('Earth Engine forcing assembly and transfer');
setStatus('Aligning satellite observations with weather timesteps...');
materialize(assembleSelectedForcing(geom,start,end,cfg),'Aligning satellite and weather inputs',function(rows,forcing) {
var geByDate={};gePeriods.forEach(function(r){geByDate[r.date]=r;});
rows=rows.map(function(r){var d=mergeParams(r,{}),g=geByDate[r.date];
d.GE=g&&carbonFinite(g.GE)?g.GE:null;
d.GCC_prime=g?g.GCC_prime:(sampleColor?1:null);
d.NGE=g?g.NGE:null;
d.GE_normalized=g&&carbonFinite(g.GE_normalized)?g.GE_normalized:null;
d.GE_missing_for_GPP=((params.faparMethod==='FGE' || params.faparMethod==='FGE_ANNUAL_NDVI' || params.faparMethod==='NDVI_BLEND_ANNUAL_FGE' || params.faparMethod==='GE_NDVI_MIN' || params.faparMethod==='NDVI_BLEND' || usesGEForFIPAR(params)) && params.fge_exp>0)&&!carbonFinite(d.GE);
if(params.faparMethod==='FIPAR_ANNUAL_GE') {
d.FAPAR_GEprime=g&&carbonFinite(g.FAPAR_GEprime)?g.FAPAR_GEprime:null;
d.GE_missing_for_GPP=d.FAPAR_GEprime===null;
}
if(d.GE_missing_for_GPP)d.model_valid=0;
if(cfg.neonEnergy) {
var obs=towerPeriodObservation(cfg.neonEnergy,d,start,end);
d.NEON_rav_count=obs.ravN;
if(obs.ravN&&d.model_valid) {
d.rn_method='NEON_RAV';d.weather_energy_basis='NEON H + T + E';
d.Rnday=obs.ravSum/obs.ravN;
d.Rndaily=d.Rnday*d.daylight_seconds/d.period_seconds;
}
}
return d;
});
if(params.kndviSigmaMode==='WARM_ALBEDO'){
var sigmaRow=rows.filter(function(r){return carbonFinite(r._warm_albedo_sigma)&&r._warm_albedo_sigma>0;})[0];
if(!sigmaRow){done(null,'Warm-period kNDVI sigma requires a positive mean albedo from valid periods with mean air temperature above 0 °C.');return;}
params.kndvi_sigma=sigmaRow._warm_albedo_sigma;
}
if(!rows.some(function(r){return r.model_valid===1||r.model_valid===true;})){complete(rows);return;}
runTimingStage('Browser physiology and fitted EVI2 diagnostics');
setStatus('Calculating native '+rows[0].model_cadence+' physiology in the browser...');
if(params.faparMethod==='EVI2_KNDVI_FIT'||params.faparMethod==='NDVI_KNDVI_FIT'){
params=mergeParams(params,fitFixedSigmaKNDVI(rows,params.kndvi_sigma,params.faparMethod==='NDVI_KNDVI_FIT'?'NDVI':'EVI2'));
}
var baseline=browserPhysiology(rows,params,rows[0].latitude,localPeakObservations);
runTimingStage('Near-surface soil-water bucket fit');
setStatus('Fitting soil-water buckets and calculating final diagnostics...');
var fitted=fitNativeBuckets(baseline.rows,params);
if(params.annualKNDVIGPP){
runTimingStage('Annual kNDVI GPP scaling');
fitted=applyAnnualKNDVIGPP(fitted,localPeakObservations,params);
}
runTimingStage('Final flux diagnostics');
complete(finishFluxRows(fitted,mergeParams(params,baseline.fit?{faparFit:baseline.fit}:{})));
});
}
cfg.timestep=cfg.timestep||(cfg.weatherPlan?cfg.weatherPlan.cadence:WEATHER_SOURCES[cfg.weatherSource||'TERRACLIMATE'].daily?'daily':'monthly');
var periods=selectedTimestepPeriods(start,end,cfg.timestep,cfg.southern);
cfg.periodCalendar=carbonRowsToFC(periods);
var first=start,last=end;
if(cfg.weatherPlan&&cfg.weatherPlan.records.length){
first=cfg.weatherPlan.records[0].data.date||cfg.weatherPlan.records[0].data.month+'-01';
var lastRecord=cfg.weatherPlan.records[cfg.weatherPlan.records.length-1].data;
if(lastRecord.period_days)last=carbonDateString(carbonDateMillis(lastRecord.date)+(lastRecord.period_days-1)*86400000);
}
var spec=SATELLITE_SOURCES[cfg.satelliteSource||'MODIS16'],pad=spec.gap+32;
var timeSigma=null, refStart=cfg.kndviRefStart, refEnd=cfg.kndviRefEnd;
if(params.faparMethod==='KNDVI_TEMPORAL'){
refStart=refStart===undefined?'2012-01-01':refStart;
refEnd=refEnd===undefined?'2012-12-31':refEnd;
if(rtISODate(refStart)===null||rtISODate(refEnd)===null||refEnd<refStart){
done(null,'Enter valid ordered temporal sigma reference dates (YYYY-MM-DD).');return;
}
timeSigma=temporalKNDVISigma(geom,cfg.satelliteSource||'MODIS16',refStart,refEnd);
}
var sigmaRegion=null, sigmaRadius=cfg.kndviRadiusKm===undefined?5:cfg.kndviRadiusKm;
if(params.faparMethod==='KNDVI_SPATIAL'){
if(!carbonFinite(sigmaRadius)||sigmaRadius<=0){done(null,'Enter a positive spatial sigma radius (km).');return;}
sigmaRegion=geom.centroid(1).buffer(sigmaRadius*1000,1);
}
var needsRT=useRTSoilEVI2 || rtAbsorptionMethod(params.faparMethod) || params.faparMethod==='PROSAIL' || params.fiparMethod==='PROSAIL' || params.fiparMethod==='RT_NDVI';
var needsColor=requiresColorDiagnostics(params,needsRT,cfg.rtObjective);
var sampleColor=needsColor||cfg.includeColorDiagnostics;
var inputKey=JSON.stringify(['ACCLIM-inputs-v11',geom.serialize(),start,end,first,last,
!!cfg.weatherPlan,cfg.weatherSource||'TERRACLIMATE',cfg.satelliteSource||'MODIS16',cfg.timestep]);
if(sampleColor)inputKey+=':color';
if(params.offsetGEByYear)inputKey+=':annual-ge-offset-v2';
if(params.faparMethod==='FIPAR_ANNUAL_GE')inputKey+=':fapar-annual-ge:'+JSON.stringify([params.fapar_ge_min,params.fapar_ge_max]);
if(timeSigma)inputKey+=':kndvi-temporal-v1:'+refStart+':'+refEnd;
if(sigmaRegion)inputKey+=':kndvi-spatial-wang-v2:'+sigmaRadius;
var store=cfg.inputStore||sessionInputStore;
var saved=cfg.refreshInputs?null:store.get(inputKey);
var weatherRows=[],diagnosticRows=null,localPeakObservations=null;
var absorptionObs=null, absorptionByDate={};
var retrieveRT=null;
function alignAndSimulate(rawSatellite) {
runTimingStage('Daily satellite interpolation');
var aligned=alignSatelliteRows(rawSatellite,first,last,cfg.satelliteSource||'MODIS16');
if(retrieveRT){
var retrieve=retrieveRT;
retrieveRT=null;
retrieve(function(){simulateAligned(aligned);});
return;
}
simulateAligned(aligned);
}
function simulateAligned(aligned) {
runTimingStage('Satellite period summaries and radiative transfer');
if(params.fgreenSource==='FAPAR_LOCAL_PEAKS'||params.annualKNDVIGPP)localPeakObservations=aligned.filter(function(row){
return row.satellite_status==='observed'&&carbonFinite(row.NDVI)&&carbonFinite(row.EVI2);
});
if(absorptionObs) {
var radiation={};
var tower=cfg.weatherPlan;
var source=tower?tower.records.map(function(e){return e.data;}):weatherRows;
var cadence=tower?tower.cadence:(WEATHER_SOURCES[cfg.weatherSource||'TERRACLIMATE'].daily?'daily':'monthly');
source.forEach(function(r){
var t=carbonDateMillis(r.date||r.month+'-01');
var days=r.period_days||(cadence==='monthly'?(Date.UTC(new Date(t).getUTCFullYear(),new Date(t).getUTCMonth()+1,1)-t)/86400000:1);
for(var i=0;i<days;i++)radiation[t+i*86400000]=r.SWRdaily;
});
var alignedByDay=null;
var jointTargets=null, relativeGE=null;
if(params.usePeriodChlRefit) {
alignedByDay={};
aligned.forEach(function(row){alignedByDay[row.millis]=row;});
}
if(cfg.rtObjective==='RED_NIR_REL_GE') {
relativeGE={};
gePeriods.forEach(function(row){if(carbonFinite(row.GE))relativeGE[row.date]=row.GE;});
alignedByDay=null;
} else if(rtUsesGETarget(cfg.rtObjective)) {
jointTargets={};
var geByDate={};
gePeriods.forEach(function(row){geByDate[row.date]=row.GE;});
periods.forEach(function(period){
var ge=geByDate[period.date];
if(params.fge_exp!==0 && !carbonFinite(ge))return;
var target=numericFge(ge,params);
if(rtUsesBlendedGETarget(cfg.rtObjective))target=rtBlendedChlorophyllTarget(period,alignedByDay,target,params);
if(carbonFinite(target))jointTargets[period.date]=target;
});
alignedByDay=null;
if(!Object.keys(jointTargets).length){done(null,'No usable observations for the selected chlorophyll absorption objective.');return;}
if(cfg.rtObjective==='RED_NIR_REL_BLEND') {
relativeGE=jointTargets;
jointTargets=null;
}
}
var absorption=rtAbsorptionPeriods(absorptionObs,periods,absorptionObs[0].latitude,cfg.rtDiffuse,radiation,alignedByDay,params.EVI2max,jointTargets,relativeGE,cfg.rtObjective==='RED_NIR_NDVI_BLEND_FGE',cfg.rtObjective==='RED_NIR_FIPAR_BOUNDS');
if(cfg.rtObjective==='RED_NIR_FIPAR_BOUNDS' && !Object.keys(absorption).some(function(date){return carbonFinite(absorption[date].rt_refit_lai);})) {
done(null,'No model periods support a PROSAIL fit with EVI2 < daytime FIPAR < NDVI.');return;
}
if(relativeGE && !Object.keys(absorption).some(function(date){return carbonFinite(absorption[date].rt_refit_lai);})) {
done(null,'The correlation objective needs at least three usable periods with varying '+(cfg.rtObjective==='RED_NIR_REL_BLEND'?'blend values':'green excess')+'.');return;
}
var cover=rtCoverPeriods(absorptionObs,periods,SATELLITE_SOURCES.MODIS8.gap);
Object.keys(absorption).forEach(function(d){absorption[d]=mergeParams(cover[d],absorption[d]);});
absorptionByDate=absorption;
cfg.rtPeriods=ee.Dictionary(absorption);
}
cfg.satelliteSummaries=ee.Dictionary(summarizeSatellitePeriods(periods,aligned,cfg.timestep==='monthly',sampledKNDVI(params.faparMethod)));
simulate();
}
function satelliteBatch() {
runTimingStage('Earth Engine satellite sampling');
sampleDateBatches(carbonDateMillis(first)-pad*86400000,carbonDateMillis(last)+(pad+1)*86400000,
90,request,'Sampling satellite reflectance',function(a,b,tileScale){
return sampleSatellite(geom,a,b,cfg.satelliteSource||'MODIS16',true,sigmaRegion,timeSigma,false,tileScale);
},function(rows,error){
if(error){done(null,error);return;}
if(diagnosticRows!==null) store.put(inputKey,{weather:weatherRows,satellite:rows,ge:diagnosticRows});
alignAndSimulate(rows);
});
}
function startInputs(){
var weatherKey=cfg.weatherSource||'TERRACLIMATE';
function useWeather(rows) {
var grid=aggregateWeatherPeriods(rows,periods,WEATHER_SOURCES[weatherKey].daily?'daily':'monthly');
var byDate={};
if(cfg.weatherPlan){
fillTowerWeather(cfg.weatherPlan,grid,weatherKey);
cfg.weatherPlan.records.forEach(function(entry){
var date=entry.data.date||entry.data.month+'-01';
if(!Object.prototype.hasOwnProperty.call(byDate,date))byDate[date]=modelTowerWeatherFeature(entry,geom).toDictionary();
});
} else grid.forEach(function(row){
if(!Object.prototype.hasOwnProperty.call(byDate,row.date))byDate[row.date]=row;
});
cfg.weatherByDate=ee.Dictionary(byDate);
}
if (saved) {
runTimingStage('Loading cached inputs and aligning weather');
setStatus('Reusing weather and satellite inputs for this location...');
weatherRows=saved.weather;useWeather(weatherRows);
alignAndSimulate(saved.satellite);
return;
}
{
runTimingStage('Earth Engine weather sampling');
setStatus('Sampling selected weather data...');
var weatherStart=WEATHER_SOURCES[weatherKey].daily?first:first.slice(0,7)+'-01';
materialize(sampleWeather(geom,weatherStart,last,weatherKey),'Sampling '+weatherKey+' weather',function(rows) {
weatherRows=rows;useWeather(rows);satelliteBatch();
});
}
}
function useGE(diagnostic,error){
diagnosticRows=error?null:diagnostic;
if(request!==UI._requestId)return;
if(error&&needsColor){done(null,error);return;}
try{
gePeriods=normalizeGE(diagnostic||[]);
cfg.gePeriods=ee.FeatureCollection(gePeriods.map(function(r){return ee.Feature(null,r);}));
if(params.fitNDVIminGE){ndviFit=ndviMinGEFit(gePeriods,params);params.ndvi_min_fapar=ndviFit.intercept;}
if(params.fitVIMinP05){
runTimingStage('Historical vegetation minima');
fetchHistoricalVIMinima(geom,start,cfg.satelliteSource||'MODIS16',params,request,function(fit,error){
if(error){done(null,error);return;}
historicalFit=fit;params.ndvi_min_fapar=fit.ndvi;params.EVI2min=fit.evi2;
cfg.modelParams=params;startInputs();
});return;
}
function prepareInputs() {
if (params.ndvi_max_fapar <= params.ndvi_min_fapar || (!useRTSoilEVI2 && params.EVI2max <= params.EVI2min)) {
done(null,'Each VI maximum must exceed its resolved minimum. Check vegetation parameters.');
return;
}
cfg.modelParams=params;
setStatus('Preparing model inputs…');
startInputs();
}
if (autoEVI2) {
runTimingStage('SoilGrids automatic EVI2 minimum');
fetchSoilGridsTexture(geom).evaluate(function(texture, error) {
if (request !== UI._requestId) return;
var soil = !error && texture && soilSpectralEstimate(texture);
if (!soil) {
done(null,'SoilGrids texture unavailable for this location. Clear Auto: SoilGrids texture and enter numerical VI minima to run.');
return;
}
if (autoEVI2) params.EVI2min = soil.evi2;
try { prepareInputs(); } catch (err) { done(null,err.message); }
});
} else {
prepareInputs();
}
}catch(error){done(null,error.message);}
}
function startModelInputs() {
if (!sampleColor) useGE([]);
else if (saved) useGE(saved.ge);
else {
runTimingStage('Earth Engine color index sampling');
fetchGEPeriods(geom,start,end,cfg.satelliteSource||'MODIS16',periods,request,useGE,
params.offsetGEByYear,cfg.southern,params.fapar_ge_min,params.fapar_ge_max,params.faparMethod==='FIPAR_ANNUAL_GE');
}
}
if(needsRT) {
if(cfg.rtDiffuse===undefined)cfg.rtDiffuse=.5;
if(!carbonFinite(cfg.rtDiffuse)||cfg.rtDiffuse<0||cfg.rtDiffuse>1){done(null,'Enter a diffuse PAR photon fraction between 0 and 1.');return;}
var km=cfg.rtBoxKm===undefined?10:cfg.rtBoxKm;
if(!isFinite(km)||km<=0){done(null,'Enter a positive PROSAIL box side in km.');return;}
var fitMode=cfg.rtObjective||RT_DEFAULT_OBJECTIVE;
var tolerance=cfg.rtCoverTolerance===undefined?0:cfg.rtCoverTolerance;
if(!carbonFinite(tolerance)||tolerance<0){done(null,'Enter a nonnegative higher-cover objective tolerance.');return;}
var blendKey=fitMode==='RED_NIR_SPECTRAL_BLEND'?[params.GE_scale,params.fge_exp,params.blend_exp,params.ndvi_exp_fapar]:null;
var rtKey=JSON.stringify(['RT-MYD09A1-point-cover-v7',fitMode==='RED_NIR_LINEAR_MIXTURE'?'MIXTURE_SOIL':fitMode,tolerance,blendKey,fitMode==='RED_NIR_FAPAR'?['chlorophyll-scaled-evi2',cfg.rtDiffuse,params.EVI2max]:null,geom.serialize(),km,start,end,
cfg.satelliteSource||'MODIS16',cfg.timestep,first,last]);
function useCover(obs,error,next) {
if(request!==UI._requestId)return;
if(error){done(null,error);return;}
if(!obs.length){done(null,'No valid target-pixel fits with same-day soil samples for the selected date range.');return;}
store.put(rtKey,obs);
absorptionObs=obs;
params.usePeriodChlRefit=fitMode==='RED_NIR_FAPAR'||fitMode==='RED_NIR_FIPAR_BOUNDS'||rtUsesGETarget(fitMode);
var absIndex=rtAbsIndex(params.faparMethod);
if(absIndex){
var absFit=rtFitDaylightLine(obs,carbonDateMillis(start),carbonDateMillis(end),cfg.rtDiffuse,absIndex,false);
if(!absFit){done(null,'Chlorophyll calibration needs matched daylight pixels with varying '+absIndex.toUpperCase()+' inside the selected dates.');return;}
params['m_abs_'+absIndex]=absFit.slope;params['b_abs_'+absIndex]=absFit.intercept;
params.abs_fit_dates=absFit.dates;params.abs_fit_pixels=absFit.pixels;
}
if(params.fiparMethod==='RT_NDVI') {
var line=rtFitDaylightLine(obs,carbonDateMillis(start),carbonDateMillis(end),cfg.rtDiffuse,'ndvi',true);
if(!line){done(null,'PROSAIL calibration needs matched pixels with varying NDVI inside the selected dates.');return;}
params=mergeParams(params,{m_cover:line.slope,b_cover:line.intercept,cover_fit_dates:line.dates,cover_fit_pixels:line.pixels});
}
cfg.modelParams=params;
next();
}
var cachedCover=cfg.refreshInputs?null:store.get(rtKey);
retrieveRT=function(next){
if(cachedCover){useCover(cachedCover,null,next);return;}
runTimingStage('Radiative transfer sampling and fitting');
fetchRTCover(geom,start,end,km,fitMode,tolerance,cfg.rtDiffuse,params.EVI2max,params,request,function(obs,error){useCover(obs,error,next);});
};
startModelInputs();
} else startModelInputs();
}
function runForGeometry(geom, startDate, endDate, paramOverrides, config) {
config = config || {};
if(paramOverrides && ['GE_BOUNDED','NDVI_EVI2_MEAN'].indexOf(paramOverrides.fiparMethod)>=0) {
config=mergeParams(config,{modelParams:mergeParams(config.modelParams||{},paramOverrides)});
}
var forcing = assembleSelectedForcing(geom,startDate,endDate,config);
var usable = forcing.filter(ee.Filter.eq('model_valid',1));
return ee.FeatureCollection(ee.Algorithms.If(usable.size().gt(0),
runACCLIM(forcing,paramOverrides),forcing));
}
function runAtPoint(lat, lon, startDate, endDate, paramOverrides, config) {
var point = ee.Geometry.Point([lon, lat]);
return runForGeometry(point, startDate, endDate, paramOverrides, config);
}
function runEnsemble(lat, lon, startDate, endDate, paramSamples) {
throw new Error(
'runEnsemble is a stub. Provide paramSamples sampled from prior, then ' +
'call runAtPoint for each. Aggregate client-side after .getInfo().'
);
}
function mcmcCalibrate(forcingFC, observationsFC, priors, mcmcConfig) {
throw new Error('mcmcCalibrate is a stub. See JSDoc for the planned interface.');
}
function kgmlPredict(acclimOutputFC, observationsFC, mlConfig) {
throw new Error('kgmlPredict is a stub. See JSDoc for the planned interface.');
}
var CARBON_UNITS = { dayMs: 86400000, gramsCPerMol: 12,
squareMetresPerAcre: 4046.86, poundsPerKilogram: 2.20462 };
function carbonDateMillis(s) {
if (!/^\d{4}-\d{2}-\d{2}$/.test(s)) throw new Error('Use YYYY-MM-DD dates.');
var parts = s.split('-');
var ms = Date.UTC(+parts[0], +parts[1] - 1, +parts[2]);
if (carbonDateString(ms) !== s) throw new Error('Invalid calendar date: ' + s);
return ms;
}
function carbonDateString(ms) { return new Date(ms).toISOString().slice(0, 10); }
function carbonFinite(x) { return typeof x === 'number' && isFinite(x); }
function carbonMonthKey(ms) {
var d = new Date(ms);
return d.getUTCFullYear() * 12 + d.getUTCMonth();
}
function carbonClamp(x) { return Math.max(0, Math.min(1, x)); }
function carbonAllocation(context, p) {
context = context || {};
var bands = ['AFG', 'PFG', 'SHR', 'TRE'];
var coversOK = bands.every(function(k) {
return carbonFinite(context[k]) && context[k] >= 0 && context[k] <= 100;
});
var herb = coversOK ? context.AFG + context.PFG : null;
var total = coversOK ? herb + context.SHR + context.TRE : null;
var share = total > 0 ? herb / total : null;
var matOK = context.temperatureMonths === 12 && carbonFinite(context.MAT);
var above = matOK ? carbonClamp(p.fANPP_intercept + p.fANPP_slope * context.MAT) : null;
return {
RAP_AFG_pct: coversOK ? context.AFG : null,
RAP_PFG_pct: coversOK ? context.PFG : null,
RAP_SHR_pct: coversOK ? context.SHR : null,
RAP_TRE_pct: coversOK ? context.TRE : null,
RAP_herbaceousCover: coversOK ? herb / 100 : null,
herbaceousNPPFraction: share,
shrubNPPFraction: total > 0 ? context.SHR / total : null,
treeNPPFraction: total > 0 ? context.TRE / total : null, MAT: matOK ? context.MAT : null,
fANPP: above, fBNPP: above === null ? null : 1 - above,
rootShootRatio: above > 0 ? (1 - above) / above : null,
carbonToBiomass: p.carbonToBiomass,
carbonFractionDryMatter: 1 / p.carbonToBiomass,
allocationStatus: !coversOK ? 'missing_RAP_cover' :
!(total > 0) ? 'zero_vegetation_cover' : !matOK ? 'missing_full_year_temperature' : 'cover_proxy'
};
}
function alignSatelliteRows(observations,start,end,key) {
var spec=SATELLITE_SOURCES[key],groups={};
observations.forEach(function(r){var k=String(r.millis),n=r.satellite_observation_count||1;
if(!groups[k])groups[k]={millis:r.millis,red:0,nir:0,n:0,ge:0,geN:0,kSum:0,sigmaSum:0,kN:0};
groups[k].red+=r.red*n;groups[k].nir+=r.nir*n;groups[k].n+=n;
if(carbonFinite(r.kNDVI)&&carbonFinite(r.kndvi_sigma)){
groups[k].kSum+=n*r.kNDVI;groups[k].sigmaSum+=n*r.kndvi_sigma;groups[k].kN+=n;
}
if(carbonFinite(r.GE)){var gn=r.GE_observation_count||n;groups[k].ge+=r.GE*gn;groups[k].geN+=gn;}
});
var obs=Object.keys(groups).map(function(k){var g=groups[k];return {millis:g.millis,red:g.red/g.n,nir:g.nir/g.n,kNDVI:g.kN?g.kSum/g.kN:null,kndvi_sigma:g.kN?g.sigmaSum/g.kN:null,GE:g.geN?g.ge/g.geN:null};})
.sort(function(a,b){return a.millis-b.millis;}),rows=[],j=0;
for(var t=carbonDateMillis(start);t<=carbonDateMillis(end);t+=86400000) {
while(j<obs.length && obs[j].millis<t)j++;
var r=obs[j],l=r&&r.millis===t?r:obs[j-1];
var gap=l&&r?(r.millis-l.millis)/86400000:null,valid=l&&r&&gap<=spec.gap,same=valid&&gap===0;
var row={date:carbonDateString(t),millis:t,GE_available_pct:0,satellite_source:key,satellite_scale_m:spec.scale,
satellite_date_basis:spec.kind==='vi'?'pixel observation date':spec.days===1?'observation date':'composite midpoint',
satellite_status:valid?(same?'observed':'interpolated'):'unavailable',satellite_missing_pct:same?0:100,
satellite_unavailable_pct:valid?0:100,satellite_gap_days:valid?gap:null,satellite_max_gap_days:spec.gap,
satellite_left_date:valid?carbonDateString(l.millis):null,satellite_right_date:valid?carbonDateString(r.millis):null};
if(valid) {
var w=gap?(t-l.millis)/(r.millis-l.millis):0;
if(carbonFinite(l.kNDVI)&&carbonFinite(r.kNDVI)){
row.kNDVI=l.kNDVI+(r.kNDVI-l.kNDVI)*w;
row.kndvi_sigma=l.kndvi_sigma+(r.kndvi_sigma-l.kndvi_sigma)*w;
}
row.red=l.red+(r.red-l.red)*w;row.nir=l.nir+(r.nir-l.nir)*w;
if(carbonFinite(l.GE)&&carbonFinite(r.GE)){row.GE=l.GE+(r.GE-l.GE)*w;row.GE_available_pct=100;}
row.NDVI=(row.nir-row.red)/(row.nir+row.red);
row.EVI2=Math.max(0,Math.min(1,2.5*(row.nir-row.red)/(row.nir+2.4*row.red+1)));
}
rows.push(row);
}
return rows;
}
function aggregateModelMonths(rows) {
if (!rows.length || rows[0].model_cadence === 'monthly') return rows;
if(rows[0].model_cadence==='weekly'){
var expanded=[];
rows.forEach(function(r){var days=nativePeriodSeconds(r)/86400;
for(var i=0;i<days;i++){
var d=mergeParams(r,{});d.date=carbonDateString(carbonDateMillis(r.date)+i*86400000);
d.period_days=1;d.period_seconds=86400;d.daylight_seconds=nativeDaylightSeconds(r)/days;d.model_cadence='daily';
['precip','GPP_period_gC_m2','NPP_period_gC_m2','ET_period_mm','T_period_mm','E_period_mm','I_period_mm'].forEach(function(k){d[k]=carbonFinite(r[k])?r[k]/days:null;});
expanded.push(d);
}
});
return aggregateModelMonths(expanded).map(function(r){r.model_cadence='weekly';r.aggregation='weekly simulation allocated by calendar-day overlap';return r;});
}
var groups={};rows.forEach(function(r){var k=r.date.slice(0,7);if(!groups[k])groups[k]=[];groups[k].push(r);});
return Object.keys(groups).sort().map(function(k) {
var list=groups[k], result={}, fields={};
list.forEach(function(r){Object.keys(r).forEach(function(f){fields[f]=true;});});
Object.keys(fields).forEach(function(f) {
var numeric=list.filter(function(r){return carbonFinite(r[f]);});
if(numeric.length) {
var total=0,weight=0;
var daylight=/^(PredGPP|GPPmax|Amax|PredLE|PT_mean|PARday|Rnday|WUE|gs$|rs$|cica)/.test(f);
numeric.forEach(function(r){var w=daylight?(r.daylength||0):1;total+=r[f]*w;weight+=w;});
result[f]=weight?total/weight:null;
} else {
var first=list[0][f];result[f]=list.every(function(r){return r[f]===first;})?first:'mixed';
if(first===null||first===undefined)result[f]=null;
}
});
result.date=k+'-01';result.millis=carbonDateMillis(result.date);result['system:time_start']=result.millis;
result.year=Number(k.slice(0,4));result.month=Number(k.slice(5));
result.period_seconds=list.reduce(function(a,r){return a+nativePeriodSeconds(r);},0);
result.daylight_seconds=list.reduce(function(a,r){return a+nativeDaylightSeconds(r);},0);
result.period_days=result.period_seconds/86400;
result.period_start_millis=carbonDateMillis(list[0].date);result.period_end_millis=result.period_start_millis+result.period_seconds*1000;
result.model_cadence='daily';result.output_cadence='monthly';
result.aggregation='daily simulation; daytime flux means weighted by daylight duration';
result.valid_model_days=list.filter(function(r){return carbonFinite(r.PredGPPmean);}).length;
result.model_missing_pct=100*(1-result.valid_model_days/list.length);
result.Tdaily_valid_days=list.filter(function(r){return carbonFinite(r.Tdaily);}).length;
['precip','GPPdaily','NPPdaily'].forEach(function(f) {
var valid=list.filter(function(r){return carbonFinite(r[f]);});
var sum=valid.reduce(function(a,r){return a+r[f];},0);
var name=f==='precip'?'precip':f.replace('daily','_period_gC_m2');
result[name]=valid.length===list.length?sum:null;
result[name+'_available_sum']=valid.length?sum:null;
});
['ET_period_mm','T_period_mm','E_period_mm','I_period_mm'].forEach(function(f){
var valid=list.filter(function(r){return carbonFinite(r[f]);});
result[f]=valid.length===list.length?valid.reduce(function(a,r){return a+r[f];},0):null;
});
result.precip_units='mm/represented period';
return result;
});
}
function nativeNPPChartRows(nativeRows,daily) {
var byDate={};daily.forEach(function(r){byDate[r.date]=r;});
return nativeRows.map(function(r){
var out={date:r.date},a=carbonDateMillis(r.date),b=a+nativePeriodSeconds(r)*1000,days=[];
for(var t=a;t<b;t+=86400000){var day=byDate[carbonDateString(t)];if(day)days.push(day);}
['NPPdaily','NPPgrass','NPPshrub','NPPtree'].forEach(function(k){
var valid=days.filter(function(d){return carbonFinite(d[k]);});
out[k]=valid.length?valid.reduce(function(sum,d){return sum+d[k];},0)/valid.length:null;
});return out;
});
}
function towerObservedAlpha(days,row) {
var t=0, energy=0, count=0;
days.forEach(function(day){
if(!(day.heatN>0)||!carbonFinite(day.heatTJ)||!carbonFinite(day.heatEqJ))return;
t+=day.heatTJ;energy+=day.heatEqJ;count+=day.heatN;
});
var result={alpha_obs:null,alpha_obs_interval_count:0,alpha_obs_transpiration_J_m2:null,
alpha_obs_equilibrium_J_m2:null,alpha_obs_energy_source:'NEON H + ET, scaled by FIPAR'};
if(!count || row.model_valid===false || row.model_valid===0 || !carbonFinite(row.FIPAR) || row.FIPAR<0 || row.FIPAR>1)return result;
var equilibrium=row.FIPAR*energy;
result.alpha_obs_interval_count=count;
result.alpha_obs_transpiration_J_m2=t;
result.alpha_obs_equilibrium_J_m2=equilibrium;
if(equilibrium>0)result.alpha_obs=t/equilibrium;
return result;
}
function alphaWindowsFromDaily(rows,start,end,cadence) {
var byDate={};
rows.forEach(function(row){byDate[row.date]=row;});
return selectedTimestepPeriods(start,end,cadence,rows.some(function(r){return r.latitude<0;})).map(function(period){
var t=0, e=0, count=0, source=null;
for(var millis=period.millis;millis<period.period_end_millis;millis+=86400000){
var row=byDate[carbonDateString(millis)];
if(row && row.alpha_obs_interval_count>0 && carbonFinite(row.alpha_obs_equilibrium_J_m2)){
t+=row.alpha_obs_transpiration_J_m2;
e+=row.alpha_obs_equilibrium_J_m2;
count+=row.alpha_obs_interval_count;source=row.alpha_obs_transpiration_source;
}
}
return {date:period.date,alpha_obs:e>0?t/e:null,alpha_obs_interval_count:count,
alpha_obs_transpiration_J_m2:count?t:null,alpha_obs_equilibrium_J_m2:count?e:null,alpha_obs_transpiration_source:source,
alpha_obs_energy_source:'NEON H + ET, scaled by FIPAR'};
});
}
function towerPeriodObservation(tower,row,start,end) {
var a=Math.max(carbonDateMillis(row.date),carbonDateMillis(start));
var b=Math.min(carbonDateMillis(row.date)+nativePeriodSeconds(row)*1000,carbonDateMillis(end)+86400000);
var days=tower.daily.filter(function(d){var t=carbonDateMillis(d.date);return t>=a&&t<b;});
var m={sum:0,n:0,secondSum:0,secondN:0,daylight:0,leSum:0,leN:0,total:0,unknownLight:0,absent:0,ravSum:0,ravLeSum:0,ravN:0};
days.forEach(function(d){Object.keys(m).forEach(function(k){m[k]+=carbonFinite(d[k])?d[k]:0;});});
if(tower.transpirationVariable) {
m.alpha=towerObservedAlpha(days,row);
['T','E'].forEach(function(k){
var sum=0,n=0;
days.forEach(function(d){
var count=d['neon'+k+'N'],value=d['neon'+k+'Sum'];
if(count>0&&carbonFinite(value)){sum+=value;n+=count;}
});
m['neon'+k]=n?sum/n*86400/2450000:null;
});
}
m.gpp=m.n?m.sum/m.n:null;m.secondGpp=m.secondN?m.secondSum/m.secondN:null;
m.leET=m.leN?m.leSum/m.leN*86400/2450000:null;
m.missingPct=m.daylight?100*(1-m.n/m.daylight):null;
m.secondMissingPct=m.daylight?100*(1-m.secondN/m.daylight):null;
var expected=Math.max(0,(b-a)/60000/tower.intervalMinutes);m.leMissingPct=expected?100*(1-m.leN/expected):null;
return m;
}
function nativeBiomassChartRows(nativeRows,daily) {
var byDate={};daily.forEach(function(r){byDate[r.date]=r;});
var conversion=0.001*CARBON_UNITS.poundsPerKilogram*CARBON_UNITS.squareMetresPerAcre;
return nativeRows.map(function(r){
var a=carbonDateMillis(r.date),b=a+nativePeriodSeconds(r)*1000,days=[];
for(var t=a;t<b;t+=86400000){var d=byDate[carbonDateString(t)];if(d)days.push(d);}
var above=days.filter(function(d){return carbonFinite(d.HerbaceousAGBdaily);});
var below=days.map(function(d){return carbonFinite(d.NPPgrass)&&carbonFinite(d.fBNPP)?d.NPPgrass*d.fBNPP*d.carbonToBiomass*conversion:null;}).filter(carbonFinite);
return {date:r.date,HerbaceousAGBmean:above.length?above.reduce(function(sum,d){return sum+d.HerbaceousAGBdaily;},0)/above.length:null,
HerbaceousBGBmean:below.length?below.reduce(function(sum,n){return sum+n;},0)/below.length:null,
HerbaceousAGBcumulative_gC_m2:days.length?days[days.length-1].HerbaceousAGBcumulative_gC_m2:null};
});
}
function monthlyNPPChartRows(daily) {
var groups={};
daily.forEach(function(r){var key=r.date.slice(0,7);if(!groups[key])groups[key]=[];groups[key].push(r);});
return Object.keys(groups).sort().map(function(key){
var out={date:key+'-01'};
['NPPdaily','NPPgrass','NPPshrub','NPPtree'].forEach(function(field){
var valid=groups[key].filter(function(r){return carbonFinite(r[field]);});
out[field]=valid.length?valid.reduce(function(sum,r){return sum+r[field];},0)/valid.length:null;
});
return out;
});
}
function carbonSummaryRows(daily,annual) {
var groups={};daily.forEach(function(r){var key=annual?(r.model_year_start||r.date.slice(0,4)+'-01-01'):r.date.slice(0,7);if(!groups[key])groups[key]=[];groups[key].push(r);});
return Object.keys(groups).sort().map(function(k) {
var rows=groups[k],year=Number(k.slice(0,4)),month=Number(k.slice(5,7))-1;
var first=Date.UTC(year,month,1),last=annual?Date.UTC(year+1,month,1):Date.UTC(year,month+1,1);
var expected=(last-first)/86400000, out={date:carbonDateString(first),year:year,
expected_days:expected,requested_days:rows.length,output_cadence:annual?'annual':'monthly'};
['GPPdaily','NPPdaily','NPPgrass','NPPshrub','NPPtree'].forEach(function(f) {
var valid=rows.filter(function(r){return carbonFinite(r[f]);});
var sum=valid.reduce(function(a,r){return a+r[f];},0),name=f.replace('daily','')+'_gC_m2';
out[name]=valid.length===expected?sum:null;out[name+'_available_sum']=valid.length?sum:null;
out[f+'_missing_pct']=100*(1-valid.length/rows.length);out[f+'_coverage_pct']=100*valid.length/expected;
});
return out;
});
}
function nativeBucketPeriod(sm,capacity,precip,potential) {
var q=potential/capacity,surplus=precip-potential,gap=Math.max(0,capacity-sm)/Math.max(surplus,1e-12),x=q*gap;
var logRatio=x<1e-5?1-x/2+x*x/3:Math.log(1+x)/Math.max(x,1e-30);
var t=surplus>0?Math.min(1,gap*logRatio):1,z=q*t,decay=Math.exp(-z);
var phi=z<1e-4?1-z/2+z*z/6-z*z*z/24:(1-decay)/Math.max(z,1e-30);
var psi=z<1e-4?.5-z/6+z*z/24-z*z*z/120:(1-phi)/Math.max(z,1e-30);
var mean=Math.max(0,Math.min(capacity,sm*t*phi+precip*t*t*psi+capacity*(1-t)));
var evaporation=potential*mean/capacity,overflow=Math.max(0,surplus)*(1-t);
return {meanSM:mean,fraction:mean/capacity,evaporation:evaporation,overflow:overflow,
endSM:Math.max(0,Math.min(capacity,sm+precip-evaporation-overflow))};
}
function nativeBucketBridge(input) {
var fields=['_bucket_rain','_bucket_demand','_bucket_surface','PT_dry_soil','PT_mean','FIPAR','fwet_mean','fSM_mean',
'PredLEsday_mean','PredLEday_mean','PredLEcday_mean','PredLEiday_mean'];
var rows=input.map(function(r) {
var f=mergeParams(r,{}),valid=['PT_dry_soil','daylength'].every(function(k){return carbonFinite(f[k]);});
var demand=f.PT_dry_soil;
f.period_seconds=nativePeriodSeconds(f);f.period_days=f.period_seconds/86400;
f.daylight_seconds=nativeDaylightSeconds(f);
f._bucket_rain=carbonFinite(f.precip)?f.precip/f.period_seconds:null;
f._bucket_demand=valid?Math.max(0,demand)*f.daylight_seconds/f.period_seconds/2450000:null;
f._bucket_surface=valid?0:null;
f.bucket_forcing_missing_pct=f.bucket_forcing_missing_pct>0||fields.some(function(k){return !carbonFinite(f[k]);})?100:0;
return f;
}).sort(function(a,b){return a.millis-b.millis;});
fields.slice(1).forEach(function(k) {
var valid=rows.filter(function(r){return carbonFinite(r[k]);}),j=0;
rows.forEach(function(r) {
while(j<valid.length&&valid[j].millis<r.millis)j++;
if(carbonFinite(r[k]))return;
var l=valid[j-1],right=valid[j];
if(l&&right)r[k]=l[k]+(right[k]-l[k])*(r.millis-l.millis)/(right.millis-l.millis);
});
});
rows.forEach(function(r) {
r.precip=carbonFinite(r._bucket_rain)?r._bucket_rain*r.period_seconds:null;
r.bucket_fit_observed=r.bucket_forcing_missing_pct?0:1;
r.bucket_forcing_status=!carbonFinite(r.precip)?'missing_precipitation':!r.bucket_forcing_missing_pct?'supplied':fields.every(function(k){return carbonFinite(r[k]);})?'interpolated':'unavailable';
});
return rows;
}
function nativeBucketTrajectory(rows,capacity,history) {
var sm=capacity,sse=0,weight=0,out=[];
rows.forEach(function(r) {
if(!r._bucket_valid) {
var bridge=!carbonFinite(r.precip)&&carbonFinite(r.fSM_mean);
if(bridge)sm=capacity*Math.max(0,Math.min(1,r.fSM_mean));
if(history)out.push(mergeParams(r,{SM_gap_bridge:bridge?sm:null}));
return;
}
var conversion=r.daylight_seconds/2450000;
var p=nativeBucketPeriod(sm,capacity,r.precip,r._bucket_demand*r.period_seconds);
var soilLE=r.PT_dry_soil*p.fraction,totalLE=r._bucket_surface+soilLE;
var w=r.PT_dry_soil>0 && r.bucket_fit_observed===1?r.period_seconds:0;
sse+=Math.pow(totalLE-r.PredLEsday_mean,2)*w;weight+=w;
if(history)out.push(mergeParams(r,{SM:sm,SM_mean:p.meanSM,SM_end:p.endSM,SMmax:capacity,
fSM_start:sm/capacity,SM_units:'mm effective evaporative storage',fSM_mean:p.fraction,
fSM_RHVPD:r.fSM_mean,PredLEsday_RHVPD:r.PredLEsday_mean,PredLEday_RHVPD:r.PredLEday_mean,
PredLEs_surface_mean:r._bucket_surface,PredLEs_soil_mean:soilLE,
Esoil_period:p.evaporation,Esurface_period:r._bucket_surface*conversion,bucket_overflow:p.overflow,
bucket_water_limited:r._bucket_demand>0&&p.fraction<1?1:0,
SM_integration:'analytic period mean; uniform precipitation within period',
PredLEsday_mean:totalLE,PredLEday_mean:r.PredLEcday_mean+r.PredLEiday_mean+totalLE}));
sm=p.endSM;
});
return {mse:sse/Math.max(1,weight),weight:weight,history:out};
}
function nativeFitBucket(input,options) {
var cfg=mergeParams(SOIL_BUCKET,options||{});
if(!(cfg.minimum>0&&cfg.maximum>cfg.minimum&&cfg.initial>=cfg.minimum&&cfg.initial<=cfg.maximum&&cfg.gridSize>=3&&cfg.gridSize%1===0))throw new Error('Invalid bucket capacity settings.');
var rows=nativeBucketBridge(input),required=['precip','period_days','daylength','fwet_mean','PT_mean','FIPAR','fSM_mean',
'PredLEsday_mean','PredLEday_mean','PredLEcday_mean','PredLEiday_mean','_bucket_demand','_bucket_surface'];
function valid(r){return required.every(function(k){return carbonFinite(r[k]);})&&r.precip>=0&&r.period_seconds>0&&r.daylight_seconds>0&&r.daylight_seconds<=r.period_seconds&&r.daylength>0&&r.daylength<=24&&r.fwet_mean>=0&&r.fwet_mean<=1&&r.FIPAR>=0&&r.FIPAR<=1&&r.fSM_mean>=0&&r.fSM_mean<=1;}
var fitRows=rows.filter(function(r){return (r._bucket_valid=valid(r));}),last=rows[rows.length-1];
var eligible=fitRows.length&&last.millis+last.period_seconds*1000-rows[0].millis>=365*86400000;
var best={capacity:cfg.initial,mse:0},spread=0,informative=false,apply=false,allFull=false;
function score(cap){return {capacity:cap,mse:nativeBucketTrajectory(rows,cap,false).mse};}
if(eligible) {
var lo=Math.log(cfg.minimum),hi=Math.log(cfg.maximum),step=(hi-lo)/(cfg.gridSize-1);
best=score(cfg.initial);var min=Infinity,max=-Infinity;
for(var i=0;i<cfg.gridSize;i++){var candidate=score(Math.exp(lo+i*step));min=Math.min(min,candidate.mse);max=Math.max(max,candidate.mse);if(candidate.mse<best.mse)best=candidate;}
spread=max-min;
for(var pass=0;pass<3;pass++){
var center=Math.log(best.capacity),challenger=best;
for(var j=-4;j<=4;j++){var refined=score(Math.exp(Math.max(lo,Math.min(hi,center+j*step/4))));if(refined.mse<challenger.mse)challenger=refined;}
best=challenger;step/=4;
}
informative=spread>1e-8&&nativeBucketTrajectory(rows,best.capacity,false).weight>0;
allFull=fitRows.every(function(r){return r.precip>=Math.max(0,r.PT_dry_soil)*r.daylight_seconds/2450000;});
apply=informative&&!allFull;
}
var boundary=best.capacity<=cfg.minimum*1.001||best.capacity>=cfg.maximum/1.001;
var status=allFull?'unconstrained_full_bucket':!eligible?'baseline_requires_year_span':
informative?(boundary?'fitted_at_search_boundary':'fitted'):'baseline_unidentifiable_capacity';
var fitted=apply?nativeBucketTrajectory(rows,best.capacity,true).history:fitRows.map(function(r){
var f=mergeParams(r,{fSM_RHVPD:r.fSM_mean,PredLEsday_RHVPD:r.PredLEsday_mean,PredLEday_RHVPD:r.PredLEday_mean});
if(allFull){var full=r.PT_dry_soil;
f.fSM_mean=1;f.fSM_start=1;f.PredLEsday_mean=full;f.PredLEday_mean=full+r.PredLEcday_mean+r.PredLEiday_mean;}
return f;
});
var totalSeconds=rows.reduce(function(a,r){return a+r.period_seconds;},0);
var missing=rows.reduce(function(a,r){return a+r.period_seconds*r.bucket_forcing_missing_pct;},0)/Math.max(1e-9,totalSeconds);
return (apply?fitted:fitted.concat(rows.filter(function(r){return !r._bucket_valid;}))).sort(function(a,b){return a.millis-b.millis;}).map(function(r){return mergeParams(r,{
SMmax:apply?best.capacity:null,SM_fit_status:carbonFinite(r.precip)?status:'baseline_missing_precipitation',SM_fit_RMSE:apply&&carbonFinite(r.precip)?Math.sqrt(best.mse):null,SM_initial_guess:cfg.initial,SM_search_min:cfg.minimum,SM_search_max:cfg.maximum,
SM_initialization:'full initially; RH–VPD bridges missing rain',precip_units:'mm/period',bucket_record_missing_pct:missing});});
}
function fitNativeBuckets(input,params) {
var p=mergeParams(ACCLIM_PARAMS,params||{}),near=nativeFitBucket(input,p.soilBucket);
runTimingStage('ET-effective soil-water bucket fit');
var proxy=near.map(function(r){var f={};['date','millis','precip','period_days','period_seconds','daylight_seconds','daylength','fwet_mean','PT_mean','fSM_mean','model_valid','bucket_forcing_missing_pct','bucket_fit_observed'].forEach(function(k){f[k]=r[k];});
var reference=carbonFinite(r.PredLEday_RHVPD)?r.PredLEday_RHVPD:r.PredLEday_mean;
return mergeParams(f,{FIPAR:0,PT_dry_soil:r.PT_mean*(1-r.fwet_mean),fSM_mean:carbonFinite(r.fSM_RHVPD)?r.fSM_RHVPD:r.fSM_mean,PredLEsday_mean:reference,PredLEday_mean:reference,PredLEcday_mean:0,PredLEiday_mean:0});});
var et=nativeFitBucket(proxy,p.etBucket);
return near.map(function(r,i){var e=et[i],hasFit=carbonFinite(e.SMmax),full=e.SM_fit_status==='unconstrained_full_bucket';
function fitted(k){return hasFit?e[k]:null;}function moisture(k){return full?e[k]:fitted(k);}
var result=mergeParams(r,{SM_et:fitted('SM'),SM_et_mean:fitted('SM_mean'),SM_et_end:fitted('SM_end'),SMmax_et:fitted('SMmax'),SM_et_gap_bridge:fitted('SM_gap_bridge'),
fSM_et_mean:moisture('fSM_mean'),fSM_et_start:moisture('fSM_start'),PredLE_ETeffective:moisture('PredLEsday_mean'),PredLE_ETreference:carbonFinite(r.PredLEday_RHVPD)?r.PredLEday_RHVPD:r.PredLEday_mean,
ETbucket_period:fitted('Esoil_period'),ETsurface_period:fitted('Esurface_period'),ETbucket_overflow:fitted('bucket_overflow'),
SM_et_fit_status:e.SM_fit_status,SM_et_fit_RMSE:e.SM_fit_RMSE,SM_et_initial_guess:e.SM_initial_guess,SM_et_search_min:e.SM_search_min,
SM_et_search_max:e.SM_search_max,SM_et_initialization:e.SM_initialization,SM_et_integration:fitted('SM_integration'),
SM_et_units:'mm effective ET storage',ETbucket_period_units:'mm/period'});
Object.keys(result).forEach(function(k){if(result[k]===undefined)result[k]=null;});
return result;
});
}
function buildCarbonProducts(monthlyRows, annualRows, startDate, endDate, overrides) {
var p = mergeParams(ACCLIM_PARAMS, overrides || {});
if (!carbonFinite(p.CUEplant) || p.CUEplant < 0 || p.CUEplant > 1)
throw new Error('CUEplant must be between 0 and 1.');
if (!carbonFinite(p.carbonToBiomass) || p.carbonToBiomass < 1)
throw new Error('carbonToBiomass must be finite and at least 1.');
var start = carbonDateMillis(startDate), end = carbonDateMillis(endDate);
if (end < start) throw new Error('End date must be on or after start date.');
var dayMs = CARBON_UNITS.dayMs;
var conversion = 0.001 * CARBON_UNITS.poundsPerKilogram * CARBON_UNITS.squareMetresPerAcre;
var annual={},allocations={};
annualRows.forEach(function(r){annual[r.year]=r;});
var byDay=periodCarbonByDay(monthlyRows,start,end);
var southern=monthlyRows.some(function(r){return r.latitude<0;});
var daily = [], windows = {}, periods = [];
for (var ms=start;ms<=end;ms+=dayMs) {
var date=new Date(ms),year=date.getUTCFullYear();
var current=byDay[carbonDateString(ms)],gpp=current?current.gpp:null;
var mode=current?current.mode:'missing_weather_period';
var modelStart=modelYearStart(carbonDateString(ms),southern), key=year+'-'+modelStart;
var thermal=annual[+modelStart.slice(0,4)];
if (!allocations[key]) allocations[key]=carbonAllocation(mergeParams(annual[year]||{},{MAT:thermal&&thermal.MAT}),p);
var a=allocations[key];
var npp = carbonFinite(gpp) ? gpp * p.CUEplant : null;
var biomass = carbonFinite(npp) && a.allocationStatus === 'cover_proxy' ?
npp * a.herbaceousNPPFraction * a.fANPP * p.carbonToBiomass * conversion : null;
var row = mergeParams(a, {
date: carbonDateString(ms), millis: ms, 'system:time_start': ms,
year: year, model_year_start:modelStart, weather_source:current ? current.weather_source : null, GPPdaily: gpp, NPPdaily: npp, CUEplant: p.CUEplant,
NPPgrass: carbonFinite(npp) && carbonFinite(a.herbaceousNPPFraction) ? npp * a.herbaceousNPPFraction : null,
NPPshrub: carbonFinite(npp) && carbonFinite(a.shrubNPPFraction) ? npp * a.shrubNPPFraction : null,
NPPtree: carbonFinite(npp) && carbonFinite(a.treeNPPFraction) ? npp * a.treeNPPFraction : null,
NPPgrass_units: 'gC/m2/day', NPPshrub_units: 'gC/m2/day', NPPtree_units: 'gC/m2/day',
HerbaceousAGBdaily: biomass, interpolation: mode,
GPPdaily_units: 'gC/m2/day', NPPdaily_units: 'gC/m2/day',
HerbaceousAGBdaily_units: 'lb dry matter/acre/day'
});
daily.push(row);
var jan1 = Date.UTC(year, 0, 1), nextJan1 = Date.UTC(year + 1, 0, 1);
var index = Math.floor((ms - jan1) / dayMs / 16);
var windowStart = jan1 + index * 16 * dayMs;
var windowEnd = Math.min(windowStart + 16 * dayMs, nextJan1);
var windowKey = String(windowStart);
if (!windows[windowKey]) {
windows[windowKey] = { start: windowStart, end: windowEnd, year: year,
index: index, requested: 0, valid: 0, biomassValid: 0, held: 0,
gpp: 0, npp: 0, biomass: 0, belowground: 0, allocation:a };
periods.push(windows[windowKey]);
}
var w = windows[windowKey];
w.requested++;
if (mode === 'allocated_from_weather_period') w.held++;
if (carbonFinite(npp)) { w.valid++; w.gpp += gpp; w.npp += npp; }
if (carbonFinite(biomass)) { w.biomassValid++; w.biomass += biomass; w.belowground += npp * a.herbaceousNPPFraction * a.fBNPP * p.carbonToBiomass * conversion; }
}
var npp16day = periods.map(function(w) {
var expected = (w.end - w.start) / dayMs;
var complete = w.valid === expected;
var biomassComplete = w.biomassValid === expected;
return mergeParams(w.allocation, {
date: carbonDateString(w.end - dayMs), year: w.year,
millis: w.end - dayMs, 'system:time_start': w.start,
period: w.index + 1, windowStart: carbonDateString(w.start),
windowEnd: carbonDateString(w.end - dayMs),
windowMidpoint: carbonDateString(w.start + (w.end - w.start) / 2),
windowEndExclusive: carbonDateString(w.end),
windowDays: expected, requestedDays: w.requested, validDays: w.valid,
biomassValidDays: w.biomassValid, heldDays: w.held,
completeWindow: complete ? 1 : 0, biomassCompleteWindow: biomassComplete ? 1 : 0,
CUEplant: p.CUEplant,
GPP16day_gC_m2: complete ? w.gpp : null,
NPP16day_gC_m2: complete ? w.npp : null,
NPP16day: complete ? w.npp * conversion : null,
HerbaceousAGB16day: biomassComplete ? w.biomass : null,
HerbaceousBGB16day: biomassComplete ? w.belowground : null,
HerbaceousBGB16day_units: 'lb dry matter/acre/window',
NPPpartial_lbC_acre: w.valid ? w.npp * conversion : null,
HerbaceousAGBpartial_lb_acre: w.biomassValid ? w.biomass : null,
NPP16day_units: 'lb C/acre/window',
HerbaceousAGB16day_units: 'lb dry matter/acre/window'
});
});
var cumulative = 0, cumulativeComplete = true, cumulativeByDate = {}, cumulativeYear = null;
daily.forEach(function(r) {
if (r.model_year_start !== cumulativeYear) {
cumulativeYear = r.model_year_start;
cumulative = 0;
cumulativeComplete = true;
}
if (!carbonFinite(r.HerbaceousAGBdaily)) cumulativeComplete = false;
if (cumulativeComplete) cumulative += r.HerbaceousAGBdaily / (r.carbonToBiomass * conversion);
r.HerbaceousAGBcumulative_gC_m2 = cumulativeComplete ? cumulative : null;
r.HerbaceousAGBcumulative_units = 'gC/m2';
r.cumulativeStart = startDate > r.model_year_start ? startDate : r.model_year_start;
cumulativeByDate[r.date] = r.HerbaceousAGBcumulative_gC_m2;
});
npp16day.forEach(function(r) {
r.model_year_start=modelYearStart(r.date,southern);
r.HerbaceousAGBcumulative_gC_m2 = cumulativeByDate.hasOwnProperty(r.date) ? cumulativeByDate[r.date] : null;
r.HerbaceousAGBcumulative_mid_gC_m2 = cumulativeByDate.hasOwnProperty(r.windowMidpoint) ?
cumulativeByDate[r.windowMidpoint] : null;
r.HerbaceousAGBcumulative_units = 'gC/m2';
r.cumulativeStart = startDate > r.model_year_start ? startDate : r.model_year_start;
});
return { daily: daily, npp16day: npp16day };
}
function fetchCarbonAnnualContext(geom, startDate, endDate, config) {
config = config || {};
var startYear = +modelYearStart(startDate,config.southern).slice(0,4), endYear = +endDate.slice(0,4);
var rows = [];
for (var y = startYear; y <= endYear; y++) {
var jan1=ee.Date.fromYMD(y,1,1), yearStart=ee.Date.fromYMD(y,config.southern?6:1,1), yearEnd=yearStart.advance(1,'year');
var coverIC=ee.ImageCollection(DATASETS.RAP_COVER).filterDate(jan1,jan1.advance(1,'year'));
var blankCover = ee.Image.constant([0, 0, 0, 0]).rename(['AFG', 'PFG', 'SHR', 'TRE'])
.updateMask(ee.Image.constant(0));
var cover = ee.Image(ee.Algorithms.If(coverIC.size().gt(0), coverIC.first(), blankCover))
.select(['AFG', 'PFG', 'SHR', 'TRE']).reduceRegion({
reducer: ee.Reducer.mean(), geometry: geom, scale: 30, maxPixels: 1e10, tileScale: 4
});
if (config.weatherPlan) {
rows.push(ee.Feature(null,cover.combine(ee.Dictionary(towerAnnualTemperature(config.weatherPlan,y,config.southern))).combine(ee.Dictionary({year:y,coverImages:coverIC.size()}))));
continue;
}
var weather=sampleWeather(geom,yearStart,yearEnd.advance(-1,'day'),config.weatherSource||'TERRACLIMATE');
var validWeather=weather.filter(ee.Filter.notNull(['Tdaily'])).map(function(f){return f.set('_tdays',f.getNumber('Tdaily').multiply(f.getNumber('period_days')));});
var days=ee.Number(validWeather.aggregate_sum('period_days'));
var mat=ee.Algorithms.If(days.eq(yearEnd.difference(yearStart,'day')),ee.Number(validWeather.aggregate_sum('_tdays')).divide(days.max(1)),null);
rows.push(ee.Feature(null,cover.combine(ee.Dictionary({MAT:mat,year:y,temperatureMonths:12,temperature_days:days,coverImages:coverIC.size()}))));
}
return ee.FeatureCollection(rows);
}
function carbonRowsToFC(rows) {
return ee.FeatureCollection(rows.map(function(r) { return ee.Feature(null, r); }));
}
function fetchSoilGridsTexture(geom) {
function depthMean(name) {
var layers = ee.Image('projects/soilgrids-isric/' + name + '_mean');
var valid = layers.updateMask(layers.gte(0).and(layers.lte(1000)));
return valid.select(name + '_0-5cm_mean').multiply(5)
.add(valid.select(name + '_5-15cm_mean').multiply(10))
.add(valid.select(name + '_15-30cm_mean').multiply(15))
.divide(300).rename(name + '_0_30cm_pct');
}
var sand = depthMean('sand');
return sand.addBands(depthMean('silt')).addBands(depthMean('clay')).reduceRegion({
reducer: ee.Reducer.mean(), geometry: geom, crs: sand.projection(),
scale: 250, maxPixels: 1e10, tileScale: 4});
}
function soilSpectralEstimate(texture) {
var sand = texture.sand_0_30cm_pct, silt = texture.silt_0_30cm_pct, clay = texture.clay_0_30cm_pct;
var valid = [sand, silt, clay].every(function(x) { return carbonFinite(x) && x >= 0 && x <= 100; });
var total = sand + silt + clay;
if (!valid || total <= 0) return null;
var red = (0.26 * sand + 0.32 * silt + 0.26 * clay) / total;
var nir = (0.37 * sand + 0.42 * silt + 0.33 * clay) / total;
return {red: red, nir: nir, ndvi: (nir - red) / (nir + red),
evi2: 2.5 * (nir - red) / (nir + 2.4 * red + 1)};
}
function relativeAWCFromSand(sandPercent) {
return carbonFinite(sandPercent) && sandPercent >= 0 && sandPercent <= 100 ?
1 - 0.0075 * sandPercent : null;
}
function addSoilMoistureChart(output, geom, requestId, regionName, info) {
var baseTitle = regionChartTitle('Soil Moisture - Near Surface', regionName);
var options = {title: baseTitle, chartArea: {top: 100},
hAxis: {title: 'Date'},
vAxes: {0: {title: 'Extractable soil moisture (mm)', viewWindow: {min: 0}},
1: {title: 'Precipitation (mm)', viewWindow: {min: 0},
gridlines: {color: 'transparent'}, minorGridlines: {color: 'transparent'}}},
seriesType: 'line',
series: {0: {targetAxisIndex: 0, color: '#8D6E63'},
1: {targetAxisIndex: 0, color: '#757575', lineDashStyle: [4, 4]},
2: {targetAxisIndex: 1, type: 'bars', color: '#64B5F6'}},
lineWidth: 1.5, pointSize: 0};
var chart = ui.Chart.feature.byFeature(output, 'date', ['SM_mean', 'SMmax', 'precip'])
.setChartType('ComboChart').setOptions(options);
addResultChart(chart);
options.title = baseTitle + '\n' + depthChartLabel(info, 'effective_soil_evaporation_depth_cm', 'Effective source depth');
options.chartArea.top = 110;
chart.setOptions(options);
addChartNote(soilChartFooter(info, 'SM_r2'));
}
function annualCarbonNote(rows, fields, labels) {
var years = {};
rows.forEach(function(r) {
var year = r.model_year_start||r.date.slice(0, 4)+'-01-01';
if (!years[year]) years[year] = {};
years[year][r.date] = r;
});
return fields.map(function(field, index) {
var totals = Object.keys(years).sort().map(function(year) {
var sum = 0, complete = true;
var first=carbonDateMillis(year),d=new Date(first);
var end=Date.UTC(d.getUTCFullYear()+1,d.getUTCMonth(),1);
for (var ms = first; ms < end; ms += 86400000) {
var key = new Date(ms).toISOString().slice(0, 10);
var row = years[year][key];
if (!row || !carbonFinite(row[field])) complete = false;
else sum += row[field];
}
return (year.slice(5)==='01-01'?year.slice(0,4):year) + ': ' + (complete ? sum.toFixed(1) : 'unavailable (incomplete year/data)');
});
return 'Annual ' + labels[index] + ' (gC/m²/yr): ' + totals.join('; ');
}).join('\n');
}
function annualClimateNote(rows, start, end, variable, southern) {
var years = {};
rows.forEach(function(row) {
var year = modelYearStart(row.date,southern);
if (!years[year]) years[year] = {};
years[year][row.date.slice(0, 7)] = row;
});
var values = Object.keys(years).sort().map(function(year) {
var months = years[year], sum = 0, days = 0;
var a=new Date(carbonDateMillis(year)),y=a.getUTCFullYear(),m0=a.getUTCMonth();
var complete=start<=year&&end>=carbonDateString(Date.UTC(y+1,m0,0));
for(var m=0;m<12;m++){
var row=months[carbonDateString(Date.UTC(y,m0+m,1)).slice(0,7)];
var n=new Date(Date.UTC(y,m0+m+1,0)).getUTCDate();
if (!row || !carbonFinite(row[variable])) { complete = false; continue; }
if(variable==='Tdaily' && row.model_cadence==='daily' && row.Tdaily_valid_days!==n)complete=false;
sum += row[variable] * (variable === 'Tdaily' ? n : 1);
days += n;
}
return (southern?year:year.slice(0,4)) + ': ' + (complete ? (variable === 'Tdaily' ? sum / days : sum).toFixed(1) +
(variable === 'Tdaily' ? ' °C' : ' mm/year') : 'unavailable (incomplete year/data)');
});
return (variable === 'Tdaily' ? 'Mean annual air temperature (24-hour): ' : 'Annual precipitation: ') + values.join('; ');
}
function geSourceSpec(key) {
var s=SATELLITE_SOURCES[key];
if(key.indexOf('MODIS')===0){var daily=key==='MODIS1';return {modis:true,daily:daily,scale:500,gap:32,
ids:daily?['MODIS/061/MOD09GA','MODIS/061/MYD09GA']:['MODIS/061/MOD09A1','MODIS/061/MYD09A1'],
label:daily?'MOD09GA / MYD09GA (500 m, daily)':'MOD09A1 / MYD09A1 (500 m, 8-day; actual observation dates)'};}
return {modis:false,scale:s.scale,gap:s.gap,label:s.label};
}
function normalizedGreenExcess(red,green,blue) {
var twiceGreen=green.multiply(2);
var denominator=twiceGreen.add(red).add(blue);
return twiceGreen.subtract(red).subtract(blue).divide(denominator)
.updateMask(denominator.gt(0)).rename('NGE');
}
function greenChromaticCoordinate(red,green,blue) {
var denominator=red.add(green).add(blue);
return green.divide(denominator).updateMask(denominator.gt(0)).rename('GCC');
}
function geDiagnosticBands(red,nir,green,blue,mask) {
[red,nir,green,blue].forEach(function(b){mask=mask.and(b.gte(0)).and(b.lte(1)).and(b.mask());});
mask=mask.and(red.add(nir).gt(0));
return green.multiply(2).subtract(red).subtract(blue).rename('GE')
.addBands(normalizedGreenExcess(red,green,blue))
.addBands(greenChromaticCoordinate(red,green,blue))
.addBands(nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(1)).rename('EVI2_GE'))
.addBands(nir.subtract(red).divide(nir.add(red)).rename('NDVI_GE')).updateMask(mask);
}
function sampleGEDiagnostics(geom,start,end,key,tileScale) {
var spec=geSourceSpec(key),images;
if(spec.modis){
images=ee.ImageCollection([]);
spec.ids.forEach(function(id){images=images.merge(ee.ImageCollection(id).filterBounds(geom).filterDate(start,ee.Date(end).advance(1,'day')).map(function(img){
var d=ee.Date(img.get('system:time_start')),qa=img.select(spec.daily?'QC_500m':'QA'),state=img.select(spec.daily?'state_1km':'StateQA');
var mask=clearModisState(state).and(state.rightShift(3).bitwiseAnd(7).eq(1))
.and(state.rightShift(6).bitwiseAnd(3).lt(3)).and(qa.bitwiseAnd(3).eq(0)).and(qa.rightShift(2).bitwiseAnd(65535).eq(0));
var out=geDiagnosticBands(img.select('sur_refl_b01').multiply(0.0001),img.select('sur_refl_b02').multiply(0.0001),
img.select('sur_refl_b04').multiply(0.0001),img.select('sur_refl_b03').multiply(0.0001),mask);
var day=spec.daily?ee.Image.constant(d.millis().divide(86400000)):
img.select('DayOfYear').subtract(1).add(ee.Date.fromYMD(d.get('year'),1,1).millis().divide(86400000));
return out.addBands(day.rename('observation_day')).set({sample_millis:d.millis()});
}));});
} else {
images=satelliteImages(geom,ee.Date(start),ee.Date(end).advance(1,'day'),key).map(function(img){
var red=img.select('red'),nir=img.select('nir'),ge=img.select('GE');
return ge.addBands(img.select(['NGE','GCC'])).addBands(nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(1)).rename('EVI2_GE'))
.addBands(nir.subtract(red).divide(nir.add(red)).rename('NDVI_GE'))
.updateMask(ge.mask().and(red.mask()).and(nir.mask())).addBands(img.select('observation_day'))
.set({sample_millis:img.get('sample_millis')});
});
}
return ee.FeatureCollection(images.toList(images.size().max(1)).map(function(item){
var img=ee.Image(item),d=ee.Date(img.get('sample_millis'));
var count=spec.modis&&!spec.daily?ee.Date.fromYMD(d.get('year').add(1),1,1).difference(d,'day').min(8):ee.Number(1);
return sampleCompositeDays(img,['GE','EVI2_GE','NDVI_GE','NGE','GCC'],geom,spec.scale,tileScale,d,count);
}).flatten()).filter(ee.Filter.notNull(['GE','EVI2_GE','NDVI_GE']));
}
function modelYearStart(date,southern) {
var year=Number(date.slice(0,4));
if(southern && Number(date.slice(5,7))<6)year--;
return year+(southern?'-06-01':'-01-01');
}
function aggregateGEDiagnostics(observations,periods,gapDays,offsetGEByYear,southern,manualMin,manualMax,annualGE,geRange) {
var fields=['GE','EVI2_GE','NDVI_GE'],optionalRGB=['NGE','GCC'],groups={};
observations.forEach(function(r){if(!fields.every(function(k){return carbonFinite(r[k]);}))return;
var g=groups[r.millis]||(groups[r.millis]={millis:r.millis,n:0,GE:0,EVI2_GE:0,NDVI_GE:0,rgbSums:{NGE:0,GCC:0},rgbCounts:{NGE:0,GCC:0}});
g.n++;fields.forEach(function(k){g[k]+=r[k];});
optionalRGB.forEach(function(k){if(carbonFinite(r[k])){g.rgbSums[k]+=r[k];g.rgbCounts[k]++;}});
});
var obs=Object.keys(groups).map(function(k){var g=groups[k];fields.forEach(function(f){g[f]/=g.n;});optionalRGB.forEach(function(f){g[f]=g.rgbCounts[f]?g.rgbSums[f]/g.rgbCounts[f]:null;});return g;}).sort(function(a,b){return a.millis-b.millis;}),j=0;
var gccPeakByYear={};
obs.forEach(function(row){
if (!carbonFinite(row.GCC)) return;
var year=modelYearStart(carbonDateString(row.millis),southern);
if (!gccPeakByYear[year] || row.GCC>gccPeakByYear[year].value) {
gccPeakByYear[year]={value:row.GCC,millis:row.millis};
}
});
if (geRange) obs=obs.filter(function(row){return row.millis>=geRange.start && row.millis<=geRange.end;});
var annualMin={};
if(offsetGEByYear)obs.forEach(function(row){
var year=modelYearStart(carbonDateString(row.millis),southern);
annualMin[year]=annualMin[year]===undefined?row.GE:Math.min(annualMin[year],row.GE);
});
var rows=periods.map(function(p){var out={date:p.date,GE:null,EVI2_GE:null,NDVI_GE:null,NGE:null,GCC:null,GCC_prime:null,GCC_max_year:null,GCC_peak_date:null,GE_available_pct:0,GE_observed_pct:0},n=0,direct=0,rawGCCSum=0,rawGCCCount=0,sums={GE:0,EVI2_GE:0,NDVI_GE:0,NGE:0,GCC:0},rgbCounts={NGE:0,GCC:0};
var a=carbonDateMillis(p.date),b=a+nativePeriodSeconds(p)*1000;
for(var t=a;t<b;t+=86400000){
var peak=gccPeakByYear[modelYearStart(carbonDateString(t),southern)];
var validPeak=peak && peak.value>0.3;
if (!validPeak) {
sums.GCC++;
rgbCounts.GCC++;
}
while(j<obs.length&&obs[j].millis<t)j++;
var r=obs[j],l=r&&r.millis===t?r:obs[j-1];
if(!l||!r||(r.millis-l.millis)>gapDays*86400000)continue;
var w=r.millis===l.millis?0:(t-l.millis)/(r.millis-l.millis);n++;if(l.millis===r.millis)direct++;
fields.forEach(function(k){sums[k]+=l[k]+(r[k]-l[k])*w;});
optionalRGB.forEach(function(k){
if(carbonFinite(l[k])&&carbonFinite(r[k])){
var value=l[k]+(r[k]-l[k])*w;
if (k==='GCC') {
rawGCCSum+=value;
rawGCCCount++;
if (!validPeak) return;
value=(value-0.3)/(peak.value-0.3);
}
sums[k]+=value;
rgbCounts[k]++;
}
});
}
if(n)fields.forEach(function(k){out[k]=sums[k]/n;});
if(rgbCounts.NGE)out.NGE=sums.NGE/rgbCounts.NGE;
if(rawGCCCount)out.GCC=rawGCCSum/rawGCCCount;
if(rgbCounts.GCC)out.GCC_prime=sums.GCC/rgbCounts.GCC;
var periodPeak=gccPeakByYear[modelYearStart(p.date,southern)];
if(periodPeak){
out.GCC_max_year=periodPeak.value;
if(periodPeak.value>0.3)out.GCC_peak_date=carbonDateString(periodPeak.millis);
}
out.GE_available_pct=100*n/((b-a)/86400000);out.GE_observed_pct=100*direct/((b-a)/86400000);return out;
});
if(annualGE) {
var bounds={};
obs.forEach(function(row){
var year=modelYearStart(carbonDateString(row.millis),southern);
var range=bounds[year]||(bounds[year]={min:row.GE,max:row.GE});
range.min=Math.min(range.min,row.GE);
range.max=Math.max(range.max,row.GE);
});
rows.forEach(function(row){
var year=modelYearStart(row.date,southern),range=bounds[year];
row.FAPAR_GE_year_start=year;
row.FAPAR_GEmin=carbonFinite(manualMin)?manualMin:range?range.min:null;
row.FAPAR_GEmax=carbonFinite(manualMax)?manualMax:range?range.max:null;
row.FAPAR_GEprime=carbonFinite(row.FAPAR_GEmin)&&row.FAPAR_GEmax>row.FAPAR_GEmin&&carbonFinite(row.GE)?
Math.max(0,Math.min(1,(row.GE-row.FAPAR_GEmin)/(row.FAPAR_GEmax-row.FAPAR_GEmin))):null;
});
}
if(!offsetGEByYear)return rows;
var periodMin={};
rows.forEach(function(row){
if(!carbonFinite(row.GE))return;
var year=modelYearStart(row.date,southern);
periodMin[year]=periodMin[year]===undefined?row.GE:Math.min(periodMin[year],row.GE);
});
rows.forEach(function(row){
var year=modelYearStart(row.date,southern), minimum=periodMin[year];
var offset=carbonFinite(minimum)?(annualMin[year]<0||minimum<0?-minimum:0):null;
row.GE_raw=row.GE;
row.GE_annual_min=carbonFinite(minimum)?minimum:null;
row.GE_annual_offset=offset;
if(carbonFinite(row.GE))row.GE+=offset;
});
return rows;
}
function normalizeGE(rows) {
var pairs=rows.filter(function(r){return carbonFinite(r.GE)&&carbonFinite(r.EVI2_GE)&&carbonFinite(r.NDVI_GE);});
var lo=null,hi=null;
pairs.forEach(function(r){lo=lo===null?r.GE:Math.min(lo,r.GE);hi=hi===null?r.GE:Math.max(hi,r.GE);});
return rows.map(function(r){var d={};Object.keys(r).forEach(function(k){d[k]=r[k];});
d.GE_min=lo;d.GE_max=hi;
d.GE_normalization_applied=lo!==null&&lo<0;
var valid=lo!==null&&carbonFinite(r.GE)&&carbonFinite(r.EVI2_GE)&&carbonFinite(r.NDVI_GE);
d.GE_normalized=valid?(lo<0?(hi-lo>1e-12?(r.GE-lo)/(hi-lo):null):r.GE):null;
return d;
});
}
function geLinearFit(rows,field) {
var pairs=normalizeGE(rows).filter(function(r){return carbonFinite(r.GE_normalized)&&carbonFinite(r[field]);}),n=pairs.length;
if(n<3)return null;
var x=pairs.reduce(function(a,r){return a+r.GE_normalized;},0)/n,y=pairs.reduce(function(a,r){return a+r[field];},0)/n,xx=0,xy=0,yy=0;
pairs.forEach(function(r){xx+=Math.pow(r.GE_normalized-x,2);xy+=(r.GE_normalized-x)*(r[field]-y);yy+=Math.pow(r[field]-y,2);});
if(xx<1e-14)return null;
return {n:n,slope:xy/xx,intercept:y-xy/xx*x,r2:yy>0?xy*xy/(xx*yy):null,
geMin:pairs[0].GE_min,geMax:pairs[0].GE_max,extrapolated:pairs.every(function(r){return r.GE_normalized>0;})||pairs.every(function(r){return r.GE_normalized<0;})};
}
function ndviMinGEFit(diagnostic,params) {
var fit=geLinearFit(diagnostic,'NDVI_GE');
if(!fit)throw new Error('Cannot estimate NDVImin at GE′=0: at least three valid timestep pairs with varying GE are required. Choose a longer date range or a different timestep/source.');
if(!carbonFinite(fit.intercept)||fit.intercept < -1||fit.intercept > 1||fit.intercept>=params.ndvi_max_fapar)
throw new Error('NDVI at GE′=0 ('+fit.intercept+') is outside [-1,1] or is not below NDVImax ('+params.ndvi_max_fapar+'). NDVImin was not applied.');
return fit;
}
function fetchGEPeriods(geom,start,end,key,periods,requestId,done,offsetGEByYear,southern,manualMin,manualMax,annualGE) {
var spec=geSourceSpec(key), pad=(spec.gap+32)*86400000;
var first=start,last=end;
if(offsetGEByYear||annualGE) {
first=modelYearStart(start,southern);
var lastYear=modelYearStart(end,southern);
last=carbonDateString(Date.UTC(Number(lastYear.slice(0,4))+1,southern?5:0,0));
}
var geRange={start:carbonDateMillis(first)-pad,end:carbonDateMillis(last)+pad};
var firstYear=modelYearStart(start,southern), lastModelYear=modelYearStart(end,southern);
var lastYearEnd=Date.UTC(Number(lastModelYear.slice(0,4))+1,southern?5:0,0);
var cursor=Math.min(geRange.start,carbonDateMillis(firstYear)-pad);
var stop=Math.max(geRange.end,lastYearEnd+pad)+86400000;
sampleDateBatches(cursor,stop,32,requestId,'Sampling GE and vegetation indices',function(a,b,tileScale){
return sampleGEDiagnostics(geom,a,b,key,tileScale);
},function(rows,error){
if(error){done(null,error);return;}
try {
done(aggregateGEDiagnostics(rows,periods,spec.gap,offsetGEByYear,southern,manualMin,manualMax,annualGE,geRange));
} catch(error) {done(null,error.message);}
});
}
function addPARIndexComparison(rows, regionName) {
function scatter(index) {
var table = {
cols: [{label: index, type: 'number'}, {label: 'FAPAR', type: 'number'}, {label: 'FIPAR', type: 'number'}],
rows: rows.filter(function(r) {
return carbonFinite(r[index]) && (carbonFinite(r.FAPAR) || carbonFinite(r.FIPAR));
}).map(function(r) {
return {c: [{v: r[index]}, {v: carbonFinite(r.FAPAR) ? r.FAPAR : null},
{v: carbonFinite(r.FIPAR) ? r.FIPAR : null}]};
})
};
var trendlines = {
0: {type: 'linear', color: '#2E7D32', lineWidth: 2, pointSize: 0, visibleInLegend: true},
1: {type: 'linear', color: '#1976D2', lineWidth: 2, pointSize: 0, visibleInLegend: true}
};
if (index !== 'EVI2') {
trendlines[0].labelInLegend = 'FAPAR linear fit';
trendlines[1].labelInLegend = 'FIPAR linear fit';
}
return ui.Chart(table).setChartType('ScatterChart').setOptions({
title: regionChartTitle('FAPAR and FIPAR vs ' + index, regionName), chartArea: {top: 80},
hAxis: {title: index, viewWindowMode: 'explicit', viewWindow: {min: 0, max: 1}},
vAxis: {title: 'Fraction of PAR', viewWindowMode: 'explicit', viewWindow: {min: 0, max: 1}},
legend: {position: 'top'}, colors: ['#2E7D32', '#1976D2'], pointSize: 4, lineWidth: 0,
series: {0: {pointShape: 'circle'}, 1: {pointShape: 'diamond'}},
trendlines: trendlines
});
}
addResultChart(scatter('NDVI'));
var replaceScatter = chartReplacer();
UI._chartCard.add(ui.Select({items: ['NDVI', 'EVI2'], value: 'NDVI',
onChange: function(index) { replaceScatter(scatter(index)); }, style: {margin: '4px 8px'}}));
}
function addWeatherCharts(output, rows, regionName) {
addResultChart(ui.Chart.feature.byFeature(output, 'date', ['VPD_kPa', 'WUE'])
.setSeriesNames(['VPD', 'WUE'])
.setOptions({title: regionChartTitle('VPD & WUE', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'},
vAxes: {0: {title: 'VPD (kPa)'}, 1: {title: 'WUE (mmol/mol)', viewWindow: {min: 0},
gridlines: {color: 'transparent'}, minorGridlines: {color: 'transparent'}}},
series: {0: {targetAxisIndex: 0, color: '#EF6C00'}, 1: {targetAxisIndex: 1, color: '#1976D2', lineDashStyle: [6, 4]}},
lineWidth: 1.5, pointSize: 0, interpolateNulls: false}));
function scatter(metric) {
var label = metric === 'WUE' ? 'WUE (mmol/mol)' : 'gs (mol/m2/s)';
var pairs = rows.filter(function(r) { return carbonFinite(r.VPD_kPa) && carbonFinite(r[metric]); });
var table = {cols: [{id: 'vpd', label: 'VPD (kPa)', type: 'number'},
{id: metric, label: label, type: 'number'}],
rows: pairs.map(function(r) { return {c: [{v: r.VPD_kPa}, {v: r[metric]}]}; })};
return ui.Chart(table).setChartType('ScatterChart').setOptions({
title: regionChartTitle(metric + ' vs VPD', regionName), chartArea: {top: 80},
hAxis: {title: 'VPD (kPa)'}, vAxis: {title: label, viewWindow: {min: 0}},
legend: {position: 'none'}, colors: [metric === 'WUE' ? '#1976D2' : '#2E7D32'],
pointSize: 4, pointShape: 'circle', lineWidth: 0
});
}
addResultChart(scatter('WUE'));
var replaceScatter = chartReplacer();
UI._chartCard.add(ui.Select({items: ['WUE', 'gs'], value: 'WUE',
onChange: function(metric) { replaceScatter(scatter(metric)); }, style: {margin: '4px 8px'}}));
}
function loadCarbonProducts(rows, geom, start, end, requestId, regionName, c4Chart, includeCarbon) {
runTimingStage('SoilGrids texture retrieval');
function ready(texture, error) {
if (requestId !== UI._requestId) return;
loadCarbonProductsWithTexture(rows, geom, start, end, requestId, regionName,
error || !texture ? {} : texture, c4Chart,includeCarbon);
}
try { fetchSoilGridsTexture(geom).evaluate(ready); } catch (error) { ready(null, error); }
}
function loadCarbonProductsWithTexture(rows, geom, start, end, requestId, regionName, texture, c4Chart, includeCarbon) {
function finish(annual,error) {
if (requestId !== UI._requestId) return;
runTimingStage('Soil and source-depth diagnostics');
UI.runButton.setDisabled(false);
var result={monthly:rows,annual:error||!annual?[]:annual.features.map(function(f){return f.properties;})};
if (!result.monthly || !result.monthly.length) {
finishRunTiming();
setStatus('No usable forcing data for this location and date range. MODIS vegetation samples may all be masked. Check the coordinates or choose a different date range.');
return;
}
try {
var soilR2 = bucketR2(result.monthly, 'PredLEsday_mean', 'PredLEsday_RHVPD');
var etR2 = bucketR2(result.monthly, 'PredLE_ETeffective', 'PredLE_ETreference');
result.monthly.forEach(function(row) {
row.SM_r2 = carbonFinite(row.SMmax) ? soilR2 : null;
row.SM_et_r2 = carbonFinite(row.SMmax_et) ? etR2 : null;
var depths = effectiveDepthFields(row, texture.sand_0_30cm_pct);
row.silt_0_30cm_pct = carbonFinite(texture.silt_0_30cm_pct) ? texture.silt_0_30cm_pct : null;
row.clay_0_30cm_pct = carbonFinite(texture.clay_0_30cm_pct) ? texture.clay_0_30cm_pct : null;
Object.keys(depths).forEach(function(key) { row[key] = depths[key]; });
var tDepth = transpirationSourceDepth([row]);
Object.keys(tDepth).forEach(function(key) { row[key] = tDepth[key]; });
});
runTimingStage('Climate summaries and chart data preparation');
var nativeRows=result.monthly;
var products=includeCarbon?buildCarbonProducts(nativeRows,result.annual,start,end):null;
var climateMonths=aggregateModelMonths(nativeRows.map(function(r){
return {date:r.date,model_cadence:r.model_cadence,period_seconds:r.period_seconds,
period_days:r.period_days,daylight_seconds:r.daylight_seconds,daylength:r.daylength,Tdaily:r.Tdaily,precip:r.precip,
Tdaily_valid_days:r.Tdaily_valid_days};
}));
var output=carbonRowsToFC(nativeRows.map(function(r){
var out={date:r.date};
['SM_et_mean','SMmax_et','precip','SM_mean','SMmax','VPD_kPa','WUE','satellite_missing_pct','gs','rs'].forEach(function(key){
if(r[key]!=null)out[key]=r[key];
});
return out;
}));
UI._lastOutput = nativeRows;
UI._monthlyExportReady = true;
var bucketInfo = {};
var bucketRow=result.monthly.filter(function(r){return carbonFinite(r.PredGPPmean);})[0];
if (bucketRow) Object.keys(bucketRow).forEach(function(key) {
bucketInfo[key] = bucketRow[key];
});
var selectedPeriodDepth = transpirationSourceDepth(result.monthly);
Object.keys(selectedPeriodDepth).forEach(function(key) {
bucketInfo[key] = selectedPeriodDepth[key];
});
runTimingStage('Carbon output and charts');
if(products){
var byDate={};nativeRows.forEach(function(r){byDate[r.date]=r;});
UI._lastDaily = products.daily.map(function(r){return nativeRows[0].model_cadence==='daily'?mergeParams(byDate[r.date]||{},r):r;});
UI._lastAnnual=carbonRowsToFC(carbonSummaryRows(products.daily,true));
UI._lastCarbonMonthly=carbonRowsToFC(carbonSummaryRows(products.daily,false));
if (UI._annualGPPNote) UI._annualGPPNote.setValue(annualCarbonNote(products.daily, ['GPPdaily'], ['GPP']));
UI._last16day = products.npp16day;
addOptionalSeriesChart({rows: nativeNPPChartRows(nativeRows,products.daily)},
['NPPdaily', 'NPPgrass', 'NPPshrub', 'NPPtree'],
['NPPeco', 'NPPgrass', 'NPPshrub', 'NPPtree'],
['#000000', '#2E7D32', '#EF6C00', '#1976D2'], [1, 2, 3], {
title: regionChartTitle('NPP ('+(nativeRows[0].model_cadence||'monthly')+'; g C per day)', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'}, vAxis: {title: 'g C/m2/day'}, lineWidth: 1.5, pointSize: 0
}, function(rows, fields, labels) { return annualCarbonNote(products.daily, fields, labels); });
var biomassChartRows=nativeBiomassChartRows(nativeRows,products.daily);
var hasBiomass=biomassChartRows.some(function(r){return carbonFinite(r.HerbaceousAGBmean)||carbonFinite(r.HerbaceousBGBmean);});
if (hasBiomass) {
var annualChartRows=biomassChartRows;
addOptionalSeriesChart({rows: annualChartRows},
['HerbaceousAGBmean', 'HerbaceousAGBcumulative_gC_m2', 'HerbaceousBGBmean'],
['ANPP', 'Accumulated aboveground production (period end)', 'BNPP'], ['#2E7D32', '#2E7D32', '#000000'], [2], {
title: regionChartTitle('Herbaceous Biomass Production', regionName), chartArea: {top: 80},
hAxis: {title: 'Model period start'},
vAxes: {0: {title: 'Mean Dry Matter Production (lbs/acre/day)'},
1: {title: 'Aboveground Biomass (gC/m2)', gridlines: {color: 'transparent'},
minorGridlines: {color: 'transparent'}}},
series: {0: {targetAxisIndex: 0, color: '#2E7D32'},
1: {targetAxisIndex: 1, color: '#2E7D32', lineWidth: 0, pointSize: 4},
2: {targetAxisIndex: 0, color: '#000000'}},
lineWidth: 1.5, pointSize: 2
});
var dryBiomassLbAcrePerGCm2 = 0.001 * CARBON_UNITS.poundsPerKilogram *
CARBON_UNITS.squareMetresPerAcre * ACCLIM_PARAMS.carbonToBiomass;
addChartNote(ui.Label('1 gC/m² = ' +
dryBiomassLbAcrePerGCm2.toFixed(2) + ' lb DM/acre (DM=47%C).'));
}
}
runTimingStage('ET and soil-moisture charts');
addETMoistureCharts(output, bucketInfo, regionName);
if (carbonFinite(bucketInfo.SMmax_et)) addChartNote(ui.Label(annualClimateNote(climateMonths, start, end, 'precip',nativeRows.some(function(r){return r.latitude<0;}))));
if (carbonFinite(bucketInfo.SMmax)) {
addSoilMoistureChart(output, geom, requestId, regionName, bucketInfo);
}
runTimingStage('FAPAR, GPP, and model comparison charts');
c4Chart(result.monthly,null,output,climateMonths);
var soil = soilSpectralEstimate(texture);
addChartNote(ui.Label('Texture-based bare-soil estimate (0–30 cm): ' + (soil ?
'R (640 nm) = ' + soil.red.toFixed(3) + ', NIR (850 nm) = ' + soil.nir.toFixed(3) +
', NDVImin = ' + soil.ndvi.toFixed(3) + ', EVI2min = ' + soil.evi2.toFixed(3) : 'unavailable')));
if (bucketInfo.FAPAR_method_requested === 'EVI2') {
addChartNote(ui.Label(bucketInfo.FAPAR_fit_status === 'PROSAIL soil minimum by period'
? 'FAPAR uses the PROSAIL soil EVI2 minimum for each model period.'
: bucketInfo.FAPAR_method === 'EVI2'
? 'FAPAR = EVI2 scaled between EVI2min=' + bucketInfo.FAPAR_EVI2min.toFixed(3) +
' and EVI2max=' + bucketInfo.FAPAR_EVI2max.toFixed(3) +
' (' + bucketInfo.FAPAR_fit_status + ')'
: 'FAPAR: NDVI² fallback. Fit needs at least 3 paired months, a positive slope, and minimum below maximum.'));
}
runTimingStage('Weather charts');
addWeatherCharts(output, result.monthly, regionName);
runTimingStage('PAR and vegetation index comparison');
addPARIndexComparison(result.monthly, regionName);
if(!products){setStatus('Model results ready. Optional carbon totals and RAP partitioning were skipped.');return;}
var valid = products.daily.filter(function(r) { return carbonFinite(r.NPPdaily); }).length;
var biomassDays = products.daily.filter(function(r) { return carbonFinite(r.HerbaceousAGBdaily); }).length;
setStatus('Ready: ' + valid + '/' + products.daily.length + ' days have GPP/NPP; ' +
biomassDays + ' have biomass estimates. Bucket forcing missing before interpolation: ' +
(carbonFinite(bucketInfo.bucket_record_missing_pct)?bucketInfo.bucket_record_missing_pct.toFixed(2)+'%':'unavailable') +
'. Incomplete windows have blank full totals in CSV.');
} catch (e) { setStatus('Could not finish model results: '+e.message); }
finally { finishRunTiming(); }
}
if(!includeCarbon){finish(null);return;}
try {
runTimingStage('Annual carbon and RAP context retrieval');
fetchCarbonAnnualContext(geom,start,end,{weatherPlan:UI._runWeatherPlan,weatherSource:UI._lastRun.weatherSource,satelliteSource:UI._lastRun.satelliteSource,southern:UI._lastRun.southern}).evaluate(finish);
} catch(error){finish(null,error);}
}
function lstNDVISettings(yearText,boxText) {
var year=Number(yearText),km=Number(boxText),latest=new Date().getUTCFullYear();
if(!/^\d{4}$/.test(String(yearText))||year<2002||year>latest)throw new Error('Choose a MODIS year from 2002 through '+latest+'.');
if(!isFinite(km)||km<0.5||km>50)throw new Error('Box side must be between 0.5 and 50 km.');
return {year:year,boxKm:km};
}
function lstNDVIBox(geom,km) {
var center=geom.centroid(1),ll=center.coordinates();
var lon=ee.Number(ll.get(0)),lat=ee.Number(ll.get(1));
var zone=lon.add(180).divide(6).floor().add(1).max(1).min(60);
var code=ee.Number(ee.Algorithms.If(lat.gte(0),32600,32700)).add(zone);
code=ee.Number(ee.Algorithms.If(lat.gte(84),32661,ee.Algorithms.If(lat.lt(-80),32761,code)));
var proj=ee.Projection(ee.String('EPSG:').cat(code.format('%d')));
var xy=center.transform(proj,1).coordinates(),x=ee.Number(xy.get(0)),y=ee.Number(xy.get(1)),half=km*500;
return ee.Geometry.Rectangle(ee.List([x.subtract(half),y.subtract(half),x.add(half),y.add(half)]),proj,false);
}
function lstNDVIReflectance(image,projection) {
var red=image.select('sur_refl_b01').multiply(0.0001),nir=image.select('sur_refl_b02').multiply(0.0001);
var state=image.select('StateQA'),qa=image.select('QA');
var clear=state.bitwiseAnd(3).eq(0).and(state.bitwiseAnd(1<<2).eq(0))
.and(state.rightShift(8).bitwiseAnd(3).eq(0)).and(state.bitwiseAnd(1<<10).eq(0))
.and(state.bitwiseAnd(1<<12).eq(0)).and(state.bitwiseAnd(1<<13).eq(0)).and(state.bitwiseAnd(1<<15).eq(0));
var good=clear.and(qa.bitwiseAnd(3).lte(1)).and(qa.rightShift(2).bitwiseAnd(15).eq(0))
.and(qa.rightShift(6).bitwiseAnd(15).eq(0)).and(red.gte(0)).and(red.lte(1))
.and(nir.gte(0)).and(nir.lte(1)).and(nir.add(red).gt(0));
var ndvi=nir.subtract(red).divide(nir.add(red)).updateMask(good).rename('NDVI');
var mean=ndvi.reduceResolution({reducer:ee.Reducer.mean(),maxPixels:64}).reproject(projection);
var fraction=ndvi.mask().unmask(0).reduceResolution({reducer:ee.Reducer.mean(),maxPixels:64})
.reproject(projection).rename('NDVI_valid_fraction');
var reflectance=red.rename('red').addBands(nir.rename('nir')).updateMask(good)
.reduceResolution({reducer:ee.Reducer.mean(),maxPixels:64}).reproject(projection);
return mean.addBands(fraction).addBands(reflectance);
}
function lstNDVIQualityLabel(quality) {
return quality==='strict'?'Strict: good retrieval, LST error ≤1 K':'Valid retrieval, LST error ≤2 K';
}
function lstNDVIQualityMask(qc,raw,quality) {
var strict=quality==='strict';
return qc.bitwiseAnd(3).lte(strict?0:1)
.and(qc.rightShift(2).bitwiseAnd(3).eq(0))
.and(qc.rightShift(6).bitwiseAnd(3).lte(strict?0:1)).and(raw.gt(0));
}
function sampleLSTNDVIPeriods(geom,year,boxKm,firstMonth,lastMonth,quality) {
var box=lstNDVIBox(geom,boxKm),start=ee.Date.fromYMD(year,firstMonth,1);
var end=lastMonth===12?ee.Date.fromYMD(year+1,1,1):ee.Date.fromYMD(year,lastMonth+1,1);
var reflectance=ee.ImageCollection('MODIS/061/MYD09A1').filterDate(start,end).filterBounds(box);
var lstSource=ee.ImageCollection('MODIS/061/MYD11A2');
var projection=ee.Image(lstSource.first()).select('LST_Day_1km').projection();
var lst=lstSource.filterDate(start,end).filterBounds(box);
var joined=ee.ImageCollection(ee.Join.saveFirst('paired_lst').apply(reflectance,lst,
ee.Filter.equals({leftField:'system:time_start',rightField:'system:time_start'})));
var grid=ee.Image.pixelCoordinates(projection).rename(['pixel_x','pixel_y']);
var pixels=grid.sample({region:box,projection:projection,geometries:false,tileScale:4}).size();
var samples=ee.FeatureCollection(joined.toList(joined.size().max(1)).map(function(item){
var image=ee.Image(item),thermal=ee.Image(image.get('paired_lst'));
var qc=thermal.select('QC_Day'),raw=thermal.select('LST_Day_1km');
var good=lstNDVIQualityMask(qc,raw,quality);
var temperature=raw.multiply(0.02).subtract(273.15).updateMask(good).rename('LST_C');
var aligned=lstNDVIReflectance(image,projection).addBands(temperature).addBands(qc.rename('LST_QC')).addBands(grid);
var date=image.date(),stop=ee.Date(date.advance(8,'day').millis().min(ee.Date.fromYMD(year+1,1,1).millis()));
return aligned.sample({region:box,projection:projection,geometries:false,tileScale:4,dropNulls:true}).map(function(f){
return f.set({date:date.format('YYYY-MM-dd'),end_exclusive:stop.format('YYYY-MM-dd'),month:date.get('month'),
pixel_id:f.getNumber('pixel_x').format('%.1f').cat('_').cat(f.getNumber('pixel_y').format('%.1f')),
box_km:boxKm,year:year,LST_quality:quality||'valid_2k',LST_source:'MODIS/061/MYD11A2',NDVI_source:'MODIS/061/MYD09A1'});
});
})).flatten();
return ee.Dictionary({rows:samples.toList(samples.size().max(1)).map(function(f){return ee.Feature(f).toDictionary();}),
pixels:pixels,paired_periods:joined.size(),reflectance_periods:reflectance.size(),lst_periods:lst.size(),
pixel_size_m:projection.nominalScale()});
}
function lstNDVIMonthFit(rows,month) {
var points=rows.filter(function(r){return r.month===month&&carbonFinite(r.NDVI)&&carbonFinite(r.LST_C);});
if(points.length<2)return null;
var mx=0,my=0;points.forEach(function(r){mx+=r.NDVI;my+=r.LST_C;});mx/=points.length;my/=points.length;
var xx=0,xy=0,maxX=-Infinity;
points.forEach(function(r){xx+=(r.NDVI-mx)*(r.NDVI-mx);xy+=(r.NDVI-mx)*(r.LST_C-my);maxX=Math.max(maxX,r.NDVI);});
if(xx<=1e-12)return null;
var slope=xy/xx,intercept=my-slope*mx,lo=0,hi=maxX;
if(hi<=0)return null;
if(Math.abs(slope)<1e-12){if(intercept>60)return null;}
else if(slope<0)lo=Math.max(lo,(60-intercept)/slope);
else hi=Math.min(hi,(60-intercept)/slope);
if(hi<=lo)return null;
return {month:month,n:points.length,slope:slope,intercept:intercept,
endpoints:[{x:lo,y:Math.min(60,intercept+slope*lo)},{x:hi,y:Math.min(60,intercept+slope*hi)}]};
}
function lstNDVIChartTable(rows,period) {
var months=['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'],all=period==='all';
var selected=rows.filter(function(r){return (all||r.date===period)&&carbonFinite(r.NDVI)&&carbonFinite(r.LST_C);});
var monthIds=all?[1,2,3,4,5,6,7,8,9,10,11,12]:[Number(period.slice(5,7))];
var cols=[{id:'NDVI',label:'NDVI (500 m values averaged within LST pixel)',type:'number'}];
monthIds.forEach(function(m){cols.push({label:all?months[m-1]:'Daytime LST',type:'number'});});
monthIds.forEach(function(m){cols.push({label:months[m-1]+' monthly linear fit',type:'number'});});
function cells(x){var c=[{v:x}];for(var i=0;i<monthIds.length*2;i++)c.push({v:null});return c;}
var result=selected.map(function(r){var c=cells(r.NDVI);c[1+monthIds.indexOf(r.month)]={v:r.LST_C};return {c:c};});
monthIds.forEach(function(m,index){var fit=lstNDVIMonthFit(rows,m);if(!fit)return;
fit.endpoints.forEach(function(p){var c=cells(p.x);c[1+monthIds.length+index]={v:p.y};result.push({c:c});});
});
result.sort(function(a,b){return a.c[0].v-b.c[0].v;});
return {cols:cols,rows:result};
}
function lstNDVIFitSeries(period) {
var colors=['#313695','#4575b4','#74add1','#abd9e9','#66bd63','#1a9850','#fee08b','#fdae61','#f46d43','#d73027','#a50026','#762a83'];
var all=period==='all',n=all?12:1,series={};
for(var i=0;i<n;i++){
var color=colors[all?i:Number(period.slice(5,7))-1];
series[i]={color:color,lineWidth:0,pointSize:2};
series[n+i]={color:color,lineWidth:2,pointSize:0,visibleInLegend:false};
}
return series;
}
function lstNDVIStats(values) {
var sorted=values.filter(carbonFinite).sort(function(a,b){return a-b;});
if(!sorted.length)return {n:0,mean:null,p05:null,p95:null};
function quantile(p){var pos=(sorted.length-1)*p,lo=Math.floor(pos),hi=Math.ceil(pos);return sorted[lo]+(sorted[hi]-sorted[lo])*(pos-lo);}
return {n:sorted.length,mean:sorted.reduce(function(a,b){return a+b;},0)/sorted.length,p05:quantile(.05),p95:quantile(.95)};
}
function lstNIRRedChartTable(rows,period) {
var months=['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'],all=period==='all';
var cols=[{label:'Red reflectance',type:'number'}];
(all?months:['NIR reflectance']).forEach(function(label){cols.push({label:label,type:'number'});});
return {cols:cols,rows:rows.filter(function(r){return (all||r.date===period)&&carbonFinite(r.NDVI)&&carbonFinite(r.LST_C)&&carbonFinite(r.red)&&carbonFinite(r.nir);}).map(function(r){
var cells=[{v:r.red}];for(var m=1;m<=(all?12:1);m++)cells.push({v:!all||r.month===m?r.nir:null});return {c:cells};
})};
}
function lstNDVITimeTable(rows,year,field) {
var groups={};rows.forEach(function(r){if(carbonFinite(r.NDVI)&&carbonFinite(r.LST_C)){if(!groups[r.date])groups[r.date]=[];groups[r.date].push(r[field]);}});
var table={cols:[{label:'Composite start',type:'date'},{label:'Mean',type:'number'},
{label:'5th percentile',type:'number'},{label:'95th percentile',type:'number'}],rows:[]};
for(var t=Date.UTC(year,0,1);t<Date.UTC(year+1,0,1);t+=8*86400000){
var key=new Date(t).toISOString().slice(0,10),stat=lstNDVIStats(groups[key]||[]),p=key.split('-');
table.rows.push({c:[{v:new Date(Number(p[0]),Number(p[1])-1,Number(p[2]))},{v:stat.mean},{v:stat.p05},{v:stat.p95}]});
}
return table;
}
function runLSTNDVI(geom) {
var settings;
try{settings=lstNDVISettings(UI.lstNDVIYear.getValue(),UI.lstNDVIBoxKm.getValue());}
catch(error){setStatus(error.message);return;}
var quality=UI.lstNDVIQuality.getValue();
var request=UI._requestId,rows=[],periods=0,available=0,pixelCount=0,month=1,pixelSize=0;
UI.runButton.setDisabled(true);
var box=lstNDVIBox(geom,settings.boxKm);
if(UI.map){
UI.map.centerObject(box);
if(UI._lstNDVILayer)UI.map.layers().remove(UI._lstNDVILayer);
UI._lstNDVILayer=ui.Map.Layer(box,{color:'FF8800'},'LST-NDVI sampling box');UI.map.layers().add(UI._lstNDVILayer);
}
function finish(){
UI.runButton.setDisabled(false);
if(!rows.length){
var reason=!pixelCount?'No LST grid-cell centers inside this box; increase the box size.':
!periods?'No paired product intervals available for this year and box. Aqua records begin in July 2002.':
periods+' paired product intervals and '+pixelCount+' grid cells were found, but no pixels passed both reflectance and LST screening ('+lstNDVIQualityLabel(quality)+').'+
(quality==='strict'?' Try the valid-retrieval ≤2 K option.':' Try another year or a larger box.');
setStatus('No paired, quality-screened LST-NDVI pixels. '+reason);return;
}
UI.resultsPanel.style().set({shown:true});UI.resultsOverlay.setExpanded(true);
function chart(period){return ui.Chart(lstNDVIChartTable(rows,period)).setChartType('LineChart').setOptions({
title:'Aqua MODIS daytime LST vs NDVI — '+(period==='all'?settings.year:period)+'\n'+settings.boxKm+' km square; '+pixelCount+' LST grid cells',
hAxis:{title:'NDVI (mean within native 1 km LST pixel)'},vAxis:{title:'Daytime LST (°C)'},
pointSize:2,lineWidth:0,interpolateNulls:true,series:lstNDVIFitSeries(period),legend:{position:period==='all'?'bottom':'none'},
colors:period==='all'?['#313695','#4575b4','#74add1','#abd9e9','#66bd63','#1a9850','#fee08b','#fdae61','#f46d43','#d73027','#a50026','#762a83']:['#1976D2']});}
var dates={};rows.forEach(function(r){dates[r.date]=true;});
var annualAllowed=rows.length<=20000,initial=annualAllowed?'all':Object.keys(dates).sort()[0];
addResultChart(chart(initial));
var replace=chartReplacer();
UI._chartCard.add(ui.Select({items:(annualAllowed?[{label:'All 8-day intervals (colored by month)',value:'all'}]:[]).concat(Object.keys(dates).sort().map(function(d){return {label:d,value:d};})),
value:initial,onChange:function(d){replace(chart(d));if(replaceReflectance)replaceReflectance(reflectanceChart(d));},style:{stretch:'horizontal'}}));
if(!annualAllowed)addChartNote(ui.Label('This box has more than 20,000 valid pairs. Select an 8-day interval to view all its pixels, or reduce the box for an annual view. No pairs were subsampled.'));
var partial=rows.filter(function(r){return r.NDVI_valid_fraction<0.999;}).length;
addChartNote(ui.Label({value:rows.length+' valid pixel–interval pairs across '+Object.keys(dates).length+' intervals. '+pixelCount+' grid-cell centers in box; native spacing '+pixelSize.toFixed(1)+' m.\n'+
'NDVI is the area-weighted mean of quality-screened 500 m NDVI, not NDVI of averaged reflectance. '+partial+' pairs have partial NDVI coverage. Reflectance cloud, shadow and snow flags are excluded; no gap filling.\n'+
'MYD09A1 selected observations and MYD11A2 8-day means share the composite interval, not necessarily the observation day. LST QA: '+lstNDVIQualityLabel(quality)+'. Missing/cloud retrievals and nonzero data-quality flags are excluded. Dates are composite starts.',style:{whiteSpace:'pre-wrap'}}));
function reflectanceChart(period){
return ui.Chart(lstNIRRedChartTable(rows,period)).setChartType('ScatterChart').setOptions({
title:'NIR vs red reflectance — '+(period==='all'?settings.year:period),
hAxis:{title:'Red surface reflectance (fraction)'},vAxis:{title:'NIR surface reflectance (fraction)'},
pointSize:2,lineWidth:0,legend:{position:period==='all'?'bottom':'none'},
colors:period==='all'?['#313695','#4575b4','#74add1','#abd9e9','#66bd63','#1a9850','#fee08b','#fdae61','#f46d43','#d73027','#a50026','#762a83']:['#1976D2']});
}
addResultChart(reflectanceChart(initial));
var replaceReflectance=chartReplacer();
addChartNote(ui.Label('NIR versus red uses the same valid pixel–interval pairs and follows the LST–NDVI interval selector. Both reflectance bands are area-averaged over the same quality-screened 500 m subpixels within each LST cell.'));
[{field:'NDVI',name:'NDVI',units:'NDVI',color:'#2E7D32'},
{field:'LST_C',name:'Daytime LST',units:'Daytime LST (°C)',color:'#D84315'}].forEach(function(spec){
addResultChart(ui.Chart(lstNDVITimeTable(rows,settings.year,spec.field)).setChartType('LineChart').setOptions({
title:spec.name+' time series — '+settings.year+'\nMean and spatial 5th–95th percentiles of paired pixels',
hAxis:{title:'8-day composite start'},vAxis:{title:spec.units},legend:{position:'bottom'},
series:{0:{color:spec.color,lineWidth:2,pointSize:3},1:{color:'#757575',lineDashStyle:[4,4],lineWidth:1},
2:{color:'#757575',lineDashStyle:[4,4],lineWidth:1}},interpolateNulls:false}));
});
addChartNote(ui.Label('Monthly ordinary least-squares fits use all valid paired pixels in each calendar month. Lines extend toward NDVI = 0 and stop at 60 °C if reached first. An individual 8-day view retains its full-month fit. Months without NDVI variation have no fit.'));
UI._lstNDVIRows=rows;
setStatus('LST-NDVI ready: '+rows.length+' pairs; '+periods+' paired product intervals ('+available+' reflectance intervals available). No ACCLIM model calculations were run.');
}
function next(){
if(request!==UI._requestId)return;
if(month>12){finish();return;}
setStatus('Sampling LST-NDVI: '+settings.year+', months '+month+'–'+Math.min(12,month+2)+'…');
sampleLSTNDVIPeriods(geom,settings.year,settings.boxKm,month,Math.min(12,month+2),quality).evaluate(function(data,error){
if(request!==UI._requestId)return;
if(error||!data){UI.runButton.setDisabled(false);setStatus('LST-NDVI error: '+(error||'No response'));return;}
rows=rows.concat(data.rows||[]);periods+=data.paired_periods;available+=data.reflectance_periods;pixelCount=data.pixels;pixelSize=data.pixel_size_m;
month+=3;next();
});
}
next();
}
function soilQuantile(values,q) {
var v=values.slice().sort(function(a,b){return a-b;});
if(!v.length)return null;
var p=(v.length-1)*q,i=Math.floor(p);return v[i]+(v[Math.min(i+1,v.length-1)]-v[i])*(p-i);
}
function soilEVI2(red,nir){return 2.5*(nir-red)/(nir+2.4*red+1);}
function soilLineEVI2(red,fit){return soilEVI2(red,fit.a*red+fit.b);}
function soilLineNDVI(red,fit){var nir=fit.a*red+fit.b,total=nir+red;return total>0?(nir-red)/total:null;}
function soilFit(rows,q) {
if(rows.length<30)return null;
var counts={};rows.forEach(function(r){counts[r.month]=(counts[r.month]||0)+1;});
var months=Object.keys(counts).length;
function profile(a){
var v=rows.map(function(r){return {z:r.nir-a*r.red,w:1/(months*counts[r.month])};});
v.sort(function(x,y){return x.z-y.z;});
var cumulative=0,b=v[v.length-1].z;
for(var i=0;i<v.length;i++){cumulative+=v[i].w;if(cumulative>=q){b=v[i].z;break;}}
var loss=0;v.forEach(function(r){var e=r.z-b;loss+=r.w*(e>=0?q*e:(q-1)*e);});
return {a:a,b:b,loss:loss};
}
var lo=-20,hi=20,g=(Math.sqrt(5)-1)/2,c=hi-g*(hi-lo),d=lo+g*(hi-lo),fc=profile(c),fd=profile(d);
for(var j=0;j<42;j++){
if(fc.loss<fd.loss){hi=d;d=c;fd=fc;c=hi-g*(hi-lo);fc=profile(c);}
else{lo=c;c=d;fc=fd;d=lo+g*(hi-lo);fd=profile(d);}
}
var fit=profile((lo+hi)/2);return Math.abs(fit.a)>19.99?null:fit;
}
function soilPrepare(rows,cut){
var selected=rows.filter(function(r){return carbonFinite(r.red)&&carbonFinite(r.nir)&&r.red>=0&&r.red<=1&&r.nir>=0&&r.nir<=1&&r.red+r.nir>0&&soilEVI2(r.red,r.nir)<=cut;});
var lo=soilQuantile(selected.map(function(r){return r.red;}),.01),hi=soilQuantile(selected.map(function(r){return r.red;}),.99);
var core=selected.filter(function(r){return r.red>=lo&&r.red<=hi;}),counts={};
core.forEach(function(r){counts[r.month]=(counts[r.month]||0)+1;});
var months=Object.keys(counts).filter(function(m){return counts[m]>=30;});
core=core.filter(function(r){return months.indexOf(String(r.month))>=0;});
if(core.length){lo=Math.min.apply(null,core.map(function(r){return r.red;}));hi=Math.max.apply(null,core.map(function(r){return r.red;}));}
return {rows:core,lo:lo,hi:hi,months:months,selected:selected.length};
}
function soilAssessLegacy(rows,settings){
var p=soilPrepare(rows,settings.cut),out={total:rows.length,n:p.rows.length,months:p.months.length,lo:p.lo,hi:p.hi,reasons:[],supported:false};
if(p.rows.length<100||p.months.length<3||p.hi-p.lo<settings.range){out.reasons.push('Insufficient samples, months or red range');return out;}
var fit=soilFit(p.rows,.05);if(!fit){out.reasons.push('Numerical slope limit');return out;}out.fit=fit;
if(fit.a<=0)out.reasons.push('Nonpositive slope');
function departure(other){return Math.max(Math.abs((other.a-fit.a)*p.lo+other.b-fit.b),Math.abs((other.a-fit.a)*p.hi+other.b-fit.b));}
var q2=soilFit(p.rows,.02),q10=soilFit(p.rows,.10);
out.quantileShift=q2&&q10?Math.max(departure(q2),departure(q10)):Infinity;
if(out.quantileShift>settings.tolerance)out.reasons.push('Quantile sensitivity');
out.omissionShift=0;
p.months.forEach(function(m){var v=p.rows.filter(function(r){return String(r.month)!==m;}),f=soilFit(v,.05);out.omissionShift=Math.max(out.omissionShift,f?departure(f):Infinity);});
if(out.omissionShift>settings.tolerance)out.reasons.push('Month sensitivity');
out.curvature=0;out.bins=0;
for(var k=0;k<6;k++){
var left=p.lo+(p.hi-p.lo)*k/6,right=p.lo+(p.hi-p.lo)*(k+1)/6;
var residuals=p.rows.filter(function(r){return r.red>=left&&(k===5?r.red<=right:r.red<right);}).map(function(r){return r.nir-fit.a*r.red-fit.b;});
if(residuals.length>=20){out.bins++;out.curvature=Math.max(out.curvature,Math.abs(soilQuantile(residuals,.05)));}
}
if(out.bins<4)out.reasons.push('Insufficient brightness-bin support');
if(out.curvature>settings.tolerance)out.reasons.push('Curved lower boundary');
out.thresholdShift=0;
[settings.cut-.05,settings.cut+.05].forEach(function(cut){
var v=soilPrepare(rows,cut),f=v.rows.length>=100&&v.months.length>=3&&v.hi-v.lo>=settings.range?soilFit(v.rows,.05):null;
out.thresholdShift=Math.max(out.thresholdShift,f?departure(f):Infinity);
});
if(out.thresholdShift>settings.tolerance)out.reasons.push('EVI2 threshold sensitivity or insufficient support');
var values=[],ndviValues=[];for(var t=0;t<=1000;t++){var red=p.lo+(p.hi-p.lo)*t/1000;values.push(soilLineEVI2(red,fit));ndviValues.push(soilLineNDVI(red,fit));}
out.eviMin=soilQuantile(values,.5);out.eviLow=Math.min.apply(null,values);out.eviHigh=Math.max.apply(null,values);
if(ndviValues.every(carbonFinite)){out.ndviMin=soilQuantile(ndviValues,.5);out.ndviLow=Math.min.apply(null,ndviValues);out.ndviHigh=Math.max.apply(null,ndviValues);}
else{out.ndviMin=null;out.ndviLow=null;out.ndviHigh=null;out.reasons.push('Undefined NDVI along reference line');}
if(fit.a*p.lo+fit.b<0||fit.a*p.hi+fit.b>1||out.eviMin<0||out.eviMin>settings.cut)out.reasons.push('Implausible reference reflectance or EVI2');
out.supported=out.reasons.length===0;return out;
}
function soilLandReflectance(image,projection){
return lstNDVIReflectance(image.updateMask(image.select('StateQA').rightShift(3).bitwiseAnd(7).eq(1)),projection);
}
function soilOLS(points){
if(points.length<3)return null;
var mx=0,my=0;points.forEach(function(p){mx+=p.x;my+=p.y;});mx/=points.length;my/=points.length;
var xx=0,xy=0,yy=0;points.forEach(function(p){xx+=(p.x-mx)*(p.x-mx);xy+=(p.x-mx)*(p.y-my);yy+=(p.y-my)*(p.y-my);});
if(xx<1e-14)return null;var a=xy/xx,b=my-a*mx;return {a:a,b:b,r2:yy>0?xy*xy/(xx*yy):null,n:points.length};
}
function soilRobustAnchors(points){
var slopes=[];for(var i=0;i<points.length;i++)for(var j=i+1;j<points.length;j++)if(Math.abs(points[i].x-points[j].x)>1e-8)slopes.push((points[j].y-points[i].y)/(points[j].x-points[i].x));
if(!slopes.length)return null;var a=soilQuantile(slopes,.5),b=soilQuantile(points.map(function(p){return p.y-a*p.x;}),.5);return {a:a,b:b};
}
function soilSimulation(fit,settings){
var bounds=settings.simBounds||[0,1,0,1],seed=173,points=[];
function random(){seed=(1664525*seed+1013904223)%4294967296;return seed/4294967296;}
for(var i=0;i<8192;i++){
var red=bounds[0]+(bounds[1]-bounds[0])*random(),nir=bounds[2]+(bounds[3]-bounds[2])*random();
var pvi=(nir-fit.a*red-fit.b)/Math.sqrt(1+fit.a*fit.a);
if(pvi>=0&&nir+red>0)points.push({x:pvi,y:soilEVI2(red,nir),ndvi:(nir-red)/(nir+red)});
}
if(points.length<100)return null;
var evi=soilOLS(points),ndvi=soilOLS(points.map(function(p){return {x:p.x,y:p.ndvi};}));
if(!evi||!ndvi)return null;
var fits=[evi],ndviFits=[ndvi];[.5,.75].forEach(function(q){var limit=soilQuantile(points.map(function(p){return p.x;}),q),subset=points.filter(function(p){return p.x<=limit;});fits.push(soilOLS(subset));ndviFits.push(soilOLS(subset.map(function(p){return {x:p.x,y:p.ndvi};})));});
return {evi:evi,ndvi:ndvi,points:points,bounds:bounds,horizons:fits,ndviHorizons:ndviFits,
horizonShift:Math.max.apply(null,fits.map(function(f){return Math.abs(f.b-evi.b);})),ndviHorizonShift:Math.max.apply(null,ndviFits.map(function(f){return Math.abs(f.b-ndvi.b);}))};
}
function soilGeometryCandidate(rows,lo,hi,bins,q,segment,tol){
var groups=[],anchors=[],k;
for(k=0;k<bins;k++)groups.push([]);
rows.forEach(function(r){groups[Math.min(bins-1,Math.floor((r.red-lo)/(hi-lo)*bins))].push(r);});
groups.forEach(function(g,index){if(g.length>=20)anchors.push({x:soilQuantile(g.map(function(r){return r.red;}),.5),y:soilQuantile(g.map(function(r){return r.nir;}),q),bin:index,n:g.length});});
var used=anchors.filter(function(p){return segment==='all'||(segment==='bright'?p.bin>=Math.floor(bins/3):p.bin<Math.ceil(2*bins/3));});
if(used.length<4)return null;
var fit=soilRobustAnchors(used);if(!fit)return null;
for(k=0;k<2;k++){
used=used.map(function(p){var g=groups[p.bin];return {x:p.x,y:fit.a*p.x+fit.b+soilQuantile(g.map(function(r){return r.nir-fit.a*r.red-fit.b;}),q),bin:p.bin,n:p.n};});
fit=soilRobustAnchors(used);
}
if(!fit||fit.a<=0||fit.a>20)return null;
var support=[],supportBins=[],dates={},pixels={},belowFractions=[],edgeTol=Math.max(.002,tol/2);
groups.forEach(function(g,index){
if(g.length<20)return;
var near=g.filter(function(r){return Math.abs(r.nir-fit.a*r.red-fit.b)<=edgeTol;});
belowFractions.push(g.filter(function(r){return r.nir-fit.a*r.red-fit.b < -edgeTol;}).length/g.length);
if(near.length>=3){supportBins.push(index);support=support.concat(near);}
});
support.forEach(function(r){if(r.date)dates[r.date]=true;if(r.pixel_x!==undefined&&r.pixel_y!==undefined)pixels[r.pixel_x+':'+r.pixel_y]=true;});
var edgeLo=support.length?soilQuantile(support.map(function(r){return r.red;}),.05):lo;
var edgeHi=support.length?soilQuantile(support.map(function(r){return r.red;}),.95):hi;
var span=(edgeHi-edgeLo)/(hi-lo),below=belowFractions.reduce(function(a,b){return a+b;},0)/Math.max(1,belowFractions.length);
var residuals=rows.map(function(r){return r.nir-fit.a*r.red-fit.b;}),top=soilQuantile(residuals,.95);
var veg=rows.filter(function(r){return r.nir-fit.a*r.red-fit.b>=top;});
var apex={x:soilQuantile(veg.map(function(r){return r.red;}),.5),y:soilQuantile(veg.map(function(r){return r.nir;}),.5)};
var height=apex.y-fit.a*apex.x-fit.b;
function enclosed(r){var w=height>0?(r.nir-fit.a*r.red-fit.b)/height:Infinity;
if(w<-.05||w>1.05)return false;var baseX=(r.red-w*apex.x)/Math.max(1e-8,1-w);return w>.95||(baseX>=edgeLo-.05*(hi-lo)&&baseX<=edgeHi+.05*(hi-lo));}
var enclosure=groups.filter(function(g){return g.length>=20;}).map(function(g){return g.filter(enclosed).length/g.length;});
var coverage=enclosure.reduce(function(a,b){return a+b;},0)/Math.max(1,enclosure.length),reasons=[];
if(supportBins.length<4||support.length<20||span<.5)reasons.push('Sparse or narrow edge support');
if(below>.1)reasons.push('Line cuts through lower observations');
if(fit.a*edgeLo+fit.b<0||fit.a*edgeHi+fit.b>1)reasons.push('Nonphysical reference reflectance');
if(height<.02||coverage<.35)reasons.push('Incomplete triangle / weak vegetation-region support');
var hasDates=rows.some(function(r){return !!r.date;}),hasPixels=rows.some(function(r){return r.pixel_x!==undefined&&r.pixel_y!==undefined;});
if(hasDates&&Object.keys(dates).length<2)reasons.push('Edge supported on only one date');
if(hasPixels&&Object.keys(pixels).length<3)reasons.push('Edge supported by too few pixels');
return {id:bins+' bins / q='+q+' / '+segment,fit:fit,q:q,bins:bins,segment:segment,anchors:used,support:support,
edgeLo:edgeLo,edgeHi:edgeHi,supportBins:supportBins.length,supportDates:Object.keys(dates).length,supportPixels:Object.keys(pixels).length,
metadataComplete:hasDates&&hasPixels,span:span,below:below,triangleCoverage:coverage,apex:apex,height:height,reasons:reasons,
score:3*below+Math.max(0,1-span)+(1-coverage)+Math.max(0,4-supportBins.length),plausible:reasons.length===0};
}
function soilAssessGeometry(input,settings){
var rows=input.filter(function(r){return carbonFinite(r.red)&&carbonFinite(r.nir)&&r.red>=0&&r.red<=1&&r.nir>=0&&r.nir<=1&&r.red+r.nir>0;});
var lo=soilQuantile(rows.map(function(r){return r.red;}),.01),hi=soilQuantile(rows.map(function(r){return r.red;}),.99);
rows=rows.filter(function(r){return r.red>=lo&&r.red<=hi;});
var months={};rows.forEach(function(r){if(r.month!==undefined)months[r.month]=true;});
var out={method:'geometry',total:input.length,n:rows.length,months:Object.keys(months).length,lo:lo,hi:hi,reasons:[],warnings:[],supported:false,candidates:[]};
if(rows.length<100||hi-lo<settings.range){out.reasons.push('Insufficient observations or red range');return out;}
[12,18,24].forEach(function(bins){[.01,.02,.05].forEach(function(q){['all','bright','dark'].forEach(function(segment){
var c=soilGeometryCandidate(rows,lo,hi,bins,q,segment,settings.tolerance);if(c)out.candidates.push(c);
});});});
if(!out.candidates.length){out.reasons.push('Too few populated brightness bins');return out;}
out.candidates.sort(function(a,b){return (a.plausible?0:1)-(b.plausible?0:1)||a.score-b.score;});
var plausible=out.candidates.filter(function(c){return c.plausible;});
var compare=plausible.length?plausible:out.candidates.slice(0,1);
compare.forEach(function(c){c.sim=soilSimulation(c.fit,settings);});
var valid=compare.filter(function(c){return c.sim;});
var median=soilQuantile(valid.map(function(c){return c.sim.evi.b;}),.5);
valid.forEach(function(c){c.rank=c.score+(Math.abs(c.sim.evi.b-median)+c.sim.horizonShift)/Math.max(.001,settings.tolerance);});
valid.sort(function(a,b){return a.rank-b.rank;});
var best=valid.length?valid[0]:out.candidates[0];out.selected=best;out.fit=best.fit;
out.supported=best.plausible&&!!best.sim;out.reasons=best.reasons.slice();
if(!best.sim)out.reasons.push('Insufficient nonnegative-PVI simulation support');
if(!best.metadataComplete)out.warnings.push('Date/pixel support cannot be verified from this input');
if(!out.supported)out.warnings.push('Exploratory boundary only; missing soil branch remains possible');
if(best.sim){
out.eviMin=best.sim.evi.b;out.ndviMin=best.sim.ndvi.b;
var evi=valid.map(function(c){return c.sim.evi.b;}),ndvi=valid.map(function(c){return c.sim.ndvi.b;});
out.eviLow=Math.min.apply(null,evi);out.eviHigh=Math.max.apply(null,evi);out.ndviLow=Math.min.apply(null,ndvi);out.ndviHigh=Math.max.apply(null,ndvi);
if(out.eviHigh-out.eviLow>settings.tolerance)out.warnings.push('EVI2 intercept varies across plausible geometries');
if(best.sim.horizonShift>settings.tolerance)out.warnings.push('EVI2 intercept depends on PVI fitting range');
if(best.sim.ndviHorizonShift>settings.tolerance)out.warnings.push('NDVI intercept depends on PVI fitting range');
if(out.eviMin<0||out.eviMin>1)out.warnings.push('EVI2 intercept outside 0–1');
var local=soilSimulation(best.fit,{simBounds:[lo,hi,soilQuantile(rows.map(function(r){return r.nir;}),.01),soilQuantile(rows.map(function(r){return r.nir;}),.99)]});
out.observedDomainEvi=local?local.evi.b:null;
if(local&&Math.abs(local.evi.b-out.eviMin)>settings.tolerance)out.warnings.push('EVI2 intercept depends on reflectance sampling bounds');
}
var exact=[],nd=[];for(var i=0;i<=1000;i++){var x=best.edgeLo+(best.edgeHi-best.edgeLo)*i/1000;exact.push(soilLineEVI2(x,best.fit));nd.push(soilLineNDVI(x,best.fit));}
out.exactEviMedian=soilQuantile(exact,.5);out.exactNdviMedian=nd.every(carbonFinite)?soilQuantile(nd,.5):null;
out.candidates.forEach(function(c){if(c!==best&&c.sim)delete c.sim.points;});
return out;
}
function soilAssess(rows,settings){return settings.method==='geometry'?soilAssessGeometry(rows,settings):soilAssessLegacy(rows,settings);}
function soilGeometryDisplay(holder,assessment,rows){
var candidates=assessment.candidates;
if(!candidates.length){holder.add(ui.Label(assessment.reasons.join('; ')));return;}
holder.add(ui.Label((assessment.supported?'Geometrically supported candidate for review. ':'Exploratory fit: '+assessment.reasons.join('; ')+'. ')+(assessment.warnings||[]).join('; ')));
holder.add(ui.Label('Intercept range across plausible geometries: EVI2 '+soilFormat(assessment.eviLow)+'–'+soilFormat(assessment.eviHigh)+', NDVI '+soilFormat(assessment.ndviLow)+'–'+soilFormat(assessment.ndviHigh)+'. These are sensitivity ranges, not confidence intervals.'));
var detail=ui.Panel();
function show(id){
detail.clear();var c=candidates.filter(function(v){return v.id===id;})[0];if(!c.sim||!c.sim.points)c.sim=soilSimulation(c.fit,UI._soilGeometrySettings);
candidates.forEach(function(other){if(other!==c&&other.sim)delete other.sim.points;});
var f=c.fit;detail.add(ui.Label('NIR = '+soilFormat(f.a)+' × Red + '+soilFormat(f.b)+'. '+c.support.length+' near-edge pairs in '+c.supportBins+' brightness bins, '+c.supportDates+' dates and '+c.supportPixels+' pixels.'));
detail.add(ui.Label('Edge span '+(100*c.span).toFixed(1)+'%; below-line fraction (bin-balanced) '+(100*c.below).toFixed(1)+'%; triangle enclosure '+(100*c.triangleCoverage).toFixed(1)+'%. '+(c.reasons.length?c.reasons.join('; '):'Geometric checks passed; soil identity unverified.')));
var points=rows.map(function(r){return {c:[{v:r.red},{v:r.nir},{v:null},{v:null},{v:null}]};});
c.support.forEach(function(r){points.push({c:[{v:r.red},{v:null},{v:r.nir},{v:null},{v:null}]});});
var vertices=[{x:c.edgeLo,y:f.a*c.edgeLo+f.b},{x:c.edgeHi,y:f.a*c.edgeHi+f.b},c.apex];
vertices.forEach(function(p){points.push({c:[{v:p.x},{v:null},{v:null},{v:p.y},{v:null}]});});
[c.edgeLo,c.edgeHi].forEach(function(x){points.push({c:[{v:x},{v:null},{v:null},{v:null},{v:f.a*x+f.b}]});});
points.sort(function(a,b){return a.c[0].v-b.c[0].v;});
detail.add(ui.Chart({cols:[{label:'Red',type:'number'},{label:'Screened observations',type:'number'},{label:'Edge support',type:'number'},{label:'Dark / bright / vegetation regions',type:'number'},{label:'Candidate soil edge',type:'number'}],rows:points}).setChartType('LineChart').setOptions({title:'Pooled geometric candidate',hAxis:{title:'Red reflectance'},vAxis:{title:'NIR reflectance'},interpolateNulls:true,series:{0:{pointSize:2,lineWidth:0,color:'#B0BEC5'},1:{pointSize:3,lineWidth:0,color:'#EF6C00'},2:{pointSize:8,lineWidth:0,color:'#1565C0'},3:{pointSize:0,lineWidth:2,color:'#111111'}}}));
var dates={};c.support.forEach(function(r){var date=r.date||'Date unavailable';dates[date]=(dates[date]||0)+1;});
detail.add(ui.Label('Edge contributions by composite date: '+Object.keys(dates).sort().map(function(d){return d+': '+dates[d];}).join(', ')));
if(c.sim){
detail.add(ui.Label('Simulation bounds [Rmin, Rmax, NIRmin, NIRmax]: '+c.sim.bounds.join(', ')+'. '+c.sim.points.length+' nonnegative-PVI pairs retained from 8192 uniform draws (seed 173).'));
detail.add(ui.Label('EVI2min intercept '+soilFormat(c.sim.evi.b)+'; slope '+soilFormat(c.sim.evi.a)+'; R² '+soilFormat(c.sim.evi.r2)+'. NDVImin intercept '+soilFormat(c.sim.ndvi.b)+'; R² '+soilFormat(c.sim.ndvi.r2)+'.'));
var exact=[];for(var t=0;t<=1000;t++)exact.push(soilLineEVI2(c.edgeLo+(c.edgeHi-c.edgeLo)*t/1000,c.fit));
detail.add(ui.Label('EVI2 intercepts using full / lower 50% / lower 75% PVI ranges: '+c.sim.horizons.map(function(f){return soilFormat(f.b);}).join(', ')+'. Exact soil-line EVI2 median (comparison only): '+soilFormat(soilQuantile(exact,.5))+'.'));
['evi','ndvi'].forEach(function(key){var reg=c.sim[key],name=key==='evi'?'EVI2':'NDVI';
var table=c.sim.points.map(function(p){return {c:[{v:p.x},{v:key==='evi'?p.y:p.ndvi},{v:null}]};});
[0,Math.max.apply(null,c.sim.points.map(function(p){return p.x;}))].forEach(function(x){table.push({c:[{v:x},{v:null},{v:reg.a*x+reg.b}]});});table.sort(function(a,b){return a.c[0].v-b.c[0].v;});
detail.add(ui.Chart({cols:[{label:'PVI',type:'number'},{label:'Simulated '+name,type:'number'},{label:'OLS fit',type:'number'}],rows:table}).setChartType('LineChart').setOptions({title:name+' versus PVI — simulated reflectances',hAxis:{title:'PVI'},vAxis:{title:name},interpolateNulls:true,series:{0:{pointSize:2,lineWidth:0},1:{pointSize:0,lineWidth:2,color:'#111111'}}}));
});
}
}
holder.add(ui.Select({items:candidates.map(function(c){return {label:c.id+' — '+(c.plausible?'plausible':'exploratory')+(c.sim?' — EVI2 intercept '+soilFormat(c.sim.evi.b):''),value:c.id};}),value:assessment.selected.id,onChange:show,style:{stretch:'horizontal'}}));holder.add(detail);show(assessment.selected.id);
}
function soilFormat(v){return carbonFinite(v)?v.toFixed(4):'unavailable';}
function soilSearchSettings(){
var s=lstNDVISettings(UI.soilYear.getValue(),UI.soilBox.getValue());
s.method=UI.soilMethod?UI.soilMethod.getValue():'legacy';
s.simBounds=s.method==='geometry'?[UI.soilRmin,UI.soilRmax,UI.soilNmin,UI.soilNmax].map(function(w){return Number(w.getValue());}):[0,1,0,1];
if(s.simBounds.some(function(v){return !isFinite(v)||v<0||v>1;})||s.simBounds[0]>=s.simBounds[1]||s.simBounds[2]>=s.simBounds[3])throw new Error('Simulation bounds must be within 0–1, with each minimum smaller than its maximum.');
s.rings=Number(UI.soilRings.getValue());s.cut=Number(UI.soilCut.getValue());s.range=Number(UI.soilRange.getValue());s.tolerance=Number(UI.soilTolerance.getValue());
if(s.boxKm<2||s.boxKm>10)throw new Error('Reference box side must be 2–10 km.');
if([0,1,2].indexOf(s.rings)<0)throw new Error('Choose a supported search extent.');
if(s.method==='legacy'&&(!isFinite(s.cut)||s.cut<.05||s.cut>.8))throw new Error('EVI2 ceiling must be 0.05–0.8.');
if(!isFinite(s.range)||s.range<.01||s.range>.3)throw new Error('Minimum red range must be 0.01–0.3.');
if(!isFinite(s.tolerance)||s.tolerance<.001||s.tolerance>.05)throw new Error('Stability tolerance must be 0.001–0.05 reflectance.');
var latValue=UI.soilLat.getValue(),lonValue=UI.soilLon.getValue();
s.latText=latValue==null?'':String(latValue).trim();s.lonText=lonValue==null?'':String(lonValue).trim();
if(s.latText||s.lonText){
s.lat=Number(s.latText);s.lon=Number(s.lonText);
if(!s.latText||!s.lonText||!isFinite(s.lat)||!isFinite(s.lon)||Math.abs(s.lat)>90||Math.abs(s.lon)>180)throw new Error('Enter both valid reference-center coordinates, or leave both blank.');
}
return s;
}
function soilSearchTiles(target,reference,settings){
var base=lstNDVIBox(reference,settings.boxKm),proj=base.projection(),xy=reference.centroid(1).transform(proj,1).coordinates();
var x=ee.Number(xy.get(0)),y=ee.Number(xy.get(1)),step=settings.boxKm*1000,tiles=[];
for(var ring=0;ring<=settings.rings;ring++)for(var iy=-ring;iy<=ring;iy++)for(var ix=-ring;ix<=ring;ix++){
if(Math.max(Math.abs(ix),Math.abs(iy))!==ring)continue;
var cx=x.add(ix*step),cy=y.add(iy*step),box=ee.Geometry.Rectangle(ee.List([cx.subtract(step/2),cy.subtract(step/2),cx.add(step/2),cy.add(step/2)]),proj,false);
tiles.push({id:'R'+ring+' E'+ix+' N'+iy,box:box,ring:ring,center:box.centroid(1).coordinates(),distance:box.centroid(1).distance(target.centroid(1),1).divide(1000)});
}
return tiles;
}
function sampleSoilReference(box,year,firstMonth,lastMonth){
var source=ee.ImageCollection('MODIS/061/MYD09A1'),projection=ee.Image(source.first()).select('sur_refl_b01').projection().scale(2,2);
var start=ee.Date.fromYMD(year,firstMonth,1),end=lastMonth===12?ee.Date.fromYMD(year+1,1,1):ee.Date.fromYMD(year,lastMonth+1,1);
var images=source.filterBounds(box).filterDate(start,end),grid=ee.Image.pixelCoordinates(projection).rename(['pixel_x','pixel_y']);
var samples=ee.FeatureCollection(images.toList(images.size().max(1)).map(function(item){
var image=ee.Image(item);
var reflectance=soilLandReflectance(image,projection).select(['red','nir','NDVI_valid_fraction']).addBands(grid);
return reflectance.sample({region:box,projection:projection,geometries:false,tileScale:4,dropNulls:true}).map(function(f){return f.set({date:image.date().format('YYYY-MM-dd'),month:image.date().get('month')});});
})).flatten();
return ee.Dictionary({rows:samples.toList(samples.size().max(1)).map(function(f){return ee.Feature(f).toDictionary();}),periods:images.size()});
}
function runSoilSearch(target){
var settings;try{settings=soilSearchSettings();}catch(e){setStatus(e.message);return;}
var reference=settings.latText?ee.Geometry.Point([settings.lon,settings.lat]):target.centroid(1);
UI._soilGeometrySettings=settings;
var tiles=soilSearchTiles(target,reference,settings),request=UI._requestId,index=0,month=1,rows=[],results=[];
UI.runButton.setDisabled(true);UI.resultsPanel.style().set({shown:true});UI.resultsOverlay.setExpanded(true);
if(UI.map){UI.map.centerObject(lstNDVIBox(reference,settings.boxKm*(2*settings.rings+1)));UI._soilLayers=UI._soilLayers||[];
var targetLayer=ui.Map.Layer(target.centroid(1),{color:'00FFFF'},'Original model target');UI.map.layers().add(targetLayer);UI._soilLayers.push(targetLayer);}
var progress=ui.Label('Searching separate reference boxes…');UI.chartHolder.add(progress);
function render(){
var supported=results.filter(function(r){return r.assessment.supported;}).sort(function(a,b){return a.distance-b.distance;});
var summary=supported.length?supported.length+' candidate references for review. Nearest: '+supported[0].id+' ('+supported[0].distance.toFixed(1)+' km from target).':'No candidate passed the configured support checks. Inspect the exploratory fits and diagnostics; this does not establish that soil is absent.';
if(supported.length){var vals=supported.map(function(r){return r.assessment.eviMin;});summary+=' Candidate EVI2min median '+soilQuantile(vals,.5).toFixed(4)+', range '+Math.min.apply(null,vals).toFixed(4)+'–'+Math.max.apply(null,vals).toFixed(4)+'.';var ndviVals=supported.map(function(r){return r.assessment.ndviMin;});summary+=' Candidate NDVImin median '+soilQuantile(ndviVals,.5).toFixed(4)+', range '+Math.min.apply(null,ndviVals).toFixed(4)+'–'+Math.max.apply(null,ndviVals).toFixed(4)+'.';}
progress.setValue(summary);
results.forEach(function(r){var a=r.assessment;UI.chartHolder.add(ui.Label(r.id+' | '+r.distance.toFixed(1)+' km | '+(!carbonFinite(a.eviMin)?'EVI2min unavailable':'EVI2min '+a.eviMin.toFixed(4))+' | '+(carbonFinite(a.ndviMin)?'NDVImin '+a.ndviMin.toFixed(4):'NDVImin unavailable')+' | '+(a.supported?'supported candidate':a.reasons.join('; '))));});
UI.chartHolder.add(ui.Label(settings.method==='geometry'?'Pooled geometric candidates; soil identity unverified. EVI2min and NDVImin are simulated index–PVI regression intercepts. Candidate ranges describe sensitivity, not confidence intervals. No model parameter was changed.': 'Empirical screening only: verify substrate, terrain, litter and exposed-soil identity before transferring a reference. No model parameter was changed. EVI2min and NDVImin are medians along PVI=0 on the same uniform red grid; their ranges describe brightness dependence, not confidence intervals.'));
var holder=ui.Panel();UI.chartHolder.add(holder);
function show(id){
holder.clear();var r=results.filter(function(v){return v.id===id;})[0],a=r.assessment;
holder.add(ui.Label(r.id+' | center '+r.center[1].toFixed(5)+', '+r.center[0].toFixed(5)+' | '+r.distance.toFixed(1)+' km from original target'));
holder.add(ui.Label(a.supported?'Statistically supported candidate; soil identity unverified.':'Not supported: '+a.reasons.join('; ')));
holder.add(ui.Label(a.n+' fitting pairs / '+a.total+' total, '+a.months+' eligible months.'));
if(a.method==='geometry'){soilGeometryDisplay(holder,a,r.rows);return;}
if(!a.fit)return;
function fmt(v){return carbonFinite(v)?v.toFixed(4):'insufficient support';}
holder.add(ui.Label('NIR = '+fmt(a.fit.a)+' × Red + '+fmt(a.fit.b)+'. Red range '+fmt(a.lo)+'–'+fmt(a.hi)+'. EVI2min '+fmt(a.eviMin)+' ('+fmt(a.eviLow)+'–'+fmt(a.eviHigh)+'). NDVImin '+fmt(a.ndviMin)+' ('+fmt(a.ndviLow)+'–'+fmt(a.ndviHigh)+').'));
holder.add(ui.Label('Maximum NIR shifts: quantile '+fmt(a.quantileShift)+', omitted month '+fmt(a.omissionShift)+', EVI2 ceiling ±0.05 '+fmt(a.thresholdShift)+'. Binned boundary departure '+fmt(a.curvature)+'.'));
var points=r.rows.map(function(v){return {c:[{v:v.red},{v:v.nir},{v:null}]};});
points.push({c:[{v:a.lo},{v:null},{v:a.fit.a*a.lo+a.fit.b}]},{c:[{v:a.hi},{v:null},{v:a.fit.a*a.hi+a.fit.b}]});
points.sort(function(x,y){return x.c[0].v-y.c[0].v;});
holder.add(ui.Chart({cols:[{id:'red',label:'Red',type:'number'},{id:'nir',label:'All QA-valid pairs',type:'number'},{id:'fit',label:'5% boundary',type:'number'}],rows:points}).setChartType('LineChart').setOptions({title:'Reference '+r.id+' — '+settings.year,hAxis:{title:'Red reflectance'},vAxis:{title:'NIR reflectance'},interpolateNulls:true,series:{0:{lineWidth:0,pointSize:2,color:'#78909C'},1:{lineWidth:2,pointSize:0,color:'#111111'}}}));
var line=[];for(var k=0;k<=100;k++){var red=a.lo+(a.hi-a.lo)*k/100;line.push({c:[{v:red},{v:soilLineEVI2(red,a.fit)},{v:soilLineNDVI(red,a.fit)}]});}
holder.add(ui.Chart({cols:[{label:'Red',type:'number'},{label:'EVI2 at PVI = 0',type:'number'},{label:'NDVI at PVI = 0',type:'number'}],rows:line}).setChartType('LineChart').setOptions({title:'Bare-soil candidate indices versus brightness',hAxis:{title:'Red reflectance'},vAxis:{title:'Index at PVI = 0'},legend:{position:'bottom'}}));
}
UI.chartHolder.add(ui.Select({items:results.map(function(r){return {label:r.id+' — '+(r.assessment.supported?'supported candidate':'not supported')+' — '+r.distance.toFixed(1)+' km',value:r.id};}),value:supported.length?supported[0].id:results[0].id,onChange:show,style:{stretch:'horizontal'}}));
show(supported.length?supported[0].id:results[0].id);
UI._soilSearch={settings:settings,results:results};UI.runButton.setDisabled(false);setStatus('Soil-reference search complete. '+summary+' No ACCLIM model calculations were run.');
}
function next(){
if(request!==UI._requestId)return;
if(index>=tiles.length){render();return;}
var tile=tiles[index];setStatus('Soil reference '+(index+1)+'/'+tiles.length+' ('+tile.id+'), months '+month+'–'+(month+2)+'…');
sampleSoilReference(tile.box,settings.year,month,month+2).evaluate(function(data,error){
if(request!==UI._requestId)return;
if(error||!data){UI.runButton.setDisabled(false);setStatus('Soil-reference sampling failed: '+(error||'No response')+'. Reduce search extent or retry.');return;}
rows=rows.concat(data.rows||[]);month+=3;
if(month<=12){next();return;}
var assessment=soilAssess(rows,settings),savedRows=rows;
ee.Dictionary({center:tile.center,distance:tile.distance}).evaluate(function(meta,err){
if(request!==UI._requestId)return;
if(err||!meta){UI.runButton.setDisabled(false);setStatus('Reference geometry error: '+err);return;}
results.push({id:tile.id,center:meta.center,distance:meta.distance,assessment:assessment,rows:savedRows});
if(UI.map){var layer=ui.Map.Layer(tile.box,{color:assessment.supported?'22AA55':'CC8844'},tile.id+' '+(assessment.supported?'supported candidate':'not supported'),true);UI.map.layers().add(layer);UI._soilLayers.push(layer);}
progress.setValue(results.length+'/'+tiles.length+' boxes evaluated. '+results.filter(function(r){return r.assessment.supported;}).length+' supported candidates.');
rows=[];month=1;index++;ui.util.setTimeout(next,25);
});
});
}
next();
}
var UI = {};
UI.mainPanel = ui.Panel({
layout: ui.Panel.Layout.flow('vertical'),
style: { stretch: 'horizontal', padding: '10px', backgroundColor: '#f5f5f5' }
});
UI.title = ui.Label({
value: 'ACCLIM (v2)',
style: { fontSize: '22px', fontWeight: 'bold', color: '#2E7D32',
margin: '6px 0px', textAlign: 'center' }
});
UI.subtitle = ui.Label({
value: '"Assimilation Capacity Coordinates with Light Interception Model"\n' +
'A dynamic physiology model of photosynthesis and evapotranspiration driven with global satellite observations',
style: { fontSize: '12px', color: '#666', textAlign: 'center', whiteSpace: 'pre-wrap',
margin: '0px 0px 12px 0px' }
});
UI.inputPanel = ui.Panel({
layout: ui.Panel.Layout.flow('vertical'),
style: { border: '1px solid #ddd', padding: '12px',
backgroundColor: 'white', margin: '8px 0px' }
});
function makeLabeledInput(labelText, defaultVal) {
var label = ui.Label({
value: labelText,
style: { fontSize: '13px', fontWeight: 'bold', margin: '8px 0px 2px 0px' }
});
var input = ui.Textbox({
value: String(defaultVal),
style: { width: '100%', margin: '2px 0px' }
});
return { label: label, input: input };
}
UI.ASSET_FOLDER = 'projects/ee-landflux/assets/public';
UI.assetList = [];
try {
var rawAssets = ee.data.listAssets(UI.ASSET_FOLDER).assets || [];
for (var ai = 0; ai < rawAssets.length; ai++) {
var aid = rawAssets[ai].id;
UI.assetList.push({ name: aid.split('/').pop(), assetId: aid });
}
} catch (e) {
print('Warning: could not list assets in ' + UI.ASSET_FOLDER + ': ' + e.message);
}
UI.assetLabel = ui.Label({
value: 'Pre-loaded geometry asset (optional)',
style: { fontSize: '13px', fontWeight: 'bold', margin: '8px 0px 2px 0px' }
});
UI.assetSelector = ui.Select({
items: UI.assetList.map(function(a) { return a.name; }),
placeholder: UI.assetList.length ? 'Choose asset…' : '(no assets found)',
style: { width: '100%', margin: '2px 0px' }
});
UI.uploadLink = ui.Label({
value: '↗ Upload a polygon (KML / shapefile / GeoJSON)',
style: { fontSize: '12px', color: '#1976D2', margin: '4px 0px 8px 0px' },
targetUrl: 'https://ecoexplorer-uploader-public.streamlit.app/'
});
UI.geomHelp = ui.Label({
value: 'Or use the map: draw a point, draw a polygon, or pick an asset above.',
style: { fontSize: '11px', color: '#666', margin: '0px 0px 6px 0px' }
});
UI.startI     = makeLabeledInput('Start date (YYYY-MM-DD)', DEFAULTS.startDate);
UI.endI       = makeLabeledInput('End date (YYYY-MM-DD)',   DEFAULTS.endDate);
UI.inputPanel.add(UI.assetLabel);
UI.inputPanel.add(UI.assetSelector);
UI.inputPanel.add(UI.uploadLink);
UI.inputPanel.add(UI.geomHelp);
UI.useCoordinates = ui.Checkbox({label: 'Use latitude / longitude instead of map or asset', value: false});
UI.latitude = ui.Textbox({placeholder: 'Latitude (−90 to 90)', style: {stretch: 'horizontal'}});
UI.longitude = ui.Textbox({placeholder: 'Longitude (−180 to 180)', style: {stretch: 'horizontal'}});
UI.inputPanel.add(UI.useCoordinates);
UI.inputPanel.add(ui.Panel({widgets: [UI.latitude, UI.longitude],
layout: ui.Panel.Layout.flow('horizontal'), style: {stretch: 'horizontal'}}));
[UI.startI, UI.endI].forEach(function(pair) {
UI.inputPanel.add(pair.label);
UI.inputPanel.add(pair.input);
});
UI.analysisMode=ui.Select({items:[{label:'Run ACCLIM model',value:'model'},
{label:'Plot MODIS LST vs NDVI (no model run)',value:'lst_ndvi'},
{label:'Search for soil reference (no model run)',value:'soil_search'}],value:'model',
onChange:function(mode){UI.lstNDVIControls.style().set({shown:mode==='lst_ndvi'});UI.soilControls.style().set({shown:mode==='soil_search'});UI.runButton.setLabel(mode==='soil_search'?'Search soil references':mode==='lst_ndvi'?'Plot LST vs NDVI':'Run ACCLIM');},style:{stretch:'horizontal'}});
UI.lstNDVIYear=ui.Textbox({value:String(Number(DEFAULTS.startDate.slice(0,4))),placeholder:'Year (YYYY)'});
UI.lstNDVIBoxKm=ui.Textbox({value:'10',placeholder:'Box side (km)'});
UI.lstNDVIQuality=ui.Select({items:[
{label:lstNDVIQualityLabel('valid_2k'),value:'valid_2k'},
{label:lstNDVIQualityLabel('strict'),value:'strict'}],value:'valid_2k',style:{stretch:'horizontal'}});
UI.lstNDVIControls=ui.Panel({widgets:[ui.Label('LST-NDVI calendar year'),UI.lstNDVIYear,
ui.Label('Square box side (km; centered on selected geometry)'),UI.lstNDVIBoxKm,
ui.Label('LST quality screening'),UI.lstNDVIQuality,
ui.Label('Aqua MYD09A1 NDVI + MYD11A2 daytime LST, paired 8-day intervals. Uses the year above; model dates and weather selections are ignored.')],style:{shown:false}});
UI.inputPanel.add(ui.Label('Analysis')).add(UI.analysisMode).add(UI.lstNDVIControls);
UI.soilMethod=ui.Select({items:[{label:'Pooled edge + triangle geometry + PVI intercept',value:'geometry'},{label:'Previous month-balanced quantile method',value:'legacy'}],value:'geometry'});
UI.soilRmin=ui.Textbox({value:'0'});UI.soilRmax=ui.Textbox({value:'1'});
UI.soilNmin=ui.Textbox({value:'0'});UI.soilNmax=ui.Textbox({value:'1'});
UI.soilYear=ui.Textbox({value:String(Number(DEFAULTS.startDate.slice(0,4)))});
UI.soilBox=ui.Textbox({value:'10'});
UI.soilRings=ui.Select({items:[{label:'Original/reference box only',value:'0'},{label:'3 × 3 boxes (default)',value:'1'},{label:'5 × 5 boxes',value:'2'}],value:'1'});
UI.soilLat=ui.Textbox({value:'',placeholder:'Optional reference-center latitude'});
UI.soilLon=ui.Textbox({value:'',placeholder:'Optional reference-center longitude'});
UI.soilCut=ui.Textbox({value:'0.25'});
UI.soilRange=ui.Textbox({value:'0.04'});
UI.soilTolerance=ui.Textbox({value:'0.01'});
UI.soilControls=ui.Panel({widgets:[ui.Label('Soil-reference method'),UI.soilMethod,ui.Label('Soil-reference calendar year'),UI.soilYear,
ui.Label('Reference-box side (2–10 km)'),UI.soilBox,ui.Label('Expansion around reference center'),UI.soilRings,
ui.Label('Leave both coordinates blank to search around the original target. Enter both to shift only the reference search.'),UI.soilLat,UI.soilLon,
ui.Label('EVI2 ceiling (previous method only; ignored for geometry)'),UI.soilCut,ui.Label('Minimum red-reflectance span'),UI.soilRange,
ui.Label('Research tolerance (NIR edge checks / EVI2 intercept warnings)'),UI.soilTolerance,
ui.Label('Simulation red minimum / maximum'),UI.soilRmin,UI.soilRmax,
ui.Label('Simulation NIR minimum / maximum'),UI.soilNmin,UI.soilNmax,
ui.Label('Geometry: pooled dates, no EVI2 cutoff; 12/18/24 red bins and 1/2/5% lower quantiles. Fits seek support in ≥4 brightness intervals, ≥2 dates and ≥3 pixels when metadata is available. Triangle support and intercept sensitivity are diagnostics, not proof of soil identity. Simulations: 8192 reproducible independent uniform draws; retain PVI ≥0. Cloud/shadow/snow/water screening before aggregation. No automatic model-baseline changes.')],style:{shown:false}});
UI.inputPanel.add(UI.soilControls);
UI.runButton = ui.Button({
label: 'Run ACCLIM',
onClick: function() { onRun(); },
style: { width: '140px', height: '30px', padding: '0px',
margin: '6px 0px 0px 0px' }
});
UI.faparSelector = ui.Select({items: [
{label: 'FAPAR = kNDVI (temporal sigma)', value: 'KNDVI_TEMPORAL'},
{label: 'FAPAR = kNDVI (spatial mean |NIR − red| sigma)', value: 'KNDVI_SPATIAL'},
{label: 'FAPAR = kNDVI × fabs × fgreen_fapar (fixed sigma)', value: 'KNDVI'},
{label: 'FAPAR = tanh(NDVI²) (sigma = (NIR + red) / 2)', value: 'KNDVI_NDVI_SIGMA'},
{label: 'FAPAR = m_abs_kNDVI × EVI2 + b_abs_kNDVI (fit to fixed-sigma kNDVI)', value: 'EVI2_KNDVI_FIT'},
{label: 'FAPAR = m_abs_kNDVI_2 × NDVI + b_abs_kNDVI_2 (fit to fixed-sigma kNDVI)', value: 'NDVI_KNDVI_FIT'},
{label: 'FAPAR = [(1 − w) × kNDVI + w × scaled NDVI] × fabs × fgreen_fapar (fixed sigma)', value: 'KNDVI_NDVI_BLEND'},
{label: 'FAPAR = 0.5 × (kNDVI + scaled NDVI) × fabs × fgreen_fapar', value: 'KNDVI_NDVI_MEAN'},
{label: 'FAPAR = scaled WDRVI × fabs × fgreen_fapar', value: 'WDRVI'},
{label: 'FAPAR = m_abs_ndvi × NDVI + b_abs_ndvi (PROSAIL chlorophyll fit)', value: 'RT_CHL_NDVI'},
{label: 'FAPAR = m_abs_evi2 × EVI2 + b_abs_evi2 (PROSAIL chlorophyll fit)', value: 'RT_CHL_EVI2'},
{label: 'FAPAR = PROSAIL chlorophyll absorption', value: 'RT_CHL'},
{label: 'FAPAR = PROSAIL green-leaf absorption', value: 'RT_LEAF'},
{label: 'FAPAR = PROSAIL daylight interception', value: 'PROSAIL'},
{label: 'FAPAR = FIPAR × fabs × fgreen_fapar', value: 'FIPAR'},
{label: 'FAPAR = scaled NDVI × fabs × fgreen_fapar', value: 'FIPAR_SEASONAL'},
{label: 'FAPAR = mSR × NIR / red × fabs × fgreen_fapar', value: 'SIMPLE_RATIO'},
{label: 'FAPAR = NIRv (NIR × NDVI)', value: 'NIRV'},
{label: 'FAPAR = NDVI^(R × 0.5 + (1 − R) × 2)', value: 'NDVI_RED_EXP'},
{label: 'FAPAR = NDVI^ndvi_exp_fapar − fitted NDVImin (GE′ = 0)', value: 'NDVI_GE_OFFSET'},
{label: 'FAPAR = FIPAR × GE′ (annual GE range)', value: 'FIPAR_ANNUAL_GE'},
{label: 'FAPAR = fge', value: 'FGE'},
{label: 'FAPAR = fge + annual NDVI max^color_exp_fapar − annual fge max', value: 'FGE_ANNUAL_NDVI'},
{label: 'FAPAR = w × NDVI^ndvi_exp_fapar + (1 − w) × (fge + annual NDVI max^color_exp_fapar − annual fge max)', value: 'NDVI_BLEND_ANNUAL_FGE'},
{label: 'FAPAR = GCC′ × annual NDVI max^color_exp_fapar / annual GCC′ max', value: 'GCC_PRIME_ANNUAL_NDVI'},
{label: 'FAPAR = NGE × annual NDVI max^color_exp_fapar / annual NGE max', value: 'NGE_ANNUAL_NDVI'},
{label: 'FAPAR = min(fge, NDVI^ndvi_exp_fapar)', value: 'GE_NDVI_MIN'},
{label: 'FAPAR = w × NDVI^ndvi_exp_fapar + (1 − w) × fge', value: 'NDVI_BLEND'},
{label: 'FAPAR = scaled NDVI × fabs (10-year fifth-percentile minimum)', value: 'FIPAR_P05'},
{label: 'FAPAR = scaled NDVI × fabs (minimum fitted at GE′ = 0)', value: 'FIPAR_GE'},
{label: 'FAPAR = scaled EVI2 × fabs × fgreen_fapar (bounds fitted to FIPAR)', value: 'EVI2_FITTED'},
{label: 'FAPAR = scaled EVI2 × fabs × fgreen_fapar (fitted minimum, maximum 0.6)', value: 'EVI2_FITTED_MIN'},
{label: 'FAPAR = scaled EVI2 × fabs × fgreen_fapar (fixed bounds, EVI2exp)', value: 'EVI2_FIXED_POWER'},
{label: 'FAPAR = scaled EVI2 × fabs × fgreen_fapar (PROSAIL soil minimum)', value: 'EVI2_RT_SOIL'}], value: 'EVI2_FIXED_POWER',
style: {stretch: 'horizontal', margin: '4px 0px'}});
UI.inputPanel.add(ui.Label('FAPAR method (applied on Run ACCLIM)'));
UI.inputPanel.add(UI.faparSelector);
UI.inputPanel.add(ui.Label('The fge, GCC′ and NGE methods use color_exp_fapar as the exponent on annual NDVImax. Annual maxima use model timesteps in each run year (January start in the north, June start in the south). FAPAR is bounded to 0–1.', {whiteSpace:'pre-wrap'}));
UI.kndviSigma=ui.Textbox({value:String(ACCLIM_PARAMS.kndvi_sigma)});
UI.kndviSigmaMode=ui.Select({items:[{label:'Enter fixed sigma',value:'MANUAL'},
{label:'Mean albedo when mean air temperature exceeds 0 °C',value:'WARM_ALBEDO'}],
value:ACCLIM_PARAMS.kndviSigmaMode,onChange:function(mode){UI.kndviSigma.setDisabled(mode==='WARM_ALBEDO');}});
UI.kndviPanel=ui.Panel([ui.Label('kNDVI sigma (fractional reflectance units)'),UI.kndviSigmaMode,UI.kndviSigma]);
UI.inputPanel.add(UI.kndviPanel);
UI.kndviRadius=ui.Textbox({value:'5'});
UI.kndviRegionPanel=ui.Panel([ui.Label('Spatial sigma radius around site center (km)'),UI.kndviRadius]);
UI.inputPanel.add(UI.kndviRegionPanel);
UI.kndviRefStart=ui.Textbox({value:'2012-01-01'});
UI.kndviRefEnd=ui.Textbox({value:'2012-12-31'});
UI.kndviTimePanel=ui.Panel([ui.Label('Temporal sigma reference start (YYYY-MM-DD)'),UI.kndviRefStart,
ui.Label('Reference end (inclusive)'),UI.kndviRefEnd]);
UI.inputPanel.add(UI.kndviTimePanel);
UI.reuseInputs=ui.Checkbox({label:'Reuse sampled weather and satellite inputs',value:true});
UI.inputPanel.add(UI.reuseInputs);
function collapsedInputSection(title, body) {
var expanded = false;
body.style().set('shown', false);
var toggle = ui.Button({label: '▶ ' + title, style: {stretch: 'horizontal'}});
toggle.onClick(function() {
expanded = !expanded;
body.style().set('shown', expanded);
toggle.setLabel((expanded ? '▼ ' : '▶ ') + title);
});
return ui.Panel([toggle, body]);
}
UI.vegetationPanel = ui.Panel();
UI.inputPanel.add(collapsedInputSection('FAPAR & FIPAR Settings', UI.vegetationPanel));
UI.vegetationParameters = {};
UI.soilMinimumSelectors = {};
[
{key:'ndvi_min_fapar', label:'ndvi_min_fapar (FAPAR NDVI minimum)'},
{key:'ndvi_max_fapar', label:'ndvi_max_fapar (FAPAR NDVI maximum)'},
{key:'ndvi_exp_fapar', label:'ndvi_exp_fapar (FAPAR NDVI exponent)'},
{key:'EVI2min', label:'EVI2min'},
{key:'EVI2max', label:'EVI2max'},
{key:'EVI2exp', label:'EVI2exp (scaled EVI2)'},
{key:'ndvi_min_fipar', label:'ndvi_min_fipar (scaled FIPAR NDVI minimum)'},
{key:'ndvi_max_fipar', label:'ndvi_max_fipar (scaled FIPAR NDVI maximum)'},
{key:'ndvi_exp_fipar', label:'ndvi_exp_fipar (FIPAR NDVI exponent)'},
{key:'color_exp_fapar', label:'color_exp_fapar (annual NDVI maximum exponent)'},
{key:'blend_exp', label:'blend_exp (blend weight = NDVI^blend_exp)'},
{key:'fDgpp_exp', label:'fDgpp_exp (GPP VPD response; 0 disables)'},
{key:'fDtrans_exp', label:'fDtrans_exp (transpiration and ci/ca VPD response; 0 disables)'},
{key:'fgreen_exp_fapar', label:'fgreen_exp_fapar (FAPAR greenness exponent; 0 disables)'},
{key:'fgreen_exp_fipar', label:'fgreen_exp_fipar (transpiration greenness exponent; 0 disables)'},
{key:'fabs', label:'fabs (fraction of intercepted PAR absorbed by chlorophyll)'},
{key:'GE_scale', label:'GE_scale'},
{key:'mSR', label:'mSR (simple-ratio FAPAR multiplier)'},
{key:'wdrvi_alpha', label:'WDRVI alpha (NIR weight)'},
{key:'WDRVImin', label:'WDRVImin (shared FAPAR and FIPAR scaling minimum)'},
{key:'WDRVImax', label:'WDRVImax (shared FAPAR and FIPAR scaling maximum)'}
].forEach(function(parameter) {
UI.vegetationPanel.add(ui.Label(parameter.label));
var input = ui.Textbox({value:String(ACCLIM_PARAMS[parameter.key]), style:{stretch:'horizontal'}});
UI.vegetationParameters[parameter.key] = input;
UI.vegetationPanel.add(input);
if (parameter.key === 'ndvi_exp_fapar') {
UI.useDynamicFAPARExponent = ui.Checkbox({
label: 'Set scaled FAPAR NDVI exponent to 1 + NDVI',
value: false
});
UI.vegetationPanel.add(UI.useDynamicFAPARExponent);
}
if (parameter.key === 'ndvi_exp_fipar') {
UI.useDynamicFIPARExponent=ui.Checkbox({
label:'Set FIPAR NDVI exponent to 1 + NDVI',value:false,
onChange:function(selected) { input.setDisabled(selected); }
});
UI.vegetationPanel.add(UI.useDynamicFIPARExponent);
}
if (parameter.key === 'EVI2min') {
var auto = ui.Checkbox({label:'Auto: SoilGrids texture', value:false,
onChange:function(selected) { input.setDisabled(selected); }});
UI.soilMinimumSelectors[parameter.key] = auto;
UI.vegetationPanel.add(auto);
}
});
UI.vegetationPanel.add(ui.Label('Scaled FAPAR uses ndvi_min_fapar, ndvi_max_fapar and ndvi_exp_fapar. The 1 + NDVI checkbox overrides the exponent for scaled FAPAR. Fitted FAPAR options estimate ndvi_min_fapar for the run.'));
UI.vegetationPanel.add(ui.Label('Scaled FIPAR uses ndvi_min_fipar, ndvi_max_fipar and ndvi_exp_fipar. The 1 + NDVI checkbox overrides the exponent. Final FIPAR is at least FAPAR.'));
UI.vegetationPanel.add(ui.Label('The fixed-maximum EVI2 method uses EVI2max = 0.6.'));
UI.fgreenSource=ui.Select({
items: [
{label:'Unweighted FAPAR / running seasonal peak', value:'FAPAR_RATIO'},
{label:'Unweighted FAPAR / full-season peak', value:'FAPAR_SEASON_PEAK'},
{label:'Unweighted FAPAR / local peaks (forward × backward)', value:'FAPAR_LOCAL_PEAKS'},
{label:'GCC′ (normalized by model-year maximum)', value:'GCC_PRIME'},
{label:'FAPAR / FIPAR (selected methods before greenness weighting)', value:'FAPAR_OVER_FIPAR'}
],
value:ACCLIM_PARAMS.fgreenSource,
style:{stretch:'horizontal'}
});
UI.vegetationPanel.add(ui.Label('fgreen Method')).add(UI.fgreenSource);
UI.annualKNDVIGPP=ui.Checkbox({label:'Scale GPP by kNDVI / annual smoothed kNDVI peak',value:ACCLIM_PARAMS.annualKNDVIGPP});
UI.gppKNDSmoothPasses=ui.Textbox({value:String(ACCLIM_PARAMS.gppKNDSmoothPasses)});
UI.gppKNDSmoothDays=ui.Textbox({value:String(ACCLIM_PARAMS.gppKNDSmoothDays)});
UI.vegetationPanel.add(UI.annualKNDVIGPP);
UI.vegetationPanel.add(ui.Label('Annual kNDVI GPP smoothing iterations')).add(UI.gppKNDSmoothPasses);
UI.vegetationPanel.add(ui.Label('Annual kNDVI GPP smoothing window (odd days)')).add(UI.gppKNDSmoothDays);
UI.localPeakIterations=ui.Textbox({value:String(ACCLIM_PARAMS.localPeakSmoothingIterations)});
UI.vegetationPanel.add(ui.Label('Local peaks smoothing iterations (0 disables smoothing)')).add(UI.localPeakIterations);
UI.localPeakWindowDays=ui.Textbox({value:String(ACCLIM_PARAMS.localPeakWindowDays)});
UI.vegetationPanel.add(ui.Label('Local peaks smoothing window (days, positive odd number)')).add(UI.localPeakWindowDays);
UI.localPeakValleyMode=ui.Select({items:[{label:'Absolute FAPAR drop',value:'ABSOLUTE'},
{label:'Fraction of lower shoulder',value:'RELATIVE'}],value:ACCLIM_PARAMS.localPeakValleyMode});
UI.vegetationPanel.add(ui.Label('Local peaks valley threshold method')).add(UI.localPeakValleyMode);
UI.localPeakMinValleyDepth=ui.Textbox({value:String(ACCLIM_PARAMS.localPeakMinValleyDepth)});
UI.localPeakRelativeDepth=ui.Textbox({value:String(ACCLIM_PARAMS.localPeakRelativeDepth)});
var absoluteValleyPanel=ui.Panel([ui.Label('Minimum valley depth (absolute FAPAR units)'),UI.localPeakMinValleyDepth]);
var relativeValleyPanel=ui.Panel([ui.Label('Relative valley depth (0.15 = 15% of the lower shoulder)'),UI.localPeakRelativeDepth]);
UI.vegetationPanel.add(absoluteValleyPanel).add(relativeValleyPanel);
function showValleyThreshold(mode){
absoluteValleyPanel.style().set('shown',mode==='ABSOLUTE');
relativeValleyPanel.style().set('shown',mode==='RELATIVE');
}
UI.localPeakValleyMode.onChange(showValleyThreshold);
showValleyThreshold(UI.localPeakValleyMode.getValue());
UI.vegetationPanel.add(ui.Label('Leave the threshold blank to use its default. Enter 0 to include every valley.'));
UI.vegetationPanel.add(ui.Label('Local peaks interpolate unweighted FAPAR daily and apply a centered moving mean. Color and period-fit methods use period FAPAR. Smoothed FAPAR sets peak references and valley resets across years. Forward and backward ratios use unsmoothed FAPAR, each bounded to 0–1, then are multiplied.'));
UI.vegetationPanel.add(ui.Label('The full-season peak uses all valid periods in each model year (January start in the north, June start in the south).'));
UI.vegetationPanel.add(ui.Label('FAPAR / FIPAR uses the selected methods before greenness weighting, annual FAPAR calibration, and the FIPAR floor. The ratio is bounded to 0–1 and is 0 when FIPAR is zero or negative.', {whiteSpace:'pre-wrap'}));
UI.offsetGEByYear=ui.Checkbox({label:'Shift negative GE to zero by model year (annual fge offset methods use unshifted GE)',value:false});
UI.vegetationPanel.add(UI.offsetGEByYear);
UI.includeColorDiagnostics=ui.Checkbox({label:'Include GE, NGE and GCC diagnostics when the model does not use them',value:false});
UI.vegetationPanel.add(UI.includeColorDiagnostics);
UI.vegetationPanel.add(ui.Label('fabs is the fraction of intercepted canopy PAR absorbed by chlorophyll. For scaled NDVI, set fabs to 1 to turn off the absorption adjustment. Set fgreen_exp_fapar or fgreen_exp_fipar to 0 to turn off greenness weighting for that pathway. Select the greenness reference below. The GCC′ greenness reference uses GCC′ for each period, bounded to 0–1 throughout the year. A period without valid GCC′ uses 1.'));
UI.faparGEmin=ui.Textbox({placeholder:'Use annual GE minimum',value:'0'});
UI.faparGEmax=ui.Textbox({placeholder:'Use annual GE maximum',value:''});
UI.fiparGEmin=ui.Textbox({placeholder:'Fit minimum',value:''});
UI.fiparGEmax=ui.Textbox({placeholder:'Fit maximum',value:''});
UI.vegetationPanel.add(ui.Label('FAPAR_GEmin')).add(UI.faparGEmin);
UI.vegetationPanel.add(ui.Label('FAPAR_GEmax')).add(UI.faparGEmax);
UI.fiparFitIndex=ui.Select({items:[
{label:'GE (green excess)',value:'GE'},
{label:'GCC (green chromatic coordinate)',value:'GCC'},
{label:'NGE (normalized green excess)',value:'NGE'}
],value:'GE',style:{stretch:'horizontal'}});
UI.fiparIndexPanel=ui.Panel([
ui.Label('Index for FIPAR fit to (NDVI + EVI2)/2'), UI.fiparFitIndex,
ui.Label('Minimum (selected index)'), UI.fiparGEmin,
ui.Label('Maximum (selected index)'), UI.fiparGEmax
]);
UI.vegetationPanel.add(UI.fiparIndexPanel);
function readGEBound(box,label) {
var text=(box.getValue()||'').trim();
if(!text)return null;
var bound=Number(text);
if(!carbonFinite(bound))throw new Error(label+' must be a finite number.');
return bound;
}
function readVegetationParameters() {
var values = {offsetGEByYear:UI.offsetGEByYear.getValue()};
if(UI.faparSelector.getValue()==='FIPAR_ANNUAL_GE') {
values.fapar_ge_min=readGEBound(UI.faparGEmin,'FAPAR_GEmin');
values.fapar_ge_max=readGEBound(UI.faparGEmax,'FAPAR_GEmax');
if(carbonFinite(values.fapar_ge_min)&&carbonFinite(values.fapar_ge_max)&&values.fapar_ge_max<=values.fapar_ge_min)
throw new Error('FAPAR_GEmax must exceed FAPAR_GEmin.');
}
if(UI.fiparSelector.getValue()==='GE_BOUNDED') {
values.fiparFitIndex=UI.fiparFitIndex.getValue();
values.ge_min_fipar=readGEBound(UI.fiparGEmin,'FIPAR fit minimum');
values.ge_max_fipar=readGEBound(UI.fiparGEmax,'FIPAR fit maximum');
if(carbonFinite(values.ge_min_fipar)&&carbonFinite(values.ge_max_fipar)&&values.ge_max_fipar<=values.ge_min_fipar)
throw new Error('FIPAR fit maximum must exceed its minimum.');
}
Object.keys(UI.vegetationParameters).forEach(function(key) {
if (key === 'ndvi_exp_fipar' && UI.useDynamicFIPARExponent.getValue()) return;
if (key === 'EVI2min' && UI.faparSelector.getValue() === 'EVI2_RT_SOIL') return;
var text = (UI.vegetationParameters[key].getValue()||'').trim();
if (UI.soilMinimumSelectors[key] && UI.soilMinimumSelectors[key].getValue()) {
values.autoSoilEVI2min = true;
return;
}
var value = Number(text);
if (!text || !isFinite(value)) throw new Error(key + ' must be a finite number.');
values[key] = value;
});
if (values.mSR < 0) throw new Error('mSR must be nonnegative.');
if (values.GE_scale <= 0) throw new Error('GE_scale must be positive.');
if (values.fabs < 0 || values.fabs > 1) throw new Error('fabs must be between 0 and 1.');
['fDgpp_exp','fDtrans_exp','fgreen_exp_fapar','fgreen_exp_fipar'].forEach(function(key) {
if (values[key] < 0) throw new Error(key + ' must be nonnegative.');
});
if (values.EVI2exp < 0) throw new Error('EVI2exp must be nonnegative.');
if (values.color_exp_fapar < 0) throw new Error('color_exp_fapar must be nonnegative.');
if (values.ndvi_exp_fapar < 0) throw new Error('ndvi_exp_fapar must be nonnegative.');
if (values.ndvi_max_fapar <= values.ndvi_min_fapar) throw new Error('ndvi_max_fapar must exceed ndvi_min_fapar.');
if (values.ndvi_max_fipar <= values.ndvi_min_fipar) throw new Error('ndvi_max_fipar must exceed ndvi_min_fipar.');
if (values.ndvi_exp_fipar < 0) throw new Error('ndvi_exp_fipar must be nonnegative.');
if (values.blend_exp < 0) throw new Error('blend_exp must be nonnegative.');
if (values.EVI2max <= values.EVI2min) throw new Error('EVI2max must exceed EVI2min.');
return values;
}
UI.sharedFPAR = ui.Checkbox({label: 'Use FAPAR for both photosynthesis and water fluxes', value: false});
UI.inputPanel.add(UI.sharedFPAR);
UI.annualFAPARFit=ui.Checkbox({label:'After standard run: fit annual FAPAR multiplier for median ci/ca = 0.7; rerun once',value:false});
UI.vegetationPanel.add(UI.annualFAPARFit);
UI.vegetationPanel.add(ui.Label('Uses dates with Tday > 0 °C in each model year, at the selected timestep. Requires separate FAPAR/FIPAR; adjusted FAPAR is bounded to 0–1, and FIPAR is raised to FAPAR where needed. Multiplier search: 0.0001–10000; unfitted years retain multiplier 1.'));
UI.inputPanel.add(ui.Label('FIPAR method (before optional shared FAPAR override)'));
UI.fiparSelector = ui.Select({
items: [
{label: 'FIPAR = m_cover × NDVI + b_cover (PROSAIL daylight fit)', value: 'RT_NDVI'},
{label: 'FIPAR = PROSAIL daylight interception', value: 'PROSAIL'},
{label: 'FIPAR = scaled NDVI', value: 'NDVI_SEASONAL'},
{label: 'FIPAR = kNDVI (fixed sigma)', value: 'KNDVI'},
{label: 'FIPAR = 0.5 × (kNDVI + scaled NDVI)', value: 'KNDVI_NDVI_MEAN'},
{label: 'FIPAR = scaled WDRVI', value: 'WDRVI'},
{label: 'FIPAR = scaled EVI2 (fixed bounds, EVI2exp)', value: 'EVI2_FIXED_POWER'},
{label: 'FIPAR = scaled GE, GCC or NGE (fit to (NDVI + EVI2)/2)', value: 'GE_BOUNDED'},
{label: 'FIPAR = (NDVI + EVI2)/2', value: 'NDVI_EVI2_MEAN'},
{label: 'FIPAR = w × NDVI^ndvi_exp_fipar + (1 − w) × fge', value: 'NDVI_BLEND'}
],
value: ACCLIM_PARAMS.fiparMethod,
style: {stretch: 'horizontal'}
});
UI.inputPanel.add(UI.fiparSelector);
UI.inputPanel.add(ui.Label({
value: 'Scaled-NDVI FIPAR uses scaled NDVI with FAPAR as a minimum. The displayed FIPAR is also used for the canopy–soil energy split. Transpiration alone applies fgreen_fipar to that fraction.',
style: {whiteSpace: 'pre-wrap'}
}));
UI.rtBoxKm=ui.Textbox({value:'10',style:{stretch:'horizontal'}});
UI.rtObjective=rtObjectiveSelector();
UI.rtDiffuse=ui.Textbox({value:'0.5'});
UI.rtCoverTolerance=ui.Textbox({value:'0'});
UI.rtBoxPanel=collapsedInputSection('PROSAIL fitting objective', ui.Panel([
UI.rtObjective, ui.Label('PROSAIL box side (km), Aqua MODIS 8-day'), UI.rtBoxKm,
ui.Label('Soil fit tolerance (BRF-equivalent). Use 0 for best fit or a positive value to favor higher cover.'), UI.rtCoverTolerance,
ui.Label('Assumed diffuse fraction of incident PAR photons (0–1)'), UI.rtDiffuse
]));
UI.inputPanel.add(UI.rtBoxPanel);
UI.inputPanel.add(ui.Button('PROSAIL retrieval diagnostics', rtApp));
function updateRTOptions() {
UI.fiparIndexPanel.style().set('shown',UI.fiparSelector.getValue()==='GE_BOUNDED');
UI.kndviTimePanel.style().set('shown',UI.faparSelector.getValue()==='KNDVI_TEMPORAL');
UI.kndviRegionPanel.style().set('shown',UI.faparSelector.getValue()==='KNDVI_SPATIAL');
UI.kndviPanel.style().set('shown',needsKNDVISigma(UI.faparSelector.getValue())||usesFixedKNDVIFIPAR(UI.fiparSelector.getValue())||UI.annualKNDVIGPP.getValue());
var rtWater=['PROSAIL','RT_NDVI'].indexOf(UI.fiparSelector.getValue())>=0;
var fixedFIPAR=rtWater||['GE_BOUNDED','NDVI_SEASONAL','WDRVI','EVI2_FIXED_POWER'].indexOf(UI.fiparSelector.getValue())>=0||usesFixedKNDVIFIPAR(UI.fiparSelector.getValue())||UI.faparSelector.getValue()==='FIPAR_SEASONAL';
if(fixedFIPAR)UI.sharedFPAR.setValue(false,false);
UI.sharedFPAR.setDisabled(fixedFIPAR);
var absorption=rtAbsorptionMethod(UI.faparSelector.getValue());
var rtSoil=UI.faparSelector.getValue()==='EVI2_RT_SOIL';
UI.rtBoxPanel.style().set('shown',absorption||rtWater||rtSoil||UI.faparSelector.getValue()==='PROSAIL');
}
UI.fiparSelector.onChange(updateRTOptions);
UI.annualKNDVIGPP.onChange(updateRTOptions);
UI.faparSelector.onChange(updateRTOptions);
updateRTOptions();
UI.inputPanel.add(ui.Label('Blend weight w = NDVI^blend_exp'));
UI.includeCarbonProducts=ui.Checkbox({label:'Calculate daily carbon totals and RAP vegetation partitioning',value:false});
UI.inputPanel.add(UI.includeCarbonProducts);
setupTowerImport();
UI.weatherSelector=ui.Select({items:Object.keys(WEATHER_SOURCES).map(function(k){return {label:WEATHER_SOURCES[k].label,value:k};}),value:'ERA5'});
UI.satelliteSelector=ui.Select({items:Object.keys(SATELLITE_SOURCES).map(function(k){return {label:SATELLITE_SOURCES[k].label,value:k};}),value:'MODIS16'});
UI.timestepSelector=ui.Select({items:[{label:'Daily',value:'daily'},{label:'Weekly',value:'weekly'},{label:'Monthly',value:'monthly'}],value:'weekly'});
UI.inputPanel.add(ui.Label('Timestep (all inputs, model, charts and exports)')).add(UI.timestepSelector);
UI.inputPanel.add(ui.Label('Weeks are anchored to Jan 1 (N) or Jun 1 (S) and clipped to the selected dates.'));
UI.inputPanel.add(ui.Label('Weather data (applied on Run ACCLIM)')).add(UI.weatherSelector);
UI.inputPanel.add(ui.Label('Satellite reflectance (applied on Run ACCLIM)')).add(UI.satelliteSelector);
UI.inputPanel.add(UI.runButton);
UI.statusPanel = ui.Panel({
layout: ui.Panel.Layout.flow('vertical'),
style: { border: '1px solid #ddd', padding: '10px',
backgroundColor: '#f0f8ff', margin: '8px 0px', shown: false }
});
UI.statusLabel = ui.Label({
value: 'Ready.',
style: { fontSize: '12px', color: '#333' }
});
UI.statusPanel.add(UI.statusLabel);
UI.resultsPanel = ui.Panel({
layout: ui.Panel.Layout.flow('vertical'),
style: { border: '1px solid #ddd', padding: '10px',
backgroundColor: 'white', margin: '8px 0px', shown: false }
});
UI.resultsTitle = ui.Label({
value: 'Results',
style: { fontSize: '16px', fontWeight: 'bold', margin: '0px 0px 8px 0px' }
});
UI.chartHolder = ui.Panel({
layout: ui.Panel.Layout.flow('vertical'),
style: { margin: '8px 0px' }
});
UI.resultsPanel.add(UI.chartHolder);
UI._resultCharts = [];
UI._chartCount = 0;
UI._chartRow = null;
UI._chartCard = null;
function addResultChart(chart) {
UI._resultCharts.push(chart);
if (UI._chartCount % 2 === 0) {
UI._chartRow = ui.Panel({layout: ui.Panel.Layout.flow('horizontal'),
style: {stretch: 'horizontal', margin: '0px', padding: '0px'}});
UI.chartHolder.add(UI._chartRow);
}
chart.style().set({width: '100%', height: '380px', margin: '0px'});
UI._chartCard = ui.Panel({widgets: [chart], layout: ui.Panel.Layout.flow('vertical'),
style: {width: '49%', margin: '4px', padding: '0px'}});
UI._chartRow.add(UI._chartCard);
UI._chartCount++;
}
function chartReplacer() {
var card = UI._chartCard, index = UI._resultCharts.length - 1;
var requestId = UI._requestId;
return function(chart) {
if (requestId !== UI._requestId) return;
chart.style().set({width: '100%', height: '380px', margin: '0px'});
card.widgets().set(0, chart);
UI._resultCharts[index] = chart;
};
}
function addOptionalSeriesChart(cache, properties, names, colors, optional, options, annualFooter, standaloneChoices, initiallyVisible) {
var choices = [{label: 'Optional', value: '0'}];
for (var mask = 1; mask < Math.pow(2, optional.length); mask++) {
var labels = [];
optional.forEach(function(index, bit) { if (mask & (1 << bit)) labels.push(names[index]); });
choices.push({label: 'Add ' + labels.join(' + '), value: String(mask)});
}
(standaloneChoices || []).forEach(function(choice) {
var mask = 0;
choice.indices.forEach(function(index) {
var bit = optional.indexOf(index);
if (bit < 0) {
bit = optional.length;
optional.push(index);
}
mask |= 1 << bit;
});
choices.push({label: choice.label, value: String(mask)});
});
function defaultSelection() {
var indices=typeof initiallyVisible==='function'?initiallyVisible(cache.rows||[]):initiallyVisible;
return (indices||[]).reduce(function(mask,index) {
var bit=optional.indexOf(index);
return bit<0?mask:mask|(1<<bit);
},0);
}
var selection=defaultSelection(), manuallySelected=false;
var annualNote = annualFooter ? ui.Label({value: '', style: {whiteSpace: 'pre-wrap'}}) : null;
function build() {
var selected = [], palette = [], seriesOptions = {};
var cols = [{id: 'date', label: 'Date', type: 'date'}];
properties.forEach(function(property, index) {
var bit = optional.indexOf(index);
if (bit < 0 || (selection & (1 << bit))) {
if (options.series && options.series[index]) seriesOptions[selected.length] = options.series[index];
selected.push(property); palette.push(colors[index]);
cols.push({id: property, label: names[index], type: 'number'});
}
});
var rows = (cache.rows || []).map(function(row) {
var parts = row.date.split('-');
var cells = [{v: new Date(Number(parts[0]), Number(parts[1]) - 1, Number(parts[2]))}];
selected.forEach(function(property) {
cells.push({v: carbonFinite(row[property]) ? row[property] : null});
});
return {c: cells};
});
if (annualNote) annualNote.setValue(annualFooter(cache.rows || [], selected, selected.map(function(p) { return names[properties.indexOf(p)]; })));
var chartOptions = {};
Object.keys(options).forEach(function(key) { chartOptions[key] = options[key]; });
chartOptions.colors = palette;
if (options.series) chartOptions.series = seriesOptions;
chartOptions.interpolateNulls = false;
return ui.Chart({cols: cols, rows: rows}).setChartType('LineChart').setOptions(chartOptions);
}
addResultChart(build());
var redraw = chartReplacer();
var selector = ui.Select({items: choices, value: String(selection), disabled: !cache.rows,
onChange: function(value) { manuallySelected=true; selection = Number(value); redraw(build()); },
style: {margin: '4px 8px', stretch: 'horizontal'}});
UI._chartCard.add(selector);
if (annualNote) addChartNote(annualNote);
function refresh() {
if(!manuallySelected && typeof initiallyVisible==='function'){
selection=defaultSelection();
selector.setValue(String(selection),false);
}
redraw(build());
}
if (!cache.rows) cache.ready.push(function() { refresh(); selector.setDisabled(false); });
if (cache.refresh) cache.refresh.push(refresh);
}
function parseTowerMonthly(text) {
var data = JSON.parse(text), seen = {};
if ((data.version !== 2 && data.version !== 3) || data.units !== 'micromol/m2/s' ||
data.filter !== 'INCOMING_SHORTWAVE_RADIATION > 0' ||
!Array.isArray(data.daily) || !data.daily.length || data.daily.length > 40000) {
throw new Error('Use the updated tower-csv-importer.html output.');
}
data.daily.forEach(function(row) {
if (!/^\d{4}-\d{2}-\d{2}$/.test(row.date) ||
!isFinite(Date.parse(row.date)) || new Date(row.date).toISOString().slice(0,10) !== row.date || seen[row.date] ||
!carbonFinite(row.sum) || !carbonFinite(row.n) || row.n < 0 || row.n % 1 !== 0) {
throw new Error('Invalid or duplicate daily tower summary.');
}
if(data.version===3) {
['daylight','total','unknownLight','absent','secondN'].forEach(function(k){if(!carbonFinite(row[k])||row[k]<0||row[k]%1!==0)throw new Error('Invalid coverage count.');});
if(!carbonFinite(row.secondSum)||row.n>row.daylight||row.secondN>row.daylight||row.daylight+row.unknownLight>row.total||(!row.n&&row.sum!==0)||(!row.secondN&&row.secondSum!==0))throw new Error('Inconsistent tower coverage.');
}
if(data.transpirationVariable &&
(!['tJ','swEqJ','lwAirEqJ','lwEqJ','alphaN'].every(function(key){return carbonFinite(row[key]);}) ||
row.alphaN<0 || row.alphaN%1!==0 || row.alphaN>row.daylight))throw new Error('Invalid NEON transpiration summary.');
if(data.leVariable&&(!carbonFinite(row.leSum)||!carbonFinite(row.leN)||row.leN<0||row.leN%1!==0||row.leN>row.total||(!row.leN&&row.leSum!==0)))throw new Error('Invalid tower LE summary.');
seen[row.date] = true;
});
data.daily.sort(function(a,b) { return a.date < b.date ? -1 : 1; });
var valid=data.daily.filter(function(row){return row.n>0 || row.secondN>0 || (data.transpirationVariable && (row.alphaN>0||row.heatN>0));});
if(!valid.length)throw new Error('No valid daytime GPP or matched transpiration.');
data.start=valid[0].date;data.end=valid[valid.length-1].date;
data.site = String(data.site || 'Tower CSV');
if (data.latitude !== null && (!carbonFinite(data.latitude) || Math.abs(data.latitude) > 90)) throw new Error('Invalid latitude.');
if (data.longitude !== null && (!carbonFinite(data.longitude) || Math.abs(data.longitude) > 180)) throw new Error('Invalid longitude.');
return data;
}
function towerMonthsInRange(tower, start, end) {
var months = {};
tower.daily.forEach(function(day) {
if (day.date < start || day.date > end) return;
var key = day.date.slice(0,7), m = months[key] || (months[key] = {leSum:0,leN:0,sum:0,n:0,days:0,secondSum:0,secondN:0,daylight:0,total:0,unknownLight:0,absent:0});
['sum','n','secondSum','secondN','daylight','total','unknownLight','absent','leSum','leN'].forEach(function(k){m[k] += day[k] || 0;});
if(tower.version === 2 || day.total > 0) m.days++;
});
Object.keys(months).forEach(function(key) {
var m=months[key]; m.gpp=m.n ? m.sum/m.n : null; m.secondGpp=m.secondN ? m.secondSum/m.secondN : null;
m.leET=tower.leVariable&&m.leN ? m.leSum/m.leN*86400/2450000 : null;
m.leMissingPct=tower.leVariable&&m.total ? 100*(m.total-m.leN)/m.total : null;
m.missingPct=tower.version===3 && m.daylight ? 100*(m.daylight-m.n)/m.daylight : null;
m.secondMissingPct=tower.version===3 && m.daylight ? 100*(m.daylight-m.secondN)/m.daylight : null;
});
return months;
}
function towerWeatherPlan(tower,start,end) {
if(!tower||!tower.weather||tower.weather.version!==2)throw new Error('Reprocess the source CSV/ZIP with the current importer for tower weather.');
var cadence=tower.weather.cadence||'monthly';
if(['daily','weekly','monthly'].indexOf(cadence)<0)throw new Error('Invalid tower weather timestep.');
if(cadence==='monthly') {
var plan=legacyTowerWeatherPlan(tower,start,end);plan.cadence=cadence;plan.records=[];
var d=new Date(start.slice(0,7)+'-01T00:00:00Z');
while(d.toISOString().slice(0,7)<=end.slice(0,7)){
var key=d.toISOString().slice(0,7),next=Date.UTC(d.getUTCFullYear(),d.getUTCMonth()+1,1),entry=plan.byMonth[key];
plan.records.push(entry||{valid:false,data:{month:key,date:key+'-01',period_days:(next-d.getTime())/86400000}});d=new Date(next);
}
return plan;
}
var weatherRows=tower.weather.periods;
if(!Array.isArray(weatherRows)&&Array.isArray(tower.weather.daily)){
if(cadence==='daily')weatherRows=tower.weather.daily;
else{
var groups={},seenDays={};
tower.weather.daily.forEach(function(d){
if(seenDays[d.date])throw new Error('Duplicate daily tower weather.');seenDays[d.date]=true;
var t=carbonDateMillis(d.date),year=new Date(t).getUTCFullYear(),jan1=Date.UTC(year,0,1);
var a=jan1+Math.floor((t-jan1)/604800000)*604800000,key=carbonDateString(a);
if(!groups[key])groups[key]=[];groups[key].push(d);
});
weatherRows=Object.keys(groups).sort().map(function(key){
var rows=groups[key],a=carbonDateMillis(key),days=Math.min(7,(Date.UTC(new Date(a).getUTCFullYear()+1,0,1)-a)/86400000);
var r={date:key,period_days:days,expected:days*1440/tower.intervalMinutes,counts:{},complete:rows.length===days&&rows.every(function(d){return d.complete===true;})};
['ta','sw','ea','pa','rain','rn'].forEach(function(k){r.counts[k]=rows.reduce(function(n,d){return n+(d.counts&&carbonFinite(d.counts[k])?d.counts[k]:0);},0);});
['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','precip','Rndaily'].forEach(function(k){r[k]=rows.length===days&&rows.every(function(d){return carbonFinite(d[k]);})?rows.reduce(function(n,d){return n+d[k];},0)/(k==='precip'?1:days):null;});
return r;
});
}
}
if(!Array.isArray(weatherRows))throw new Error('Use the importer to prepare '+cadence+' tower weather.');
var supplied={},fields=['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','precip','Rndaily'],counts=['ta','sw','ea','pa','rain','rn'];
if(tower.intervalMinutes!==30&&tower.intervalMinutes!==60)throw new Error('Unsupported tower recording interval.');
weatherRows.forEach(function(r){
if(!/^\d{4}-\d{2}-\d{2}$/.test(r.date)||!isFinite(Date.parse(r.date))||new Date(r.date).toISOString().slice(0,10)!==r.date||supplied[r.date])throw new Error('Invalid or duplicate tower-weather period.');
var a=Date.parse(r.date+'T00:00:00Z'),yearStart=Date.UTC(new Date(a).getUTCFullYear(),0,1);
var days=cadence==='daily'?1:Math.min(7,(Date.UTC(new Date(a).getUTCFullYear()+1,0,1)-a)/86400000);
if(r.period_days!==days||(cadence==='weekly'&&(a-yearStart)%604800000!==0))throw new Error('Invalid tower-weather period duration or weekly anchor.');
var expected=days*1440/tower.intervalMinutes;
supplied[r.date]={data:r,valid:r.complete===true&&r.expected===expected&&fields.every(function(k){return carbonFinite(r[k]);})&&counts.every(function(k){return r.counts&&r.counts[k]===expected;})&&r.Tmin<=r.Tdaily&&r.Tdaily<=r.Tmax&&r.ea>=0&&r.Pdaily>0&&r.precip>=0};
});
var plan={cadence:cadence,records:[],segments:[],missing:[],rejected:[],byMonth:{},source:tower.weather.source||{}};
(tower.weather.months||[]).forEach(function(r){plan.byMonth[r.month]={data:r,valid:r.complete===true};});
var a=carbonDateMillis(start),stop=carbonDateMillis(end),segment=null;
if(cadence==='weekly'){var y=Date.UTC(new Date(a).getUTCFullYear(),0,1);a=y+Math.floor((a-y)/604800000)*604800000;}
while(a<=stop){
var b=cadence==='daily'?a+86400000:Math.min(a+604800000,Date.UTC(new Date(a).getUTCFullYear()+1,0,1));
var key=carbonDateString(a),entry=supplied[key]||{valid:false,data:{date:key,period_days:(b-a)/86400000}};
plan.records.push(entry);
if(entry.valid){if(!segment){segment=[];plan.segments.push(segment);}segment.push(entry.data);}
else{segment=null;plan.missing.push(key);plan.rejected.push(key+': incomplete or missing '+cadence+' weather');}
a=b;
}
return plan;
}
function legacyTowerWeatherPlan(tower, start, end) {
if (!tower || !tower.weather || tower.weather.version !== 2)
throw new Error('Reprocess the original tower CSV/ZIP with the updated importer to include P_F, PA_F and LE_CORR + H_CORR weather inputs.');
var seen = {}, byMonth = {}, fields = ['Tmin','Tmax','Tdaily','SWRdaily','ea','Pdaily','precip','Rndaily'];
var counts = ['ta','sw','ea','pa','rain','rn'];
if (!Array.isArray(tower.weather.months)) throw new Error('Invalid tower weather summary.');
tower.weather.months.forEach(function(m) {
if (!/^\d{4}-\d{2}$/.test(m.month) || seen[m.month]) throw new Error('Invalid or duplicate weather month.');
var date = new Date(m.month + '-01T00:00:00Z');
if (!isFinite(date.getTime()) || date.toISOString().slice(0,7) !== m.month) throw new Error('Invalid weather month.');
seen[m.month] = true;
var days = new Date(Date.UTC(date.getUTCFullYear(),date.getUTCMonth()+1,0)).getUTCDate();
var interval = tower.intervalMinutes;
if (interval !== 30 && interval !== 60) throw new Error('Unsupported weather interval.');
var expected = days*1440/interval;
var valid = m.complete === true && m.expected === expected && fields.every(function(k){return carbonFinite(m[k]);}) &&
counts.every(function(k){return m.counts && m.counts[k] === expected;}) &&
m.Tmin <= m.Tdaily && m.Tdaily <= m.Tmax && m.ea >= 0 && m.Pdaily > 0 && m.precip >= 0;
byMonth[m.month] = {data:m,valid:valid};
});
var segments=[], missing=[], rejected=[], current=null;
var first = new Date(start.slice(0,7)+'-01T00:00:00Z'), last=end.slice(0,7);
for(var d=first;d.toISOString().slice(0,7)<=last;d=new Date(Date.UTC(d.getUTCFullYear(),d.getUTCMonth()+1,1))){
var key=d.toISOString().slice(0,7), entry=byMonth[key];
if(entry && entry.valid){if(!current){current=[];segments.push(current);}current.push(entry.data);}
else {
missing.push(key);current=null;
var reasons=[],labels={ta:'temperature',sw:'shortwave',ea:'humidity',pa:'pressure',rain:'precipitation',rn:'LE_CORR + H_CORR'};
if(!entry)reasons.push('no weather records');
else {
counts.forEach(function(k){var n=entry.data.counts&&entry.data.counts[k];if(n!==entry.data.expected)reasons.push(labels[k]+': '+(carbonFinite(n)?n:0)+'/'+entry.data.expected+' valid intervals');});
if(!reasons.length)reasons.push('invalid monthly values or incomplete daily temperature extrema');
}
rejected.push(key+' — '+reasons.join('; '));
}
}
return {segments:segments,missing:missing,rejected:rejected,byMonth:byMonth,source:tower.weather.source||{}};
}
function towerWeatherFeature(row, geom) {
var date=row.date||row.month+'-01',d=ee.Date(date);
var days=row.period_days||d.advance(1,'month').difference(d,'day');
return ee.Feature(geom,{date:date,millis:d.millis(),year:d.get('year'),month:d.get('month'),
Tmin:(row.Tmin===undefined?null:row.Tmin),Tmax:(row.Tmax===undefined?null:row.Tmax),Tdaily:(row.Tdaily===undefined?null:row.Tdaily),SWRdaily:(row.SWRdaily===undefined?null:row.SWRdaily),ea:(row.ea===undefined?null:row.ea),
Pdaily:(row.Pdaily===undefined?null:row.Pdaily),precip:(row.precip===undefined?null:row.precip),Rndaily:(row.Rndaily===undefined?null:row.Rndaily),period_days:days,period_seconds:ee.Number(days).multiply(86400),period_start_millis:d.millis(),period_end_millis:d.advance(days,'day').millis(),
weather_source:'tower',weather_missing_day_pct:row.weather_missing_day_pct||0,weather_source_cadence:row.weather_source_cadence||'unknown',weather_temporally_allocated_pct:row.weather_temporally_allocated_pct||0,weather_temporal_method:row.weather_temporal_method||'source values',weather_energy_basis:'LE_CORR + H_CORR',weather_status:'complete',weather_expected_intervals:(row.expected===undefined?null:row.expected)});
}
function towerAnnualTemperature(plan, year, southern) {
var sum=0,days=0,count=0;
for(var m=0;m<12;m++){
var month=new Date(Date.UTC(year,m+(southern?5:0),1));
var entry=plan.byMonth[month.toISOString().slice(0,7)], row=entry&&entry.data;
if(row && carbonFinite(row.Tdaily) && row.counts && row.counts.ta===row.expected){
var n=new Date(Date.UTC(month.getUTCFullYear(),month.getUTCMonth()+1,0)).getUTCDate();sum+=row.Tdaily*n;days+=n;count++;
}
}
return {MAT:count===12?sum/days:null,temperatureMonths:count,MAT_source:'tower'};
}
function setupTowerImport() {
UI.inputPanel.add(ui.Label({value: 'Open flux tower CSV importer',
targetUrl: 'https://kevinptu.github.io/ACCLIM/tower-csv-importer.html', style: {color: '#1565C0'}}));
UI.towerInput = ui.Textbox({placeholder: 'Tower CSV data: paste importer output', style: {stretch:'horizontal'}});
UI.towerNote = ui.Label({value:'Prepare your CSV with tower-csv-importer.html. Import before running ACCLIM.', style:{whiteSpace:'pre-wrap'}});
function load(defaults) {
try {
var data = parseTowerMonthly(UI.towerInput.getValue());
if (defaults && (data.latitude === null || data.longitude === null)) throw new Error('CSV coordinates missing. Enter coordinates manually and use Load with current settings.');
UI._towerData = data;
var neonComparison=data.transpirationVariable&&!(data.weather&&data.weather.version===2);
UI.useTowerWeather.setDisabled(neonComparison);
if(neonComparison) {
UI.useTowerWeather.setValue(false);
UI.rnSelector.setValue('ISOTHERMAL');
UI.weatherNote.setValue('Reprocess this NEON summary with the current importer to enable tower weather.');
}
if (defaults) {
UI.latitude.setValue(String(data.latitude)); UI.longitude.setValue(String(data.longitude));
UI.useCoordinates.setValue(true);
UI.startI.input.setValue(data.start); UI.endI.input.setValue(data.end);
}
UI.towerNote.setValue(data.site + ': ' + data.start + ' to ' + data.end +
'. Review/edit coordinates and dates, then Run ACCLIM. Existing results are unchanged until you run again.');
} catch(error) { UI.towerNote.setValue('Tower import error: ' + error.message); }
}
UI.inputPanel.add(UI.towerInput);
UI.inputPanel.add(ui.Button({label:'Use CSV coordinates and dates', onClick:function(){load(true);}}));
UI.inputPanel.add(ui.Button({label:'Load with current settings', onClick:function(){load(false);}}));
UI.inputPanel.add(ui.Button({label:'Clear tower import',onClick:function(){UI._towerData=null;UI.useTowerWeather.setDisabled(false);UI.rnSelector.setDisabled(false);UI.towerInput.setValue('');UI.towerNote.setValue('Tower import cleared. Run again to update the chart.');}}));
UI.inputPanel.add(UI.towerNote);
UI.useTowerWeather=ui.Checkbox({label:'Use Tower Weather Data',value:false});
UI.inputPanel.add(UI.useTowerWeather);
UI.humidityFallback=ui.Select({items:[
{label:'Selected gridded humidity',value:'GRID'},
{label:'Dew point = daily tower Tmin',value:'TMIN'}
],value:'GRID'});
UI.inputPanel.add(ui.Label('Missing tower humidity')).add(UI.humidityFallback);
UI.rnSelector = ui.Select({items:[{label:'ACCLIM isothermal Rn',value:'ISOTHERMAL'},{label:'Tower LE_CORR + H_CORR (requires Tower Weather Data)',value:'TOWER_FLUX'},{label:'NEON available energy (H + T + E)',value:'NEON_RAV'}],value:'ISOTHERMAL',style:{stretch:'horizontal'}});
UI.inputPanel.add(ui.Label('Net radiation source (applied on Run ACCLIM)')).add(UI.rnSelector);
UI.inputPanel.add(ui.Label('Tower LE is an independent ET comparison; isothermal Rn does not use tower heat fluxes.'));
UI.weatherNote=ui.Label({value:'Missing tower weather uses the selected gridded source.',style:{whiteSpace:'pre-wrap'}});
UI.inputPanel.add(UI.weatherNote);
}
function addObservedAlphaChart(cache,start,end,cadence,regionName) {
var window=cadence;
function displayRows(){
var rows=cache.rows||[];
return rows.length && window!==cadence?alphaWindowsFromDaily(rows,start,end,window):rows;
}
function build(){
var rows=displayRows(), n=0,sum=0;
rows.forEach(function(r){if(carbonFinite(r.alpha_obs)){sum+=r.alpha_obs;n++;}});
var mean=n?sum/n:null;
var equation=n?'\nα = '+mean.toPrecision(4):'';
var table={cols:[{label:'Date',type:'date'},{label:'Observed α',type:'number'},{label:'1.26',type:'number'},{label:'Horizontal fit',type:'number'}],
rows:rows.map(function(row){
var date=row.date.split('-').map(Number);
return {c:[{v:new Date(date[0],date[1]-1,date[2])},{v:carbonFinite(row.alpha_obs)?row.alpha_obs:null},{v:1.26},{v:mean}]};
})};
return ui.Chart(table).setChartType('LineChart').setOptions({
title:regionChartTitle('Observed Priestley–Taylor α ('+window+')',regionName)+equation,chartArea:{top:105},
hAxis:{title:'Date'},vAxis:{title:'α'},legend:{position:'top'},interpolateNulls:false,pointSize:3,
series:{0:{lineWidth:0},1:{color:'#777777',pointSize:0,lineDashStyle:[4,4]},2:{color:'#D55E00',pointSize:0}}
});
}
addResultChart(build());
var redraw=chartReplacer();
if(cadence==='daily')UI._chartCard.add(ui.Select({items:['daily','weekly','monthly'],value:window,
onChange:function(value){window=value;redraw(build());}}));
UI._chartCard.add(ui.Button('Prepare alpha CSV (displayed window)',function(){
var rows=displayRows();
if(!rows.length){setStatus('Wait for the alpha results before exporting.');return;}
var fields=['date','alpha_obs','alpha_obs_interval_count','alpha_obs_transpiration_J_m2',
'alpha_obs_equilibrium_J_m2','alpha_obs_transpiration_source','alpha_obs_energy_source'];
var alphaRows=rows.map(function(row){
var entry={};
fields.forEach(function(key){if(row[key]!==undefined)entry[key]=row[key];});
return entry;
});
prepareCsvDownload(carbonRowsToFC(alphaRows),'alpha_'+window);
}));
addChartNote(ui.Label('Matched daytime NEON transpiration over FIPAR × equilibrium-weighted (fluxTemp + ET). Reprocess the source folder to add H + ET.'));
if(!cache.rows)cache.ready.push(function(){redraw(build());});
}
function addTowerComparison(cache, modelKey, towerKey, metric, units, regionName, primaryLabel, secondaryLabel) {
var selected=towerKey, selector;
function pairedRows(key) {
return (cache.rows||[]).filter(function(row) {
return carbonFinite(row[modelKey]) && carbonFinite(row[key]);
});
}
function selectAvailableSeries() {
selected=towerKey;
if(secondaryLabel && !pairedRows(towerKey).length && pairedRows('TowerGPP2').length)selected='TowerGPP2';
}
selectAvailableSeries();
var note=ui.Label({value:'',style:{whiteSpace:'pre-wrap'}});
function build() {
var pairs=pairedRows(selected);
var towerLabel=selected==='TowerGPP2'?secondaryLabel:primaryLabel;
var n=pairs.length, sumX=0, sumY=0, errorSquares=0;
var minX=Infinity, maxX=-Infinity, low=Infinity, high=-Infinity;
function chartRow(x,y,identity,fit) {
return {c:[{v:x},{v:y},{v:identity},{v:fit}]};
}
var rows=pairs.map(function(row) {
var x=row[modelKey], y=row[selected];
sumX+=x; sumY+=y; errorSquares+=(x-y)*(x-y);
minX=Math.min(minX,x); maxX=Math.max(maxX,x);
low=Math.min(low,x,y); high=Math.max(high,x,y);
return chartRow(x,y,null,null);
});
var bounds={};
if(n) {
var meanX=sumX/n, meanY=sumY/n, xx=0, yy=0, xy=0;
pairs.forEach(function(row){
var x=row[modelKey]-meanX, y=row[selected]-meanY;
xx+=x*x; yy+=y*y; xy+=x*y;
});
var regression='Linear fit unavailable';
if(n>=2 && maxX>minX && xx>0) {
var slope=xy/xx, intercept=meanY-slope*meanX;
[minX,maxX].forEach(function(x){
var fitted=slope*x+intercept;
rows.push(chartRow(x,null,null,fitted));
low=Math.min(low,fitted); high=Math.max(high,fitted);
});
var r2=yy>0?Math.min(1,xy*xy/(xx*yy)).toFixed(3):'unavailable';
regression='Tower = '+slope.toFixed(3)+' × ACCLIM '+(intercept<0?'− ':'+ ')+Math.abs(intercept).toFixed(3)+' | R² '+r2;
}
var padding=high>low?.05*(high-low):Math.max(1,Math.abs(low))*.05;
bounds={viewWindowMode:'explicit',viewWindow:{min:low-padding,max:high+padding}};
[low-padding,high+padding].forEach(function(x){rows.push(chartRow(x,null,x,null));});
var rmse=Math.sqrt(errorSquares/n);
var relative=Math.abs(meanY)>1e-12?(100*rmse/Math.abs(meanY)).toFixed(1)+'% of mean tower '+metric:'% of mean unavailable';
note.setValue(regression+String.fromCharCode(10)+'RMSE '+rmse.toFixed(3)+' '+units+' ('+relative+') | '+n+' paired periods');
} else {
note.setValue(cache.rows?'No paired ACCLIM and tower observations.':'Loading paired observations…');
}
var cols=['ACCLIM '+metric,towerLabel?'Tower '+towerLabel:'Flux tower '+metric,'1:1','Linear fit'].map(function(label){
return {label:label,type:'number'};
});
return ui.Chart({cols:cols,rows:rows}).setChartType('ScatterChart').setOptions({
title:regionChartTitle('Flux tower vs ACCLIM '+metric,regionName),
chartArea:{top:95},
hAxis:mergeParams(bounds,{title:'ACCLIM '+metric+' ('+units+')'}),
vAxis:mergeParams(bounds,{title:'Flux tower '+metric+' ('+units+')'}),
legend:{position:'top'},interpolateNulls:true,
series:{0:{color:'#1976D2',pointSize:4,lineWidth:0},
1:{color:'#777777',pointSize:0,lineWidth:1,lineDashStyle:[4,4]},
2:{color:'#D55E00',pointSize:0,lineWidth:2}}
});
}
addResultChart(build());
var redraw=chartReplacer();
addChartNote(note);
if(secondaryLabel) {
selector=ui.Select({items:[{label:'Tower '+(primaryLabel||metric),value:towerKey},
{label:'Tower '+secondaryLabel,value:'TowerGPP2'}],value:selected,disabled:!cache.rows,
onChange:function(value){selected=value;redraw(build());}});
UI._chartCard.add(selector);
}
if(!cache.rows)cache.ready.push(function(){
selectAvailableSeries();
if(selector){selector.setValue(selected,false);selector.setDisabled(false);}
redraw(build());
});
}
function addTowerControls(cache, tower, start, end, lat, lon, coordinateMode) {
var note=ui.Label({value:'Import tower data in the inputs before running ACCLIM.',style:{whiteSpace:'pre-wrap'}});
UI._chartCard.add(note); if(!tower)return;
var months={};
var coverage=ui.Label({value:'',style:{whiteSpace:'pre-wrap'}});
var monthChoice=ui.Select({items:[],placeholder:'Tower coverage by timestep',onChange:function(key){
var m=months[key]; if(!m)return;
function pct(x){return x===null?'unavailable':x.toFixed(1)+'%';}
coverage.setValue(key+': missing GPP '+pct(m.missingPct)+(tower.secondVariable?'; missing '+tower.secondVariable+' '+pct(m.secondMissingPct):'')+
'; tower LE missing '+pct(m.leMissingPct)+'. Valid primary/daytime records: '+m.n+'/'+m.daylight+'. Unknown radiation: '+(m.total?(100*m.unknownLight/m.total).toFixed(1)+'%':'unavailable')+
'; absent intervals: '+m.absent+'. No coverage cutoff. Missing percentages exclude records whose daytime status is unknown.');
}});
UI._chartCard.add(monthChoice).add(coverage);
function update(){
var count=0,partial=[],keys=[];
cache.rows.concat(cache.monthlyRows||[]).forEach(function(row){
var key=row.date,m=towerPeriodObservation(tower,row,start,end);months[key]=m;
row.TowerLE_mm_day=m?m.leET:null;row.TowerLE_source=tower.leVariable||'';row.TowerLE_CORR_mm_day=tower.leVariable==='LE_CORR'&&m?m.leET:null;row.TowerLE_count=m?m.leN:null;row.TowerLE_missing_pct=m?m.leMissingPct:null;row.TowerLE_CORR_count=tower.leVariable==='LE_CORR'&&m?m.leN:null;row.TowerLE_CORR_missing_pct=tower.leVariable==='LE_CORR'&&m?m.leMissingPct:null;
if(row.rn_method==='NEON_RAV'){
row.TowerLE_mm_day=m.ravN?m.ravLeSum/m.ravN*row.daylight_seconds/nativePeriodSeconds(row)*86400/2450000:null;
row.TowerLE_source='NEON matched T + E';row.TowerLE_count=m.ravN;row.TowerLE_missing_pct=null;
}
row.TowerGPP=m?m.gpp:null;row.TowerGPP2=m?m.secondGpp:null;row.TowerGPP_count=m?m.n:null;
row.TowerGPP_missing_pct=m?m.missingPct:null;row.TowerGPP2_missing_pct=m?m.secondMissingPct:null;
if(tower.transpirationVariable){row.NEON_T_mm_day=m.neonT;row.NEON_E_mm_day=m.neonE;}
if(m.alpha) {
Object.keys(m.alpha).forEach(function(key){row[key]=m.alpha[key];});
row.alpha_obs_transpiration_source=tower.transpirationVariable;
}
if(m&&keys.indexOf(key)<0){keys.push(key);if(months[key]&&(months[key].n||months[key].secondN))count++;}
});
monthChoice.items().reset(keys);if(keys.length)monthChoice.setValue(keys[0]);
var mismatch=!coordinateMode||tower.latitude===null||tower.longitude===null||Math.abs(lat-tower.latitude)>0.00001||Math.abs(lon-tower.longitude)>0.00001;
var provenance=tower.provenance||{};
note.setValue(tower.site+': '+(tower.transpirationVariable?
'NEON transpiration '+tower.transpirationVariable+' and ET imported'+(tower.gppVariable?'. '+count+' periods with '+tower.gppVariable:'. This summary has no usable GPP. Reprocess the NEON source folder with the current importer'):
count+' periods with GPP. Primary: '+(tower.gppVariable||'GPP')+(tower.secondVariable?'; additional: '+tower.secondVariable:''))+
'. '+(mismatch?'Verify selected location against tower coordinates. ':'')+'Whole-footprint observations; dates '+start+' through '+end+'. '+
(partial.length?'Partial-month coverage: '+partial.join(', ')+'. Model points remain full-month estimates. ':'')+
(provenance.citation?'Citation: '+provenance.citation+' ':'')+(provenance.productId?'Product: '+provenance.productId:''));
UI._lastOutput=cache.rows;
cache.refresh.forEach(function(refresh){refresh();});
}
if(cache.rows)update();else cache.ready.push(update);
}
function loadThermalComparisons(cache, geom, start, end, requestId) {
var dates=carbonRowsToFC(cache.rows.map(function(r){return {date:r.date,period_days:nativePeriodSeconds(r)/86400};}));
var first = ee.Date(start);
var last = ee.Date(end).advance(1,'day');
function load(name, field, fetch) {
var note = ui.Label(name + ': loading observations… Model results are ready.');
addChartNote(note);
function finish(result, error) {
if (requestId !== UI._requestId) return;
if (error || !result) { note.setValue(name + ': unavailable — ' + (error || 'empty response')); return; }
var byDate = {};
result.forEach(function(row) { byDate[row.date] = row; });
cache.rows.concat(cache.monthlyRows||[]).forEach(function(row) {
var observed = byDate[row.date];
if (observed) Object.keys(observed).forEach(function(key) { if (key !== 'date') row[key] = observed[key]; });
});
var count = cache.rows.filter(function(row) { return carbonFinite(row[field]); }).length;
var details = field === 'Landsat_LST' ? ' Valid scenes/month: ' + cache.rows.map(function(row) {
return row.date.slice(0, 7) + ': ' + (row.Landsat_LST_scene_count || 0);
}).join(', ') : ' Quality-screened observations.';
note.setValue(name + ': '+UI._lastRun.timestep+' observations; '+count+' periods with quality-screened observations.');
UI._lastOutput=cache.rows;
cache.refresh.forEach(function(refresh) { refresh(); });
}
try {
var periodRows=cache.rows.map(function(r){return {date:r.date,period_days:nativePeriodSeconds(r)/86400};});
var offset=0,all=[];
function batch() {
if(requestId!==UI._requestId)return;
if(offset>=periodRows.length){finish(all);return;}
var subset=periodRows.slice(offset,offset+30);
var observations=fetch(carbonRowsToFC(subset),geom,ee.Date(subset[0].date),
ee.Date(subset[subset.length-1].date).advance(subset[subset.length-1].period_days,'day'));
observations.toList(observations.size().max(1)).map(function(f){return ee.Feature(f).toDictionary();}).evaluate(function(result,error){
if(error){finish(null,error);return;}all=all.concat(result||[]);offset+=subset.length;batch();
});
}
batch();
} catch (error) { finish(null, error.message); }
}
load('Terra LST (MOD11A1)', 'LST', attachMonthlyLST);
load('Aqua LST (MYD11A1)', 'Aqua_LST', attachMonthlyAquaLST);
}
function addChartNote(note) {
if (UI._chartCard) UI._chartCard.add(note);
}
UI.exportPanel = ui.Panel({
layout: ui.Panel.Layout.flow('vertical'),
style: { margin: '8px 0px 0px 0px' }
});
UI.exportCsv = ui.Button({
label: 'Prepare CSV download (selected timestep)',
onClick: function() { onExportCsv(); },
style: { stretch: 'horizontal', padding: '6px',
margin: '0px 4px 0px 0px' }
});
UI.exportPanel.add(UI.exportCsv);
UI.csvExportPreview = ui.Panel();
UI.exportPanel.add(UI.csvExportPreview);
UI.exportRunSettings = ui.Button({
label: 'Prepare run settings CSV',
onClick: onExportRunSettings,
disabled: true,
style: {stretch:'horizontal'}
});
UI.runSettingsDownloadLink = ui.Label({value:'',style:{shown:false,color:'#1565C0'}});
UI.runSettingsStatus = ui.Label({value:'',style:{shown:false,whiteSpace:'pre-wrap'}});
UI.statusPanel.add(UI.exportRunSettings).add(UI.runSettingsDownloadLink).add(UI.runSettingsStatus);
UI.resultsPanel.add(UI.exportPanel);
UI.mainPanel.add(UI.subtitle);
UI.mainPanel.add(UI.inputPanel);
UI.mainPanel.add(UI.statusPanel);
UI._lastOutput = null;
UI._lastDaily = null;
UI._last16day = null;
UI._lastRun = null;
UI._requestId = 0;
UI.runTimingLabel=ui.Label('',{whiteSpace:'pre-wrap',shown:false});
UI.statusPanel.add(UI.runTimingLabel);
function runTimingStage(name) {
var t=UI._runTiming;
if(!t||t.request!==UI._requestId||t.total!==undefined||name===t.stage)return;
var now=Date.now();
if(t.stage)t.stages.push({name:t.stage,seconds:(now-t.since)/1000});
t.stage=name;
t.since=now;
}
function finishRunTiming() {
var t=UI._runTiming;
if(!t||t.request!==UI._requestId||t.total!==undefined)return;
runTimingStage(null);
t.total=(t.since-t.start)/1000;
UI.runTimingLabel.setValue('Run time '+t.total.toFixed(2)+' s\n'+t.stages.map(function(stage){
return stage.name+'  '+stage.seconds.toFixed(2)+' s';
}).join('\n'));
UI.runTimingLabel.style().set('shown',true);
}
function setStatus(msg) {
UI.statusPanel.style().set({shown: true});
UI.statusLabel.setValue(msg);
}
function clearResults() {
UI._soilSearch=null;
if(UI.map&&UI._soilLayers)UI._soilLayers.forEach(function(layer){UI.map.layers().remove(layer);});
UI._soilLayers=[];
UI._requestId++;
UI._runTiming=null;
UI.runTimingLabel.style().set('shown',false);
UI._monthlyExportReady = false;
UI._lastAnnual=null; UI._lastCarbonMonthly=null; UI._lstNDVIRows=null;
UI._downloadRequestId = (UI._downloadRequestId || 0) + 1;
UI.csvExportPreview.clear();
UI._lastOutput = null;
UI._lastDaily = null;
UI._last16day = null;
UI._lastRun = null;
setRunSettingsSnapshot(null);
UI.runButton.setDisabled(false);
UI.chartHolder.clear();
UI._resultCharts = [];
UI._chartCount = 0;
UI._chartRow = null;
UI._chartCard = null;
UI.resultsPanel.style().set({shown: false});
if (UI.resultsOverlay) UI.resultsOverlay.setExpanded(false);
}
function readEnteredCoordinates() {
if (!UI.useCoordinates.getValue()) return null;
var latText = String(UI.latitude.getValue() || '').trim();
var lonText = String(UI.longitude.getValue() || '').trim();
if (!latText || !lonText) throw new Error('Enter both latitude and longitude in decimal degrees.');
var lat = Number(latText), lon = Number(lonText);
if (!isFinite(lat) || lat < -90 || lat > 90) throw new Error('Latitude must be a number from −90 to 90.');
if (!isFinite(lon) || lon < -180 || lon > 180) throw new Error('Longitude must be a number from −180 to 180.');
return [lon, lat];
}
function resolveGeometry() {
var coordinates = readEnteredCoordinates();
if (coordinates) return ee.Geometry.Point(coordinates);
var drawn = UI.drawingTools && UI.drawingTools.layers().length()
? UI.drawingTools.layers().get(0).getEeObject()
: null;
if (drawn) return drawn;
var assetName = UI.assetSelector.getValue();
if (assetName) {
for (var i = 0; i < UI.assetList.length; i++) {
if (UI.assetList[i].name === assetName) {
return ee.FeatureCollection(UI.assetList[i].assetId).geometry();
}
}
}
return null;
}
function resolveGeometryName(geom, done) {
var coordinates = readEnteredCoordinates();
if (coordinates) {
done('Center: ' + coordinates[1].toFixed(5) + '° latitude, ' + coordinates[0].toFixed(5) + '° longitude');
return;
}
if (UI.drawingTools && UI.drawingTools.layers().length() &&
UI.drawingTools.layers().get(0).getEeObject()) {
geom.centroid(1, ee.Projection('EPSG:4326')).coordinates().evaluate(function(coords, error) {
if (error || !coords || !carbonFinite(coords[0]) || !carbonFinite(coords[1])) {
done(null, error || 'Could not determine the drawn geometry center.');
return;
}
done('Center: ' + coords[1].toFixed(5) + '° latitude, ' + coords[0].toFixed(5) + '° longitude');
});
return;
}
done(UI.assetSelector.getValue() || 'Selected geometry');
}
function regionChartTitle(title, regionName) {
return title + '\n' + regionName;
}
function onRun() {
clearResults();
setStatus('Resolving geometry…');
var startDate = UI.startI.input.getValue();
var endDate = UI.endI.input.getValue();
var runTower = UI._towerData;
var towerLat = Number(UI.latitude.getValue()), towerLon = Number(UI.longitude.getValue());
var towerCoordinateMode = UI.useCoordinates.getValue();
var geom;
try { geom = resolveGeometry(); }
catch (coordinateError) { setStatus(coordinateError.message); return; }
if (!geom) {
setStatus('Please enter coordinates and enable coordinate mode, draw a point/polygon, or choose a pre-loaded asset.');
return;
}
if(UI.analysisMode.getValue()==='lst_ndvi'){runLSTNDVI(geom);return;}
if(UI.analysisMode.getValue()==='soil_search'){runSoilSearch(geom);return;}
UI._runTiming={request:UI._requestId,start:Date.now(),stages:[]};
runTimingStage('Site and run setup');
if (!startDate || !endDate) {
setStatus('Please fill both start and end dates (YYYY-MM-DD).');
return;
}
setStatus('Assembling forcing data…');
try {
var manualParameters = readVegetationParameters();
validateWDRVI(mergeParams(manualParameters,{faparMethod:UI.faparSelector.getValue(),fiparMethod:UI.fiparSelector.getValue()}));
manualParameters.calibrateAnnualFAPAR=UI.annualFAPARFit.getValue();
manualParameters.fgreenSource=UI.fgreenSource.getValue();
manualParameters.annualKNDVIGPP=UI.annualKNDVIGPP.getValue();
manualParameters.gppKNDSmoothPasses=Number(UI.gppKNDSmoothPasses.getValue());
manualParameters.gppKNDSmoothDays=Number(UI.gppKNDSmoothDays.getValue());
var gp=manualParameters.gppKNDSmoothPasses, gw=manualParameters.gppKNDSmoothDays;
if(manualParameters.annualKNDVIGPP&&(!isFinite(gp)||gp<0||gp%1!==0||!isFinite(gw)||gw<1||gw%2!==1))
throw new Error('Annual kNDVI GPP requires nonnegative whole iterations and a positive odd window.');
var peakIterations=(UI.localPeakIterations.getValue()||'').trim();
manualParameters.localPeakSmoothingIterations=peakIterations?Number(peakIterations):ACCLIM_PARAMS.localPeakSmoothingIterations;
if(manualParameters.fgreenSource==='FAPAR_LOCAL_PEAKS'&&
(!isFinite(manualParameters.localPeakSmoothingIterations)||Math.floor(manualParameters.localPeakSmoothingIterations)!==manualParameters.localPeakSmoothingIterations||manualParameters.localPeakSmoothingIterations<0||manualParameters.localPeakSmoothingIterations>9007199254740991))
throw new Error('Local peaks smoothing iterations must be a nonnegative whole number.');
var peakWindow=(UI.localPeakWindowDays.getValue()||'').trim();
manualParameters.localPeakWindowDays=peakWindow?Number(peakWindow):ACCLIM_PARAMS.localPeakWindowDays;
var windowDays=manualParameters.localPeakWindowDays;
if(manualParameters.fgreenSource==='FAPAR_LOCAL_PEAKS'&&
(!isFinite(windowDays)||windowDays<1||windowDays%2!==1))
throw new Error('Local peaks smoothing window must be a positive odd number of days.');
manualParameters.localPeakValleyMode=UI.localPeakValleyMode.getValue();
var useRelativeDepth=manualParameters.localPeakValleyMode==='RELATIVE';
var valleyField=useRelativeDepth?UI.localPeakRelativeDepth:UI.localPeakMinValleyDepth;
var valleyKey=useRelativeDepth?'localPeakRelativeDepth':'localPeakMinValleyDepth';
var valleyText=(valleyField.getValue()||'').trim();
var valleyDepth=valleyText?Number(valleyText):ACCLIM_PARAMS[valleyKey];
if(manualParameters.fgreenSource==='FAPAR_LOCAL_PEAKS'&&(!isFinite(valleyDepth)||valleyDepth<0||valleyDepth>1))
throw new Error('The selected local peaks valley depth must be between 0 and 1.');
manualParameters[valleyKey]=valleyDepth;
manualParameters.faparExponentMode=UI.useDynamicFAPARExponent.getValue()?'ONE_PLUS_NDVI':'FIXED';
if(manualParameters.calibrateAnnualFAPAR&&UI.sharedFPAR.getValue())throw new Error('Annual FAPAR calibration requires separate FAPAR/FIPAR. Clear Use FAPAR for both photosynthesis and water fluxes.');
manualParameters.rnMethod = UI.rnSelector.getValue();
var neonEnergy=manualParameters.rnMethod==='NEON_RAV'?runTower:null;
if(manualParameters.rnMethod==='NEON_RAV' && (!neonEnergy || !neonEnergy.transpirationVariable||
!neonEnergy.daily.some(function(d){return d.date>=startDate&&d.date<=endDate&&d.ravN>0;})))
throw new Error('Import a current NEON summary with matched H, T and E in the selected dates.');
if(runTower&&runTower.transpirationVariable&&manualParameters.rnMethod==='TOWER_FLUX')throw new Error('For NEON, select isothermal Rn or NEON H + T + E.');
if (manualParameters.rnMethod === 'TOWER_FLUX' && !UI.useTowerWeather.getValue()) throw new Error('Enable Use Tower Weather Data for tower-flux Rn.');
if(manualParameters.annualKNDVIGPP||needsKNDVISigma(UI.faparSelector.getValue())||usesFixedKNDVIFIPAR(UI.fiparSelector.getValue())){
manualParameters.kndviSigmaMode=UI.kndviSigmaMode.getValue();
if(manualParameters.kndviSigmaMode==='MANUAL'){
manualParameters.kndvi_sigma=Number(UI.kndviSigma.getValue());
if(!(isFinite(manualParameters.kndvi_sigma)&&manualParameters.kndvi_sigma>0))throw new Error('kNDVI sigma must be finite and positive.');
}
}
if (carbonDateMillis(endDate) < carbonDateMillis(startDate))
throw new Error('End date must be on or after start date.');
var humidityFallback=UI.humidityFallback.getValue();
UI._runWeatherPlan=null;
if(UI.useTowerWeather.getValue()) {
if(!runTower || !towerCoordinateMode || !carbonFinite(runTower.latitude) || !carbonFinite(runTower.longitude) || Math.abs(towerLat-runTower.latitude)>0.00001 || Math.abs(towerLon-runTower.longitude)>0.00001)
throw new Error('Use the imported tower coordinates for a tower-weather run.');
UI._runWeatherPlan=selectedTowerWeatherPlan(runTower,startDate,endDate,UI.timestepSelector.getValue(),manualParameters.rnMethod,humidityFallback);
UI.weatherNote.setValue('Missing tower inputs use the selected fallbacks.');
} else {UI.weatherNote.setValue(runTower&&runTower.transpirationVariable?'Gridded weather selected for model forcing. NEON tower observations are used for comparisons.':'Gridded weather selected; tower weather is not used.');}
UI.runButton.setDisabled(true);
var runRequestId = UI._requestId;
resolveGeometryName(geom, function(regionName, locationError) {
if (runRequestId !== UI._requestId) return;
if (locationError) {
UI.runButton.setDisabled(false);
setStatus('Location error: ' + locationError);
return;
}
try {
var runDataConfig={includeCarbonProducts:UI.includeCarbonProducts.getValue(),includeColorDiagnostics:UI.includeColorDiagnostics.getValue(),kndviRefStart:(UI.kndviRefStart.getValue()||'').trim(),kndviRefEnd:(UI.kndviRefEnd.getValue()||'').trim(),kndviRadiusKm:Number(UI.kndviRadius.getValue()),rtObjective:UI.rtObjective.getValue(),rtCoverTolerance:(UI.rtCoverTolerance.getValue()||'').trim()===''?NaN:Number(UI.rtCoverTolerance.getValue()),rtDiffuse:(UI.rtDiffuse.getValue()||'').trim()===''?NaN:Number(UI.rtDiffuse.getValue()),rtBoxKm:Number(UI.rtBoxKm.getValue()),refreshInputs:!UI.reuseInputs.getValue(),timestep:UI.timestepSelector.getValue(),weatherPlan:UI._runWeatherPlan,neonEnergy:neonEnergy,weatherSource:UI.weatherSelector.getValue(),satelliteSource:UI.satelliteSelector.getValue()};
var faparSelection=UI.faparSelector.getValue();
var annualGEFAPAR=faparSelection==='FIPAR_ANNUAL_GE';
var runInputSettings=mergeParams(runDataConfig,{});
delete runInputSettings.weatherPlan;
delete runInputSettings.neonEnergy;
runInputSettings.faparSelection=faparSelection;
runInputSettings.humidityFallback=humidityFallback;
runInputSettings.geometry=geom.serialize();
runInputSettings.coordinateMode=towerCoordinateMode;
runInputSettings.towerWeather=!!runDataConfig.weatherPlan;
runInputSettings.towerAvailableEnergy=!!neonEnergy;
if(runDataConfig.weatherPlan) {
runInputSettings.towerWeatherCadence=runDataConfig.weatherPlan.cadence;
runInputSettings.towerWeatherSource=runDataConfig.weatherPlan.source;
}
if(runTower) {
runInputSettings.tower={
site:runTower.site, latitude:runTower.latitude, longitude:runTower.longitude,
intervalMinutes:runTower.intervalMinutes, gppVariable:runTower.gppVariable,
secondVariable:runTower.secondVariable, transpirationVariable:runTower.transpirationVariable
};
}
var requestedParams=mergeParams(manualParameters, {fiparMethod: UI.fiparSelector.getValue(), fiparExponentMode:UI.useDynamicFIPARExponent.getValue()?'ONE_PLUS_NDVI':'FIXED', useSharedFPAR: UI.sharedFPAR.getValue(), fitVIMinP05: UI.faparSelector.getValue() === 'FIPAR_P05', fitNDVIminGE: UI.faparSelector.getValue() === 'FIPAR_GE' || UI.faparSelector.getValue() === 'NDVI_GE_OFFSET', faparMethod: (annualGEFAPAR||UI.faparSelector.getValue()==='FIPAR_SEASONAL'||usesFAPARGreenness(UI.faparSelector.getValue())||['KNDVI_NDVI_SIGMA','EVI2_KNDVI_FIT','NDVI_KNDVI_FIT'].indexOf(faparSelection)>=0||sampledKNDVI(UI.faparSelector.getValue())||rtAbsorptionMethod(UI.faparSelector.getValue())) ? UI.faparSelector.getValue() : UI.faparSelector.getValue() === 'PROSAIL' ? 'PROSAIL' : UI.faparSelector.getValue() === 'NIRV' ? 'NIRV' : UI.faparSelector.getValue() === 'NDVI_RED_EXP' ? 'NDVI_RED_EXP' : UI.faparSelector.getValue() === 'NDVI_GE_OFFSET' ? 'NDVI_GE_OFFSET' : UI.faparSelector.getValue() === 'GE_NDVI_MIN' ? 'GE_NDVI_MIN' : UI.faparSelector.getValue() === 'NDVI_BLEND' ? 'NDVI_BLEND' : ['FGE','FGE_ANNUAL_NDVI','GCC_PRIME_ANNUAL_NDVI','NGE_ANNUAL_NDVI','NDVI_BLEND_ANNUAL_FGE'].indexOf(UI.faparSelector.getValue()) >= 0 ? UI.faparSelector.getValue() : (UI.faparSelector.getValue().indexOf('FIPAR') === 0 ? 'FIPAR' : 'EVI2'), fitEVI2: UI.faparSelector.getValue() === 'EVI2_FITTED' || UI.faparSelector.getValue() === 'EVI2_FITTED_MIN', useRTSoilEVI2min: UI.faparSelector.getValue() === 'EVI2_RT_SOIL', powerFixedEVI2: ['EVI2_FIXED_POWER','EVI2_RT_SOIL'].indexOf(UI.faparSelector.getValue()) >= 0, fitEVI2maxFixed: UI.faparSelector.getValue() === 'EVI2_FITTED_MIN'});
runInputSettings.location=regionName;
runInputSettings.start=startDate;
runInputSettings.end=endDate;
setRunSettingsSnapshot({
inputs:runInputSettings,
configured:JSON.parse(JSON.stringify(mergeGreennessParams(requestedParams))),
applied:{}, fitRows:[], outcome:{status:'running'}
});
runDataConfig.returnRows=true;
runForGeometryAsync(geom, startDate, endDate, requestedParams, runDataConfig, function(modelRows,modelError,settings) {
if(runRequestId!==UI._requestId)return;
if(modelError){
finishRunTiming();
var message='Model error: '+(modelError.message || modelError);
recordRunSettingsFailure(message);
UI.runButton.setDisabled(false);
setStatus(message);
return;
}
try {
runTimingStage('Initial result charts');
var output;
UI._lastOutput = modelRows;
UI._lastRun = {timestep:runDataConfig.timestep,start: startDate, end: endDate, site: regionName, regionName: regionName, weatherSource:runDataConfig.weatherPlan?'tower':runDataConfig.weatherSource,satelliteSource:runDataConfig.satelliteSource,southern:runDataConfig.southern,longitude:runDataConfig.longitude,siteId:runTower&&runTower.site||regionName};
setRunSettingsSnapshot(mergeParams(settings,{inputs:runInputSettings,outcome:{status:'completed'}}));
var towerSiteName = runTower && String(runTower.site || '').trim();
if (towerSiteName) regionName = 'Tower: ' + towerSiteName + ' — ' + regionName;
regionName += UI._runWeatherPlan ? '\nTower weather ('+UI._runWeatherPlan.cadence+')' : '\n'+WEATHER_SOURCES[runDataConfig.weatherSource].label;
regionName+='\nTimestep: '+runDataConfig.timestep+'; Rn: '+(manualParameters.rnMethod==='ISOTHERMAL'?'ACCLIM isothermal':neonEnergy?'NEON H + T + E':'tower LE_CORR + H_CORR');
if (UI.map) UI.map.centerObject(geom);
setStatus('Building chart (server-side)...');
var conductanceChart;
var chartCache = {rows: null, ready: [], refresh: []};
var c4Chart = function(rows,monthlyRows,chartFeatures,climateMonths) {
chartCache.monthlyRows=monthlyRows;
chartCache.rows = rows;
output=chartFeatures;
addRemainingDiagnosticCharts(climateMonths);
if (UI._lastRun.timestep === 'monthly') {
addResultChart(ui.Chart.feature.byFeature(output, 'date', ['satellite_missing_pct'])
.setOptions({
title: regionChartTitle('Monthly satellite missing data', regionName),
hAxis: {title: 'Date'},
vAxis: {title: 'Missing NDVI/EVI2 days (%)', viewWindow: {min: 0, max: 100}},
legend: {position: 'none'}, lineWidth: 1, pointSize: 3, interpolateNulls: false
}));
addChartNote(ui.Label('Monthly NDVI/EVI2 use the median of available daily values after gap filling. Missing percentage counts days still unavailable.'));
}
var resistance = rows.map(function(row) { return row.rs; }).filter(carbonFinite);
var conductanceOptions = conductanceChart.getOptions();
conductanceOptions.vAxes[1].viewWindow.max = resistance.length ? 10 * Math.min.apply(null, resistance) : 1000;
conductanceChart.setOptions(conductanceOptions);
chartCache.ready.forEach(function(ready) { ready(); });
chartCache.ready = [];
var hasSoilReflectance=rows.some(function(row){return carbonFinite(row.rt_soil_red)&&carbonFinite(row.rt_soil_nir);});
var soilChoices=hasSoilReflectance?[
{label: 'Add Soil NIR (PROSAIL)', indices: [11]},
{label: 'Add Soil red (PROSAIL)', indices: [10]},
{label: 'Add Soil NIR and red (PROSAIL)', indices: [10, 11]},
{label: 'Add Soil NDVI (PROSAIL)', indices: [12]},
{label: 'Add Soil EVI2 (PROSAIL)', indices: [13]},
{label: 'Add Soil NDVI and EVI2 (PROSAIL)', indices: [12, 13]},
{label: 'Add Soil NDVI (PROSAIL) + NDVI', indices: [12, 3]},
{label: 'Add Soil EVI2 (PROSAIL) + EVI2', indices: [13, 4]}
]:[];
var hasPredicted=rows.some(function(row){return carbonFinite(row.rt_pred_red)&&carbonFinite(row.rt_pred_nir);});
var reflectanceStart=hasSoilReflectance?14:10;
var reflectanceChoices=[
{label:'Add obs red',indices:[reflectanceStart]},
{label:'Add obs NIR',indices:[reflectanceStart+1]}
];
if(hasPredicted)reflectanceChoices=reflectanceChoices.concat([
{label:'Add pred red',indices:[reflectanceStart+2]},
{label:'Add pred NIR',indices:[reflectanceStart+3]},
{label:'Add obs + pred red',indices:[reflectanceStart,reflectanceStart+2]},
{label:'Add obs + pred NIR',indices:[reflectanceStart+1,reflectanceStart+3]},
{label:'Add obs + pred NDVI',indices:[reflectanceStart+4,reflectanceStart+5]},
{label:'Add obs + pred EVI2',indices:[reflectanceStart+6,reflectanceStart+7]}
]);
addOptionalSeriesChart(chartCache, ['FIPAR', 'FAPAR', 'C4frac', 'NDVI', 'EVI2', 'LAI', 'GE', annualGEFAPAR?'FAPAR_GEprime':'GE_normalized', 'fge', 'NIRv']
.concat(hasSoilReflectance?['rt_soil_red','rt_soil_nir','rt_soil_ndvi','rt_soil_evi2']:[])
.concat(hasPredicted?['rt_obs_red','rt_obs_nir','rt_pred_red','rt_pred_nir','rt_obs_ndvi','rt_pred_ndvi','rt_obs_evi2','rt_pred_evi2']:['red','nir']).concat(['fgreen_fapar','fgreen_fipar','NGE','GCC_prime','FIPAR_energy','kNDVI','fgreen_for','fgreen_bac','albedo_red_nir']),
['FIPAR (selected method)', 'FAPAR (used for GPP)', 'C4 fraction', 'NDVI', 'EVI2', 'Green LAI', 'GE', annualGEFAPAR?'GE′ (annual)':'GE′', 'fge', 'NIRv']
.concat(hasSoilReflectance?['Soil red (PROSAIL)','Soil NIR (PROSAIL)','Soil NDVI (PROSAIL)','Soil EVI2 (PROSAIL)']:[])
.concat(hasPredicted?['Obs red (MYD09A1)','Obs NIR (MYD09A1)','Pred red (PROSAIL)','Pred NIR (PROSAIL)','Obs NDVI (MYD09A1)','Pred NDVI (PROSAIL)','Obs EVI2 (MYD09A1)','Pred EVI2 (PROSAIL)']:['Obs red','Obs NIR']).concat(['fgreen FAPAR','fgreen FIPAR','NGE','GCC′','FIPAR for energy partition','kNDVI','fgreen_for','fgreen_bac','Albedo (red + NIR)/2']),
['#D55E00', '#000000', '#1976D2', '#2E7D32', '#8E24AA', '#EF6C00', '#00838F', '#795548', '#D81B60', '#43A047']
.concat(hasSoilReflectance?['#A51C30','#6042A6','#2E7D32','#EF6C00']:[])
.concat(hasPredicted?['#A51C30','#6042A6','#D55E00','#1976D2','#2E7D32','#8E24AA','#2E7D32','#8E24AA']:['#A51C30','#6042A6']).concat(['#00796B','#5D4037','#33691E','#009688','#6A1B9A','#3949AB','#0072B2','#D55E00','#455A64']), [3, 4, 5, 6, 7, 8, 9], {
series: {0: {color: '#D55E00'}, 1: {color: '#000000', lineDashStyle: [6, 4]},
2: {color: '#1976D2', lineDashStyle: [6, 4]},
3: {color: '#2E7D32'}, 4: {color: '#8E24AA'},
5: {color: '#EF6C00', targetAxisIndex: 1},
10: {lineDashStyle: [3, 3]}, 11: {lineDashStyle: [3, 3]},
12: {lineDashStyle: [3, 3]}, 13: {lineDashStyle: [3, 3]}},
title: regionChartTitle('FAPAR, FIPAR & C4 Fraction', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'},
vAxes: {0: {title: 'Fraction / vegetation index / reflectance'},
1: {title: 'Green LAI (m² leaf/m² ground)', viewWindow: {min: 0},
gridlines: {color: 'transparent'}, minorGridlines: {color: 'transparent'}}},
lineWidth: 1.2, pointSize: 0
}, null, soilChoices.concat(reflectanceChoices,[{label:'Add fgreen FAPAR',indices:[reflectanceStart+(hasPredicted?8:2)]},
{label:'Add fgreen FIPAR',indices:[reflectanceStart+(hasPredicted?9:3)]},
{label:'Add NGE',indices:[reflectanceStart+(hasPredicted?10:4)]},
{label:'Add GCC′ (annual maximum)',indices:[reflectanceStart+(hasPredicted?11:5)]},
{label:'Add FIPAR for energy partition',indices:[reflectanceStart+(hasPredicted?12:6)]},
{label:'Add kNDVI',indices:[reflectanceStart+(hasPredicted?13:7)]},
{label:'Add fgreen_for',indices:[reflectanceStart+(hasPredicted?14:8)]},
{label:'Add fgreen_bac',indices:[reflectanceStart+(hasPredicted?15:9)]},
{label:'Add albedo',indices:[reflectanceStart+(hasPredicted?16:10)]}]));
};
var autoTowerFluxes=!!runDataConfig.weatherPlan;
var extraTower=runTower && runTower.secondVariable;
addOptionalSeriesChart(chartCache, ['PredGPPmean', 'GPPmax', 'Amax', 'TowerGPP'].concat(extraTower?['TowerGPP2']:[]),
['GPPmean', 'GPPmax', 'Amax', 'Tower '+(runTower && runTower.gppVariable || 'GPP')].concat(extraTower?['Tower '+extraTower]:[]),
['#2E7D32', '#1976D2', '#EF6C00', '#111111'].concat(extraTower?['#8E24AA']:[]), extraTower?[1,2,3,4]:[1,2,3], {
series: {3: {lineWidth: 0, pointSize: 5},4:{lineWidth:0,pointSize:5}},
title: regionChartTitle('GPP', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'}, vAxis: {title: 'umol/m2/s (daytime)'}, lineWidth: 1.5, pointSize: 0
},null,null,autoTowerFluxes?function(rows){
if(rows.some(function(row){return carbonFinite(row.TowerGPP);}))return [3];
return extraTower&&rows.some(function(row){return carbonFinite(row.TowerGPP2);})?[4]:[];
}:[]);
addTowerControls(chartCache, runTower, startDate, endDate, towerLat, towerLon, towerCoordinateMode);
UI._annualGPPNote=null;
if(runDataConfig.includeCarbonProducts){
UI._annualGPPNote=ui.Label({value:'Annual GPP: calculating...',style:{whiteSpace:'pre-wrap'}});
addChartNote(UI._annualGPPNote);
}
if(manualParameters.calibrateAnnualFAPAR){
var annualFAPARNote=ui.Label({value:'Annual FAPAR calibration: loading results...',style:{whiteSpace:'pre-wrap'}});
addChartNote(annualFAPARNote);
function updateAnnualFAPARNote(){
var annualFitLines={};chartCache.rows.forEach(function(r){var y=rowModelYear(r);if(r.FAPAR_ci_ca_fit_status)annualFitLines[y]=y+': FAPAR × '+Number(r.FAPAR_annual_multiplier).toPrecision(5)+'; median ci/ca '+(carbonFinite(r.FAPAR_ci_ca_after)?r.FAPAR_ci_ca_after.toFixed(4):'unavailable')+'; '+r.FAPAR_ci_ca_n+' dates; '+r.FAPAR_ci_ca_fit_status;});
var years=Object.keys(annualFitLines).sort();
annualFAPARNote.setValue('Annual FAPAR calibration (Tday > 0 °C):\n'+(years.length?years.map(function(y){return annualFitLines[y];}).join('\n'):'No annual calibration results available.'));
}
if(chartCache.rows)updateAnnualFAPARNote();else chartCache.ready.push(updateAnnualFAPARNote);
}
var neonET=runTower&&runTower.transpirationVariable;
addOptionalSeriesChart(chartCache,['ET_mm_day','T_mm_day','E_mm_day','I_mm_day','TowerLE_mm_day'].concat(neonET?['NEON_T_mm_day','NEON_E_mm_day']:[]),
['ET','T','E','I',neonET?'NEON evapotranspiration':runTower&&runTower.leVariable?'Tower ET ('+runTower.leVariable+')':'Tower ET'].concat(neonET?['NEON transpiration','NEON soil evaporation']:[]),['#000000','#2E7D32','#1976D2','#808080','#D81B60'].concat(neonET?['#00838F','#795548']:[]),neonET?[]:[4],{
title:regionChartTitle('Evapotranspiration',regionName),chartArea:{top:80},
hAxis:{title:'Date'},vAxis:{title:'mm/day'},lineWidth:1.2,pointSize:0,
series:{4:{lineWidth:0,pointSize:5},5:{lineWidth:0,pointSize:5},6:{lineWidth:0,pointSize:5}}
},null,neonET?[
{label:'Add NEON transpiration',indices:[5]},
{label:'Add NEON soil evaporation',indices:[6]},
{label:'Add NEON evapotranspiration',indices:[4]}
]:[],autoTowerFluxes&&(neonET||runTower.leVariable)?[4]:[]);
addChartNote(ui.Label(neonEnergy?'NEON ET uses matched daytime T + E and the same daylight-duration conversion as ACCLIM.':neonET?'NEON points use available full-day flux means in mm/day.':runTower&&runTower.leVariable?
'Tower '+runTower.leVariable+': available full-day flux mean × 86400 / 2450000 (mm/day). Includes night and negative fluxes; missing percentages are in Tower coverage by timestep.':
'To add tower LE, reprocess a CSV/ZIP containing LE_CORR, Quanterra LATENT_HEAT_FLUX, LE_F_MDS, LE_F or LE and import the new summary.'));
if(runTower) {
if(!runTower.transpirationVariable||runTower.gppVariable)addTowerComparison(chartCache,'PredGPPmean','TowerGPP','GPP','µmol CO₂ m⁻² s⁻¹, daytime',regionName,
runTower.gppVariable,runTower.secondVariable);
addTowerComparison(chartCache,'ET_mm_day','TowerLE_mm_day','ET','mm/day',regionName);
if(neonET)addTowerComparison(chartCache,'T_mm_day','NEON_T_mm_day','Transpiration','mm/day',regionName);
if(runTower.transpirationVariable)addObservedAlphaChart(chartCache,startDate,endDate,runDataConfig.timestep,regionName);
}
function addRemainingDiagnosticCharts(climateMonths) {
conductanceChart = ui.Chart.feature.byFeature(output, 'date', ['gs', 'rs'])
.setSeriesNames(['gs', 'rs'])
.setOptions({title: regionChartTitle('Canopy Stomatal Conductance', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'},
vAxes: {0: {title: 'gs (mol/m2/s)', viewWindow: {min: 0}},
1: {title: 'rs (s/m)', viewWindow: {min: 0, max: 1000},
gridlines: {color: 'transparent'}, minorGridlines: {color: 'transparent'}}},
series: {0: {targetAxisIndex: 0, color: '#2E7D32'}, 1: {targetAxisIndex: 1, color: '#EF6C00', lineDashStyle: [6, 4]}},
lineWidth: 1.5, pointSize: 0, interpolateNulls: false});
addResultChart(conductanceChart);
addOptionalSeriesChart(chartCache, ['cica_mean', 'cicaC3_mean', 'cicaC4_mean'],
['ci/ca', 'C3', 'C4'], ['#000000', '#2E7D32', '#1976D2'], [1, 2], {
title: regionChartTitle('ci/ca', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'}, vAxis: {title: 'ci/ca', viewWindow: {min: 0, max: 1}}, lineWidth: 0, pointSize: 4, pointShape: 'circle'
});
addOptionalSeriesChart(chartCache, ['Omega_surface', 'Omega_canopy', 'Omega_soil'],
['Omega_surface', 'Omega_canopy', 'Omega_soil'], ['#000000', '#2E7D32', '#1976D2'], [2], {
title: regionChartTitle('Decoupling Coefficient', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'}, vAxis: {title: 'Omega (dimensionless)'}, lineWidth: 1.5, pointSize: 0
});
addOptionalSeriesChart(chartCache,
['Tsurface_mean', 'Tcanopy_mean', 'Tsoil_mean', 'Tday_mean', 'Tsurface_max', 'Tmax_mean', 'LST', 'Aqua_LST'],
['Tsurface_mean', 'Tcanopy_mean', 'Tsoil_mean', 'Tair', 'Tsurface_max', 'Tmax', 'Terra LST', 'Aqua LST'],
['#000000', '#2E7D32', '#8D6E63', '#1976D2', '#EF6C00', '#8E24AA', '#000000', '#D81B60'], [0, 1, 2, 3, 5, 6], {
series: {6: {color: '#000000', lineWidth: 0, pointSize: 3, pointShape: 'circle'},
7: {color: '#D81B60', lineWidth: 0, pointSize: 3, pointShape: 'circle'}},
title: regionChartTitle('Surface, Canopy & Soil Temperatures', regionName), chartArea: {top: 80},
hAxis: {title: 'Date'}, vAxis: {title: 'Temperature (°C)'}, lineWidth: 1.5, pointSize: 0
});
addChartNote(ui.Label(annualClimateNote(climateMonths, startDate, endDate, 'Tdaily',chartCache.rows.some(function(r){return r.latitude<0;}))));
loadThermalComparisons(chartCache, geom, startDate, endDate, runRequestId);
}
UI.resultsPanel.style().set({shown: true});
UI.resultsOverlay.setExpanded(true);
setStatus(runDataConfig.includeCarbonProducts?'Calculating daily carbon totals and loading annual RAP cover...':'Preparing model charts and soil diagnostics...');
loadCarbonProducts(modelRows, geom, startDate, endDate, runRequestId, regionName, c4Chart,runDataConfig.includeCarbonProducts);
} catch(renderError){finishRunTiming();UI.runButton.setDisabled(false);setStatus('Chart error: '+renderError.message);}
});
} catch (runError) {
UI.runButton.setDisabled(false);
var message='Error: '+runError.message;
recordRunSettingsFailure(message);
setStatus(message);
}
});
} catch (e) {
UI.runButton.setDisabled(false);
setStatus('Error: ' + e.message);
}
}
function onReset() {
UI.startI.input.setValue(DEFAULTS.startDate);
UI.endI.input.setValue(DEFAULTS.endDate);
if (UI.drawingTools) {
while (UI.drawingTools.layers().length() > 0) {
UI.drawingTools.layers().remove(UI.drawingTools.layers().get(0));
}
}
UI.statusPanel.style().set({shown: false});
clearResults();
}
var MODEL_CSV_COLUMNS = [
'export_site', 'date', 'model_cadence', 'period_days', 'period_start_millis', 'period_end_millis',
'model_valid', 'latitude', 'export_start', 'export_end', 'export_weather_source',
'export_satellite_source', 'NDVI', 'EVI2', 'red', 'nir', 'FAPAR', 'FIPAR', 'FIPAR_energy', 'GPPdaily',
'NPPdaily', 'GPP_period_gC_m2', 'NPP_period_gC_m2', 'ET_period_mm', 'T_period_mm', 'E_period_mm',
'I_period_mm', 'ET_mm_day', 'T_mm_day', 'E_mm_day', 'I_mm_day', 'TowerGPP', 'TowerGPP2',
'TowerLE_mm_day', 'TowerLE_CORR_mm_day', 'NEON_T_mm_day', 'NEON_E_mm_day', '_bucket_demand',
'_bucket_rain', '_bucket_surface', '_bucket_valid', 'abs_fit_dates', 'abs_fit_pixels',
'aerodynamic_resistance_units', 'albedo', 'alpha_obs', 'alpha_obs_energy_source',
'alpha_obs_equilibrium_J_m2', 'alpha_obs_interval_count', 'alpha_obs_transpiration_J_m2',
'alpha_obs_transpiration_source', 'Amax', 'Amax_units', 'Aqua_LST', 'Aqua_LST_image_count',
'Aqua_LST_sampling', 'Aqua_LST_source', 'Aqua_LST_units', 'Aqua_LST_valid_days', 'AWC_fraction',
'AWC_pct_vol', 'b_abs_evi2', 'b_abs_ndvi', 'b_cover', 'b_fge', 'bC3', 'blend_exp', 'bucket_fit_observed',
'bucket_forcing_missing_pct', 'bucket_forcing_status', 'bucket_overflow', 'bucket_record_missing_pct',
'bucket_water_limited', 'C4frac', 'ca_daily', 'ca_mean', 'carbon_integration', 'carbon_water_factor',
'cC3', 'ci_T_multiplier_valid', 'ciC3_ppm', 'cica_mean', 'cicaC3_mean', 'cicaC4_mean', 'clay_0_30cm_pct',
'cover_fit_dates', 'cover_fit_pixels', 'CUEplant', 'daylength', 'daylight_seconds', 'doy', 'dt', 'ea',
'effective_root_depth_et_cm', 'effective_root_depth_t_cm', 'effective_soil_evaporation_depth_cm',
'elapsed_seconds', 'Epot_mean', 'Esoil_period', 'esTday', 'esTday_mean', 'esTmax', 'esTmax_mean',
'esTmin', 'Esurface_period', 'ETbucket_overflow', 'ETbucket_period', 'ETbucket_period_units',
'ETsurface_period', 'EVI2_GE', 'evi2_min_ge', 'evi2_min_p05', 'EVI2max_parameter', 'EVI2min_parameter',
'fabs', 'FAPAR_annual_multiplier', 'FAPAR_base', 'FAPAR_chl', 'FAPAR_chl_refit_target',
'FAPAR_ci_ca_after', 'FAPAR_ci_ca_before', 'FAPAR_ci_ca_fit_status', 'FAPAR_ci_ca_n',
'FAPAR_ci_ca_target', 'FAPAR_EVI2exp_used', 'FAPAR_EVI2max', 'FAPAR_EVI2min', 'FAPAR_FIPAR_ratio',
'FAPAR_FIPAR_valid', 'FAPAR_fit_a', 'FAPAR_fit_b', 'FAPAR_fit_n', 'FAPAR_fit_status', 'FAPAR_fit_target',
'FAPAR_GE_year_start', 'FAPAR_GEmax', 'FAPAR_GEmin', 'FAPAR_GEprime', 'FAPAR_leaf', 'FAPAR_method',
'FAPAR_method_requested', 'FAPAR_season', 'FAPARmax', 'FAPARmax_reset', 'fcold_mean', 'fDgpp',
'fDgpp_exp', 'fDtrans', 'fDtrans_exp', 'fexp', 'fge', 'fge_exp', 'fge_max_year', 'fgreen', 'fgreen_exp',
'fgreen_exp_fapar', 'fgreen_exp_fipar', 'fgreen_fapar', 'fgreen_fipar', 'fgreen_reference',
'fgreen_source', 'FIPAR_before_constraint', 'FIPAR_fit_index', 'FIPAR_GCCmax', 'FIPAR_GCCmin',
'FIPAR_GEmax', 'FIPAR_GEmin', 'FIPAR_method', 'FIPAR_NDVI', 'fipar_ndvi_min_used', 'FIPAR_NGEmax',
'FIPAR_NGEmin', 'FIPAR_outside_unit_interval', 'flux_time_basis', 'fM', 'FPAR_mode', 'fSM_et_mean',
'fSM_et_start', 'fSM_mean', 'fSM_RHVPD', 'fSM_start', 'fwet_mean', 'gamma_ppm', 'gamma_star_mean', 'GCC',
'GCC_max_year', 'GCC_peak_date', 'GCC_prime', 'GCC_prime_max_year', 'GE', 'GE_available_pct',
'GE_for_GPP', 'GE_max', 'GE_min', 'GE_missing_for_GPP', 'GE_normalization_applied', 'GE_normalized',
'GE_observed_pct', 'GE_scale', 'GE_scale_m', 'GE_source', 'GE_status', 'GPP_multiplier',
'GPPday_mean_C3', 'GPPday_mean_C4', 'GPPmax', 'GPPmax_C3', 'GPPmax_C4', 'gs', 'gs_C3', 'gs_C4',
'gs_units', 'humidity_tmin_days', 'initialization_seconds', 'k', 'kNDVI', 'kndvi_radius_km',
'kndvi_reference_end', 'kndvi_reference_start', 'kndvi_sigma', 'LAI', 'LAI_units', 'LST',
'LST_image_count', 'LST_sampling', 'LST_source', 'LST_units', 'LST_valid_days', 'm_abs_evi2',
'm_abs_ndvi', 'm_cover', 'millis', 'month', 'ndvi_exp_fapar', 'ndvi_exp_fapar_used', 'ndvi_exp_fipar',
'NDVI_GE', 'ndvi_max_fapar', 'ndvi_max_fipar', 'ndvi_max_used', 'NDVI_max_year', 'ndvi_min_fapar',
'ndvi_min_fapar_source', 'ndvi_min_fipar', 'ndvi_min_fit_end', 'ndvi_min_fit_extrapolated',
'ndvi_min_fit_n', 'ndvi_min_fit_r2', 'ndvi_min_fit_slope', 'ndvi_min_fit_start', 'ndvi_min_ge',
'ndvi_min_p05', 'ndvi_min_source', 'ndvi_min_used', 'NEON_rav_count', 'NGE', 'NGE_max_year', 'NIRv',
'Omega_canopy', 'Omega_soil', 'Omega_surface', 'Omega_units', 'PARday', 'PARday_mean', 'Pdaily',
'period_end_exclusive', 'period_seconds', 'period_time_units', 'PET_mean', 'piC3_mean', 'piC4_mean',
'Pmean', 'potential_LE_units', 'precip', 'precip_units', 'precipitation_missing_pct', 'PredGPPmean',
'PredLE_ETeffective', 'PredLE_ETreference', 'PredLEcday_mean', 'PredLEday_mean', 'PredLEday_RHVPD',
'PredLEi_canopy_day_mean', 'PredLEi_soil_day_mean', 'PredLEiday_mean', 'PredLEs_soil_mean',
'PredLEs_surface_mean', 'PredLEsday_mean', 'PredLEsday_RHVPD', 'PT_dry_soil', 'PT_mean', 'QYC3_mean',
'QYC4_mean', 'ra', 'rac', 'ras', 'RHmax', 'RHmin', 'RHmin_mean', 'RHmin_sm_mean', 'rn_method', 'Rndaily',
'Rnday', 'Rnday_mean', 'root_depth_E_fraction', 'root_depth_periods_included',
'root_depth_periods_non_evaporating', 'root_depth_T_fraction', 'rs', 'rs_units',
'rt_abs_interpolated_days', 'rt_abs_missing_pct', 'rt_abs_observed_days', 'rt_blend_correlation',
'rt_chl_diffuse', 'rt_chl_direct', 'rt_diffuse_par_fraction', 'rt_fcover', 'rt_fipar_daylight',
'rt_fipar_lower', 'rt_fipar_upper', 'rt_fit_objective', 'rt_interpolated_days', 'rt_leaf_diffuse',
'rt_leaf_direct', 'rt_missing_pct', 'rt_obs_evi2', 'rt_obs_ndvi', 'rt_obs_nir', 'rt_obs_red',
'rt_observed_days', 'rt_pred_evi2', 'rt_pred_ndvi', 'rt_pred_nir', 'rt_pred_red', 'rt_refit_lai',
'rt_relGE_correlation', 'rt_soil_evi2', 'rt_soil_ndvi', 'rt_soil_nir', 'rt_soil_red', 's_mean',
's_ratio_mean', 'sand_0_30cm_pct', 'satellite_aggregation', 'satellite_date_basis', 'satellite_gap_days',
'satellite_left_date', 'satellite_max_gap_days', 'satellite_missing_pct', 'satellite_right_date',
'satellite_scale_m', 'satellite_source', 'satellite_status', 'satellite_unavailable_pct',
'satellite_unobserved_pct', 'satellite_valid_days', 'seasonal_ratio', 'silt_0_30cm_pct', 'SM', 'SM_end',
'SM_et', 'SM_et_end', 'SM_et_fit_RMSE', 'SM_et_fit_status', 'SM_et_initial_guess',
'SM_et_initialization', 'SM_et_integration', 'SM_et_mean', 'SM_et_r2', 'SM_et_search_max',
'SM_et_search_min', 'SM_et_units', 'SM_fit_RMSE', 'SM_fit_status', 'SM_initial_guess',
'SM_initialization', 'SM_integration', 'SM_mean', 'SM_r2', 'SM_search_max', 'SM_search_min', 'SM_units',
'SMmax', 'SMmax_et', 'surface_temperature_units', 'SWRdaily', 'T_multiplier', 'Tair', 'Tair_F',
'tau_mean', 'tc', 'tc_sm', 'Tcanopy_mean', 'Tdaily', 'Tday', 'Tday_mean', 'Tmax', 'Tmax_mean', 'Tmin',
'Tmin_mean', 'tower_weather_valid', 'TowerGPP2_missing_pct', 'TowerGPP_count', 'TowerGPP_missing_pct',
'TowerLE_CORR_count', 'TowerLE_CORR_missing_pct', 'TowerLE_count', 'TowerLE_missing_pct',
'TowerLE_source', 'Tpot_mean', 'transpiration_mol_m2_s', 'Tsoil_mean', 'Tsurface_max', 'Tsurface_mean',
'vi_baseline_end', 'vi_baseline_first_observation', 'vi_baseline_last_observation', 'vi_baseline_n',
'vi_baseline_start', 'VPD_kPa', 'VPDdaily', 'VPDday', 'VPDday_mean', 'VPDmax', 'VPDmax_mean',
'VPDmax_sm_mean', 'VPDmin', 'w', 'w_sm', 'weather_dataset', 'weather_energy_basis',
'weather_expected_intervals', 'weather_fill_fields', 'weather_fill_source', 'weather_gapfill_provenance',
'weather_missing_day_pct', 'weather_missing_pct', 'weather_scale_m', 'weather_source',
'weather_source_cadence', 'weather_source_missing_pct', 'weather_status', 'weather_temporal_method',
'weather_temporally_allocated_pct', 'WUE', 'WUE_units', 'year', 'zC3', 'zMet', 'fgreen_for', 'fgreen_bac', 'local_peak_fapar_interpolated', 'local_peak_fapar_smoothed',
'GPP_physiology', 'GPP_kNDVI', 'GPP_kNDVImax', 'GPP_kNDVI_peak_date'
];
var OFFLINE_INPUT_CSV_COLUMNS = [
'site_id','date','latitude','longitude','millis','doy','daylength','period_seconds','daylight_seconds',
'Tmin','Tmax','Tdaily','Tday','ea','Pdaily','SWRdaily','precip','red','nir','NDVI','EVI2','ca_daily',
'input_ready','weather_source','sand_0_30cm_pct'
];
function modelCsvTable(rows, run, cadence, offlineInputs) {
var metadata={export_site:run.site,export_start:run.start,export_end:run.end,
export_weather_source:run.weatherSource,export_satellite_source:run.satelliteSource};
var columns=offlineInputs?OFFLINE_INPUT_CSV_COLUMNS:MODEL_CSV_COLUMNS;
if(offlineInputs){
metadata.site_id=run.siteId||run.site;
metadata.longitude=run.longitude;
} else if(cadence==='16day'){
var fields=mergeParams(metadata,{});
rows.forEach(function(row){Object.keys(row).forEach(function(key){fields[key]=true;});});
columns=Object.keys(fields).sort();
}
return {
cols:columns.map(function(key){return {id:key,label:key,type:'string'};}),
rows:rows.slice().sort(function(a,b){return String(a.date).localeCompare(String(b.date));}).map(function(row){
return {c:columns.map(function(key){
var value=key==='input_ready'&&offlineInputs?(Number(row.model_valid)===1?1:0):Object.prototype.hasOwnProperty.call(metadata,key)?metadata[key]:row[key];
return {v:value==null||typeof value==='number'&&!isFinite(value)?'':String(value)};
})};
})
};
}
function prepareCsvDownload(rows, cadence, offlineInputs) {
var run=UI._lastRun;
UI.csvExportPreview.clear();
try {
var name=('acclim_'+run.site+'_'+cadence+'_'+run.start+'_to_'+run.end).replace(/[^A-Za-z0-9_-]/g,'_');
if(offlineInputs)name+='_inputs';
var chart=ui.Chart(modelCsvTable(rows,run,cadence,offlineInputs),'Table',
{title:name,page:'enable',pageSize:5,sort:'disable',allowHtml:false});
UI.csvExportPreview.add(ui.Label('Open the table in a new tab using its upper-right icon, then click Download CSV. The export includes every row.'));
if(offlineInputs)UI.csvExportPreview.add(ui.Label(cadence==='daily'?
'Daily red and NIR use linear gap filling, nearest values at the edges, and 20 passes of a centered 3-day mean. NDVI and EVI2 use the smoothed reflectance.':
'Select Daily and rerun to load these inputs into the current offline dashboard.'));
UI.csvExportPreview.add(chart);
setStatus('Ready to export '+rows.length+' '+cadence+' rows.');
} catch(error) {
setStatus('CSV download could not be prepared: '+error.message);
}
}
function runSettingsFitRows(rows) {
var fields={};
rows.forEach(function(row) {
Object.keys(row).forEach(function(key) {
if (/^(FAPAR_(method|fit_|EVI2|annual_multiplier|ci_ca_|GEmin|GEmax)|FIPAR_(fit_index|(?:GE|GCC|NGE)(?:min|max))|(?:NDVI|NGE|GCC_prime|fge)_max_year$|b_fge$|fipar_ndvi_min_used$|ndvi_min_fapar_source$|SMmax(?:_et)?$|SM(?:_et)?_fit_status$)/.test(key))
fields[key]=true;
});
});
var entries=[];
Object.keys(fields).sort().forEach(function(key) {
var values=rows.filter(function(row){return row[key]!==undefined && row[key]!==null;});
if (!values.length) return;
var first=values[0][key];
if (values.every(function(row){return row[key]===first;})) {
entries.push({section:'fit',setting:key,date:'',value:JSON.stringify(first)});
} else {
values.forEach(function(row) {
entries.push({section:'fit',setting:key,date:row.date,value:JSON.stringify(row[key])});
});
}
});
return entries;
}
function setRunSettingsSnapshot(settings) {
UI._lastRunSettings=settings;
UI.exportRunSettings.setDisabled(!settings);
UI.runSettingsDownloadLink.style().set({shown:false});
UI.runSettingsStatus.style().set({shown:false});
}
function recordRunSettingsFailure(message) {
if (UI._lastRunSettings) {
setRunSettingsSnapshot(mergeParams(UI._lastRunSettings,{outcome:{status:'failed',error:message}}));
}
}
function onExportRunSettings() {
var settings=UI._lastRunSettings;
if (!settings) return;
var request=UI._requestId, rows=settings.fitRows.slice(), timer=UI._runTiming;
if(timer&&timer.request===request){
timer.stages.forEach(function(stage,i){
rows.push({section:'timing',setting:(i+1)+' '+stage.name,date:'',value:stage.seconds});
});
if(timer.total!==undefined)rows.push({section:'timing',setting:'Total seconds',date:'',value:timer.total});
}
['inputs','configured','applied','outcome'].forEach(function(section) {
Object.keys(settings[section]).sort().forEach(function(key) {
var value=settings[section][key];
if (value!==undefined) rows.push({section:section,setting:key,date:'',value:JSON.stringify(value)});
});
});
var run=settings.inputs;
var name=('acclim_'+run.location+'_'+run.start+'_to_'+run.end+'_settings').replace(/[^A-Za-z0-9_-]/g,'_');
UI.exportRunSettings.setDisabled(true);
UI.runSettingsDownloadLink.style().set({shown:false});
UI.runSettingsStatus.setValue('Preparing run settings CSV…');
UI.runSettingsStatus.style().set({shown:true});
function finish(url,error) {
if (request!==UI._requestId || settings!==UI._lastRunSettings) return;
UI.exportRunSettings.setDisabled(false);
if (error || !url) {
UI.runSettingsStatus.setValue('Run settings CSV could not be prepared: '+(error && error.message || error || 'No download URL returned.'));
return;
}
UI.runSettingsDownloadLink.setValue('Download run settings CSV');
UI.runSettingsDownloadLink.setUrl(url);
UI.runSettingsDownloadLink.style().set({shown:true});
UI.runSettingsStatus.style().set({shown:false});
}
try {
ee.FeatureCollection(rows.map(function(row){return ee.Feature(null,row);}))
.getDownloadURL({format:'csv',selectors:['section','setting','date','value'],filename:name,callback:finish});
} catch(error) { finish(null,error); }
}
function onExportCarbon(cadence) {
var rows = cadence === 'daily' ? UI._lastDaily : UI._last16day;
if (!rows || !UI._lastRun) { setStatus('Run the model and wait for carbon products before exporting.'); return; }
prepareCsvDownload(rows, cadence);
}
function dailyOfflineReflectance(rows) {
var ordered=rows.slice().sort(function(a,b){return a.date.localeCompare(b.date);});
var paired=ordered.filter(function(r){return carbonFinite(r.red)&&carbonFinite(r.nir);});
if(!paired.length)return ordered;
var start=carbonDateMillis(ordered[0].date), end=carbonDateMillis(ordered[ordered.length-1].date);
function smoothBand(band){
var anchors=paired.map(function(r){return {time:carbonDateMillis(r.date),value:r[band]};});
return smoothDailyCurve(anchors,start,end,20,3).smoothed;
}
var red=smoothBand('red'),nir=smoothBand('nir');
return ordered.map(function(row){
var r=mergeParams(row,{}),i=(carbonDateMillis(r.date)-start)/86400000;
r.red=red[i];r.nir=nir[i];
var sum=r.nir+r.red,denominator=r.nir+2.4*r.red+1;
r.NDVI=sum>0?(r.nir-r.red)/sum:null;
r.EVI2=denominator>0?Math.max(0,Math.min(1,2.5*(r.nir-r.red)/denominator)):null;
if(!carbonFinite(r.Tday)&&carbonFinite(r.Tmin)&&carbonFinite(r.Tmax))r.Tday=.75*r.Tmax+.25*r.Tmin;
r.model_valid=r.period_seconds===86400&&r.daylight_seconds>0&&r.daylight_seconds<=86400&&
OFFLINE_INPUT_CSV_COLUMNS.filter(function(key){return !/^(site_id|date|longitude|precip|input_ready|weather_source|sand_0_30cm_pct)$/.test(key);})
.every(function(key){return carbonFinite(r[key]);})?1:0;
return r;
});
}
function onExportCsv() {
if (!UI._lastOutput || !UI._lastRun || !UI._monthlyExportReady) {
setStatus('Run the model and wait for results before exporting.');
return;
}
var cadence=UI._lastRun.timestep||'monthly';
var rows=cadence==='daily'?dailyOfflineReflectance(UI._lastOutput):UI._lastOutput;
prepareCsvDownload(rows,cadence,true);
}
UI.map = ui.Map();
UI.map.setOptions('SATELLITE');
UI.map.setControlVisibility({ layerList: false, mapTypeControl: false, zoomControl: false });
UI.map.style().set('cursor', 'crosshair');
UI.map.setCenter(DEFAULTS.lon, DEFAULTS.lat, 6);
UI.drawingTools = UI.map.drawingTools();
UI.drawingTools.setShown(false);
UI.drawingTools.setDrawModes(['point', 'polygon']);
UI.drawingTools.setLinked(false);
function _clearDrawnGeometry() {
while (UI.drawingTools.layers().length() > 0) {
UI.drawingTools.layers().remove(UI.drawingTools.layers().get(0));
}
}
function _startDrawPoint() {
_clearDrawnGeometry();
UI.drawingTools.setShape('point');
UI.drawingTools.draw();
}
function _startDrawPolygon() {
_clearDrawnGeometry();
UI.drawingTools.setShape('polygon');
UI.drawingTools.draw();
}
UI.drawPanel = ui.Panel({
widgets: [
ui.Label({value: 'Geometry', style: {fontWeight: 'bold', fontSize: '13px', margin: '0px 0px 4px 0px'}}),
ui.Panel({widgets: [
ui.Button({label: 'Draw point', onClick: _startDrawPoint,
style: {width: '100px', height: '30px', padding: '0px', margin: '0px 4px 0px 0px'}}),
ui.Button({label: 'Draw polygon', onClick: _startDrawPolygon,
style: {width: '110px', height: '30px', padding: '0px', margin: '0px 4px 0px 0px'}}),
ui.Button({label: 'Clear drawn', onClick: _clearDrawnGeometry,
style: {width: '100px', height: '30px', padding: '0px', margin: '0px'}})
], layout: ui.Panel.Layout.flow('horizontal'), style: {margin: '0px', padding: '0px'}})
], style: {padding: '4px', backgroundColor: 'white'}
});
UI.drawPanel.style().set({position: 'top-left', width: '100%'});
UI.mainPanel.add(UI.drawPanel);
ui.root.clear();
function makeCollapsibleMapPanel(titleWidget, content, position, width, expanded, fullHeight) {
var body = ui.Panel({widgets: [content], layout: ui.Panel.Layout.flow('vertical'),
style: {stretch: 'horizontal', height: '480px', maxHeight: '60vh', shown: expanded}});
var toggle = ui.Button({label: expanded ? '▼' : '▶',
style: {width: '36px', margin: '2px 6px 2px 0px'}});
var header = ui.Panel({widgets: [toggle, titleWidget], layout: ui.Panel.Layout.flow('horizontal'),
style: {stretch: 'horizontal', padding: '4px', backgroundColor: '#f5f5f5', borderRadius: '8px'}});
var panel = ui.Panel({widgets: [header, body], layout: ui.Panel.Layout.flow('vertical'),
style: {position: position, width: width, maxHeight: '95%', margin: '8px',
padding: '4px', backgroundColor: 'white', border: '1px solid #bbb', borderRadius: '12px'}});
function setExpanded(value) {
expanded = value;
body.style().set('shown', expanded);
toggle.setLabel(expanded ? '▼' : '▶');
panel.style().set('width', expanded ? width : '190px');
if (fullHeight) panel.style().set('height', expanded ? '95%' : '46px');
}
toggle.onClick(function() { setExpanded(!expanded); });
setExpanded(expanded);
return {panel: panel, setExpanded: setExpanded};
}
UI.map.style().set('stretch', 'both');
UI.controlsOverlay = makeCollapsibleMapPanel(UI.title, UI.mainPanel, 'top-left', '420px', true, false);
UI.controlsOverlay.panel.style().set({maxHeight: '100%', margin: '0px 0px 0px 8px'});
function makeResultsOverlay() {
var timer = null, expanded = false, revision = 0;
var close = ui.Button({label: '▼', onClick: function() { setExpanded(false); },
style: {width: '36px', margin: '2px 6px 2px 0px'}});
var header = ui.Panel({widgets: [close, UI.resultsTitle], layout: ui.Panel.Layout.flow('horizontal'),
style: {stretch: 'horizontal', padding: '4px', backgroundColor: '#f5f5f5', borderRadius: '8px'}});
var panel = ui.Panel({widgets: [header, UI.resultsPanel], layout: ui.Panel.Layout.flow('vertical'),
style: {position: 'top-right', width: '70%', height: '95%', maxHeight: '95%', shown: false,
margin: '8px', padding: '4px', backgroundColor: 'white', border: '1px solid #bbb', borderRadius: '12px'}});
var launcher = ui.Panel({widgets: [ui.Button({label: '▶ Results', onClick: function() { setExpanded(true); },
style: {stretch: 'horizontal', margin: '0px'}})],
style: {position: 'top-right', width: '190px', margin: '8px', padding: '4px',
backgroundColor: 'white', border: '1px solid #bbb', borderRadius: '12px'}});
function setExpanded(value) {
expanded = value;
revision++;
if (timer !== null) { ui.util.clearTimeout(timer); timer = null; }
panel.style().set('shown', expanded);
launcher.style().set('shown', !expanded);
if (expanded) {
var currentRevision = revision, request = UI._requestId;
timer = ui.util.setTimeout(function() {
timer = null;
if (!expanded || revision !== currentRevision || request !== UI._requestId) return;
UI._resultCharts.forEach(function(chart) { chart.setOptions(chart.getOptions()); });
}, 250);
}
}
return {panel: panel, launcher: launcher, setExpanded: setExpanded};
}
UI.resultsOverlay = makeResultsOverlay();
function selectBaseMap(type) {
UI.map.setOptions(type);
UI.mapButton.setDisabled(type === 'ROADMAP');
UI.satelliteButton.setDisabled(type === 'SATELLITE');
}
UI.mapButton = ui.Button({label: 'Map', onClick: function() { selectBaseMap('ROADMAP'); },
style: {margin: '0px', width: '70px', height: '36px'}});
UI.satelliteButton = ui.Button({label: 'Satellite', onClick: function() { selectBaseMap('SATELLITE'); },
style: {margin: '0px', width: '90px', height: '36px'}});
UI.baseMapPanel = ui.Panel({widgets: [UI.mapButton, UI.satelliteButton],
layout: ui.Panel.Layout.flow('horizontal'),
style: {position: 'top-left', margin: '8px', padding: '4px', backgroundColor: 'white', borderRadius: '8px'}});
function changeMapZoom(delta) {
UI.map.setZoom(Math.max(0, Math.min(24, UI.map.getZoom() + delta)));
}
UI.zoomPanel = ui.Panel({widgets: [
ui.Button({label: '+', onClick: function() { changeMapZoom(1); }, style: {width: '36px', height: '36px', margin: '0px'}}),
ui.Button({label: '−', onClick: function() { changeMapZoom(-1); }, style: {width: '36px', height: '36px', margin: '0px'}})
], layout: ui.Panel.Layout.flow('vertical'),
style: {position: 'top-left', width: '44px', minWidth: '44px', height: '80px', maxHeight: '80px', margin: '0px', padding: '4px', backgroundColor: 'white', borderRadius: '8px'}});
selectBaseMap('SATELLITE');
UI.map.add(UI.baseMapPanel);
UI.leftControlsRow = ui.Panel({widgets: [UI.zoomPanel, UI.controlsOverlay.panel],
layout: ui.Panel.Layout.flow('horizontal'),
style: {position: 'top-left', margin: '8px', padding: '0px',
width: '95%', maxWidth: '480px', maxHeight: '85%', backgroundColor: 'rgba(0,0,0,0)'}});
UI.map.add(UI.leftControlsRow);
UI.map.add(UI.resultsOverlay.panel);
UI.map.add(UI.resultsOverlay.launcher);
ui.root.add(UI.map);
exports = exports || {};
exports.ACCLIM_PARAMS = ACCLIM_PARAMS;
exports.runAtPoint = runAtPoint;
exports.runForGeometry = runForGeometry;
exports.runACCLIM = runACCLIM;
exports.assembleForcing = assembleForcing;
exports.magnusVP = magnusVP;
exports.astronomicalDaylength = astronomicalDaylength;
exports.co2ForDate = co2ForDate;
exports.runEnsemble = runEnsemble;
exports.mcmcCalibrate = mcmcCalibrate;
exports.kgmlPredict = kgmlPredict;
exports.buildCarbonProducts = buildCarbonProducts;
exports.fetchCarbonAnnualContext = fetchCarbonAnnualContext;
