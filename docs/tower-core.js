/* Shared browser/Node parser. Input files stay local; no network or storage calls. */
(function(root) {
'use strict';
const weatherTools=typeof module!=='undefined'&&module.exports?require('./tower-weather.js'):root.TowerWeather;
function* chunks(source){
  if(typeof source==='string'){yield source;return;}
  const decoder=new TextDecoder();for(let i=0;i<source.length;i+=65536)yield decoder.decode(source.subarray(i,i+65536),{stream:true});yield decoder.decode();
}
function* csv(source) {
  let row=[], value='', quoted=false,afterQuote=false,skipLF=false,first=true;
  for(const text of chunks(source))for(let i=0;i<text.length;i++) {
    const c=text[i];if(first){first=false;if(c==='\uFEFF')continue;}
    if(skipLF){skipLF=false;if(c==='\n')continue;}
    if(c==='"') {if(quoted){quoted=false;afterQuote=true;}else if(afterQuote){value+='"';quoted=true;afterQuote=false;}else quoted=true;continue;}
    afterQuote=false;
    if(c===','&&!quoted){row.push(value);value='';}
    else if((c==='\n'||c==='\r')&&!quoted){skipLF=c==='\r';row.push(value);yield row;row=[];value='';}
    else value+=c;
  }
  if(quoted)throw Error('Unclosed CSV quote.');
  if(value||row.length){row.push(value);yield row;}
}
function num(value) {
  if(value==null||!String(value).trim())return NaN;
  const n=Number(value);
  return !Number.isFinite(n)||n===-999|| /^-9999(?:\.[09]+)?$/.test(String(value).trim()) ? NaN:n;
}
function timestamp(value) {
  let s=String(value||'').trim();
  if(/^\d{12}$/.test(s))s=s.slice(0,4)+'-'+s.slice(4,6)+'-'+s.slice(6,8)+'T'+s.slice(8,10)+':'+s.slice(10,12)+':00';
  s=s.replace(' ','T');if(/^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}$/.test(s))s+=':00';
  if(!/^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}$/.test(s))throw Error('Expected a subdaily local timestamp: '+value);
  const t=Date.parse(s+'Z');
  if(!Number.isFinite(t)||new Date(t).toISOString().slice(0,19)!==s)throw Error('Invalid date: '+value);
  // UTC arithmetic preserves the supplied local clock; no timezone/DST conversion.
  return t;
}
function fluxnetTimestampUTC(value,utcOffsetHours) {
  return timestamp(value)-(utcOffsetHours??0)*3600000;
}
function inspect(text,name) {
  let pre=[],header=null;
  for(const row of csv(text)) {
    const h=row.map(v=>v.trim());
    if((h.includes('TIMESTAMP_START')&&h.includes('TIMESTAMP_END'))||h.includes('MIDPOINT_DATETIME')) {header=h;break;}
    pre.push(row.join(' '));if(pre.length>500)break;
  }
  if(!header)throw Error('No supported subdaily timestamp columns. Select FLUXMET/FULLSET HH or HR data, or a Quanterra CSV.');
  const variables=header.filter(h=>['GPP','GPP_NT_VUT_REF','GPP_DT_VUT_REF','GPP_NT_CUT_REF','GPP_DT_CUT_REF'].includes(h));
  const radiation=['INCOMING_SHORTWAVE_RADIATION','SW_IN_F','SW_IN_F_MDS','SW_IN'].filter(h=>header.includes(h));
  if(!variables.length||!radiation.length)throw Error('This file has no supported GPP/incoming-shortwave columns. Avoid ERA5-only, NEE-only, daily and monthly files.');
  const meta=pre.join('\n');
  function coord(label,limit){const m=meta.match(new RegExp('Location '+label+':\\s*([-+]?\\d+(?:\\.\\d+)?)','i'));return m&&Math.abs(Number(m[1]))<=limit?Number(m[1]):null;}
  const site=meta.match(/Location Name:\s*([^\r\n]+)/i), id=String(name).match(/(?:^|_)([A-Z]{2}-[A-Za-z0-9]+)(?:_|\.)/);
  return {weatherOptions:weatherTools.options(header),header,variables,radiation,quanterra:header.includes('MIDPOINT_DATETIME'),site:site?site[1].trim():id?id[1]:name,latitude:coord('Latitude',90),longitude:coord('Longitude',180)};
}
function metadata(files,site) {
  const result={site,latitude:null,longitude:null,utcOffsetHours:null,citation:'',productId:'',sourceFiles:[]};
  // Accept a Shuttle snapshot/manifest row only when its site ID matches.
  for(const [name,text] of Object.entries(files||{})) {
    if(text.length>5000000)continue;
    if(/\.csv$/i.test(name)) {
      const rows=csv(text.replace(/^\uFEFF/,''));let h=rows.next().value||[];h=h.map(s=>s.trim());
      const si=h.indexOf('site_id');
      if(si>=0)for(const row of rows)if(row[si]===site){
        function val(k){return row[h.indexOf(k)];}
        const lat=num(val('location_lat')),lon=num(val('location_long'));
        const offset=num(val('utc_offset')??val('UTC_OFFSET'));
        if(Number.isFinite(offset)&&offset>=-12&&offset<=14)result.utcOffsetHours=offset;
        if(Number.isFinite(lat))result.latitude=lat;if(Number.isFinite(lon))result.longitude=lon;
        result.citation=val('product_citation')||result.citation;result.productId=val('product_id')||result.productId;result.sourceFiles.push(name);
      }
      // BADM long format: VARIABLE and DATAVALUE, scoped to this site's package.
      const vi=h.indexOf('VARIABLE'),di=h.indexOf('DATAVALUE');
      if(vi>=0&&di>=0)for(const row of rows){
        const sid=h.indexOf('SITE_ID');if(sid>=0&&row[sid]!==site)continue;
        if(sid<0&&!name.includes(site))continue;
        if(row[vi]==='LOCATION_LAT')result.latitude=num(row[di]);
        if(row[vi]==='LOCATION_LONG')result.longitude=num(row[di]);
        if(row[vi]==='UTC_OFFSET'){
          const offset=num(row[di]);
          if(Number.isFinite(offset)&&offset>=-12&&offset<=14){
            result.utcOffsetHours=offset;
            if(!result.sourceFiles.includes(name))result.sourceFiles.push(name);
          }
        }
        if(row[vi]==='PRODUCT_CITATION')result.citation=row[di];
        if(row[vi]==='PRODUCT_ID'||row[vi]==='DOI')result.productId=row[di];
      }
    }
  }
  if(!Number.isFinite(result.latitude)||Math.abs(result.latitude)>90)result.latitude=null;
  if(!Number.isFinite(result.longitude)||Math.abs(result.longitude)>180)result.longitude=null;
  return result;
}
function monthly(data,start,end) {
  const out={};
  for(const d of data.daily){if(d.date<start||d.date>end)continue;const key=d.date.slice(0,7);
    const m=out[key]||(out[key]={month:key,sum:0,n:0,secondSum:0,secondN:0,daylight:0,total:0,unknownLight:0,absent:0,days:0,radiationQC:{},neeQC:{}});
    ['sum','n','secondSum','secondN','daylight','total','unknownLight','absent'].forEach(k=>m[k]+=d[k]||0);if(d.total>0)m.days++;
    ['radiationQC','neeQC'].forEach(k=>Object.keys(d[k]||{}).forEach(q=>m[k][q]=(m[k][q]||0)+d[k][q]));
  }
  return Object.keys(out).sort().map(key=>{const m=out[key];m.gpp=m.n?m.sum/m.n:null;m.secondGpp=m.secondN?m.secondSum/m.secondN:null;m.missingPct=m.daylight?100*(m.daylight-m.n)/m.daylight:null;m.secondMissingPct=m.daylight?100*(m.daylight-m.secondN)/m.daylight:null;return m;});
}
function parse(text,name,options={}) {
  const info=inspect(text,name),h=info.header;
  const meta=options.metadata||{};
  const utcOffsetHours=info.quanterra?null:meta.utcOffsetHours??null;
  if(utcOffsetHours!==null&&(!Number.isFinite(utcOffsetHours)||utcOffsetHours < -12||utcOffsetHours > 14))
    throw Error('Enter the FLUXNET UTC offset in hours, from -12 to +14.');
  const variable=options.variable||info.variables[0],rad=options.radiation||info.radiation[0],other=options.secondVariable||'';
  if(!info.variables.includes(variable)||!info.radiation.includes(rad)||(other&&!info.variables.includes(other))||other===variable)throw Error('Selected fields are not available or duplicated.');
  const leFields=(info.quanterra?['LE_CORR','LATENT_HEAT_FLUX','LE_F_MDS','LE_F','LE']:['LE_CORR','LE_F_MDS','LE_F','LE']).filter(k=>h.includes(k)),leUsed=new Set();
  const gi=h.indexOf(variable),ri=h.indexOf(rad),oi=h.indexOf(other),mi=h.indexOf('MIDPOINT_DATETIME'),si=h.indexOf('TIMESTAMP_START'),ei=h.indexOf('TIMESTAMP_END');
  const rqi=h.indexOf(rad+'_QC'),nqi=h.indexOf('NEE_VUT_REF_QC');
  const weather=weatherTools.create(h,options.weather,rad,num,info.quanterra);
  const days={},seen=new Set();let started=false,units=false,previous=null,interval=null,validStart=null,validEnd=null;
  function bucket(t){const date=new Date(t).toISOString().slice(0,10);return days[date]||(days[date]={date,leSum:0,leN:0,sum:0,n:0,secondSum:0,secondN:0,daylight:0,total:0,unknownLight:0,absent:0,radiationQC:{},neeQC:{}});}
  for(const row of csv(text)) {
    if(!started){if(row.map(v=>v.trim()).join('|')===h.join('|'))started=true;continue;}
    if(info.quanterra&&!units){if(row[gi]!=='micromol/m2/s')throw Error('Expected micromol/m2/s GPP units.');weather.checkUnits(row);units=true;continue;}
    if(row.every(v=>!v.trim()))continue;
    if(row.length!==h.length)throw Error('CSV row has a different number of columns than the header.');
    let t,dt;
    if(info.quanterra){t=timestamp(row[mi]);const a=h.indexOf('STARTING_DATETIME'),b=h.indexOf('ENDING_DATETIME');if(a>=0&&b>=0)dt=timestamp(row[b])-timestamp(row[a]);}
    else{const a=fluxnetTimestampUTC(row[si],utcOffsetHours),b=fluxnetTimestampUTC(row[ei],utcOffsetHours);dt=b-a;t=(a+b)/2;}
    if(dt!=null){if(dt!==1800000&&dt!==3600000)throw Error('Only 30- or 60-minute intervals are supported.');if(interval&&interval!==dt)throw Error('Mixed interval lengths: split the file before import.');interval=dt;}
    if(seen.has(t))throw Error('Duplicate timestamp: '+new Date(t).toISOString());seen.add(t);
    if(previous!==null&&t<previous)throw Error('Timestamps must be sorted.');
    if(previous!==null&&!interval){const gap=t-previous;if(gap===1800000||gap===3600000)interval=gap;}
    if(previous!==null&&interval){const gap=t-previous;if(gap%interval!==0)throw Error('Timestamp cadence does not match interval length.');if(gap>interval){if(gap/interval>2000000)throw Error('Unreasonable timestamp gap.');for(let missing=previous+interval;missing<t;missing+=interval)bucket(missing).absent++;}}
    previous=t;
    const d=bucket(t),g=num(row[gi]),sw=num(row[ri]),g2=other?num(row[oi]):NaN;d.total++;weather.add(d.date,row);for(const field of leFields){const le=num(row[h.indexOf(field)]);if(Number.isFinite(le)){d.leSum+=le;d.leN++;leUsed.add(field);break;}}
    if(!Number.isFinite(sw)){d.unknownLight++;continue;}
    if(sw<=0)continue;
    d.daylight++;
    if(Number.isFinite(g)){d.sum+=g;d.n++;}
    if(Number.isFinite(g2)){d.secondSum+=g2;d.secondN++;}
    if(Number.isFinite(g)||Number.isFinite(g2)){if(!validStart)validStart=d.date;validEnd=d.date;}
    for(const [key,index] of [['radiationQC',rqi],['neeQC',nqi]])if(index>=0){const q=num(row[index]);if(Number.isFinite(q))d[key][String(q)]=(d[key][String(q)]||0)+1;}
  }
  if(!interval)throw Error('Cannot establish a subdaily 30/60-minute cadence.');
  if(!validStart)throw Error('No valid daytime GPP in the selected field(s).');
  const result={version:3,site:meta.site||info.site,latitude:meta.latitude??info.latitude,longitude:meta.longitude??info.longitude,start:validStart,end:validEnd,units:'micromol/m2/s',filter:'INCOMING_SHORTWAVE_RADIATION > 0',gppVariable:variable,secondVariable:other,radiationVariable:rad,intervalMinutes:interval/60000,provenance:{filename:name,citation:meta.citation||'',productId:meta.productId||'',utcOffsetHours,
      dateBasis:info.quanterra?'source clock':utcOffsetHours===null?'source clock (UTC offset unavailable)':'UTC',
      qualityNote:'All finite GPP retained, including gap-filled and negative values. NEE QC is not a direct GPP quality flag.'},daily:Object.values(days).sort((a,b)=>a.date.localeCompare(b.date))};
  result.leVariable=leFields.filter(k=>leUsed.has(k)).join(' → ');
  result.weather=weather.finish(interval);
  result.months=monthly(result,result.daily[0].date,result.daily.at(-1).date);return result;
}
function archiveList(bytes,zip) {
  const list=[];
  zip.unzipSync(bytes,{filter:f=>{list.push({name:f.name,size:f.originalSize});return false;}});
  return list.filter(f=>!f.name.includes('__MACOSX')&&!f.name.endsWith('/'));
}
function fluxFiles(list){return list.filter(f=>/\.csv$/i.test(f.name)&&/(?:FLUXMET|FULLSET|SUBSET)_(?:HH|HR)_/i.test(f.name));}
function archiveRead(bytes,name,zip) {
  const list=archiveList(bytes,zip),target=list.find(f=>f.name===name);
  if(!target||target.size>1200000000)throw Error('Missing or oversized CSV (limit 1.2 GB expanded). Extract/select a smaller CSV.');
  let total=0;
  const extracted=zip.unzipSync(bytes,{filter:f=>{const keep=f.name===name||(/(?:BADM|_BIF_|SITE|META|MANIFEST|README|LICENSE|CITATION)/i.test(f.name)&&f.originalSize<5000000&&/\.(csv|txt|json)$/i.test(f.name));if(keep)total+=f.originalSize;if(total>1250000000)throw Error('Selected archive contents exceed size limit.');return keep;}});
  const decoder=new TextDecoder(),files={};let text='';
  for(const [key,value] of Object.entries(extracted)){if(key===name)text=value;else files[key]=decoder.decode(value);}
  return {text,files};
}
const neonCoordinates={"ABBY":[45.762439,-122.33032],"BARR":[71.28241,-156.61936],"BART":[44.063889,-71.287375],"BLAN":[39.033698,-78.041788],"BONA":[65.15401,-147.50258],"CLBJ":[33.40123,-97.57],"CPER":[40.815536,-104.74559],"DCFS":[47.16165,-99.10656],"DEJU":[63.88112,-145.75136],"DELA":[32.541727,-87.803877],"DSNY":[28.12505,-81.43619],"GRSM":[35.68896,-83.50195],"GUAN":[17.96955,-66.8687],"HARV":[42.53691,-72.17265],"HEAL":[63.875798,-149.21335],"JERC":[31.194839,-84.468623],"JORN":[32.590694,-106.84254],"KONA":[39.110446,-96.612935],"KONZ":[39.100774,-96.563075],"LAJA":[18.021261,-67.076889],"LENO":[31.853861,-88.161181],"MLBS":[37.378314,-80.524847],"MOAB":[38.248283,-109.38827],"NIWO":[40.05425,-105.58237],"NOGP":[46.76972,-100.91535],"OAES":[35.410599,-99.058779],"ONAQ":[40.177599,-112.45245],"ORNL":[35.964128,-84.282588],"OSBS":[29.689282,-81.993431],"PUUM":[19.55309,-155.31731],"RMNP":[40.275903,-105.54596],"SCBI":[38.892925,-78.139494],"SERC":[38.890131,-76.560014],"SJER":[37.10878,-119.73228],"SOAP":[37.03337,-119.26219],"SRER":[31.91068,-110.83549],"STEI":[45.50894,-89.58637],"STER":[40.461894,-103.02929],"TALL":[32.95047,-87.393259],"TEAK":[37.00583,-119.00602],"TOOL":[68.66109,-149.37047],"TREE":[45.49369,-89.58571],"UKFS":[39.040431,-95.19215],"UNDE":[46.23391,-89.537254],"WOOD":[47.1282,-99.241334],"WREF":[45.82049,-121.95191],"YELL":[44.95348,-110.53914]};
const neonStats=['tJ','swEqJ','lwAirEqJ','lwEqJ','alphaN','neonTSum','neonTN','neonESum','neonEN','heatTJ','heatEqJ','heatN','ravSum','ravLeSum','ravN'];
function neonMetadata(site) {
  const coordinates=neonCoordinates[site]||[null,null];
  return {site,latitude:coordinates[0],longitude:coordinates[1]};
}
function neonRows(source,required) {
  const records=csv(source), header=records.next().value||[];
  if(!required.every(k=>header.includes(k)))throw Error('NEON CSV lacks required columns: '+required.filter(k=>!header.includes(k)).join(', '));
  let previous;
  return {header,*[Symbol.iterator](){
    for(const row of records) {
      if(row.every(value=>!value.trim()))continue;
      const time=timestamp(row[0].replace(/(?:\+00:00|Z)$/,''));
      if(time%1800000!==0 || (previous!==undefined && time<=previous))throw Error('NEON CSV requires ordered, unique half-hour timestamps.');
      previous=time;
      yield {time,row};
    }
  }};
}
function parseNeon(partition,meteorology,filename,site,options={}) {
  const met=neonRows(meteorology,['SolarRadIn','AirTemperature','RH']);
  const flux=neonRows(partition,['ET']);
  const rawField=flux.header.find(k=>/^T(cea|cec|cecw|fvs|rea)$/.test(k));
  const tField=rawField && (options.gapFilled?rawField+'_xgb':rawField);
  if(!tField || !flux.header.includes(tField))throw Error('Select a NEON partition CSV with the requested transpiration column.');
  const index=met.header.indexOf('SolarRadIn'), temp=met.header.indexOf('AirTemperature'), humidity=met.header.indexOf('RH');
  const tIndex=flux.header.indexOf(tField), etIndex=flux.header.indexOf('ET');
  const pxField='P'+rawField.slice(1), pxIndex=flux.header.indexOf(pxField);
  const eIndex=flux.header.indexOf(tField.replace(/^T/,'E')), heatIndex=met.header.indexOf('fluxTemp');
  const pressure=options.stationPressureKPa;
  if(pressure!=null&&(!Number.isFinite(pressure)||pressure<=0||pressure>110))throw Error('Enter station pressure in kPa.');
  const pressureIndex=met.header.indexOf('AirPressure_kPa');
  const seaLevelPressure=101.3125;
  const pa=pressure!=null?'User override: '+pressure+' kPa':
    pressureIndex>=0?'AirPressure_kPa or 101.3125 kPa fallback':'Sea-level default: 101.3125 kPa';
  const weather=weatherTools.create(met.header.concat(pa),
    {ta:'AirTemperature',humidity:'RH',rain:met.header.includes('Rain')?'Rain':'',pa,le:'',h:''},'SolarRadIn',num,false);
  const metIterator=met[Symbol.iterator](), daily=[];
  function nextWeather(){
    const entry=metIterator.next();
    if(!entry.done){
      const {time,row}=entry.value;
      const measured=num(row[pressureIndex]);
      const station=pressure??(measured>0&&measured<=110?measured:seaLevelPressure);
      weather.add(new Date(time).toISOString().slice(0,10),row.concat(String(station)));
    }
    return entry;
  }
  let metEntry=nextWeather(), lastDate='', d;
  for(const {time,row} of flux) {
    while(!metEntry.done && metEntry.value.time<time)metEntry=nextWeather();
    const metRow=!metEntry.done && metEntry.value.time===time?metEntry.value.row:[];
    const date=new Date(time).toISOString().slice(0,10);
    if(date!==lastDate){
      d={date,sum:0,n:0,secondSum:0,secondN:0,daylight:0,total:0,unknownLight:0,absent:0,
        leSum:0,leN:0,tJ:0,swEqJ:0,lwAirEqJ:0,lwEqJ:0,alphaN:0,neonTSum:0,neonTN:0,neonESum:0,neonEN:0,heatTJ:0,heatEqJ:0,heatN:0,ravSum:0,ravLeSum:0,ravN:0};
      daily.push(d);lastDate=date;
    }
    d.total++;
    const et=num(row[etIndex]), sw=num(metRow[index]), t=num(row[tIndex]), e=eIndex<0?NaN:num(row[eIndex]);
    if(Number.isFinite(t)){d.neonTSum+=t;d.neonTN++;}
    if(Number.isFinite(e)){d.neonESum+=e;d.neonEN++;}
    if(Number.isFinite(et)){d.leSum+=et;d.leN++;}
    if(!Number.isFinite(sw)){d.unknownLight++;continue;}
    if(sw<=0)continue;
    d.daylight++;
    const heat=heatIndex<0?NaN:num(metRow[heatIndex]);
    if([heat,t,e].every(Number.isFinite)){
      d.ravSum+=heat+t+e;
      d.ravLeSum+=t+e;
      d.ravN++;
    }
    // NEON uptake is negative mg CO2. ACCLIM GPP uses positive uptake in µmol CO2.
    const px=pxIndex<0?NaN:num(row[pxIndex]);
    if(Number.isFinite(px)){d.sum+=-px*1.1*1000/44.01;d.n++;}
    const ta=num(metRow[temp]), rh=num(metRow[humidity]);
    if(![t,ta].every(Number.isFinite)||ta<=-100)continue;
    const es=.61121*Math.exp(17.502*ta/(ta+240.97));
    const slope=17.502*240.97*es/(ta+240.97)**2;
    const equilibrium=slope/(slope+.066), kelvin=ta+273.15;
    if(Number.isFinite(heat)&&Number.isFinite(et)){
      d.heatTJ+=t*1800;
      d.heatEqJ+=equilibrium*(heat+et)*1800;
      d.heatN++;
    }
    if(!Number.isFinite(rh)||rh<0||rh>100)continue;
    const emAir=1.31*(10*es*rh/100/kelvin)**(1/7);
    const lw=5.67e-8*kelvin**4;
    d.tJ+=t*1800;
    d.swEqJ+=equilibrium*sw*1800;
    d.lwAirEqJ+=equilibrium*lw*emAir*1800;
    d.lwEqJ+=equilibrium*lw*1800;
    d.alphaN++;
  }
  while(!metEntry.done)metEntry=nextWeather();
  const usable=daily.filter(r=>r.alphaN||r.n||r.heatN);
  if(!usable.length)throw Error('No usable daytime NEON photosynthesis or matched transpiration.');
  const hasGpp=usable.some(r=>r.n);
  const coordinates=neonMetadata(site), meta=options.metadata||{};
  const result={...coordinates,...meta,site:meta.site||coordinates.site,latitude:meta.latitude??coordinates.latitude,
    longitude:meta.longitude??coordinates.longitude,version:3,units:'micromol/m2/s',
    filter:'INCOMING_SHORTWAVE_RADIATION > 0',start:usable[0].date,end:usable.at(-1).date,
    gppVariable:hasGpp?'GPP estimate (1.1 × '+pxField+' uptake)':'',secondVariable:'',radiationVariable:'SolarRadIn',intervalMinutes:30,leVariable:'ET',
    transpirationVariable:tField,provenance:{filename,citation:meta.citation||'',productId:meta.productId||'',
      qualityNote:'NEON partitioned transpiration on matched daytime meteorology intervals. UTC dates. '+(hasGpp?'GPP = 1.1 × net photosynthetic uptake from '+pxField+' with 10% leaf respiration. Converted from negative uptake in mg CO2 to positive uptake in µmol CO2.':'No usable photosynthesis.')},daily};
  result.weather=weather.finish(1800000);
  result.weather.energyBasis='Separate net radiation selection';
  for(const row of result.weather.daily.concat(result.weather.months))
    row.complete=['ta','sw','ea','pa','rain'].every(k=>row.counts[k]===row.expected);
  result.months=monthly(result,daily[0].date,daily.at(-1).date);
  return result;
}
function restoreSummary(text) {
  const d=JSON.parse(text);
  if(d.version!==3||d.units!=='micromol/m2/s'||d.filter!=='INCOMING_SHORTWAVE_RADIATION > 0'||!Array.isArray(d.daily)||!d.daily.length||d.daily.length>40000)throw Error('Select a saved version 3 ACCLIM summary JSON.');
  if(d.weather&&((d.weather.version!==1&&d.weather.version!==2)||!Array.isArray(d.weather.months)))throw Error('Unsupported weather summary. Reprocess the source CSV/ZIP.');
  const seen=new Set();
  for(const r of d.daily){
    if(!/^\d{4}-\d{2}-\d{2}$/.test(r.date)||!Number.isFinite(Date.parse(r.date))||new Date(r.date).toISOString().slice(0,10)!==r.date||seen.has(r.date))throw Error('Invalid or duplicate summary date.');
    seen.add(r.date);
    if(d.transpirationVariable&&(!neonStats.slice(0,5).every(k=>Number.isFinite(r[k]))||!Number.isInteger(r.alphaN)||r.alphaN<0||r.alphaN>r.daylight))throw Error('Invalid NEON transpiration summary.');
    if(d.leVariable&&(!Number.isFinite(r.leSum)||!Number.isInteger(r.leN)||r.leN<0||r.leN>r.total||(!r.leN&&r.leSum!==0)))throw Error('Invalid tower LE summary.');
    for(const k of ['n','secondN','daylight','total','unknownLight','absent'])if(!Number.isInteger(r[k])||r[k]<0)throw Error('Invalid summary coverage.');
    if(!Number.isFinite(r.sum)||!Number.isFinite(r.secondSum)||r.n>r.daylight||r.secondN>r.daylight||r.daylight+r.unknownLight>r.total||(!r.n&&r.sum!==0)||(!r.secondN&&r.secondSum!==0))throw Error('Inconsistent summary coverage.');
  }
  for(const [k,limit] of [['latitude',90],['longitude',180]])if(d[k]!==null&&(!Number.isFinite(d[k])||Math.abs(d[k])>limit))throw Error('Invalid '+k);
  d.daily.sort((a,b)=>a.date.localeCompare(b.date));
  const valid=d.daily.filter(r=>r.n||r.secondN||(d.transpirationVariable&&(r.alphaN||r.heatN)));if(!valid.length)throw Error('No valid daytime GPP or matched transpiration.');
  d.site=String(d.site||'Tower');d.start=valid[0].date;d.end=valid.at(-1).date;
  d.months=monthly(d,d.daily[0].date,d.daily.at(-1).date);return d;
}
function transferSummary(data,start,end,cadence){
  weatherTools.validateRange(start,end);
  const fields=['date','sum','n','secondSum','secondN','daylight','total','unknownLight','absent','leSum','leN'].concat(data.transpirationVariable?neonStats:[]);
  const daily=data.daily.filter(r=>r.date>=start&&r.date<=end).map(r=>Object.fromEntries(fields.map(k=>[k,r[k]])));
  if(!daily.some(r=>r.n||r.secondN||(data.transpirationVariable&&(r.alphaN||r.heatN))))throw Error('No valid daytime GPP or matched transpiration in the selected date range.');
  const first=data.daily[0].date,last=data.daily[data.daily.length-1].date;
  if(start<first||end>last)throw Error('Choose dates within the loaded record: '+first+' to '+last+'.');
  const out={};for(const k of ['version','site','latitude','longitude','units','filter','gppVariable','secondVariable','radiationVariable','intervalMinutes','provenance','leVariable','transpirationVariable'])out[k]=data[k];
  if(data.weather){
    cadence=cadence||(Array.isArray(data.weather.daily)?'daily':'monthly');
    const periods=weatherTools.periods(data.weather,cadence,start,end,data.intervalMinutes);
    out.weather={version:data.weather.version,energyBasis:data.weather.energyBasis,source:data.weather.source,
      policy:'complete_calendar_period',units:{...data.weather.units,precip:'mm/period'},cadence,periods,
      daily:data.transpirationVariable&&data.weather.daily?data.weather.daily.filter(r=>r.date>=start&&r.date<=end):undefined,
      months:data.weather.months.filter(m=>m.month>=start.slice(0,7)&&m.month<=end.slice(0,7))};
  }
  out.daily=daily;out.start=start;out.end=end;return out;
}
function dailyFluxCsv(data){
  const header=['site_id','date','tower_gpp_daytime','tower_gpp_secondary_daytime',
    'tower_et_mm_day','tower_t_mm_day','tower_e_mm_day','gpp_count','secondary_gpp_count',
    'le_count','t_count','e_count','expected_intervals','date_basis','gpp_source',
    'secondary_gpp_source','le_source'];
  const mean=(sum,count)=>count>0&&Number.isFinite(sum)?sum/count:null;
  const mmPerDay=(sum,count)=>count>0&&Number.isFinite(sum)?sum/count*86400/2450000:null;
  const expected=data.intervalMinutes>0?1440/data.intervalMinutes:null;
  const rows=data.daily.map(r=>[data.site,r.date,mean(r.sum,r.n),mean(r.secondSum,r.secondN),
    mmPerDay(r.leSum,r.leN),mmPerDay(r.neonTSum,r.neonTN),mmPerDay(r.neonESum,r.neonEN),
    r.n,r.secondN,r.leN,r.neonTN,r.neonEN,expected,data.provenance?.dateBasis,
    data.gppVariable,data.secondVariable,data.leVariable]);
  const escape=value=>{
    const field=String(value??'');
    return /[",\r\n]/.test(field)?'"'+field.replace(/"/g,'""')+'"':field;
  };
  return [header,...rows].map(row=>row.map(escape).join(',')).join('\r\n')+'\r\n';
}
const api={dailyFluxCsv,parseNeon,neonMetadata,restoreSummary,transferSummary,csv,num,timestamp,fluxnetTimestampUTC,inspect,metadata,monthly,parse,archiveList,fluxFiles,archiveRead};
if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.TowerCore=api;
})(typeof self!=='undefined'?self:globalThis);
