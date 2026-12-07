'use strict';
const el=id=>document.getElementById(id);let worker=null,prepared=null,request=0,neonMode=false;
function createImportWorker(){
  if(location.protocol!=='file:')return new Worker('tower-worker.js?v=daily-flux-csv-v1');
  if(typeof createTowerMessageHandler!=='function'||typeof TowerCore==='undefined'||typeof fflate==='undefined')
    throw Error('Keep the importer HTML and its JavaScript files, including the vendor folder, together.');
  let active=true;
  const client={
    onmessage:null,onerror:null,
    postMessage(message){setTimeout(()=>{if(active)handle(message);},0);},
    terminate(){active=false;}
  };
  const handle=createTowerMessageHandler(data=>{if(active)client.onmessage?.({data});});
  return client;
}
function setStatus(s){el('status').textContent=s;}
function invalidate(){request++;prepared=null;el('prepare').disabled=false;el('results').hidden=true;}
function choices(id,values,none){el(id).replaceChildren();if(none)el(id).add(new Option('None',''));values.forEach(v=>el(id).add(new Option(v,v)));}
function coordinates(meta){for(const k of ['site','latitude','longitude','citation','productId','utcOffsetHours'])if(meta[k]!=null&&meta[k]!=='')el(k).value=meta[k];}
function receive(event){const m=event.data;if(m.request!==request)return;
 if(m.type==='error'){setStatus(m.message);el('prepare').disabled=false;return;}
 if(m.type==='files'){choices('archive',m.files.map(f=>f.name));el('archiveLabel').hidden=false;worker.postMessage({request,action:'choose',name:el('archive').value});setStatus('Reading CSV…');}
 if(m.type==='neonFiles'){choices('neonPartition',m.files);if(m.files.includes('partCEA.csv'))el('neonPartition').value='partCEA.csv';for(const k of ['site','latitude','longitude','citation','productId'])el(k).value='';coordinates(m.metadata);el('settings').hidden=false;el('fluxSettings').hidden=true;el('neonSettings').hidden=false;setStatus('Choose a partition method. CEA is selected when available.');}
 if(m.type==='fields'){el('utcOffsetLabel').hidden=m.info.quanterra;el('utcOffsetHours').value='';el('fluxSettings').hidden=false;el('neonSettings').hidden=true;choices('variable',m.info.variables);choices('second',m.info.variables,true);choices('radiation',m.info.radiation);for(const [k,id] of Object.entries({ta:'weatherTa',humidity:'weatherHumidity',pa:'weatherPa',rain:'weatherRain',le:'weatherLe',h:'weatherH'})){choices(id,m.info.weatherOptions[k]||[],true);if(m.info.weatherOptions[k]?.length)el(id).value=m.info.weatherOptions[k][0];}for(const k of ['site','latitude','longitude','citation','productId'])el(k).value='';coordinates(m.info);if(m.meta)coordinates(m.meta);if(m.info.variables.includes('GPP_DT_VUT_REF'))el('variable').value='GPP_DT_VUT_REF';if(m.info.variables.includes('GPP_NT_CUT_REF'))el('second').value='GPP_NT_CUT_REF';el('settings').hidden=false;el('prepare').disabled=false;setStatus('Review fields and metadata, then prepare. Missing metadata can be entered manually or loaded from a Shuttle snapshot or a BIF CSV.');}
 if(m.type==='result'){prepared=m.data;el('weatherSummary').textContent=prepared.weather?(prepared.weather.version===2?'Tower weather ('+prepared.weather.energyBasis+'): ':'Older weather summary uses NETRAD; reprocess the CSV/ZIP for tower-weather runs. Coverage: ')+prepared.weather.months.filter(m=>m.complete).length+' / '+prepared.weather.months.length+' complete calendar months. Missing weather is not filled. Fields: '+Object.entries(prepared.weather.source).map(([k,v])=>k+'='+ (v||'unavailable')).join(', ')+'.':'This saved JSON has no weather. Reprocess the original CSV/ZIP to add weather.';el('weatherCoverage').textContent=prepared.weather?prepared.weather.months.map(m=>m.month+': '+(m.complete?'complete':'unavailable')+'; missing % '+Object.entries(m.counts).map(([k,n])=>k+'='+(100*(m.expected-n)/m.expected).toFixed(2)).join(', ')+'; source QC '+JSON.stringify(m.qc||{})).join('\n'):'No saved weather information.';el('transferStart').value=prepared.start;el('transferEnd').value=prepared.end;for(const id of ['transferStart','transferEnd']){el(id).min=prepared.daily[0].date;el(id).max=prepared.daily[prepared.daily.length-1].date;}updateTransfer();el('results').hidden=false;el('prepare').disabled=false;setStatus((prepared.transpirationVariable?'NEON transpiration: '+prepared.transpirationVariable+'. ':'')+(prepared.provenance?.dateBasis?'Tower dates: '+prepared.provenance.dateBasis+'. ':'')+'Tower ET: '+(prepared.leVariable||'no valid LE_CORR / LATENT_HEAT_FLUX / LE_F_MDS / LE_F / LE')+'. '+prepared.site+': '+prepared.start+' to '+prepared.end+'. '+prepared.months.length+' months.');el('summary').replaceChildren();const fmt=v=>v==null?'—':v.toFixed(2);for(const r of prepared.months){const tr=document.createElement('tr');for(const v of [r.month,fmt(r.gpp),fmt(r.missingPct),fmt(r.secondGpp),prepared.secondVariable?fmt(r.secondMissingPct):'—',r.total?fmt(100*r.unknownLight/r.total):'—',r.absent,r.days]){const td=document.createElement('td');td.textContent=v;tr.append(td);}el('summary').append(tr);}el('quality').textContent=JSON.stringify({provenance:prepared.provenance,primary:prepared.gppVariable,additional:prepared.secondVariable,radiation:prepared.radiationVariable,monthlyQC:prepared.months.map(r=>({month:r.month,radiationQC:r.radiationQC,neeQC:r.neeQC}))},null,2);}
}
el('file').onchange=async()=>{neonMode=false;el('neonFolder').value='';invalidate();el('settings').hidden=true;el('archiveLabel').hidden=true;if(worker)worker.terminate();const file=el('file').files[0];if(!file)return;if(/\.json$/i.test(file.name)){const id=request;try{if(file.size>30000000)throw Error('Summary JSON exceeds 30 MB.');const data=TowerCore.restoreSummary(await file.text());receive({data:{request:id,type:'result',data}});}catch(e){if(id===request)setStatus(e.message);}return;}try{worker=createImportWorker();worker.onmessage=receive;worker.onerror=e=>setStatus('Worker failed. Use the hosted HTTPS importer. '+e.message);worker.postMessage({request,action:'open',file});setStatus('Reading file locally…');}catch(e){setStatus(e.message);}};
el('neonFolder').onchange=()=>{
  invalidate();neonMode=true;el('file').value='';el('settings').hidden=true;el('archiveLabel').hidden=true;
  if(worker)worker.terminate();
  const files=Array.from(el('neonFolder').files);
  if(!files.length)return;
  try {
    worker=createImportWorker();
    worker.onmessage=receive;
    worker.onerror=e=>setStatus('Worker failed. Use the hosted HTTPS importer. '+e.message);
    worker.postMessage({request,action:'openNeon',files});
    setStatus('Reading NEON site folder…');
  } catch(e){setStatus(e.message);}
};
el('archive').onchange=()=>{invalidate();el('settings').hidden=true;worker.postMessage({request,action:'choose',name:el('archive').value});};
el('settings').addEventListener('input',invalidate);
el('metadata').onchange=async()=>{try{const f=el('metadata').files[0];if(!f)return;const meta=TowerCore.metadata({[f.name]:await f.text()},el('site').value.trim());coordinates(meta);setStatus(meta.sourceFiles.length?'Metadata matched.':'No matching snapshot row; enter metadata manually.');}catch(e){setStatus(e.message);}};
el('prepare').onclick=()=>{try{invalidate();const metadata={};for(const k of ['site','citation','productId'])metadata[k]=el(k).value.trim();for(const k of ['latitude','longitude']){metadata[k]=el(k).value.trim()===''?null:Number(el(k).value);if(metadata[k]!==null&&(!Number.isFinite(metadata[k])||Math.abs(metadata[k])>(k==='latitude'?90:180)))throw Error('Invalid '+k);}el('prepare').disabled=true;setStatus('Calculating…');if(neonMode){worker.postMessage({request,action:'parseNeon',name:el('neonPartition').value,options:{metadata,gapFilled:el('neonGapFilled').checked,stationPressureKPa:el('neonPressure').value===''?null:Number(el('neonPressure').value)}});return;}metadata.utcOffsetHours=el('utcOffsetHours').value===''?null:Number(el('utcOffsetHours').value);worker.postMessage({request,action:'parse',options:{variable:el('variable').value,secondVariable:el('second').value,radiation:el('radiation').value,weather:{ta:el('weatherTa').value,humidity:el('weatherHumidity').value,pa:el('weatherPa').value,rain:el('weatherRain').value,le:el('weatherLe').value,h:el('weatherH').value},metadata}});}catch(e){setStatus(e.message);el('prepare').disabled=false;}};
el('copy').onclick=async()=>{try{await navigator.clipboard.writeText(el('result').value);setStatus('Copy requested. Paste into ACCLIM, then press Tab. If nothing appears, use Select text for Ctrl+C, press Ctrl+C, and paste again.');}catch(e){el('result').select();setStatus('Press Ctrl+C to copy.');}};
function downloadSummary(content,type,suffix){
  const url=URL.createObjectURL(new Blob([content],{type})),a=document.createElement('a');
  a.href=url;
  a.download=prepared.site.replace(/[^\w-]/g,'_')+suffix;
  a.click();
  setTimeout(()=>URL.revokeObjectURL(url),1000);
}
el('download').onclick=()=>{
  if(prepared)downloadSummary(JSON.stringify(prepared),'application/json','_acclim.json');
};
el('downloadCsv').onclick=()=>{
  if(prepared)downloadSummary(TowerCore.dailyFluxCsv(prepared),'text/csv;charset=utf-8','_tower_daily.csv');
};

function updateTransfer(){
  try{const transfer=TowerCore.transferSummary(prepared,el('transferStart').value,el('transferEnd').value);el('result').value=JSON.stringify(transfer);if(transfer.weather)el('weatherSummary').textContent='Tower weather: '+transfer.weather.cadence+'; '+transfer.weather.periods.filter(r=>r.complete).length+' / '+transfer.weather.periods.length+' complete periods. Missing weather is not filled. Energy: '+transfer.weather.energyBasis+'.';el('copy').disabled=false;el('selectCopy').disabled=false;el('transferNote').textContent=(transfer.transpirationVariable?'NEON daytime GPP records in selected dates: '+transfer.daily.reduce((sum,row)=>sum+row.n,0)+'. ':'')+'Copy size: '+Math.ceil(new Blob([el('result').value]).size/1024)+' KB. Daily tower data for the selected dates are copied. Choose the aggregation timestep in ACCLIM. Save JSON retains the full record and quality details.';}
  catch(e){el('result').value='';el('copy').disabled=true;el('selectCopy').disabled=true;el('transferNote').textContent=e.message;}
}
function transferDatesChanged(){
 el('result').value='';el('copy').disabled=true;el('selectCopy').disabled=true;
 el('transferNote').textContent='Finish editing both dates, then click Apply dates.';
}
for(const id of ['transferStart','transferEnd']){el(id).oninput=transferDatesChanged;el(id).onchange=transferDatesChanged;}
el('applyDates').onclick=updateTransfer;

el('selectCopy').onclick=()=>{el('result').focus();el('result').select();setStatus('Text selected. Press Ctrl+C (Command+C on Mac), paste into ACCLIM, then press Tab before loading.');};
