'use strict';
// Share archive and CSV handling between the hosted worker and file:// mode.
function createTowerMessageHandler(emit){
let bytes=null,text=null,name='',neon=null;
return async function(m){const send=value=>emit({...value,request:m.request});try{
 if(m.action==='open'){neon=null;const f=m.file;bytes=null;text=null;name=f.name;if(f.size>600000000)throw Error('Limit: 600 MB input. Extract a smaller CSV.');if(/\.zip$/i.test(name)){bytes=new Uint8Array(await f.arrayBuffer());const files=TowerCore.fluxFiles(TowerCore.archiveList(bytes,fflate));if(!files.length)throw Error('No FLUXMET/FULLSET/SUBSET HH/HR CSV found.');send({type:'files',files});}else{text=new Uint8Array(await f.arrayBuffer());send({type:'fields',info:TowerCore.inspect(text,name)});}}
 if(m.action==='openNeon'){
  const files=m.files, met=files.filter(f=>f.name==='MeteorologicalVariables.csv');
  const partitions=files.filter(f=>/^part(?:CEA|CEC|REA|FVS).*\.csv$/.test(f.name));
  if(met.length!==1||!partitions.length)throw Error('Select one NEON site folder containing MeteorologicalVariables.csv and partition CSVs.');
  const path=met[0].webkitRelativePath.split('/');
  neon={met:await met[0].text(),partitions,site:path[path.length-2]};
  send({type:'neonFiles',files:partitions.map(f=>f.name),metadata:TowerCore.neonMetadata(neon.site)});
 }
 if(m.action==='parseNeon'){
  if(!neon)throw Error('Select a NEON site folder first.');
  const file=neon.partitions.find(f=>f.name===m.name);
  if(!file)throw Error('Select a NEON partition CSV.');
  send({type:'result',data:TowerCore.parseNeon(await file.text(),neon.met,file.name,neon.site,m.options)});
 }
 if(m.action==='choose'){name=m.name;const r=TowerCore.archiveRead(bytes,name,fflate);text=r.text;const info=TowerCore.inspect(text,name);send({type:'fields',info,meta:TowerCore.metadata(r.files,info.site)});}
 if(m.action==='parse'){if(text===null)throw Error('Choose a file first.');send({type:'result',data:TowerCore.parse(text,name,m.options)});}
 }catch(e){send({type:'error',message:e.message});}};
}
if(typeof importScripts==='function'){
  importScripts('vendor/fflate-0.8.2.js','tower-weather.js','tower-core.js?v=daily-flux-csv-v1');
  const handle=createTowerMessageHandler(message=>postMessage(message));
  self.onmessage=event=>handle(event.data);
}
