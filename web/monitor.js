import {InteractiveSeriesPlot,PlotControlGroup} from './lib/interactive_series.js?v=mobile-1';
import {monitorHealth} from './health.mjs';
import {zenithTemperature,fitCharts,phaseChart,rawChart,meteorCharts,rtiChart,latencyChart,detectionHistory} from './monitor_data.mjs?v=restore-2';
const $=id=>document.getElementById(id),plots=new Map(),pending=new Map();
let telemetry,operations,rti,chosenDay='',manifest,followLive=true;
const cardControls=new Map();
const plotHeight=id=>id.startsWith('raw-')?(Number(id.slice(4))<6?105:132):id==='meteorGround'?280:id.startsWith('meteor')?220:['rti','processing'].includes(id)?255:id==='speed'?275:300;
let rtiRetry;
let checkingTelemetry=false,telemetryError='';
const utc=t=>new Date(t*1000).toISOString().replace('T',' ').slice(0,19)+' UTC';
function message(id,text){$(id).textContent=text;}
function freshness(){
 if(!telemetry||!Number.isFinite(telemetry.generated_unix_s))return;
 const age=Date.now()/1000-telemetry.generated_unix_s,raw=telemetry.freshness?.Raw,rawAge=Date.now()/1000-raw;
 message('freshness',`Source telemetry ${utc(telemetry.generated_unix_s)} · raw voltage ${Number.isFinite(rawAge)?Math.max(0,rawAge).toFixed(0)+' s old':'unavailable'}${age>1800?' · telemetry delayed':''}${checkingTelemetry?' · checking for updates…':''}${telemetryError?' · '+telemetryError:''}`);
 $('freshness').classList.toggle('stale',!!telemetryError||age>1800||!Number.isFinite(raw)||rawAge>600);
}
function snapshot(name){try{return JSON.parse(sessionStorage.getItem('pansy-monitor-v2:'+name)||'null');}catch{return null;}}
function saveSnapshot(name,data){try{sessionStorage.setItem('pansy-monitor-v2:'+name,JSON.stringify(data));}catch{/* Storage availability must never block the monitor. */}}
async function json(url){const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),30000);try{const response=await fetch(url,{cache:'no-cache',signal:controller.signal});if(!response.ok)throw Object.assign(Error(`HTTP ${response.status}`),{status:response.status});return await response.json();}finally{clearTimeout(timer);}}
async function draw(id,spec){
 const height=plotHeight(id),controls=cardControls.get($(id).closest('.card'));
 if(!plots.has(id)){
  if(!pending.has(id))pending.set(id,InteractiveSeriesPlot.mount($(id),spec,{height,controls}).then(p=>{plots.set(id,p);return p;}).finally(()=>pending.delete(id)));
  await pending.get(id);
 }
 plots.get(id).setSpec(spec);
}
async function attempt(id,fn){try{await fn();$(id).classList.remove('error');}catch(error){if(!plots.has(id)&&!$(id).querySelector('canvas'))message(id,`Awaiting data: ${error.message}`);console.warn(id,error);}}
function table(root,headers,rows){
 const t=document.createElement('table'),head=document.createElement('tr');
 headers.forEach(s=>{const th=document.createElement('th');th.textContent=s;head.append(th);});t.append(head);
 for(const row of rows){const tr=document.createElement('tr');row.forEach(s=>{const td=document.createElement('td');td.textContent=s;tr.append(td);});t.append(tr);}
 root.replaceChildren(t);
}
async function refreshNoise(){
 try{
  message('noiseStatus','Loading receiver temperatures…');
  let model;
  try{model=await json('/rvd/data/monitor-noise.json');if(!model.noise_model_data?.sky_temperature_k)model=await json('/rvd/data/sky-noise/status.json');}
  catch(error){if(error.status!==404)throw error;model=await json('/rvd/data/sky-noise/status.json');}
  await draw('noiseTemperature',zenithTemperature(model));
  const fits=model.noise_zenith_model_status;
  table($('noiseFits'),['Receiver','Zenith fitted Trec (K)','Fit RMS','Calibration status'],fits.map((f,ch)=>[
   `RX ${ch}`,Number.isFinite(f.receiver_temp_k)?f.receiver_temp_k.toFixed(0):'Unavailable',
   Number.isFinite(f.fractional_rms)?(100*f.fractional_rms).toFixed(1)+'%':'—',f.status]));
  const age=Date.now()/1000-model.noise_model_observation_stop_unix_s;
  message('noiseStatus',`Zenith only · measured system temperature, not receiver offset · observations through ${utc(model.noise_model_observation_stop_unix_s)}${age>3600?' · source data delayed':''}`);
 }catch(error){message('noiseStatus',`Temperature refresh delayed: ${error.message}. Last successful plot is retained.`);}
}
async function refreshRTI(){
 try{
  if(!rti){const cached=snapshot('overview');if(cached){try{await draw('rti',rtiChart(cached));rti=plots.get('rti');message('pmseStatus',`${cached.selected_day} · source spectra through ${utc(cached.latest_mode_us/1e6)} · checking for updates…`);}catch{/* Retry from the live feed if a cached packet is unusable. */}}}
  let latest;
  try{latest=await json('/rvd/data/monitor-overview.json');}catch{latest=await json('/rvd/data/manifest.json');}
  const days=latest.available_days||[];
  if(followLive||!chosenDay||!days.includes(chosenDay))chosenDay=days.at(-1)||latest.selected_day;
  $('day').replaceChildren(...days.map(day=>{const option=document.createElement('option');option.value=day;option.textContent=day;return option;}));$('day').value=chosenDay;
  const data=latest.selected_day===chosenDay?latest:await json(`/rvd/data/days/${chosenDay}.json`);
  if(!(data.frame_count||data.frame_packets?.length))throw Error('No completed mesosphere modes available');
  manifest=data;
  if(data.schema==='pansy_zenith_display_v1')saveSnapshot('overview',data);
  await draw('rti',rtiChart(data));rti=plots.get('rti');
  clearTimeout(rtiRetry);
  message('pmseStatus',`${chosenDay} · ${data.frame_count??data.frame_packets.length} completed modes · source spectra through ${utc(data.latest_mode_us/1e6)}`);
 }catch(error){message('pmseStatus',`PMSE refresh delayed: ${error.message}. Last successful plot is retained.`);
  if(!rti){clearTimeout(rtiRetry);rtiRetry=setTimeout(()=>void refreshRTI(),10000);}}
}
function renderRaw(){if(!telemetry?.raw)return;return Promise.all(telemetry.raw.channels.map((_,ch)=>attempt(`raw-${ch}`,()=>draw(`raw-${ch}`,rawChart(telemetry.raw,ch)))));}
async function renderTelemetry(data,checking=false){
  telemetry=data;checkingTelemetry=checking;freshness();renderHealth();
  const fits=fitCharts(data);
  for(const [id,select] of [['counts','counts'],['speed','speed'],['radiant','radiant']])await attempt(id,()=>draw(id,fits[select]));
  await attempt('phase',()=>draw('phase',phaseChart(data)));
  if(data.meteor){const m=data.meteor;message('meteorStatus',utc(m.time_unix_s));
   const views=meteorCharts(m),ids={east:'meteorEast',north:'meteorNorth',up:'meteorUp',ground:'meteorGround',signal:'meteorSignal',doppler:'meteorDoppler'};
   for(const [key,spec] of Object.entries(views))await attempt(ids[key],()=>draw(ids[key],spec));
   const speed=m.v0_km_s?Math.hypot(...m.v0_km_s).toFixed(1)+' km/s · ':'';
   message('meteorDetail',speed+(m.residual_std_km?'Blue: measured points, error bars ±2 residual RMS · red: saved straight-line fit. ':'')+
    (m.range_time?'':m.detection_trace?'Range and Doppler show saved upstream detected peaks; the full range–time field appears after the next fitted event.':'This legacy fit lacks range–time and measured-Doppler arrays; showing the available SNR and match-function diagnostics.'));
  }
  if(data.raw){message('rawStatus',`${utc(data.raw.start_unix_s)} · ${data.raw.units}`);await renderRaw();}
  else message('rawStatus',`Raw trace unavailable: ${data.errors?.raw||'no sample yet'}`);
  await attempt('processing',()=>draw('processing',latencyChart(data)));
  if(!document.body.dataset.primaryReadyMs)document.body.dataset.primaryReadyMs=String(Math.round(performance.now()));
}
async function refreshTelemetry(){
 checkingTelemetry=true;freshness();
 const incoming=json('./monitor-data.json').then(data=>({data})).catch(error=>({error}));
 try{
  if(!telemetry){const cached=snapshot('telemetry');if(cached){try{await renderTelemetry(cached,true);}catch{/* Do not let an invalid cache block fresh observations. */}}}
  const {data,error}=await incoming;if(error)throw error;
  telemetryError='';await renderTelemetry(data);saveSnapshot('telemetry',data);
 }catch(error){telemetryError=`Refresh delayed: ${error.message}`;checkingTelemetry=false;if(telemetry)freshness();else message('freshness',`Telemetry refresh delayed: ${error.message}.`);$('freshness').classList.add('stale');}
}
async function refreshOperations(){
 try{const ops=await json('./ops_status.json');operations=ops;renderHealth();message('operationsStatus',`Source service report ${ops.generated_utc}`);
  const services=ops.services.map(s=>{const node=document.createElement('span');node.className='service'+(s.active_state==='active'?'':' bad');node.textContent=s.name.replace('pansy-','').replace('.service','')+': '+s.active_state;return node;});
  $('serviceStatus').replaceChildren(...services);
  const inactive=ops.services.filter(s=>s.active_state!=='active').length;
  message('healthSummary',inactive?`${inactive} services not active`:'all services active');$('healthSummary').className=inactive?'bad':'ok';
  table($('diskStatus'),['Disk','Used','Free (GiB)','Health'],ops.disks.map(d=>[d.path,d.used_percent?.toFixed(1)+'%',d.free_bytes==null?'Unavailable':(d.free_bytes/2**30).toFixed(1),d.error?'Unknown':d.critical?'CRITICAL ≥95%':d.warning?'Warning ≥80%':'OK']));
 }catch(error){message('operationsStatus',`Operations refresh delayed: ${error.message}`);}
 try{const backup=await json('./status.json');
  const description=document.createElement('p');description.textContent=`Backup report ${backup.generated_utc||'undated'}`;
  const remote=document.createElement('div'),mirror=document.createElement('div');
  $('backupStatus').replaceChildren(description,remote,mirror);
  const rows=channels=>(channels||[]).map(c=>[c.channel,c.latest_file_date||'Unavailable',c.rsync_active?'Transferring':String(c.last_rsync_exit_code??'Unknown')]);
  table(remote,['Source metadata channel','Latest UTC day','Transfer exit/state'],rows(backup.channels));
  table(mirror,['Mirror metadata channel','Latest UTC day','Transfer exit/state'],rows(backup.local_mirror?.channels));
 }catch(error){message('backupStatus',`Backup report unavailable: ${error.message}`);}
}
async function refreshHistory(){
 try{
  const packet=await json('./detections_daily.json'),history=detectionHistory(packet);
  await draw('detectionHistory',history.spec);
  message('historyStatus',`${history.total.toLocaleString('en-US')} total meteor detections · ${history.first}–${history.last} UTC · ${history.days} reported days · updated ${packet.generated_utc.replace('T',' ').replace(/\.\d+\+00:00$/,' UTC')}`);
 }catch(error){message('historyStatus',`Historical counts refresh delayed: ${error.message}. Last successful plot is retained.`);}
}
for(let ch=0;ch<8;ch++){const root=document.createElement('div');root.id=`raw-${ch}`;root.className='plot';$('rawVoltage').append(root);}
let lastHealth='';
function renderHealth(){
 const health=monitorHealth(operations,telemetry);
 const key=JSON.stringify(health);if(key===lastHealth)return;lastHealth=key;
 $('systemHealth').dataset.state=health.state;
 message('overallHealth',({ok:'SYSTEM OK',bad:'ACTION REQUIRED',warn:'CHECK DISK HEADROOM',unknown:'HEALTH NOT FULLY CONFIRMED'})[health.state]);
 $('healthItems').replaceChildren(...health.items.map(item=>{const node=document.createElement('div');node.className='health-item';node.dataset.state=item.state;const label=document.createElement('strong'),detail=document.createElement('span');label.textContent=`${item.label}: ${item.state==='bad'?'FAULT':item.state==='warn'?'WARNING':item.state==='unknown'?'UNKNOWN':'OK'}`;detail.textContent=item.detail;node.append(label,detail);return node;}));
}
let maximized;
function restoreCard(){if(!maximized)return;const {card,button,scroll,title}=maximized;card.classList.remove('maximized');button.textContent='Maximize';button.setAttribute('aria-label',`Maximize ${title}`);button.setAttribute('aria-expanded','false');document.body.classList.remove('has-maximized');for(const [id,p]of plots)if(card.contains($(id)))p.setHeight(plotHeight(id));maximized=undefined;window.scrollTo(0,scroll);button.focus({preventScroll:true});}
for(const card of document.querySelectorAll('section.card')){
 const top=document.createElement('div');top.className='card-top';const heading=card.querySelector(':scope > .heading,:scope > h2'),title=card.querySelector('h2')?.textContent||'panel';if(heading)top.append(heading);
 const actions=document.createElement('div');actions.className='card-actions';
 if(card.querySelector('.plot,.raw-grid')){const controls=new PlotControlGroup();cardControls.set(card,controls);actions.append(controls.element);}
 const button=document.createElement('button');button.type='button';button.className='maximize';button.textContent='Maximize';button.setAttribute('aria-expanded','false');button.setAttribute('aria-label',`Maximize ${title}`);
 button.onclick=()=>{if(maximized?.card===card){restoreCard();return;}restoreCard();maximized={card,button,scroll:window.scrollY,title};card.classList.add('maximized');document.body.classList.add('has-maximized');button.textContent='Restore';button.setAttribute('aria-label',`Restore ${title}`);button.setAttribute('aria-expanded','true');for(const [id,p]of plots)if(card.contains($(id)))p.setHeight(id.startsWith('raw-')?Math.max(plotHeight(id),Math.floor((innerHeight-200)/4)):Math.max(plotHeight(id),Math.min(650,innerHeight-220)));card.scrollTop=0;button.focus({preventScroll:true});};
 actions.append(button);top.append(actions);card.prepend(top);
}
document.addEventListener('keydown',event=>{if(event.key==='Escape')restoreCard();});
$('day').onchange=()=>{chosenDay=$('day').value;followLive=chosenDay===$('day').options[$('day').options.length-1]?.value;void refreshRTI();};
function clock(){message('utc',utc(Date.now()/1000));freshness();renderHealth();}clock();setInterval(clock,1000);
// Failures in one feed must not prevent the remaining independent panels.
let refreshing=false;
async function refresh(){if(refreshing)return;refreshing=true;$('refresh').disabled=true;
 try{await Promise.allSettled([refreshRTI(),refreshNoise(),refreshTelemetry(),refreshOperations(),refreshHistory(),refreshDetectionDiagnostics(),refreshDetectionOverview()]);}
 finally{refreshing=false;$('refresh').disabled=false;if(!document.body.dataset.initialReadyMs)document.body.dataset.initialReadyMs=String(Math.round(performance.now()));}}
$('refresh').onclick=()=>void refresh();
void refresh();setInterval(()=>void refresh(),300_000);

let detectionIndex,detectionPacket,detectionSelected='';
const decisions=['Unresolved','Stationary-compatible','Phase-inconsistent','Radial head candidate','Angular head candidate'];
async function refreshDetectionDiagnostics(){
 try{
  detectionIndex=await json('detection/index.json');
  const frames=detectionIndex.frames||[];
  if(!frames.length)throw Error('No completed diagnostic samples have arrived');
  if(!frames.some(f=>f.file===detectionSelected))detectionSelected=frames[0].file;
  $('detectionFrame').replaceChildren(...frames.map(f=>{const o=document.createElement('option');o.value=f.file;o.textContent=utc(f.epoch_unix_s)+(f.recovered_event?' · recovered event':'');o.selected=f.file===detectionSelected;return o;}));
  await loadDetectionFrame();
 }catch(error){message('detectionStatus',`Detection diagnostics delayed: ${error.message}`);}
}
async function loadDetectionFrame(){
 if(!/^frame-[0-9]+\.json$/.test(detectionSelected))throw Error('Invalid diagnostic frame');
 const previous=detectionPacket?.epoch_unix_s;
 detectionPacket=await json('detection/'+detectionSelected);
 if(detectionPacket.epoch_unix_s!==previous){
  const head=detectionPacket.proposals.find(p=>p.published_match===true&&p.decision===3);
  if(head?.points.length){
   const counts=[0,0,0,0,0];for(const p of head.points)counts[p[2]]++;
   $('detectionBeam').value=String(counts.indexOf(Math.max(...counts)));
  }
 }
 await drawDetectionFrame();
}
async function drawDetectionFrame(){
 const d=detectionPacket;if(!d)return;
 const beam=Number($('detectionBeam').value),b=d.beams.find(b=>b.beam===beam),nx=d.x.length-1,nr=d.y.length-1;
 const xlabel=`Seconds from ${utc(d.epoch_unix_s).slice(11,19)} UTC`;
 const shown=d.proposals.filter(p=>p.points.some(p=>p[2]===beam));
 const overlays=shown.map(p=>({name:`${p.id}: ${decisions[p.decision]}`,color:p.decision>=3?'#d62719':'#b09c82',line:false,radius:p.decision>=3?1.15:.7,points:p.points.filter(p=>p[2]===beam).map(p=>[p[0]-.001,p[1]])}));
 const written=(d.published_tracks||[]).map((points,i)=>({name:i===0?'Written detections':'',color:'#39834f',line:false,radius:.8,points:points.filter(p=>p[2]===beam).map(p=>[p[0]+.001,p[1]])}));
 for(const [id,column]of [['detectionOriginal',2],['detectionResidual',3]]){
  const values=new Array(nx*nr).fill(null);
  b.coverage.forEach((n,c)=>{if(n)for(let r=0;r<nr;r++)values[r*nx+c]=5;});
  if(b.pixels_hex){
   if(b.pixels_hex.length!==nx*nr*4)throw new Error('Invalid diagnostic pixel shape');
   for(let i=0;i<nx*nr;i++)if(b.coverage[i%nx])values[i]=parseInt(b.pixels_hex.slice(i*4+(column-2)*2,i*4+(column-2)*2+2),16)*b.pixel_unit_db;
  }else for(const cell of b.cells)values[cell[1]*nx+cell[0]]=cell[column];
  await draw(id,{bounds:[d.x[0],Math.max(60,d.y[0]),d.x.at(-1),Math.min(140,d.y.at(-1))],xlabel,ylabel:'Slant range (km)',series:id==='detectionResidual'?[...written,...overlays]:written,field:{x:d.x,y:d.y,values,limits:d.background_limits_db,palette:'plasma',label:'Peak power / median background (dB)'}});
 }
 const age=Date.now()/1000-detectionIndex.generated_unix_s;
 const sampleAge=Math.max(0,Date.now()/1000-d.epoch_unix_s),runs=detectionIndex.sampler?.run_count;
 const health=detectionIndex.health||{},lag=health.grouping_lag_seconds;
 const guard=health.supplement_enabled&&Number.isFinite(lag)?` · grouping ${lag.toFixed(0)} s behind search`:!health.supplement_enabled&&health.rollback_completed_unix_s?' · supplement paused by backlog guard':'';
 message('detectionStatus',`${detectionIndex.mode||'Isolated comparison'}${guard} · interval ${utc(d.epoch_unix_s)} · sample ${sampleAge.toFixed(0)} s old · report ${Math.max(0,age).toFixed(0)} s old${runs?' · '+runs+' completed diagnostic samples':''}${age>900?' · REPORT STALE':''}`);
 message('detectionCoverage',`${d.represented_pulses} replayed pulses across five beams · ${d.represented_seconds.toFixed(3)} s represented in ${d.span_seconds.toFixed(3)} s elapsed · ${d.gaps.length} unrepresented intervals. White/blank columns are not zero-power measurements. Proposals are candidates, not reviewed meteor counts.`);
 const status=(match,complete)=>match===true?'Saved':match===false?(complete?'No match':'Pending'):'Not checked';
 table($('detectionDecisions'),['Proposal','Selector decision','Pulses','Peak SNR (dB)','Radial velocity (km/s)','Moving / stationary range error (km)','Phase prediction','Detection match','Voltage cut','Trajectory fit'],shown.map(p=>[String(p.id),decisions[p.decision],String(p.points.length),p.peak_excess_db?.toFixed(1)??'—',p.radial_km_s?.toFixed(1)??'—',`${p.range_error_km?.toFixed(3)??'—'} / ${p.stationary_range_error_km?.toFixed(3)??'—'}`,p.phase_prediction?.toFixed(3)??'—',status(p.published_match,d.grouping_completed),status(p.cut_match,d.cutting_completed),p.fit_match===false&&d.fitting_completed&&p.passes_fit_peak_gate===false?'Below 13.01 dB precheck':status(p.fit_match,d.fitting_completed)]));
}
$('detectionFrame').onchange=()=>{detectionSelected=$('detectionFrame').value;void loadDetectionFrame().catch(e=>message('detectionStatus',e.message));};
$('detectionBeam').onchange=()=>void drawDetectionFrame();
let detectionOverview;
async function refreshDetectionOverview(){try{detectionOverview=await json('detection/overview.json');await drawDetectionOverview();}catch(error){message('detectionOverviewStatus',`Search overview delayed: ${error.message}`);}}
async function drawDetectionOverview(){
 const d=detectionOverview;if(!d)return;
 const beam=Number($('detectionOverviewBeam').value),b=d.beams[beam],nx=d.x.length-1,nr=d.y.length-1,values=new Array(nx*nr).fill(null);
 for(const [c,r,v]of b.cells)values[r*nx+c]=v;
 const series=d.published_tracks.map((p,i)=>({name:i===0?'Written detections':'',color:'#39834f',line:false,radius:.8,points:p.filter(p=>p[2]===beam).map(p=>[p[0],p[1]])}));
 await draw('detectionOverviewPlot',{bounds:[0,60,d.x.at(-1),140],xlabel:'Time (UTC)',ylabel:'Slant range (km)',utc_origin_seconds:d.epoch_unix_s,series,field:{x:d.x,y:d.y,values,limits:[5,20],palette:'plasma',label:'Search peak / background (dB)'}});
 message('detectionOverviewStatus',`${utc(d.epoch_unix_s)}–${utc(d.end_unix_s).slice(11)} · ${d.represented_pulses} represented meteor-mode search pulses across five beams · ${d.published_tracks.length} detection traces${d.represented_pulses===0?' · No meteor-mode search samples in this interval':''}`);
}
$('detectionOverviewBeam').onchange=()=>void drawDetectionOverview();
