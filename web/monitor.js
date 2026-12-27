import catalogue from './iau_showers.json' with {type:'json'};
import {showerOverlay} from './showers.mjs';
let updateShowers;
import {age as dataAge,transferState,transferSummary,newestFirst} from './transfer.mjs';
import {beamContours} from './meteor_beam_contours.mjs';
import {InteractiveSeriesPlot,PlotControlGroup} from './lib/interactive_series.js?v=mobile-1';
import {monitorHealth} from './health.mjs';
import {groupBounds,groupColor,overlapColor,detectionField,detectionColor,detectionScale,zenithTemperature,fitCharts,phaseChart,rawChart,meteorCharts,rtiChart,latencyChart,detectionHistory} from './monitor_data.mjs?v=restore-2';
const $=id=>document.getElementById(id),plots=new Map(),pending=new Map();
let telemetry,operations,rti,chosenDay='',manifest,followLive=true;
const cardControls=new Map();
const plotHeight=id=>id.startsWith('raw-')?(Number(id.slice(4))<6?105:132):id==='meteorPositions'?550:id==='detectionOriginal'?440:id==='meteorGround'?280:id.startsWith('meteor')?220:['rti','processing'].includes(id)?255:id==='speed'?275:300;
let rtiRetry;
let checkingTelemetry=false,telemetryError='';
const utc=t=>new Date(t*1000).toISOString().replace('T',' ').slice(0,19)+' UTC';
function message(id,text){$(id).textContent=text;}
function freshness(){
 if(!telemetry||!Number.isFinite(telemetry.generated_unix_s))return;
 const mf=telemetry.freshness?.['Matched filter'];
 const age=Date.now()/1000-telemetry.generated_unix_s,raw=telemetry.freshness?.Raw,rawAge=Date.now()/1000-raw;
 message('freshness',`Source telemetry ${utc(telemetry.generated_unix_s)} · raw voltage ${Number.isFinite(rawAge)?Math.max(0,rawAge).toFixed(0)+' s old':'unavailable'}${Number.isFinite(mf)?' · matched filter through '+utc(mf):''}${age>1800?' · telemetry delayed':''}${checkingTelemetry?' · checking for updates…':''}${telemetryError?' · '+telemetryError:''}`);
 $('freshness').classList.toggle('stale',!!telemetryError||age>1800||!Number.isFinite(raw)||rawAge>600);
}
function snapshot(name){try{return JSON.parse(sessionStorage.getItem('pansy-monitor-v2:'+name)||'null');}catch{return null;}}
function saveSnapshot(name,data){try{sessionStorage.setItem('pansy-monitor-v2:'+name,JSON.stringify(data));}catch{/* Storage availability must never block the monitor. */}}
async function json(url){const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),30000);try{const response=await fetch(url,{cache:'no-cache',signal:controller.signal});if(!response.ok)throw Object.assign(Error(`HTTP ${response.status}`),{status:response.status});return await response.json();}finally{clearTimeout(timer);}}
async function draw(id,spec){
 const height=plotHeight(id),controls=cardControls.get($(id).closest('.card'));
 if(!plots.has(id)){
  if(!pending.has(id))pending.set(id,InteractiveSeriesPlot.mount($(id),spec,{height,controls}).then(p=>{if(id==='detectionOriginal')attachSavedCells(p);
   plots.set(id,p);return p;}).finally(()=>pending.delete(id)));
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
  if(plots.has('radiant'))await attempt('showerInfo',()=>{
   updateShowers??=showerOverlay(plots.get('radiant'),catalogue);
   updateShowers(data.generated_unix_s);
  });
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
}
let lastBackup=snapshot('backup'),priorBackup;
const stamp=iso=>Number.isFinite(Date.parse(iso))?utc(Date.parse(iso)/1000):'Unavailable';
function renderBackup(backup){
 const channels=backup.channels||[],summary=transferSummary(backup,priorBackup);
 message('transferSummary',summary.text);
 $('transferSummary').parentElement.classList.toggle('warning',summary.warning);
 $('transferChannels').replaceChildren(...channels.map(c=>{
  const item=document.createElement('div'),label=document.createElement('strong'),status=document.createElement('span');
  label.textContent=({simple_meteor_fit:'Fits',cut:'Cutouts',tx:'TX'}[c.channel]||c.channel);
  status.textContent=dataAge(c.newest_entry_utc)+' old';
  item.title=stamp(c.newest_entry_utc)+' · '+transferState(c);
  item.className=Number(c.last_rsync_exit_code??c.last_recorded_rsync_exit_code)>0?'failed':'';
  item.append(label,status);return item;
 }));
 const description=document.createElement('p');description.textContent='Latest metadata records on Revontuli · report '+stamp(backup.generated_utc)+'. Record times refer to observations. A running process alone does not confirm delivery.';
 const remote=document.createElement('div'),mirror=document.createElement('div');
 remote.className=mirror.className='table-wrap';
 $('backupStatus').replaceChildren(description,remote,mirror);
 table(remote,['Channel','Newest on Revontuli','Data age','Last attempt ended','Result / current activity'],channels.map(c=>[c.channel,stamp(c.newest_entry_utc),dataAge(c.newest_entry_utc),stamp(c.last_rsync_finished),transferState(c)]));
 table(mirror,['Channel','Newest on URDR','Data age'],(backup.local_mirror?.channels||[]).map(c=>[c.channel,stamp(c.mirror_newest_entry_utc),dataAge(c.mirror_newest_entry_utc)]));
}
async function refreshBackup(){
 try{
  const backup=await json('./status.json');
  if(lastBackup?.generated_utc!==backup.generated_utc)priorBackup=lastBackup;
  lastBackup=backup;saveSnapshot('backup',backup);renderBackup(backup);
 }catch(error){
  if(lastBackup)renderBackup(lastBackup);
  $('transferSummary').parentElement.classList.add('warning');
  message('transferSummary','Transfer report unavailable · '+error.message+(lastBackup?' · showing last report from '+stamp(lastBackup.generated_utc):''));
 }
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
 message('overallHealth',({ok:'RECEIVER OK',bad:'ACTION REQUIRED',warn:'CHECK DISK HEADROOM',unknown:'HEALTH NOT FULLY CONFIRMED'})[health.state]);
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
 try{await Promise.allSettled([refreshRTI(),refreshNoise(),refreshTelemetry(),refreshOperations(),refreshBackup(),refreshHistory(),refreshDetectionDiagnostics(),refreshDetectionOverview(),refreshMeteorPositions()]);}
 finally{refreshing=false;$('refresh').disabled=false;if(!document.body.dataset.initialReadyMs)document.body.dataset.initialReadyMs=String(Math.round(performance.now()));}}
$('refresh').onclick=()=>void refresh();


let detectionIndex,detectionPacket,detectionSelected='',followLatestEcho=true;
const decisions=['Unresolved','Stationary-compatible','Phase-inconsistent','Radial head candidate','Angular head candidate'];
async function refreshDetectionDiagnostics(){
 try{
  detectionIndex=await json('detection/index.json');
  const frames=newestFirst(detectionIndex.frames||[]);
  if(!frames.length)throw Error('No completed diagnostic samples have arrived');
  if(followLatestEcho||!frames.some(f=>f.file===detectionSelected))detectionSelected=frames[0].file;
  $('detectionFrame').replaceChildren(...frames.map(f=>{const o=document.createElement('option');o.value=f.file;o.textContent=utc(f.epoch_unix_s)+(f.recovered_event?' · supplemental example':'');o.selected=f.file===detectionSelected;return o;}));
  if(isEchoView())await loadDetectionFrame();
 }catch(error){message('detectionStatus',`Detection diagnostics delayed: ${error.message}`);}
}
async function loadDetectionFrame(){
 if(!/^frame-[0-9]+\.json$/.test(detectionSelected))throw Error('Invalid diagnostic frame');
 const previous=detectionPacket?.epoch_unix_s;
 const file=detectionSelected;
 const packet=await json('detection/'+file);
 if(file!==detectionSelected||!isEchoView())return;
 detectionPacket=packet;
 showDownload(file);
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
 const d=detectionPacket;if(!d||!isEchoView())return;
 const beam=Number($('detectionBeam').value),b=d.beams.find(b=>b.beam===beam),nx=d.x.length-1,nr=d.y.length-1;
 const xlabel=`Seconds from ${utc(d.epoch_unix_s).slice(11,19)} UTC`;
 const shown=d.proposals.filter(p=>p.points.some(p=>p[2]===beam));
 const layer=$('detectionLayer').value;
 const series=[];
 function overlay(name,color,radius,tracks){
  const points=tracks.flatMap(track=>track.filter(p=>p[2]===beam).map(p=>[p[0],p[1]]));
  if(points.length)series.push({name,color,line:false,radius,points});
 }
 if(layer==='all')overlay('Other supplemental proposals','#87339e',2,shown.filter(p=>p.decision<3).map(p=>p.points));
 if(layer!=='saved')overlay('Supplemental head candidates','#d45100',3,shown.filter(p=>p.decision>=3).map(p=>p.points));
 overlay('Saved detections','#006bd6',layer==='saved'?2.3:1.5,d.published_tracks||[]);
 const values=new Array(nx*nr).fill(null);
 if(b.pixels_hex&&b.pixels_hex.length!==nx*nr*4)throw Error('Invalid echo image dimensions');
 b.coverage.forEach((count,col)=>{
  if(!count)return;
  for(let row=0;row<nr;row++){
   const i=row*nx+col;
   values[i]=b.pixels_hex?parseInt(b.pixels_hex.slice(i*4,i*4+2),16)*b.pixel_unit_db:d.display_floor_db;
  }
 });
 if(!b.pixels_hex)for(const [col,row,value] of b.cells)values[row*nx+col]=value;
 await draw('detectionOriginal',{
  bounds:[d.x[0],Math.max(60,d.y[0]),d.x.at(-1),Math.min(140,d.y.at(-1))],
  xlabel,ylabel:'Slant range (km)',series,
  field:{x:d.x,y:d.y,values,limits:d.background_limits_db,palette:'gray_r',missing_color:'#e1e9ef',label:'Power above background (dB)'}
 });
 const saved=(d.published_tracks||[]).filter(track=>track.some(p=>p[2]===beam)).length;
 const age=Date.now()/1000-d.epoch_unix_s;
 const enabled=detectionIndex.health?.supplement_enabled;
 const mode=typeof enabled==='boolean'?`The live feed reports the supplement ${enabled?'enabled':'disabled'}.`:'Production detector status unavailable.';
 message('detectionMode',age>900?'Production detector status is delayed.':mode);
 const state=!b.coverage.some(Boolean)?'No sampled pulses in this beam':saved?`${saved} saved detection trace${saved===1?'':'s'} in this beam`:'No saved detection in this beam';
 message('detectionStatus',`${utc(d.epoch_unix_s)} · ${state}${followLatestEcho&&age>900?' · Latest sample delayed':''}`);
 const status=(match,complete)=>match===true?'Saved':match===false?(complete?'No match':'Pending'):'Not checked';
 table($('detectionDecisions'),['Proposal','Selector decision','Pulses','Peak SNR (dB)','Radial velocity (km/s)','Moving / stationary range error (km)','Phase prediction','Detection match','Voltage cut','Saved fit overlap'],shown.map(p=>[String(p.id),decisions[p.decision],String(p.points.length),p.peak_excess_db?.toFixed(1)??'—',p.radial_km_s?.toFixed(1)??'—',`${p.range_error_km?.toFixed(3)??'—'} / ${p.stationary_range_error_km?.toFixed(3)??'—'}`,p.phase_prediction?.toFixed(3)??'—',status(p.published_match,d.grouping_completed),status(p.cut_match,d.cutting_completed),p.fit_match===false&&d.fitting_completed&&p.passes_fit_peak_gate===false?'Below 13.01 dB precheck':status(p.fit_match,d.fitting_completed)]));
}
$('detectionFrame').onchange=()=>{
 detectionSelected=$('detectionFrame').value;
 followLatestEcho=detectionSelected===newestFirst(detectionIndex.frames)[0]?.file;
 void loadDetectionFrame().catch(e=>message('detectionStatus',e.message));
};
for(const id of ['detectionBeam','detectionLayer']){
 $(id).onchange=()=>void drawDetectionFrame().catch(e=>message('detectionStatus',e.message));
}
const isEchoView=()=>$('detectionView').value==='echo';
// Paint into the Rustplotlib canvas after every render, including navigation,
// resize and changes to the grayscale limits.
function attachSavedCells(plot){
 const drawBase=plot.draw.bind(plot);
 plot.draw=()=>{drawBase();paintSavedCells(plot);};
 plot.canvas.addEventListener('pointermove',event=>{
  const rect=plot.canvas.getBoundingClientRect();
  const x=(event.clientX-rect.left)*plot.canvas.width/rect.width;
  const y=(event.clientY-rect.top)*plot.canvas.height/rect.height;
  const hits=plot.groupHits.filter(([l,t,w,h])=>x>=l&&x<l+w&&y>=t&&y<t+h);
  plot.canvas.title=hits.map(hit=>hit[4].map(([id,v])=>'Group #'+id+' · '+v.toFixed(1)+' dB').join(' / ')).join(' · ');
 });
 paintSavedCells(plot);
}
function paintSavedCells(plot){
 plot.groupHits=[];
 plot.canvas.title='';
 const {savedCells,field}=plot.spec;
 if(!savedCells?.length)return;
 const [x0,y0,x1,y1]=plot.viewport.bounds();
 const [left,top,width,height]=plot.rect;
 const {x,y}=field,ctx=plot.canvas.getContext('2d');
 const ratio=Math.min(devicePixelRatio||1,2);
 const px=i=>Math.round(ratio*(left+width*((x[i]-x[0])/(x.at(-1)-x[0])-x0)/(x1-x0)));
 const py=i=>Math.round(ratio*(top+height*(y1-(y[i]-y[0])/(y.at(-1)-y[0]))/(y1-y0)));
 ctx.save();
 ctx.resetTransform();
 ctx.beginPath();
 ctx.rect(left*ratio,top*ratio,width*ratio,height*ratio);
 ctx.clip();
 const {focus,isolated,byGroup}=plot.spec;
 for(const [c,r,members] of savedCells){
  const active=focus&&members.find(([id])=>id===focus);
  if(isolated&&!active)continue;
  const l=px(c),t=py(r+1);
  const db=isolated?active[1]:Math.max(...members.map(([,v])=>v));
  ctx.fillStyle=byGroup?(members.length>1?overlapColor:groupColor(members[0][0])):detectionColor(db);
  const w=Math.max(1,px(c+1)-l),h=Math.max(1,py(r)-t);
  ctx.fillRect(l,t,w,h);
  plot.groupHits.push([l,t,w,h,members]);
 }
 ctx.restore();
}
const modeCaption=$('detectionCaption').textContent;
const key=$('detectionKey');
const picker=$('meteorGroup'),isolate=$('isolateGroup');
function updateGroupKey(groups,focus,byGroup){
 key.replaceChildren();
 function swatch(color,label){
  const item=document.createElement('span'),chip=document.createElement('i');
  item.style.whiteSpace='nowrap';
  chip.style.cssText='display:inline-block;width:1em;height:.8em;margin:0 .3em 0 .8em;background:'+color;
  item.append(chip,label);
  key.append(item);
 }
 if(byGroup){
  key.append('Saved groups');
  for(const {id} of groups.slice(0,24))swatch(groupColor(id),'#'+id);
  if(groups.length>24)key.append(' · '+(groups.length-24)+' more');
  swatch(overlapColor,'Shared cell');
 }else{
  key.append('Peak SNR (dB)');
  for(const [db] of detectionScale)swatch(detectionColor(db),String(db)+(db===40?'+':''));
 }
 if(focus)key.append(' · Inspecting #'+focus+' · updates paused');
}
function focusGroup(){
 const plot=plots.get('detectionOriginal');
 if(!plot?.spec.savedCells)return;
 const bounds=groupBounds(plot.spec.field,plot.spec.savedCells,Number(picker.value));
 plot.viewport.reset();
 if(bounds)plot.viewport.zoom_box(...bounds);
 void drawDetectionOverview();
 if(!bounds)void refreshDetectionOverview();
}
picker.onchange=focusGroup;
for(const [button,step] of [['prevGroup',-1],['nextGroup',1]]){
 $(button).onclick=()=>{
  const n=picker.options.length-1;
  if(!n)return;
  picker.selectedIndex=picker.selectedIndex===0?(step===1?1:n):1+(picker.selectedIndex-1+step+n)%n;
  focusGroup();
 };
}
isolate.onchange=$('meteorColor').onchange=()=>void drawDetectionOverview();
let modePacket;
function showDownload(file){
 $('mfDownload').href='detection/'+file;
 $('mfDownload').hidden=false;
}
async function refreshDetectionOverview(){
 if(isEchoView()||picker.value)return;
 const view=$('detectionView').value,file=view==='live'?'overview.json':'mesomode.json';
 try{
  const packet=await json('detection/'+file);
  if(view!==$('detectionView').value||picker.value)return;
  modePacket=packet;
  await drawDetectionOverview();
  if(view===$('detectionView').value)showDownload(file);
 }catch(error){if(view===$('detectionView').value)message('detectionOverviewStatus','Matched-filter view delayed · '+error.message);}
}
async function drawDetectionOverview(){
 const d=modePacket;if(!d||isEchoView())return;
 const selected=$('detectionOverviewBeam').value;
 const {values,cells,groups}=detectionField(d,selected);
 const count=groups.length,byGroup=$('meteorColor').value==='group';
 const focus=Number(picker.value);
 if(byGroup)cells.sort((a,b)=>a[2].length-b[2].length);
 else cells.sort((a,b)=>Math.max(...a[2].map(m=>m[1]))-Math.max(...b[2].map(m=>m[1])));
 picker.replaceChildren(new Option('All groups',''),...groups.map(({id,size})=>new Option('#'+id+' · '+size+' cells',String(id))));
 picker.value=focus?String(focus):'';
 $('prevGroup').disabled=$('nextGroup').disabled=!count;
 isolate.disabled=!focus;
 if(!focus)isolate.checked=false;
 updateGroupKey(groups,focus,byGroup);
 await draw('detectionOriginal',{
  bounds:[d.x[0],d.y[0],d.x.at(-1),d.y.at(-1)],xlabel:'Time (UTC)',ylabel:'Slant range (km)',
  utc_origin_seconds:d.epoch_unix_s,
  series:[],savedCells:cells,focus,isolated:isolate.checked,byGroup,
  field:{x:d.x,y:d.y,values,limits:[d.display_floor_db,20],palette:'gray_r',missing_color:'#e1e9ef',label:'Search peak above background (dB)'}
 });
 const seconds=d.end_unix_s-d.epoch_unix_s;
 const delay=' · '+dataAge(new Date(d.end_unix_s*1000).toISOString())+' old'+(d.represented_pulses?' · '+d.represented_pulses.toLocaleString()+' pulses':'');
 $('detectionOverviewStatus').classList.toggle('stale',Date.now()/1000-d.end_unix_s>900);
 message('detectionOverviewStatus',`${utc(d.epoch_unix_s)} to ${utc(d.end_unix_s).slice(11)} · ${seconds.toFixed(1)} s · ${count} saved detections in view${delay}`);
}
$('detectionOverviewBeam').onchange=()=>{
 const d=modePacket;
 if(picker.value&&d&&!detectionField(d,$('detectionOverviewBeam').value).groups.some(g=>g.id===Number(picker.value))){
  picker.value='';
  plots.get('detectionOriginal')?.viewport.reset();
 }
 void drawDetectionOverview().catch(e=>message('detectionOverviewStatus',e.message));
};
$('detectionView').onchange=()=>{
 const echo=isEchoView();
 picker.value='';
 modePacket=null;$('mfDownload').hidden=true;
 for(const id of ['detectionEchoControls','detectionStatus','detectionReview'])$(id).hidden=!echo;
 for(const id of ['detectionOverviewControls','detectionOverviewStatus'])$(id).hidden=echo;
 key.hidden=echo;
 message('detectionCaption',echo?'Darker echoes are stronger. Blue-gray bands mark times with no sampled pulse in this beam.':modeCaption);
 const id=echo?'detectionStatus':'detectionOverviewStatus';
 plots.get('detectionOriginal')?.reset();
 message(id,'Loading…');
 const target=echo?(detectionSelected?loadDetectionFrame():refreshDetectionDiagnostics()):refreshDetectionOverview();
 void target.catch(e=>message(id,e.message));
};

async function refreshMeteorPositions(){
 try{
  const d=await json('detection/positions.json');
  const extent=d.points.reduce((limit,[x,y])=>Math.max(limit,Math.abs(x)*1.05,Math.abs(y)*1.05),46);
  const series=['-10','-3'].map((gain,i)=>({
   name:gain+' dB beam gain',color:i?'#7b2f14':'#b46a06',line:true,radius:0,line_width:i?2:1.6,
   points:beamContours[gain].flatMap(line=>[[null,null],...line])
  }));
  series.unshift({name:'Fitted meteors',color:'#1264a7',line:false,radius:1.35,points:d.points});
  await draw('meteorPositions',{bounds:[-extent,-extent,extent,extent],equal_aspect:true,
   xlabel:'East–west position (km)',ylabel:'North–south position (km)',series});
  const delay=Date.now()/1000-d.end_unix_s>1800?' · Position feed delayed':'';
  message('meteorPositionsStatus',`${utc(d.start_unix_s)} to ${utc(d.end_unix_s)} · ${d.points.length} saved fits${delay}`);
 }catch(error){message('meteorPositionsStatus',`Meteor positions unavailable: ${error.message}`);}
}

$('latestMF').onclick=()=>{$('detectionView').value='live';$('detectionView').onchange();};
$('latestEcho').onclick=()=>{
 followLatestEcho=true;detectionSelected='';$('detectionView').value='echo';$('detectionView').onchange();
};
void refresh();
setInterval(()=>void refresh(),300_000);
setInterval(()=>{if(!document.hidden&&!refreshing)void refreshBackup();},60_000);
