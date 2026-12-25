export function age(iso, now=Date.now()){
 const seconds=(now-Date.parse(iso))/1000;
 if(!Number.isFinite(seconds))return 'unknown';
 if(seconds< -120)return 'clock ahead';
 const m=Math.max(0,Math.floor(seconds/60));
 return m<1?'<1 min':m<60?m+' min':Math.floor(m/60)+' h '+m%60+' min';
}
export function transferState(c){
 const code=c.last_rsync_exit_code??c.last_recorded_rsync_exit_code;
 const last=code==null?'No result':Number(code)===0?'OK':Number(code)===30?'Timed out (30)':'Failed ('+code+')';
 return last+(c.rsync_active?' · '+(Number(code)>0?'retry active':'running'):'');
}
export function transferSummary(report, previous, now=Date.now()){
 const channels=report.channels||[];
 const updated=Date.parse(report.generated_utc);
 const stale=!Number.isFinite(updated)||now-updated>15*60000||updated>now+120000;
 const failures=channels.filter(c=>Number(c.last_rsync_exit_code??c.last_recorded_rsync_exit_code)>0).length;
 const comparable=previous&&Date.parse(previous.generated_utc)<updated;
 const moved=channels.filter(c=>Date.parse(c.newest_entry_utc)>Date.parse(previous?.channels?.find(p=>p.channel===c.channel)?.newest_entry_utc));
 const latest=channels.map(c=>Date.parse(c.newest_entry_utc)).filter(Number.isFinite);
 const lag=latest.length?now-Math.max(...latest):Infinity;
 const state=stale?'Report delayed':!latest.length?'No records':failures?'Transfer errors':lag>3600000?'Data delayed':comparable&&moved.length?'New data received':'Last transfers checked';
 const detail=comparable?moved.length?moved.length+(moved.length===1?' channel':' channels')+' advanced since previous report':'No newer records since previous report':'';
 return {warning:stale||failures>0||lag>3600000,text:[state,failures?failures+' of '+channels.length+' last attempts failed':'',detail,'report age '+age(report.generated_utc,now)].filter(Boolean).join(' · ')};
}
export const newestFirst=frames=>[...frames].sort((a,b)=>b.epoch_unix_s-a.epoch_unix_s);
