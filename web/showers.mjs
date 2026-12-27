// IAU MDC S_LoR and LaR are already Sun-centred. Match iau_meteor_showers
// activity windows and average only solutions active at the observation time.
const rad=Math.PI/180;
const wrap=a=>((a%360)+360)%360;
export function solarLongitude(seconds){
 const t=(seconds/86400+2440587.5-2451545)/36525;
 const m=(357.52911+35999.05029*t-.0001537*t*t)*rad;
 const c=(1.914602-.004817*t-.000014*t*t)*Math.sin(m)
   +(.019993-.000101*t)*Math.sin(2*m)+.000289*Math.sin(3*m);
 return wrap(280.46646+36000.76983*t+.0003032*t*t+c-.00569-.00478*Math.sin((125.04-1934.136*t)*rad));
}
export function active(rows,sun){
 const groups=new Map();
 for(const [code,name,start,end,peak,lon,lat] of rows){
  const visible=start!=null && end!=null
    ? wrap(sun-start)<=wrap(end-start)
    : peak!=null && Math.abs(wrap(sun-peak+180)-180)<=5;
  if(!visible)continue;
  if(!groups.has(code))groups.set(code,{code,name,x:0,y:0,sum:0,n:0});
  const g=groups.get(code);
  g.x+=Math.cos(lon*rad);g.y+=Math.sin(lon*rad);g.sum+=lat;g.n++;
 }
 return Array.from(groups.values(),g=>({code:g.code,name:g.name,lon:wrap(Math.atan2(g.y,g.x)/rad),lat:g.sum/g.n}));
}

// Normalized west-positive Hammer coordinates in Rustplotlib's bottom-up viewport.
export function hammer(lon,lat){
 const a=-(wrap(lon-270+180)-180)*rad/2,p=lat*rad;
 const k=.5/Math.sqrt(1+Math.cos(p)*Math.cos(a));
 return [.5+k*Math.cos(p)*Math.sin(a),.5+k*Math.sin(p)];
}

export function showerOverlay(plot,catalogue){
 const mode=document.getElementById('showerMode'),info=document.getElementById('showerInfo');
 const layer=document.createElement('canvas');
 layer.style.cssText='position:absolute;inset:0;pointer-events:none';
 layer.setAttribute('aria-hidden','true');
 plot.canvas.after(layer);
 let points=[],time;
 function paint(){
  layer.hidden=mode.value==='off';
  layer.style.display=layer.hidden?'none':'block';
  if(layer.hidden)return;
  const [left,top,w,h]=plot.rect,[x0,y0,x1,y1]=plot.viewport.bounds();
  layer.width=plot.canvas.width;layer.height=plot.canvas.height;
  layer.style.width=plot.canvas.style.width;layer.style.height=plot.canvas.style.height;
  const ctx=layer.getContext('2d');
  ctx.scale(layer.width/parseFloat(layer.style.width),layer.height/parseFloat(layer.style.height));
  ctx.translate(left,top);ctx.beginPath();ctx.rect(0,0,w,h);ctx.clip();
  const marks=points.map(s=>{
   const [u,v]=hammer(s.lon,s.lat);
   return {...s,x:(u-x0)*w/(x1-x0),y:(y1-v)*h/(y1-y0)};
  }).filter(s=>s.x>=0&&s.x<=w&&s.y>=0&&s.y<=h);
  ctx.font='bold 11px system-ui';ctx.textBaseline='middle';ctx.lineJoin='round';
  const boxes=marks.map(({x,y})=>[x-5,y-5,x+5,y+5]);
  for(const {code,x,y,working} of marks){
   const color=working?'#ffdb60':'#62ffff';
   ctx.beginPath();
   if(working)ctx.rect(x-3,y-3,6,6);else ctx.arc(x,y,4,0,Math.PI*2);
   ctx.strokeStyle='#000';ctx.lineWidth=3;ctx.stroke();
   ctx.strokeStyle=color;ctx.lineWidth=1.5;ctx.stroke();
   const width=ctx.measureText(code).width+4;
   for(const [l,t] of [[x+5,y-7],[x-width-5,y-7],[x-width/2,y-20],[x-width/2,y+6]]){
    if(l<0||t<0||l+width>w||t+14>h||boxes.some(([a,b,c,d])=>l<c&&l+width>a&&t<d&&t+14>b))continue;
    boxes.push([l,t,l+width,t+14]);
    ctx.lineWidth=3;ctx.strokeStyle='#000';ctx.strokeText(code,l+2,t+7);
    ctx.fillStyle=color;ctx.fillText(code,l+2,t+7);break;
   }
  }
 }
 function update(seconds){
  time=seconds;
  info.hidden=mode.value==='off';
  if(info.hidden){paint();return;}
  const sun=solarLongitude(time-12*3600);
  const established=active(catalogue.established,sun);
  const working=mode.value==='both'?active(catalogue.working,sun):[];
  points=[...established,...working.map(s=>({...s,working:true}))];
  info.querySelector('summary').textContent='○ '+established.length+' established'+
    (mode.value==='both'?' · □ '+working.length+' working':'')+' · λ☉ '+sun.toFixed(1)+'°';
  info.querySelector('ul').replaceChildren(...points.map(s=>{
   const item=document.createElement('li');
   item.textContent=(s.working?'□ ':'○ ')+s.code+' — '+s.name+' ('+s.lon.toFixed(1)+'°, '+s.lat.toFixed(1)+'°)';
   return item;
  }));
  paint();
 }
 // The shared renderer publishes the bounds after every draw, including resize.
 new MutationObserver(paint).observe(plot.root,{attributes:true,attributeFilter:['data-view-bounds']});
 try{const saved=localStorage.getItem('pansy-iau');if(['off','established','both'].includes(saved))mode.value=saved;}catch{}
 mode.onchange=()=>{try{localStorage.setItem('pansy-iau',mode.value);}catch{}update(time);};
 return update;
}
