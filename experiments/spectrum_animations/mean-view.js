const el = id => document.getElementById(id);
const {n, counts, alphas, means, presets} = spectrumGrid;
const choices = {ne: counts, va: alphas, me: means};
const colors = ['#376e78', '#805e82'];
const muted = '#aab9ba';
const boundary = '#a18160';
let timer, active;

function surface(id) {
  const ctx = el(id).getContext('2d');
  ctx.setTransform(2,0,0,2,0,0);
  ctx.clearRect(0,0,360,350);
  ctx.fillStyle='#46595e';
  ctx.font='14px system-ui';
  return ctx;
}
function line(ctx,x,y,endX,endY,color=muted,width=1) {
  ctx.strokeStyle=color;
  ctx.lineWidth=width;
  ctx.beginPath();
  ctx.moveTo(x,y);
  ctx.lineTo(endX,endY);
  ctx.stroke();
}
function circle(ctx,x,y,r,color,filled=false) {
  ctx.beginPath();
  ctx.arc(x,y,r,0,2*Math.PI);
  ctx.lineWidth=1.5;
  if(filled){
    ctx.fillStyle=color;
    ctx.fill();
  }else{
    ctx.strokeStyle=color;
    ctx.stroke();
  }
}
function scatter(id,points,limit,metric,peak,color) {
  const ctx=surface(id);
  points=points.flatMap(([x,y])=>y===0?[[x,0]]:[[x,y],[x,-y]]);
  const scale=145/limit;
  line(ctx,30,170,330,170);
  line(ctx,180,20,180,320);
  ctx.fillText('Re',333,174);
  ctx.fillText('Im',187,19);
  ctx.fillText('−'+limit,21,191);
  ctx.fillText(limit,315,191);
  circle(ctx,180,170,scale,boundary);
  for(const point of points){
    const x=180+point[0]*scale, y=170-point[1]*scale;
    circle(ctx,x,y,2.4,color,true);
    if(Math.abs(metric(point)-peak)<1e-6) circle(ctx,x,y,6,color);
  }
  el(id+'Value').value=peak.toFixed(3);
}
function plotTrend(axis,index,peaks) {
  const ctx=surface('trend');
  const values=choices[axis].map(v=>axis==='ne'?v/n:v);
  const ticks=axis==='va'?values.map(Math.log):values;
  const x=k=>45+282*(ticks[k]-ticks[0])/(ticks.at(-1)-ticks[0]);
  const low=Math.min(1,...peaks.flat()), high=Math.max(1,...peaks.flat());
  const pad=Math.max(.04,(high-low)*.12);
  const y=v=>283-235*(v-low+pad)/(high-low+2*pad);
  for(const v of [low-pad,(high+low)/2,high+pad]){
    line(ctx,45,y(v),327,y(v),'#e0e6e6');
    ctx.fillText(v.toFixed(2),4,y(v)+4);
  }
  line(ctx,45,y(1),327,y(1),boundary);
  line(ctx,x(index),48,x(index),283);
  ctx.fillText(el('metric').value==='radius'?'max |λ|':'max Re(λ)',45,27);
  ctx.textAlign='center';
  for(const k of [0,axis==='va'?alphas.indexOf(1):Math.floor(values.length/2),values.length-1])
    ctx.fillText(Number(values[k].toFixed(3)),x(k),308);
  ctx.fillText({ne:'f',va:'α · log',me:'μE'}[axis],186,334);
  for(const [j,color] of colors.entries()){
    peaks.forEach((pair,k)=>{
      if(k>0)line(ctx,x(k-1),y(peaks[k-1][j]),x(k),y(pair[j]),color,2);
      if(k===index) circle(ctx,x(k),y(pair[j]),5,color,true);
    });
  }
  ctx.textAlign='start';
}
// Reuse the current slice while scrubbing. Compute custom scans in short
// batches so switching axes can discard stale work without blocking the UI.
function loadSlice(axis,indices){
  const fixed=Object.keys(choices).filter(id=>id!==axis);
  const key=[axis,...fixed.map(id=>indices[id])].join('/');
  if(active?.key===key)return active;
  const preset=presets[axis];
  if(fixed.every(id=>indices[id]===preset.start[id])){
    active={key,frames:preset.frames,ready:true};
    return active;
  }
  const job={key,frames:[],ready:false};
  active=job;
  let row, next=0;
  job.solve=k=>{
    if(!job.frames[k]){
      const p={...indices,[axis]:k};
      const pair=pairedSpectra(counts[p.ne],alphas[p.va],means[p.me],row);
      if(axis==='me')row=pair[1];
      job.frames[k]=pair;
    }
    return job.frames[k];
  };
  function batch(){
    if(active!==job)return;
    try{
      for(let j=0;j<6 && next<choices[axis].length;j++) job.solve(next++);
      if(next<choices[axis].length)setTimeout(batch,0);
      else{job.ready=true;draw()}
    }catch(error){failed(error)}
  }
  setTimeout(batch,0);
  return job;
}
function failed(error){
  console.error(error);
  active=null;
  pause();
  for(const id of ['raw','row','trend'])surface(id);
  el('rawValue').value=el('rowValue').value='—';
  el('frame').value='求谱失败，请调整参数';
}
function draw() {
  const axis=el('axis').value;
  const indices=Object.fromEntries(Object.keys(choices).map(id=>[id,Number(el(id).value)]));
  const index=indices[axis];
  el('frame').value=(index+1)+' / '+choices[axis].length+' 帧';
  const ne=counts[indices.ne], mean=means[indices.me];
  el('fOut').value=ne?ne+'/'+n:'0 · 零均值参照';
  el('aOut').value=Number(alphas[indices.va].toPrecision(5));
  el('eOut').value=mean.toFixed(4);
  el('iOut').value=(-mean*ne/(n-ne)).toFixed(4);
  const job=loadSlice(axis,indices);
  let slice;
  try{slice=job.ready?job.frames:[job.solve(index)]}
  catch(error){failed(error);return}
  const selected=job.ready?index:0;
  const metric=el('metric').value==='radius'?p=>Math.hypot(...p):p=>p[0];
  const peaks=slice.map(pair=>pair.map(points=>Math.max(...points.map(metric))));
  // Keep both axes fixed across the entire parameter slice.
  const extent=Math.max(1,...slice.flat(2).map(p=>Math.max(Math.abs(p[0]),Math.abs(p[1]))));
  const limit=Math.ceil(extent*11)/10;
  ['raw','row'].forEach((id,j)=>scatter(id,slice[selected][j],limit,metric,peaks[selected][j],colors[j]));
  if(job.ready)plotTrend(axis,index,peaks);
  else surface('trend').fillText('正在计算扫描曲线…',105,170);
}
function pause(){
  clearTimeout(timer);
  timer=null;
  el('cycle').textContent='播放';
}
for(const [id,initial] of Object.entries({ne:48,va:.08,me:0})){
  el(id).min=0;
  el(id).max=choices[id].length-1;
  el(id).value=choices[id].indexOf(initial);
  el(id).oninput=()=>{pause();el('axis').value=id;draw()};
}
el('axis').onchange=()=>{pause();draw()};
el('metric').onchange=draw;
function advance(delta){
  const axis=el('axis').value;
  const length=choices[axis].length;
  el(axis).value=(Number(el(axis).value)+delta+length)%length;
  draw();
}
function schedule(){
  const axis=el('axis').value;
  const atEnd=Number(el(axis).value)===choices[axis].length-1;
  timer=setTimeout(()=>{
    if(active?.ready)advance(1);
    if(active)schedule();
  },atEnd?850:60);
}
el('cycle').onclick=()=>{
  if(timer){pause();return}
  el('cycle').textContent='暂停';
  schedule();
};
el('previous').onclick=()=>{pause();advance(-1)};
el('next').onclick=()=>{pause();advance(1)};
for(const button of document.querySelectorAll('[data-scan]')){
  button.onclick=()=>{
    pause();
    const axis=button.dataset.scan;
    for(const [id,index] of Object.entries(presets[axis].start))el(id).value=index;
    el('axis').value=axis;
    el('metric').value='radius';
    draw();
    el('cycle').click();
  };
}
draw();
