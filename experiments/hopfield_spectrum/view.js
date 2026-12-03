const el=id=>document.getElementById(id);
const V=Array.from({length:64},(_,i)=>i%4<2?1:-1);
const H=V.map((_,i)=>V[Math.floor(i/8)]);
const names=['竖纹 · 正反馈','横纹 · 同谱对照','竖纹 · 负反馈','竖纹 · 固定弱反馈'];
const times=Array.from({length:128},(_,k)=>24*(k/127)**1.5);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)/64;
const fmt=x=>(Math.abs(x)<.0005?0:x).toFixed(3);
const ink='#306876', light='#c6d4d8', rust='#ae6844';
const line=(x,y,u,v,c=light,dash='')=>`<line x1="${x}" y1="${y}" x2="${u}" y2="${v}" stroke="${c}" stroke-dasharray="${dash}"/>`;
const point=(x,y,r=4,c=ink)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${c}"/>`;
const label=(x,y,s)=>`<text x="${x}" y="${y}">${s}</text>`;
const path=(p,c=ink)=>`<polyline points="${p.join(' ')}" fill="none" stroke="${c}" stroke-width="2.5"/>`;

function pixels(id,r){
  const ctx=el(id).getContext('2d');
  r.forEach((a,j)=>{
    const rgb=a>0?[48,104,118]:[174,104,68];
    ctx.fillStyle='rgb('+rgb.map(b=>Math.round(238+(b-238)*Math.abs(a))).join(',')+')';
    ctx.fillRect(j%8*12,Math.floor(j/8)*12,11,11);
  });
}

function simulate(cue,p,g){
  const m0=dot(cue,p), f=m=>-m+Math.tanh(g*m);
  let m=m0;
  return times.map((t,k)=>{
    if(k){
      const interval=t-times[k-1], steps=Math.ceil(interval/.04), dt=interval/steps;
      for(let i=0;i<steps;i++){
        const a=f(m), b=f(m+dt*a/2), c=f(m+dt*b/2), d=f(m+dt*c);
        m+=dt*(a+2*b+2*c+d)/6;
      }
    }
    const r=p.map((s,i)=>s*m+Math.exp(-t)*(cue[i]-s*m0));
    return {r,overlap:dot(r,V)};
  });
}

function root(g){
  if(g<=1)return 0;
  let lo=0, hi=1;
  for(let i=0;i<50;i++){
    const x=(lo+hi)/2;
    if(Math.tanh(g*x)>x)lo=x;
    else hi=x;
  }
  return hi;
}
function branch(g){
  const x=a=>43+148*a,y=m=>134-96*m;
  let marks=label(12,23,'长期重叠度')+label(358,255,'g');
  for(const m of [-1,0,1])marks+=label(12,y(m)+6,m)+line(43,y(m),339,y(m));
  for(const a of [0,1,2])marks+=label(x(a)-4,255,a);
  marks+=line(x(g),34,x(g),231,rust)+line(x(1),y(0),x(2),y(0),ink,'5 4');
  const b=root(g);
  for(const sign of [1,-1]){
    marks+=path(Array.from({length:401},(_,i)=>[x(i/200),y(sign*root(i/200))]));
    marks+=point(x(g),y(sign*b),5,rust);
  }
  el('branch').innerHTML=marks;
  el('stability').textContent=g>1?
    `稳定重叠度 ±${fmt(b)}，此处 τJ 的最大实部 ${fmt(g*(1-b*b)-1)}`:
    g===1?'临界点，零态仍缓慢吸引附近状态':'只有零态稳定';
}
function prior(){
  const {upper,far,radius,right}=recallData.ei;
  const x=a=>155+46*a,y=b=>135-46*b;
  let marks=line(70,135,275,135)+line(155,16,155,251)+line(x(1),15,x(1),251,rust)
    +label(278,141,'Re λ')+label(93,20,'Im λ')+label(212,23,'Re λ = 1')
    +`<circle cx="155" cy="135" r="46" fill="none" stroke="${rust}"/>`;
  for(const [a,b] of upper){
    for(const z of b?[b,-b]:[0])marks+=point(x(a),y(z),b===far[1]?5:2.4,b===far[1]?rust:ink);
  }
  el('ei').innerHTML=marks+label(18,54,'最远共轭对')+line(115,46,x(far[0])-6,y(far[1]),rust);
  el('eiText').textContent=`最大模 ${fmt(radius)}，最大实部 ${right.toFixed(5)}`;
}

let tracks,timer;
function prepare(){
  const g=+el('gain').value, flips=+el('noise').value, cue=V.slice();
  recallData.order.slice(0,flips).forEach(j=>cue[j]*=-1);
  pixels('cue',cue);
  el('gainOut').value=g.toFixed(2);
  el('noiseOut').value=flips+' / 64';
  tracks=[g,g,-g,.8].map((s,j)=>{
    el('val'+j).textContent='λ = '+s.toFixed(2)+'，其余 63 个为 0';
    return simulate(cue,j===1?H:V,s);
  });
  branch(g);
  draw();
}
function draw(){
  const k=+el('time').value;
  el('timeOut').value=times[k].toFixed(2);
  el('play').textContent=timer?'暂停':k===127?'从头播放':'播放';
  tracks.forEach((track,j)=>{
    const points=track.map((q,i)=>[39+272*times[i]/24,48-34*q.overlap]);
    let marks='';
    for(const a of [1,0,-1]){
      const y=48-34*a;
      marks+=line(39,y,311,y)+label(9,y+5,a);
    }
    el('plot'+j).innerHTML=marks+label(37,104,0)+label(287,104,'24 τ')+
      path(points,light)+path(points.slice(0,k+1))+point(...points[k]);
    pixels('state'+j,track[k].r);
    el('read'+j).textContent='目标重叠度 '+fmt(track[k].overlap);
  });
}
function stop(){
  clearTimeout(timer);
  timer=null;
}
function playFrame(){
  const k=+el('time').value;
  if(k===127)stop();
  else timer=setTimeout(()=>{el('time').value=k+1;playFrame()},k?60:650);
  draw();
}
el('play').onclick=()=>{
  if(timer){stop();draw();return}
  if(+el('time').value===127)el('time').value=0;
  playFrame();
};
el('time').oninput=()=>{stop();draw()};
el('gain').oninput=el('noise').oninput=()=>{stop();prepare()};
el('rows').innerHTML=names.map((name,j)=>`<div class="row">
<div><strong>${name}</strong><br><span id="val${j}"></span><br><span id="read${j}"></span></div>
<canvas width="96" height="96" id="state${j}" aria-label="${name}当前活动"></canvas>
<svg role="img" aria-label="${name}目标重叠度随时间变化" viewBox="0 0 330 110" id="plot${j}"></svg></div>`).join('');
el('scores').innerHTML=[...recallData.results,recallData.binary].map((d,j)=>
  `<tr><td>${names[j]||'竖纹 · 二值 Hopfield'}</td><td>${d.radius?d.radius.toFixed(6):Math.abs(d.g)}</td><td>${d.hits} / 256</td></tr>`
).join('');
pixels('goal',V);
prior();
prepare();

const bg=recallData.background;
for(const id of ['w','jac']){
  const weights=id==='w', cutoff=weights?1:0;
  const x=a=>(weights?90:280)+143*a,y=b=>69-143*b;
  const right=Math.max(...bg[id].map(([a])=>a));
  let marks=line(30,69,350,69)+line(x(cutoff),10,x(cutoff),122,rust);
  for(const a of weights?[0,1]:[-1,0])marks+=label(x(a)-6,146,a);
  if(weights)marks+=`<circle cx="90" cy="69" r="35.75" fill="none" stroke="${rust}"/>`;
  for(const [a,b] of bg[id])marks+=point(x(a),y(b),a===right?5:2.2,a===right?rust:ink);
  el(id).innerHTML=marks+label(x(right)-18,48,fmt(right));
}
pixels('recovered',bg.r);
el('bgText').textContent='恢复竖纹 · 目标重叠度 '+fmt(bg.overlap);
