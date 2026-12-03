const el=id=>document.getElementById(id);
const canvas=el('animation'), ctx=canvas.getContext('2d');
let pair, timer, first=true;
function paint(commands){
  const narrow=canvas.clientWidth<740, scale=narrow?2:1.5;
  const w=narrow?420:W, h=narrow?1280:H;
  if(canvas.width!==w*scale || canvas.height!==h*scale){
    canvas.width=w*scale;
    canvas.height=h*scale;
  }
  ctx.setTransform(scale,0,0,scale,0,0);
  ctx.fillStyle='white';
  ctx.fillRect(0,0,w,h);
  function draw(){
    for(const [op,a,b,c,d,e,f] of commands){
      if(op==='rect'){
        ctx.fillStyle=e;
        // Round both ends in device pixels to avoid seams between pixels.
        const fit=x=>Math.round(x*scale)/scale;
        ctx.fillRect(fit(a),fit(b),fit(a+c)-fit(a),fit(b+d)-fit(b));
      }else if(op==='text'){
        ctx.font=d+'px system-ui';
        ctx.textAlign=f;ctx.textBaseline='middle';ctx.fillStyle=e;
        ctx.fillText(c,a,b);
      }else if(op==='dot'){
        ctx.beginPath();ctx.arc(a,b,c,0,2*Math.PI);ctx.fillStyle=d;ctx.fill();
      }else if(op==='path'){
        ctx.beginPath();ctx.moveTo(...a[0]);
        a.slice(1).forEach(p=>ctx.lineTo(...p));
        ctx.strokeStyle=b;ctx.lineWidth=c;ctx.stroke();
      }
    }
  }
  if(!narrow){draw();return}
  // Stack the same graph segments on small displays.
  function crop(x,y,w,h,u,v){
    ctx.save();ctx.beginPath();ctx.rect(u,v,w,h);ctx.clip();
    ctx.translate(u-x,v-y);draw();ctx.restore();
  }
  crop(0,6,245,86,0,0);crop(503,6,165,86,245,0);
  for(let i=0;i<2;i++){
    const y=142+212*i, top=90+i*558;
    crop(0,y,395,212,8,top);
    crop(795,y+27,395,146,20,top+208);
    crop(400,y+19,390,190,14,top+356);
  }
  crop(770,571,415,66,0,1208);
}
function drawFrame(){
  const k=+el('frame').value, {g,frames}=pair[1], m=frames[k].m;
  paint(scene(pair,k));
  el('counter').value=(k+1)+' / 128';
  el('play').textContent=timer?'暂停':first||k===127?'从头播放':'播放';
  el('balance').textContent='下行当前　反馈 '+fmt(Math.tanh(g*m))+'　减去 m ('+fmt(m)+')　得到 τ dm/dt = '+fmt(drift(g,m));
}
function stop(){
  clearTimeout(timer);timer=null;
}
function crossings(g,star){
  const x=m=>197+151*m,y=v=>134-87*v;
  const points=Array.from({length:321},(_,k)=>{
    const m=k/160-1;
    return [x(m),y(Math.tanh(g*m))];
  });
  const nodes=star?[-star,0,star]:[0];
  el('zoomGain').value=g;
  el('slope').value=g.toFixed(2);
  el('crossings').innerHTML=`
    <g font-size="17" fill="#233f49">
      <text x="39" y="22" fill="#306f78">反馈 tanh(λm)</text>
      <text x="231" y="22" fill="#96502e">泄漏 m</text>
      <text x="369" y="139">m</text>
      <text x="20" y="140">−1</text><text x="350" y="140">1</text>
      <text x="178" y="51">1</text><text x="166" y="228">−1</text>
    </g>
    <path d="M46,134H348 M197,47V221" stroke="#adc1c5"/>
    <line x1="46" y1="221" x2="348" y2="47" stroke="#96502e" stroke-width="2"/>
    <polyline points="${points.join(' ')}" stroke="#306f78" stroke-width="3" fill="none"/>
    ${nodes.map(m=>`<circle cx="${x(m)}" cy="${y(m)}" r="5" stroke="#233f49"
      stroke-width="2" fill="${star && !m?'white':'#233f49'}"/>`).join('')}`;
  el('local').textContent=star?
    '沿图案方向，零态附近的小偏差以 +'+fmt(g-1)+'/τ 的速率增长。到了心形附近，同一方向的速率变为 '+fmt(g*(1-star**2)-1)+'/τ，偏差会衰减。':'';
}
el('zoomGain').oninput=()=>{el('gain').value=el('zoomGain').value;first=true;prepare()};
function prepare(){
  stop();
  const g=+el('gain').value, damage=+el('damage').value, kick=+el('kick').value;
  pair=[track(.8,damage,kick),track(g,damage,kick)];
  el('value').value=g.toFixed(2);
  el('damageOut').value=damage+' / 256';
  el('kickOut').value=kick+' / 256';
  const star=pair[1].star;
  crossings(g,star);
  el('roots').textContent=star?
    '当前下行有三个不动点。0 不稳定，±'+fmt(star)+' 稳定。正值对应心形，负值对应反色心形。':
    g===1?'当前下行处在临界点。零态仍吸引附近状态，但靠近它时衰减很慢。':
    '当前下行只有一个不动点，所有活动最终降至 0。';
  drawFrame();
}
function tick(k){
  el('frame').value=k;
  timer=k===127?null:setTimeout(()=>tick(k+1),duration(k));
  drawFrame();
}
el('play').onclick=()=>{
  if(timer){stop();drawFrame();return}
  const k=+el('frame').value, start=first||k===127?0:k;
  first=false;tick(start);
};
el('again').onclick=()=>{stop();first=false;tick(63)};
el('frame').oninput=()=>{stop();first=false;drawFrame()};
for(const id of ['gain','damage','kick'])el(id).oninput=()=>{first=true;prepare()};
el('preset').onclick=()=>{
  el('gain').value=1.5;el('damage').value=96;el('kick').value=64;
  first=false;prepare();tick(0);
};
window.addEventListener('resize',drawFrame);
prepare();
