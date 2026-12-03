const el=id=>document.getElementById(id);
const blue='#317781', brown='#a55831', pale='#dae4e7';
const x=i=>46+i*21;
const text=(u,v,s)=>`<text x="${u}" y="${v}">${s}</text>`;
const line=(a,b,c,d,color=pale)=>`<line x1="${a}" y1="${b}" x2="${c}" y2="${d}" stroke="${color}"/>`;
const circle=(a,b,c,r=5)=>`<circle cx="${a}" cy="${b}" r="${r}" fill="${c}"/>`;
function axes(ticks,y,horizontal,vertical){
  let s=text(10,19,vertical)+text(294,219,horizontal);
  for(const v of ticks)s+=text(14,y(v)+5,v)+line(x(0),y(v),x(15),y(v));
  for(const i of [0,3,7,11,15])s+=text(x(i)-6,197,i+1);
  return s;
}
function pixels(id,r,p){
  const ctx=el(id).getContext('2d');
  r.forEach((v,i)=>{
    const a=10*(i%16),b=10*Math.floor(i/16);
    const colors=v>0?[35,80,94]:[255,255,255];
    ctx.fillStyle='rgb('+colors.map(c=>Math.round(165+(c-165)*Math.abs(v))).join(',')+')';
    ctx.fillRect(a,b,10,10);
    if(p && v*p[i]<=0){
      ctx.fillStyle='#ec8334';ctx.beginPath();ctx.arc(a+5,b+5,2.5,0,2*Math.PI);ctx.fill();
    }
  });
}
function options(id,n){
  const elem=el(id), previous=elem.selectedIndex;
  elem.replaceChildren(...Array.from({length:n},(_,j)=>new Option(j+1,j)));
  elem.selectedIndex=Math.max(0,Math.min(previous,n-1));
}
function draw(){
  const group=banks[el('kind').value], bank=group[el('rep').value];
  const p=Number(el('load').value), row=bank.rows[p-1];
  const detail=group===banks.iid && bank===group[0];
  el('details').hidden=!detail;
  el('hint').hidden=detail;
  if(detail)el('detailPlot').src='spectra/'+p+'.png';
  el('num').value=p;
  el('count').textContent=`当前组　写入 ${p} 幅　·　λ > 1 有 ${row.k} 个　·　可靠找回 ${row.recalled} 幅`;
  const y=v=>174-46*v;
  let s=axes([0,1,2,3],y,'谱的序号','λ')+line(x(0),y(1),x(15),y(1),brown);
  row.eig.forEach((v,j)=>s+=`<g><title>λ = ${v.toFixed(6)}</title>${circle(x(j),y(v),j<row.k?blue:'#8c979b')}</g>`);
  el('spectrum').innerHTML=s;
  el('zeros').textContent=`棕线为 1。其余 ${128-p} 个特征值为零，省略。序号与图案编号无关。`;
  const t=v=>174-8.6*v;
  let curve=axes([0,4,8,12,16],t,'写入数 P','个数')+
    line(x(0),t(1),x(15),t(16),'#919ea3')+line(x(p-1),t(16),x(p-1),t(0),'#919ea3');
  const labels=[];
  for(const [key,color,dash,title] of [['k',blue,'','实线 K · λ > 1'],['recalled',brown,'6 4','虚线 R · 找回']]){
    const means=bank.rows.map((_,i)=>group.reduce((s,b)=>s+b.rows[i][key],0)/group.length);
    const pts=means.map((v,i)=>[x(i),t(v)]);
    curve+=`<polyline points="${pts.join(' ')}" fill="none" stroke="${color}" stroke-width="3" stroke-dasharray="${dash}"/>`+
      circle(...pts[p-1],color,dash?4:7);
    labels.push(`<span style="color:${color}">${title}　${means[p-1].toFixed(1)}</span>`);
  }
  el('trend').innerHTML=curve;el('mean').innerHTML=labels.join('　');
  options('target',p);
  const j=+el('target').value, goal=bank.target[j], end=row.final[j].map(v=>v/1000);
  pixels('original',goal);pixels('cue',bank.cue[j],goal);pixels('final',end,goal);
  const wrong=end.filter((v,i)=>v*goal[i]<=0).length;
  el('score').textContent=`通过 ${row.hits[j]} / 4 次　·　第 1 次错 ${wrong} 格　·　${row.firstOk[j]?'通过':'未通过'}`;
}
let timer=null;
function stop(){
  clearInterval(timer);timer=null;
  el('play').textContent='从 1 幅播放';
}
el('play').onclick=()=>{
  if(timer){stop();return}
  el('load').value=1;draw();el('play').textContent='停止';
  timer=setInterval(()=>{
    el('load').stepUp();draw();
    if(+el('load').value===16)stop();
  },850);
};
options('rep',banks.iid.length);
for(const id of ['load','target','kind','rep'])el(id).oninput=()=>{stop();draw()};
draw();

// First block positive represents each global sign pair once.
for(let i=0;i<8;i++){
  const signs=[1,...[4,2,1].map(mask=>(i&mask)?-1:1)];
  const stored=signs.reduce((a,b)=>a*b,1)>0;
  const tile=document.createElement('span');
  tile.textContent=signs.map(s=>s>0?'＋':'－').join('');
  el(stored?'stored':'other').append(tile);
}
