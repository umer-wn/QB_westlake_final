for (const [id,max] of [['ev',.14**2/12],['iv',.35**2/12]]) {
  for (const ratio of [0,.25,1]) {
    const value = ratio*max;
    el(id).add(new Option(value.toFixed(5),value,false,ratio===1));
  }
}

function showMatrix(id, matrix) {
  const ctx=el(id).getContext('2d');
  matrix.forEach((row,i)=>row.forEach((w,j)=>{
    const light=100-65*Math.sqrt(Math.min(1,Math.abs(w)/.35));
    ctx.fillStyle='hsl('+(w<0?25:185)+' 25% '+light+'%)';
    ctx.fillRect(6*j,6*i,6,6);
  }));
}

const circular = circularMatrix(32);

function updateContrast() {
  plotSweep();
  const matrix=connections(32*Number(el('fraction').value),Number(el('ev').value),Number(el('iv').value));
  const random=shuffleInputs(matrix,12342);
  showMatrix('dale',matrix);showMatrix('shuffled',random);
  const matched = matchStrength(circular,matrix);
  showMatrix('circular',circular);
  showMatrix('matched',matched);
  const f = Number(el('fraction').value);
  el('balanceMean').textContent = '已连接边的期望均值 = f × 0.07 − (1 − f) × 0.175 = ' +
    (f*.07-(1-f)*.175).toFixed(5);
  const target = 5;
  const example = matrix[target].flatMap((w,j) => w === 0 ? [] :
    ['W('+(target+1)+','+(j+1)+')　'+w.toFixed(3)+' → '+random[target][j].toFixed(3)]);
  el('shuffleExample').textContent = example.join('　｜　');
  const drives=[cases.vertical.drive,cases.horizontal.drive];
  const rows=el('metrics');rows.replaceChildren();
  for(const [label,values] of [
    ['无反馈',visualMetrics(...drives.map(h=>trajectory(h,matrix,false).at(-1)))],
    ['E/I',matrixMetrics(drives,matrix)],['随机重排',matrixMetrics(drives,random)],
    ['圆律高斯',matrixMetrics(drives,circular)],['等总强度高斯',matrixMetrics(drives,matched)]
  ]){
    const row=rows.insertRow();
    for(const value of [label,...values.map(v=>v.toFixed(4))]) row.insertCell().textContent=value;
  }
}
function plotSweep() {
  const rows=sweepResults.filter(r=>Math.abs(r.e*.14**2/12-Number(el('ev').value))<1e-9 &&
    Math.abs(r.i*.35**2/12-Number(el('iv').value))<1e-9);
  const ctx=el('scanplot').getContext('2d');
  ctx.clearRect(0,0,640,205);ctx.font='14px system-ui';
  for(const [panel,title,min,max] of [[0,'平均活动',0,.30],[1,'竖横响应距离',.15,.20]]){
    const left=45+panel*314;
    ctx.fillStyle='#35494c';ctx.fillText(title,left,19);
    for(const tick of [min,(max+min)/2,max]){
      const y=157-112*(tick-min)/(max-min);
      ctx.strokeStyle='#dae2e0';ctx.beginPath();ctx.moveTo(left,y);ctx.lineTo(left+230,y);ctx.stroke();
      ctx.fillText(tick.toFixed(3),left-42,y+4);
    }
    for(const control of [0,1]){
      ctx.strokeStyle=control?'#997a68':'#527d82';ctx.fillStyle=ctx.strokeStyle;
      ctx.setLineDash(control?[5,4]:[]);ctx.beginPath();
      const points=rows.map(r=>[left+(r.f-.5)/.375*220,157-112*(r.averages[2*panel+control]-min)/(max-min)]);
      points.forEach(([x,y],k)=>k?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.stroke();ctx.setLineDash([]);
      rows.forEach((r,k)=>{
        const [x,y]=points[k];
        if(r.f===Number(el('fraction').value)){ctx.beginPath();ctx.arc(x,y,4,0,2*Math.PI);ctx.fill()}
        if(!control)ctx.fillText(String(r.f),x-8,184);
      });
    }
  }
}
for(const id of ['fraction','ev','iv']) el(id).onchange=updateContrast;
el('shift').addEventListener('input',updateContrast);
updateContrast();
