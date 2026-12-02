const el = id => document.getElementById(id);
const fmt = n => n.toFixed(3);
const nameOf = j => (j < 24 ? 'E' : 'I') + (j < 24 ? j + 1 : j - 23);
const weights = connections();
let probe = 0;
let cases = {};
let visible = null;
let cell = 0;

function gray(value) {
  const v = Math.round(255 * Math.max(0, Math.min(1, value)));
  return 'rgb('+[v,v,v].join(',')+')';
}

// The magnified fields show the upper-left 20×20 sites of the same image.
function raster(canvas, values, span = side, originX = 0, originY = 0) {
  const ctx = canvas.getContext('2d'), unit = canvas.width / span;
  for (let y = 0; y < span; y++) {
    for (let x = 0; x < span; x++) {
      const i = ((y+originY+side)%side)*side + (x+originX+side)%side;
      ctx.fillStyle = gray(values[i]);
      ctx.fillRect(x*unit,y*unit,Math.ceil(unit),Math.ceil(unit));
    }
  }
}

function field(canvas, data, j) {
  raster(canvas,data.pixels,20);
  const ctx = canvas.getContext('2d'), unit = canvas.width/20;
  for (const [indices,channel,round] of [[fields[j].positive,data.on,true],[fields[j].negative,data.off,false]]) {
    for (const i of indices) {
      const x = (i%side+.5)*unit, y = (Math.floor(i/side)+.5)*unit;
      const strength = Math.min(1,channel[i]/.22);
      ctx.fillStyle = round ? 'hsl(188 27% '+(88-63*strength)+'%)' : 'hsl(24 27% '+(88-63*strength)+'%)';
      ctx.strokeStyle = '#34464a';
      ctx.beginPath();
      if (round) ctx.arc(x,y,unit*.39,0,2*Math.PI);
      else ctx.rect(x-unit*.35,y-unit*.35,unit*.7,unit*.7);
      ctx.fill(); ctx.stroke();
    }
  }
}

function inspect() {
  const {pixels,mean,on,off} = visible;
  const x = probe%side, y = Math.floor(probe/side);
  raster(el('pixels'),pixels);
  const ctx = el('pixels').getContext('2d');
  ctx.strokeStyle='#b07150';ctx.lineWidth=2;
  for(const dx of [-side,0,side]) for(const dy of [-side,0,side])
    ctx.strokeRect((x-3+dx)*6,(y-3+dy)*6,42,42);
  raster(el('zoom'),pixels,7,x-3,y-3);
  const zoom = el('zoom').getContext('2d');
  zoom.strokeStyle='#b07150';zoom.lineWidth=3;zoom.strokeRect(60,60,20,20);
  el('position').textContent='中心 ('+x+', '+y+')';
  const positive = fields[cell].positive.includes(probe);
  const negative = fields[cell].negative.includes(probe);
  const channel = positive ? 'ON' : 'OFF';
  const activity = positive ? on[probe] : off[probe];
  el('route').textContent = positive || negative
    ? nameOf(cell)+' 在此点连接 '+channel+' 通道，通道活动 '+fmt(activity)
      +' ÷ 12 = '+fmt(activity / 12)+'（该点对前馈输入的贡献）'
    : nameOf(cell)+' 在此点没有前馈连线，贡献为 0';
  el('local').textContent='中心 '+fmt(pixels[probe])+' − 邻域均值 '+fmt(mean[probe])+' = '+fmt(on[probe]-off[probe])+'　｜　ON '+fmt(on[probe])+' · OFF '+fmt(off[probe]);
}

function dynamics() {
  const j=cell, data=visible, active=el('feedback').checked;
  const history=active?data.withFeedback:data.without;
  const rates=history.at(-1);
  const contributions=weights[j].map((w,k)=>active?w*rates[k]:0);
  const sum=arr=>arr.reduce((a,b)=>a+b,0);
  const e=sum(contributions.slice(0,24)), i=sum(contributions.slice(24));
  const balance=el('balance');
  balance.replaceChildren();
  for(const [label,value] of [['丘脑输入',data.drive[j]],['E 反馈',e],['I 反馈',i]]){
    const line=document.createElement('div'), track=document.createElement('span');
    const bar=document.createElement('i');
    line.className='component';
    line.append(label,track);
    track.append(bar);
    bar.style.width=(Math.abs(value)/.6*50)+'%';
    bar.style[value < 0 ? 'right' : 'left']='50%';
    if(value < 0) bar.style.background='#a28071';
    balance.append(line);
  }
  el('terms').textContent='t = 10　丘脑 '+fmt(data.drive[j])+' + 兴奋 '+fmt(e)+' − 抑制 '+fmt(-i)+' = 净驱动 '+fmt(data.drive[j]+e+i);
  const c=el('trace'),ctx=c.getContext('2d');
  ctx.clearRect(0,0,c.width,c.height);ctx.font='14px system-ui';
  ctx.fillStyle='#40585b';ctx.fillText(nameOf(j)+' 活动率',8,17);
  for(const v of [0,.2,.4,.6]){
    const y=185-v*260;
    ctx.strokeStyle='#dde4e3';ctx.beginPath();ctx.moveTo(38,y);ctx.lineTo(523,y);ctx.stroke();ctx.fillText(v.toFixed(1),4,y+4);
  }
  ctx.fillText('0',38,210);ctx.fillText('模型时间',251,210);ctx.fillText('10',505,210);
  for(const [samples,color,width,dash] of [[history,'#476f78',4,[]],[data.without,'#ab795b',2,[5,5]]]){
    ctx.beginPath();ctx.strokeStyle=color;ctx.lineWidth=width;ctx.setLineDash(dash);
    samples.forEach((row,k)=>{const x=38+485*k/200,y=185-row[j]*260;k?ctx.lineTo(x,y):ctx.moveTo(x,y)});
    ctx.stroke();ctx.setLineDash([]);ctx.lineWidth=1;
  }
}

function comparisons() {
  const box=el('compare');box.replaceChildren();
  for(const j of [cell-cell%2,cell-cell%2+1]) for(const [kind,label] of [['vertical','竖纹'],['horizontal','横纹']]){
    const fig=document.createElement('figure'),c=document.createElement('canvas'),cap=document.createElement('figcaption');
    c.width=c.height=160;field(c,cases[kind],j);
    cap.textContent=(j%2?'横排':'竖排')+' × '+label+'　h = '+fmt(cases[kind].drive[j]);
    fig.append(c,cap);box.append(fig);
  }
}

function heatmap() {
  const root=el('heat');root.replaceChildren();
  const active=el('feedback').checked?'withFeedback':'without';
  for(const [begin,end] of [[0,24],[24,32]]) {
    const table=document.createElement('table');
    table.innerHTML='<thead><tr><th>细胞 / 相位</th><th>竖纹 h</th><th>横纹 h</th><th>竖纹活动</th><th>横纹活动</th></tr></thead>';
    const body=table.createTBody();
    const order=Array.from({length:end-begin},(_,k)=>k+begin).sort((a,b)=>a%2-b%2||fields[a].phase-fields[b].phase);
    for(const j of order){
      const row=body.insertRow(),button=document.createElement('button');
      button.textContent=nameOf(j)+' '+(j%2?'横':'竖')+' '+fields[j].phase;
      row.insertCell().append(button);row.setAttribute('aria-current',j===cell);
      row.onclick=()=>selectCell(j);
      for(const v of [cases.vertical.drive[j],cases.horizontal.drive[j],cases.vertical[active].at(-1)[j],cases.horizontal[active].at(-1)[j]]){
        const td=row.insertCell();td.textContent=fmt(v);
        td.style.background='hsl(185 21% '+(97-55*Math.min(v/.6,1))+'%)';
      }
    }
    const wrapper=document.createElement('div');wrapper.append(table);root.append(wrapper);
  }
}

function selectCell(j) {
  cell=j;el('cell').value=j;paint();
}
function paint() {
  visible=cases[el('kind').value];
  inspect();field(el('field'),visible,cell);
  for(const key of ['on','off']) raster(el(key),visible[key].map(v=>1-v/.22));
  const [a,b]=visible.parts[cell];
  el('parts').textContent=nameOf(cell)+'　ON '+fmt(a)+' + OFF '+fmt(b)+' = h '+fmt(a+b);
  dynamics();comparisons();heatmap();
}
function compute() {
  const shift=Number(el('shift').value);el('offset').value=shift;
  for(const kind of ['vertical','horizontal','blank']){
    const data=encode(stimulus(kind,shift));
    data.withFeedback=trajectory(data.drive,weights,true);
    data.without=trajectory(data.drive,weights,false);
    cases[kind]=data;
  }
  paint();
}
for(let j=0;j<32;j++) el('cell').add(new Option(nameOf(j)+' · '+(j%2?'横排':'竖排'),j));
el('cell').onchange=()=>selectCell(Number(el('cell').value));
el('shift').oninput=compute;el('kind').onchange=el('feedback').onchange=paint;
function pick(event,span) {
  const rect=event.currentTarget.getBoundingClientRect();
  const clamp=v=>Math.max(0,Math.min(span-1,Math.floor(v*span)));
  probe=clamp((event.clientY-rect.top)/rect.height)*side+clamp((event.clientX-rect.left)/rect.width);
  inspect();
}
el('pixels').onpointerdown=e=>{e.currentTarget.setPointerCapture(e.pointerId);pick(e,side)};
el('pixels').onpointermove=e=>{if(e.buttons===1)pick(e,side)};
el('field').onpointerdown=e=>pick(e,20);
compute();
