const byId=id=>document.getElementById(id);
const sizes=[1,4,8,16,32,48,56,60,63];
function meanView(){
  const ne=sizes[Number(byId('ne').value)], f=ne/64;
  const mean=Number(byId('me').value),alpha=Number(byId('va').value);
  const pair=pairedSpectra[[ne,alpha,mean].join('/')];
  const maxima=pair.map(points=>Math.max(...points.map(p=>Math.hypot(...p))));
  const limit=Math.max(1.3,...maxima)*1.08;
  byId('read').textContent='f = '+ne+'/64　μI = '+(-f*mean/(1-f)).toFixed(3)+'　两图坐标范围 ±'+limit.toFixed(2);
  const ctx=byId('paired').getContext('2d');
  ctx.clearRect(0,0,900,430);ctx.font='18px system-ui';
  pair.forEach((points,k)=>{
    const x=225+450*k,y=224,scale=179/limit;
    ctx.fillStyle='#344149';
    ctx.fillText((k?'逐行平衡':'总体均值平衡')+'　最大模 '+maxima[k].toFixed(3),x-130,27);
    ctx.strokeStyle='#bbc9cb';ctx.beginPath();ctx.moveTo(x-183,y);ctx.lineTo(x+183,y);
    ctx.moveTo(x,y-183);ctx.lineTo(x,y+183);ctx.stroke();
    ctx.fillText('Re',x+185,y);ctx.fillText('Im',x+6,y-166);
    ctx.strokeStyle='#a18160';ctx.beginPath();ctx.arc(x,y,scale,0,2*Math.PI);ctx.stroke();
    ctx.fillStyle='#527980';
    for(const [a,b] of points){
      ctx.beginPath();ctx.arc(x+a*scale,y-b*scale,2.8,0,2*Math.PI);ctx.fill();
    }
  });
}
for(const id of ['ne','me','va'])byId(id).oninput=meanView;
let timer;
byId('cycle').onclick=()=>{
  if(timer){clearInterval(timer);timer=null;byId('cycle').textContent='播放 f 扫描';return}
  byId('cycle').textContent='暂停';
  timer=setInterval(()=>{byId('ne').value=(Number(byId('ne').value)+1)%sizes.length;meanView()},700);
};
meanView();
