// Single stored pattern. Time is measured in units of the leak time constant.
const heart=[
  '................','................','...###....###...',
  '..#####..#####..','.##############.','.##############.',
  '.##############.','.##############.','..############..',
  '...##########...','....########....','.....######.....',
  '......####......','.......##.......','................','................'
].join('').split('').map(c=>c==='#'?1:-1);
const N=heart.length;
function permutation(seed){
  const a=Array.from(heart.keys());
  for(let j=N-1;j>0;j--){
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;
    const i=Math.floor((j+1)*seed/4294967296);
    [a[i],a[j]]=[a[j],a[i]];
  }
  return a;
}
function flip(r,count,seed){
  const q=r.slice();
  for(const i of permutation(seed).slice(0,count)) q[i]*=-1;
  return q;
}
const overlap=r=>r.reduce((s,a,i)=>s+a*heart[i],0)/N;
const drift=(g,m)=>Math.tanh(g*m)-m;
function fixed(g){
  if(g<=1)return 0;
  let lo=0,hi=1;
  for(let k=0;k<52;k++){
    const mid=(lo+hi)/2;
    if(drift(g,mid)>0)lo=mid;
    else hi=mid;
  }
  return hi;
}
function track(g,damage=96,kick=64){
  let r=flip(heart,damage,20261207);
  const frames=[], f=m=>drift(g,m);
  for(let part=0;part<2;part++){
    if(part)r=flip(r,kick,20261208);
    const m0=overlap(r), residual=r.map((a,i)=>a-m0*heart[i]);
    let m=m0, last=0;
    for(let k=0;k<64;k++){
      const t=24*(k/63)**2, steps=Math.ceil((t-last)/.04);
      if(steps){
        const dt=(t-last)/steps;
        for(let j=0;j<steps;j++){
          const a=f(m), b=f(m+dt*a/2), c=f(m+dt*b/2), d=f(m+dt*c);
          m+=dt*(a+2*b+2*c+d)/6;
        }
      }
      // Orthogonal components obey dr_perp/dt = -r_perp exactly.
      r=residual.map((a,i)=>a*Math.exp(-t)+m*heart[i]);
      frames.push({t:24*part+t,m,r});
      last=t;
    }
  }
  return {g,damage,kick,star:fixed(g),frames};
}
const duration=k=>({0:950,63:900,64:1000,127:1550}[k]||70);
const fmt=x=>(Math.abs(x)<.0005?0:x).toFixed(3);
const W=1200,H=644;
// Identical drawing commands for the browser canvas and the PPT animation.
function scene(pair,k){
  const cmds=[];
  const ink='#233F49',teal='#306F78',orange='#B05A2C',rule='#D5DFE2',white='#FFFFFF';
  const rect=(x,y,w,h,c)=>cmds.push(['rect',x,y,w,h,c]);
  const text=(x,y,s,size=20,c=ink,align='left')=>cmds.push(['text',x,y,String(s),size,c,align]);
  const path=(points,c=rule,width=2)=>cmds.push(['path',points,c,width]);
  const line=(x,y,u,v,c,w)=>path([[x,y],[u,v]],c,w);
  const dot=(x,y,r,c)=>cmds.push(['dot',x,y,r,c]);
  function pixels(x,y,r,step){
    rect(x-1,y-1,16*step+2,16*step+2,rule);
    r.forEach((a,j)=>{
      const rgb=a>=0?[36,86,99]:[255,255,255];
      const c='#'+rgb.map(b=>Math.round(164+(b-164)*Math.abs(a)).toString(16).padStart(2,'0')).join('');
      rect(x+(j%16)*step,y+Math.floor(j/16)*step,step,step,c);
    });
  }
  const {damage,kick}=pair[0], t=pair[0].frames[k].t;
  rect(0,0,W,H,white);
  pixels(24,17,heart,4);
  text(104,49,'存入的图案',22);
  text(270,49,k<64?'初始翻转 '+damage+' 格':kick?'再次翻转 '+kick+' 格':'继续演化',22);
  text(520,49,'t / τ  '+t.toFixed(2));
  rect(689,46,475,6,rule);
  rect(689,46,475*t/48,6,teal);
  if(kick)line(926,37,926,61,orange,2);
  text(24,117,'图案特征值');
  text(200,117,'当前活动');
  text(442,117,'重叠度 m 随时间变化');
  text(824,117,'沿箭头走向稳定点');
  pair.forEach(({g,star,frames},j)=>{
    const top=142+212*j, mid=top+106, {r,m}=frames[k];
    line(24,top,1176,top);
    text(24,mid-20,'λ = '+g.toFixed(2),26);
    text(24,mid+23,g>1?'零态失稳':g===1?'临界':'零态稳定',19);
    pixels(200,mid-88,r,11);
    const x=t=>460+292*t/48, y=m=>mid-65*m;
    for(const a of [-1,0,1]){
      text(447,y(a),a,17,ink,'right');
      line(x(0),y(a),x(48),y(a));
    }
    for(const a of [0,24,48])text(x(a),mid+86,a===48?'48 τ':a,17,ink,'center');
    if(kick)line(x(24),y(-1),x(24),y(1),'#DEB59C',2);
    const pts=frames.map(q=>[x(q.t),y(q.m)]);
    path(pts,'#CBD8DA',3);
    if(k)path(pts.slice(0,k+1),teal,4);
    dot(...pts[k],6,orange);
    const px=m=>995+160*m;
    line(px(-1),mid,px(1),mid,'#95ADB2',2);
    const nodes=star?[-star,0,star]:[0], bounds=[-1,...nodes,1];
    for(let i=1;i<bounds.length;i++){
      const center=(bounds[i]+bounds[i-1])/2;
      const size=Math.min(9,(bounds[i]-bounds[i-1])*48);
      if(size<4)continue;
      const sign=Math.sign(drift(g,center)), u=px(center);
      path([[u-sign*size/2,mid-size],[u+sign*size/2,mid],[u-sign*size/2,mid+size]],teal,3);
    }
    for(const a of nodes){
      dot(px(a),mid,7,ink);
      if(star && a===0)dot(px(a),mid,4,white);
      text(px(a),mid+(star<.36 && a!==0?52:27),a?fmt(a):'0',17,ink,'center');
    }
    const pos=px(m);
    line(pos,mid-29,pos,mid-11,orange,2);
    dot(pos,mid-34,6,orange);
    text(Math.max(867,Math.min(1124,pos)),mid-62,'m = '+fmt(m),20,orange,'center');
  });
  line(24,568,1176,568);
  text(24,604,'m 为与原图的重叠度',19);
  text(324,604,'-1  反色     0  无投影     +1  原图',19);
  dot(798,604,7,ink);text(817,604,'稳定',19);
  dot(912,604,7,ink);dot(912,604,4,white);text(931,604,'不稳定',19);
  dot(1050,604,6,orange);text(1069,604,'当前值',19);
  return cmds;
}
if(typeof module!=='undefined')module.exports={heart,track,scene,duration,W,H};
