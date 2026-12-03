(() => {
  const grid=el('grid');
  const labels=document.createElement('div');
  labels.className='labels';
  labels.innerHTML='<span>细胞</span><span>A 输入 h</span><span>B 输入 h</span><span>A 活动 r</span><span>B 活动 r</span>';
  grid.append(labels);
  let selected=0, matrix, animation, last;
  const columns=Array.from({length:32},(_,j)=>{
    const button=document.createElement('button');
    for(let k=0;k<5;k++) button.append(document.createElement('span'));
    button.onclick=()=>{selected=j;selectCell(j);drawPopulation()};
    grid.append(button);
    return button;
  });

  function configure(){
    const mode=el('network').value;
    const count=Number(el('countE').value),alpha=Number(el('ratio').value),mu=Number(el('meanE').value);
    const variance=.14**2/12;
    el('params').disabled=mode!=='ei';
    el('fractionValue').value=count+'/32';
    el('ratioValue').value=alpha.toFixed(2);
    el('meanValue').value=fmt(mu);
    if(mode==='ei'){
      matrix=connections(count,variance,variance*alpha,42,mu);
      el('modelInfo').textContent='μI = '+fmt(-mu*count/(32-count))+'　·　Var E = '+variance.toFixed(5)+'　·　Var I = '+(variance*alpha).toFixed(5)+'　·　α = Var I / Var E';
    }else{
      matrix=circular;
      el('modelInfo').textContent=mode==='none'?'W = 0':'独立高斯权重 · 均值 0 · 方差 1/32';
    }
    columns.forEach((button,j)=>{
      button.children[0].textContent=mode==='ei'?(j<count?'E'+(j+1):'I'+(j-count+1)):j+1;
    });
    drawPopulation();
  }

  function drawPopulation(){
    const theta=Number(el('angle').value);
    el('degrees').value=theta.toFixed(1)+'°';
    const images=[theta,(theta+90)%180].map((angle,k)=>{
      const image=rotatingImage(angle),key=k?'B':'A';
      raster(el('stim'+key),image.pixels);
      el('caption'+key).textContent=key+' · '+angle.toFixed(1)+'°';
      return image;
    });
    field(el('pickedField'),images[0],selected);
    const drives=images.map(image=>image.drive);
    const rates=drives.map(h=>trajectory(h,matrix,el('network').value!=='none').at(-1));
    const rows=[...drives,...rates];
    const max=Math.max(.6,Math.ceil(Math.max(...rows.flat())*10)/10);
    el('ceiling').textContent=max.toFixed(1);
    columns.forEach((button,j)=>{
      button.setAttribute('aria-pressed',j===selected);
      rows.forEach((row,k)=>{
        const box=button.children[k+1],strength=row[j]/max;
        box.style.background='hsl(185 26% '+(97-strength*68)+'%)';
        box.style.color=strength>.73?'white':'#192d31';
        box.textContent=row[j].toFixed(2).replace(/^0\./,'.');
        box.title=row[j].toFixed(5);
      });
    });
    el('detail').textContent='第 '+(selected+1)+' 号 · '+(selected%2?'横排':'竖排')+'　'+
      ['A','B'].map((key,k)=>key+'　h '+drives[k][selected].toFixed(5)+' → r '+rates[k][selected].toFixed(5)).join('　｜　');
  }
  function tick(now){
    if(now-last>=40){
      el('angle').value=(Number(el('angle').value)+Math.min(now-last,100)*.015)%180;
      last=now;
      drawPopulation();
    }
    animation=requestAnimationFrame(tick);
  }
  function pause(){
    cancelAnimationFrame(animation);
    animation=null;
    el('rotate').textContent='播放旋转';
  }
  el('rotate').onclick=()=>{
    if(animation){pause();return}
    el('rotate').textContent='暂停';
    last=performance.now();
    animation=requestAnimationFrame(tick);
  };
  el('angle').oninput=()=>{pause();drawPopulation()};
  for(const id of ['network','countE','ratio','meanE']) el(id).oninput=configure;
  configure();
})();
