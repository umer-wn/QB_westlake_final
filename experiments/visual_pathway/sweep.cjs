// Run with node sweep.cjs from any directory.
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const model = fs.readFileSync(path.join(__dirname,'model.js'),'utf8');
const {stimulus,encode,connections,shuffleInputs,matrixMetrics} =
  vm.runInNewContext(model+';({stimulus,encode,connections,shuffleInputs,matrixMetrics})');
const drives=['vertical','horizontal'].map(kind=>encode(stimulus(kind)).drive);
const lines=['# 视觉输入与连接矩阵的配对对照','','固定相位 0。每个配置使用种子 42 至 61，随机重排种子为对应种子加 12300。表中为 20 次均值，最后一列为配对距离差的均值 ± 样本标准差。方差为已连接权重的分布参数。','','| f | Var E | Var I | E/I 活动 | 随机活动 | E/I 距离 | 随机距离 | 配对差 E/I − 随机 |','|---|---|---|---|---|---|---|---|'];
const records=[];
const mean = a=>a.reduce((s,v)=>s+v,0)/a.length;
for(const f of [.5,.75,.875]) for(const e of [0,.25,1]) for(const i of [0,.25,1]){
  const ve=e*.14**2/12, vi=i*.35**2/12;
  const results=[];
  for(let seed=42;seed<62;seed++){
    const w=connections(f*32,ve,vi,seed), r=shuffleInputs(w,seed+12300);
    for(let k=0;k<32;k++){
      if(w[k].some((v,j)=>(v===0)!==(r[k][j]===0) || (j<f*32?v<0:v>0))) throw Error('mask or sign');
      if(w[k].slice().sort().join()!==r[k].slice().sort().join()) throw Error('row mismatch');
    }
    const a=matrixMetrics(drives,w), b=matrixMetrics(drives,r);
    results.push([a[0],b[0],a[1],b[1],a[1]-b[1]]);
  }
  const averages=results[0].map((_,j)=>mean(results.map(row=>row[j])));
  const sd=Math.sqrt(results.reduce((s,r)=>s+(r[4]-averages[4])**2,0)/19);
  records.push({f,e,i,averages,sd});
  lines.push('| '+[f,ve.toFixed(5),vi.toFixed(5),...averages.slice(0,4).map(v=>v.toFixed(4)),averages[4].toFixed(4)+' ± '+sd.toFixed(4)].join(' | ')+' |');
}
fs.writeFileSync(path.join(__dirname,'sweep.md'),lines.join('\n')+'\n');

fs.writeFileSync(path.join(__dirname,'sweep-data.js'),'const sweepResults = '+JSON.stringify(records)+';\n');
