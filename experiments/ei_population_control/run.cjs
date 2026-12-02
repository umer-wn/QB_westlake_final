// Run from any directory with Node.
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const source = fs.readFileSync(path.join(__dirname,'../visual_pathway/model.js'),'utf8');
const {connections,shuffleInputs,trajectory,stimulus,encode} = vm.runInNewContext(
  source+';({connections,shuffleInputs,trajectory,stimulus,encode})');
const mean = values => values.reduce((s,v)=>s+v,0)/values.length;
const rows=[];
for(let seed=42;seed<=61;seed++){
  const original=connections(24,.14**2/12,.35**2/12,seed);
  for(const [condition,w] of [['EI',original],['shuffled',shuffleInputs(original,seed+12300)]]){
    for(const kind of ['vertical','horizontal']){
      const h=encode(stimulus(kind)).drive;
      const before=trajectory(h,w,true).at(-1);
      const after=trajectory(h.map((v,j)=>v+(j>=24?.05:0)),w,true).at(-1);
      const change=before.slice(0,24).map((v,j)=>after[j]-v);
      rows.push({seed,condition,kind,meanChange:mean(change),
        fractionSuppressed:mean(change.map(v=>Number(v < -1e-6)))});
    }
  }
}
const summary={};
for(const condition of ['EI','shuffled']){
  const group=rows.filter(row=>row.condition===condition);
  summary[condition]=Object.fromEntries(['meanChange','fractionSuppressed'].map(key=>[key,mean(group.map(r=>r[key]))]));
}
const paired=Array.from({length:20},(_,k)=>{
  const group=rows.filter(row=>row.seed===42+k);
  const average=c=>mean(group.filter(r=>r.condition===c).map(r=>r.meanChange));
  return average('EI')-average('shuffled');
});
summary.seedsWithGreaterSuppression=paired.filter(d=>d<0).length;
fs.writeFileSync(path.join(__dirname,'results.json'),JSON.stringify({summary,paired,rows},null,2)+'\n');
console.log(summary);
