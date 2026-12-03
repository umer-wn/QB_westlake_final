// Run with Node. Optional JSON file contains additional NumPy reference cases.
const assert=require('node:assert/strict');
const fs=require('node:fs');
const load=name=>fs.readFileSync(require('node:path').join(__dirname,'../experiments/spectrum_animations',name),'utf8');
const {spectrumGrid,pairedSpectra}=Function(
  load('mean-data.js')+load('spectrum-solver.js')+';return {spectrumGrid,pairedSpectra}'
)();
const {n,counts,alphas,means,presets}=spectrumGrid;
assert.deepEqual(counts,Array.from({length:64},(_,k)=>k));
for(const values of [alphas,means]){
  assert.equal(values.length,128);
  assert(values.slice(1).every((v,k)=>v>values[k]));
}
assert(alphas.includes(1) && alphas.includes(.08));
let worst=0, cases=0;
function check(ne,a,m,expected){
  cases++;
  pairedSpectra(ne,a,m).forEach((upper,j)=>{
    const expand=points=>points.flatMap(([x,y])=>y?[[x,y],[x,-y]]:[[x,0]]);
    const actual=expand(upper), left=expand(expected[j]);
    assert.equal(actual.length,n);
    assert.equal(left.length,n);
    for(const [x,y] of actual){
      const errors=left.map(([u,v])=>Math.hypot(x-u,y-v));
      const err=Math.min(...errors);
      assert(err<1e-7,JSON.stringify({ne,a,m,j,x,y,err}));
      worst=Math.max(worst,err);
      left.splice(errors.indexOf(err),1);
    }
  });
}
for(const [axis,{start,frames}] of Object.entries(presets)){
  assert.equal(frames.length,axis==='ne'?64:128);
  frames.forEach((pair,k)=>{
    const {ne,va,me}={...start,[axis]:k};
    check(counts[ne],alphas[va],means[me],pair);
  });
}
if(process.argv[2])for(const args of JSON.parse(fs.readFileSync(process.argv[2])))check(...args);
console.log({cases,worst});
