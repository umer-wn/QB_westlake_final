const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const source = fs.readFileSync(path.join(__dirname,'../visual_pathway/model.js'),'utf8');
const {circularMatrix,connections,shuffleInputs,stimulus,encode} = vm.runInNewContext(
  source+';({circularMatrix,connections,shuffleInputs,stimulus,encode})');
const [f,e,i] = process.argv.slice(2).map(Number);
const h = encode(stimulus('vertical')).drive;
const pairs = Array.from({length:20}, (_,k)=>{
  const w=connections(32*f,e,i,k+42);
  return [w,shuffleInputs(w,k+12342),circularMatrix(32,20261203+k)];
});
process.stdout.write(JSON.stringify({h,pairs}));
