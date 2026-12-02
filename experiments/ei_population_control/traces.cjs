// Emit representative trajectories for the animation, using the experiment model.
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const source = fs.readFileSync(path.join(__dirname,'../visual_pathway/model.js'),'utf8');
const {connections,shuffleInputs,trajectory,stimulus,encode} = vm.runInNewContext(
  source+';({connections,shuffleInputs,trajectory,stimulus,encode})');
const weights = connections();
const drive = encode(stimulus('vertical')).drive;
const traces = [weights,shuffleInputs(weights,12342)].map(matrix=>{
  const baseline = trajectory(drive,matrix,true);
  const recruited = trajectory(drive.map((v,j)=>j>=24?v+.05:v),matrix,true);
  return recruited.map((row,t)=>row.slice(0,24).map((v,j)=>v-baseline[t][j]));
});
console.log(JSON.stringify(traces));
