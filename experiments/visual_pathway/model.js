// A grayscale pixel array is the encoder's only input.
const side = 48;
function stimulus(kind, shift = 0) {
  return Array.from({length: side * side}, (_, i) => {
    const x = i % side, y = Math.floor(i / side);
    if (kind === 'blank') return 0.5;
    const coordinate = kind === 'vertical' ? x : y;
    return 0.5 + 0.45 * Math.cos(2 * Math.PI * (coordinate - shift) / 12);
  });
}

function encode(pixels, padded = null) {
  const on = [], off = [], mean = [];
  // Periodic boundaries avoid introducing an edge around the grating.
  const at = padded ? (x,y) => padded[(y+3)*(side+6)+x+3] : (x, y) => pixels[((y + side) % side) * side + (x + side) % side];
  for (let y = 0; y < side; y++) {
    for (let x = 0; x < side; x++) {
      let surround = 0;
      for (let dy = -3; dy <= 3; dy++)
        for (let dx = -3; dx <= 3; dx++) surround += at(x + dx, y + dy);
      mean.push(surround / 49);
      const contrast = at(x, y) - surround / 49;
      on.push(Math.max(0, contrast));
      off.push(Math.max(0, -contrast));
    }
  }
  // Each unit sums a row of ON sites and a parallel row of OFF sites.
  const parts = fields.map(({positive, negative}) => [
    positive.reduce((sum, p) => sum + on[p], 0) / 12,
    negative.reduce((sum, p) => sum + off[p], 0) / 12,
  ]);
  return {pixels, on, off, mean, parts, drive: parts.map(([a,b]) => a+b)};
}

const fields = Array.from({length: 32}, (_, j) => {
  const vertical = j % 2 === 0;
  const phase = Math.floor(j / 2) % 12;
  const positive = Array.from({length:12}, (_, k) => vertical ? k*side+phase : phase*side+k);
  return {positive, negative: positive.map(i => i + (vertical ? 6 : 6*side)), phase};
});

function connections(nE = 24, varE = 0.14**2/12, varI = 0.35**2/12, seed = 42, muE = .07) {
  if (!(nE>0 && nE<32 && Number.isInteger(nE))) throw Error("Expected 1 to 31 E cells");
  const muI = muE*nE/(32-nE);
  function random() {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    return seed / 4294967296;
  }
  return Array.from({length: 32}, (_, i) => Array.from({length: 32}, (_, j) => {
    if (i === j || random() > 0.3) return 0;
    const excitatory = j < nE;
    const mean = excitatory ? muE : muI;
    const width = Math.sqrt(12 * (excitatory ? varE : varI));
    const u = random();
    // A power quantile preserves the requested moments if a uniform
    // interval would cross zero. Var/mean² = a²/(2a+1).
    const cv2 = (excitatory ? varE : varI) / (mean * mean);
    const a = cv2 + Math.sqrt(cv2 * (cv2 + 1));
    const magnitude = width <= 2*mean ? mean + width*(u-.5) : mean*(1+a)*u**a;
    return excitatory ? magnitude : -magnitude;
  }));
}

function trajectory(drive, weights, recurrent) {
  let rates = drive.map(() => 0);
  const history = [rates];
  for (let step = 0; step < 200; step++) {
    rates = drive.map((h, i) => {
      const feedback = recurrent ? weights[i].reduce((s, w, j) => s + w * rates[j], 0) : 0;
      return rates[i] + 0.05 * (Math.max(0, h + feedback) - rates[i]);
    });
    history.push(rates);
  }
  return history;
}

// Keep each postsynaptic cell's incoming weights and mask exactly matched.
function shuffleInputs(weights, seed) {
  return weights.map(row => {
    const indices = row.flatMap((w,j) => w === 0 ? [] : [j]);
    const copy = row.slice();
    for (let k=indices.length-1; k>0; k--) {
      seed = (Math.imul(1664525,seed) + 1013904223) >>> 0;
      const a = indices[k], b = indices[Math.floor(seed / 4294967296 * (k+1))];
      [copy[a],copy[b]] = [copy[b],copy[a]];
    }
    return copy;
  });
}

function visualMetrics(vertical, horizontal) {
  const n = vertical.length;
  const amplitude = vertical.reduce((s,v,i)=>s+v+horizontal[i],0)/(2*n);
  const distance = Math.sqrt(vertical.reduce((s,v,i)=>s+(v-horizontal[i])**2,0)/n);
  return [amplitude,distance];
}

function matrixMetrics(drives, matrix) {
  return visualMetrics(...drives.map(h=>trajectory(h,matrix,true).at(-1)));
}

// Standard real Gaussian circular-law ensemble, including diagonal entries.
function circularMatrix(n, seed = 20261203) {
  function uniform() {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    return (seed + 0.5) / 4294967296;
  }
  return Array.from({length:n}, () => Array.from({length:n}, () =>
    Math.sqrt(-2 * Math.log(uniform()) / n) * Math.cos(2 * Math.PI * uniform())));
}

function matchStrength(source, target) {
  const norm = matrix => Math.hypot(...matrix.flat());
  const scale = norm(target) / norm(source);
  return source.map(row => row.map(w => scale * w));
}

// Render a three-pixel halo so tilted gratings have no artificial wrap seam.
function rotatingImage(degrees) {
  const angle = degrees * Math.PI / 180;
  const dx = Math.cos(angle), dy = Math.sin(angle);
  const padded = [], pixels = [];
  for (let y=-3; y<side+3; y++) {
    for (let x=-3; x<side+3; x++) {
      const value = .5 + .45*Math.cos(Math.PI*(x*dx+y*dy)/6);
      padded.push(value);
      if(x>=0 && y>=0 && x<side && y<side) pixels.push(value);
    }
  }
  return encode(pixels,padded);
}
