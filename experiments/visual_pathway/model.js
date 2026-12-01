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

function encode(pixels) {
  const on = [], off = [], mean = [];
  // Periodic boundaries avoid introducing an edge around the grating.
  const at = (x, y) => pixels[((y + side) % side) * side + (x + side) % side];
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

function connections() {
  let seed = 42;
  function random() {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    return seed / 4294967296;
  }
  return Array.from({length: 32}, (_, i) => Array.from({length: 32}, (_, j) =>
    i === j || random() > 0.3 ? 0 : random() * (j < 24 ? 0.14 : -0.35)));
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
