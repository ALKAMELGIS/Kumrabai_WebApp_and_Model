// Compares the browser engine with the Python model. Run: node tests/compare.js
const fs = require('fs'), path = require('path'), R = f => path.join(__dirname, '..', f); globalThis.window = globalThis;
eval(fs.readFileSync(R('data.js'), 'utf8')); eval(fs.readFileSync(R('engine.js'), 'utf8'));
const ref = Uint8Array.from(Buffer.from(fs.readFileSync(path.join(__dirname, 'python_classes.b64'), 'utf8'), 'base64'));
(async () => { const M = KUM, m = new Screening.Model(M, await Screening.unpack(M));
  for (const seed of [1, 2, 3, 4, 5, 42]) { const s = m.start({ w: M.weights, dems: M.dems, share: M.budget, spread: M.spread, runs: M.runs, seed, siteHa: M.siteHa0 }); s.step(M.runs); const c = m.classes(s.F, M.runs);
    let same = 0, flip = 0, rob = 0; m.cells.forEach((i, k) => { same += c[k] === ref[i]; flip += Math.abs(c[k] - ref[i]) === 2; rob += c[k] === 3; });
    console.log(`seed ${seed}: same class ${(same / m.m * 100).toFixed(1)}%, robust ${m.ha(rob).toFixed(1)} ha, robust/low flips ${flip}, best site ${s.sites[0].name} ${s.sites[0].score.toFixed(3)} at ${s.sites[0].ll[1].toFixed(4)}, ${s.sites[0].ll[0].toFixed(4)}, first in ${(s.first[0] / M.runs * 100).toFixed(1)}%`); } })();
