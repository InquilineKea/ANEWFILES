// Runs the moiré page's own solver and physics code in Node, extracted from the HTML.
// Usage: node moire_page_driver.cjs <out.json> <a|b|c>   (called by check_moire_physics.py)
const fs = require('fs'), h = fs.readFileSync(__dirname + '/../twisted-kagome-moire-bands.html', 'utf8');
const cut = (a, b) => h.slice(h.indexOf(a) + a.length, h.indexOf(b));
let T; new Function('self', cut('/*<core>*/', '/*</core>*/') + ';solverCore(self)')({ test: x => T = x });
const PH = new Function(cut('/*<phys>*/', '/*</phys>*/') + ';return PH')();
const base = { m: 2, t: 1, breath: 0, flux: 0, lso: 0, tp: .497, gamma: 6, d: .59, relax: true, vs: .00025, lam: 3.4, corr: .025, lb: .3, sx: 0, sy: 0, V: 0 };
const TAU = 2 * Math.PI, recip = ({ S1, S2 }) => { const d = S1[0] * S2[1] - S1[1] * S2[0]; return [[TAU * S2[1] / d, -TAU * S2[0] / d], [-TAU * S1[1] / d, TAU * S1[0] / d]]; };
const geo = G => { const o = {}; for (const k of ['N', 'th', 'n', 'S1', 'S2', 'X', 'Y', 'Z', 'X0', 'Y0', 'L', 'Q', 'umax', 'zmin', 'zmax']) o[k] = G[k]; return o; };
const mesh = (G, nk) => { const [a, b] = recip(G), o = []; for (let i = 0; i < nk; i++) for (let j = 0; j < nk; j++) o.push([(i * a[0] + j * b[0]) / nk, (i * a[1] + j * b[1]) / nk]); return o; };
const out = { bands: [], relax: [], chern: [], scf: [], arpes: [], stm: [], ring: [] };
const OLD = { tp: .267, gamma: 20, d: .9, vs: .0015, lam: .3, corr: .047, lb: .33 };
const part = process.argv[3], P = (x, l) => part === x ? l : [];
for (const o of P('a', [{}, { m: 1, relax: false }, { breath: .1, flux: 40, lso: .1, V: .3 }, { m: 3, vs: .02, corr: .1, lso: .2 }, { m: 1, sx: .3, sy: .15, lso: .05 }, { m: 4, gamma: 14, d: .82 }, { ...OLD, m: 2, lso: .1 }])) for (const s of [1, -1]) {
  const p = { ...base, ...o }, k = [.37, -.21], r = T.run({ cmd: 'evals', p, k, s }); out.bands.push({ p, k, s, ev: [...r.ev], sum: r.sum, g: geo(T.build(p)) });
}
for (const o of P('a', [{ m: 3 }, { m: 3, vs: .02, corr: .1 }, { m: 6, vs: .01 }, { m: 2, vs: .01, sx: .3, sy: .1 }, { ...OLD, m: 3 }])) { const p = { ...base, ...o }; out.relax.push({ p, g: geo(T.build(p)) }); }
for (const [o, nk] of [...P('b', [[{ m: 1, lso: .12, relax: false }, 16], [{ m: 1, lso: .12 }, 16]]), ...P('c', [[{ m: 2, lso: .12 }, 12]])]) {
  const p = { ...base, ...o }, G = T.build(p), ks = mesh(G, nk), b0 = G.n - 2 * G.N, vec = ks.map(k => T.run({ cmd: 'cvec', p, k, s: 1, b: [b0, G.n] })), lo = Array(G.n).fill(1e9), hi = Array(G.n).fill(-1e9);
  for (const v of vec) v.ev.forEach((e, b) => { lo[b] = Math.min(lo[b], e); hi[b] = Math.max(hi[b], e); });
  const g = []; let a = b0; for (let b = a; b < G.n; b++) if (b === G.n - 1 || lo[b + 1] - hi[b] > 1e-3) { g.push([a, b]); a = b + 1; }
  out.chern.push({ p, g: geo(G), r: PH.chern(vec, nk, G.n, b0, g, G.X, G.Y, ...recip(G)) });
}
for (const [o, U, seed] of P('b', [[{ m: 1 }, 1.5, 'fm'], [{ m: 1 }, 1.5, 'afm'], [{ m: 1, tp: 0, relax: false }, .5, 'fm'], [{ m: 1 }, .2, 'fm']])) {
  const p = { ...base, ...o }, G = T.build(p), ks = mesh(G, 3), S = PH.scfStart(G, 10 * G.N, seed);
  while (!S.done && S.it < 200) { const W = PH.scfPot(S, U), res = []; for (const k of ks) for (const s of [1, -1]) { const q = T.run({ cmd: 'dens', p, k, s, W: s > 0 ? W.up : W.dn }); res.push({ s, w: 1 / 9, ev: q.ev, wt: q.w }); } PH.scfStep(S, U, res, .005, 1e-7); }
  out.scf.push({ p, U, seed, g: geo(G), nu: [...S.nu], nd: [...S.nd], E: S.E, mu: S.mu, M: S.M, Mabs: S.Mabs, err: S.err, it: S.it });
}
for (const o of P('a', [{ m: 2, lso: .1 }, { m: 1, tp: 0, relax: false }])) { const p = { ...base, ...o }, K = [2.9, .8], r = T.run({ cmd: 'arpes', p, k: K, s: 1, att: .45 }); out.arpes.push({ p, K, att: .45, ev: [...r.ev], w: [...r.w], g: geo(T.build(p)) }); }
if (part === 'a') { const p = { ...base, m: 2 }, G = T.build(p), k = [.2, .1], r = T.run({ cmd: 'vecs', p, k, s: 1 }), n = G.n, q = n - 1, nx = 12; out.stm.push({ p, g: geo(G), k, tip: .7, kap: 5.5, nx, ur: [...r.xr.slice(q * n)], ui: [...r.xi.slice(q * n)], img: [...PH.stm(G, k, r.xr, r.xi, [q], nx, .7, 5.5)] }); }
for (const o of P('c', [{ m: 3 }, { ...OLD, m: 3 }])) {
  const p = { ...base, ...o }, G = T.build(p), [a, b] = recip(G), ks = [[.17, .11], [0, 0], [.5, 0], [1 / 3, 1 / 3], [.4, .1]].map(([x, y]) => [x * a[0] + y * b[0], x * a[1] + y * b[1]]);
  out.ring.push({ p, g: geo(G), ks, r: PH.ring(G, ks, ks.map(k => T.run({ cmd: 'cvec', p, k, s: 1, b: [G.n - 2 * G.N, G.n] }))) });
}
fs.writeFileSync(process.argv[2], JSON.stringify(out));
