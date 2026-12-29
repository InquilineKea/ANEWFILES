// Runs the magic-angle bench of the moiré page in Node, extracted from the HTML.
// Usage: node magic_bench_driver.cjs <out.json> <bands|topo|kagome|wave|rival|mix|refs>   (called by the checkers beside it)
const fs = require('fs'), h = fs.readFileSync(__dirname + '/../twisted-kagome-moire-bands.html', 'utf8');
const cut = (a, b) => h.slice(h.indexOf(a) + a.length, h.indexOf(b));
let T; new Function('self', cut('/*<core>*/', '/*</core>*/') + ';solverCore(self)')({ test: x => T = x });
const BP = new Function(cut('/*<bench>*/', '/*</bench>*/') + ';return BP')(), D = Math.PI / 180, part = process.argv[3], out = {};
const gr = { a: 2.46, v: 2.1354 * 2.46, w0: .82 * .0975, w1: .0975, th: 1.08 * D, eps: 0, phi: 0, pois: .16, beta: 3.14, ga: 1, scal: 0, nL: 2, mb: 0, mt: 0, V: 0, L: 3.1 };
const wk = [.615, .59].map(d => 1.5 * 1.5 * BP.ft(.497, 6, .59, d)), kg = { ...gr, a: 5.2, v: Math.sqrt(3) / 2 * 1.5 * 5.2, w0: wk[0], w1: wk[1], beta: 3, ga: 2 / 3, scal: 2.25, pois: 3.4 / 5.4 };
const full = (q, nk) => { const g = T.bmGeom(q), M = BP.mesh(g, nk), r = T.runBm({ q, ks: M.ks }); return { r, g, M, R: BP.range(r.ev) }; };
if (part === 'bands') {
  out.bands = [gr, { ...gr, eps: .004, phi: .7, V: .06, mb: .015, mt: -.02 }, { ...gr, nL: 3, th: 1.53 * D, V: .05, mb: .01 }, { ...gr, nL: 4, th: 1.75 * D }, { ...kg, th: 5.2 * D, eps: .006, phi: 1.1 }].map(q => { const g = T.bmGeom(q), ks = [[g.Gm[0] + .013, g.Gm[1] - .021], g.k[0]]; return { q, ks, ev: [...T.runBm({ q, ks }).ev] }; });
  out.ft = [[.497, 6, .59, .59], [.497, 6, .59, .615], [.267, 20, .9, .9]].map(a => ({ a, v: BP.ft(...a) }));
  // flavour model on a real and an artificial band pair, coarse grid so that brute force is possible
  out.fl = [[1.08, .011], [1.16, .011], [1.8, .018], [1.08, 0]].map(([d, U]) => { const { r, R } = full({ ...gr, th: d * D }, 6), f = BP.fine(r.ev, 6, 3), F = BP.flavours(f, U, R, 5); return { U, f: f.map(x => [...x]), E: Array.from({ length: F.n }, (_, s) => F.E(s)) }; });
  // electron density: the page's Fourier sum
  const q = { ...gr, th: 1.08 * D }, g = T.bmGeom(q), r = T.runBm({ q, ks: BP.mesh(g, 2).ks, vec: true }), n = 2 * r.pw.length, vecs = BP.mesh(g, 2).ks.map((_, i) => ({ xr: r.xr.subarray(i * 2 * n, (i + 1) * 2 * n), xi: r.xi.subarray(i * 2 * n, (i + 1) * 2 * n) }));
  const src = h.slice(h.indexOf('function bDensity(r)'), h.indexOf('function bFill()')), rho = new Function('B', 'TAU', src + ';return bDensity')({ nL: 2 }, 2 * Math.PI)({ pw: r.pw, vecs });
  out.rho = { q, pw: r.pw, n, vr: vecs.map(v => [...v.xr]), vi: vecs.map(v => [...v.xi]), nG: rho.nG, rho: rho.rho.map(x => [...x]) };
}
if (part === 'topo') out.chern = [{ mb: .015 }, { mb: .03, th: 1.2 * D }, { mb: .02, mt: .02 }].map(o => { const q = { ...gr, ...o }, nk = 12, { M, R, g } = full(q, nk), v = T.runBm({ q, ks: M.ks, vec: true }), n = 2 * v.pw.length; return { q, up: R.up, dn: R.dn, gap: R.gap, r: BP.chern(M.ks.map((_, i) => ({ xr: v.xr.subarray(i * 2 * n, (i + 1) * 2 * n), xi: v.xi.subarray(i * 2 * n, (i + 1) * 2 * n) })), v.pw, n, nk, M.shift, g) }; });
if (part === 'kagome') {
  const base = { t: 1, breath: 0, flux: 0, lso: 0, tp: .497, gamma: 6, d: .59, relax: true, vs: .00025, lam: 3.4, corr: .025, lb: .3, sx: 0, sy: 0, V: 0 };
  out.lat = (process.argv[4] ? [+process.argv[4]] : [4, 5, 6, 7]).map(m => { const p = { ...base, m }, G = T.build(p), det = G.S1[0] * G.S2[1] - G.S1[1] * G.S2[0], t = 2 * Math.PI / det, b1 = [t * G.S2[1], -t * G.S2[0]], b2 = [-t * G.S1[1], t * G.S1[0]]; let lo = 9, hi = -9;
    for (const [u, v] of [[0, 0], [2 / 3, 1 / 3], [.5, .5]]) { const e = T.run({ cmd: 'evals', p, k: [u * b1[0] + v * b2[0], u * b1[1] + v * b2[1]], s: 1 }).ev; lo = Math.min(lo, e[2 * G.N - 2]); hi = Math.max(hi, e[2 * G.N + 1]); } return { deg: G.th / D, W: hi - lo }; });
  out.con = Array.from({ length: 16 }, (_, i) => 4 + i * .2).map(d => ({ deg: d, W: (({ R }) => R.hi[3] - R.lo[2])(full({ ...kg, th: d * D }, 6)) / 1.5 }));
}
if (part === 'wave') {
  const run = (o, nu, ids) => { const q = { ...gr, ...o }, m = T.hfSetup(q, 6, 10, 200), c = BP.orders(6, nu, false).filter(x => ids.includes(x.id)).map(({ id, fam, s }) => { const r = T.hfSolve(m, nu, s, { it: 300 }); return { id, fam, r, w: BP.wave(r, 6) }; }).sort((x, y) => ids.indexOf(x.id) - ids.indexOf(y.id)); const aa = []; for (let i = 0; i < 6; i++) for (let j = 0; j < 6; j++) aa.push(BP.density(c[0].r.n, 6, i, j)); const R = 2 * Math.PI / (m.g1[0] * m.g2[1] - m.g1[1] * m.g2[0]); return { q, nu, c, aa, cells: BP.cells(c[0].r.n, 6, [R * m.g2[1], -R * m.g2[0]], [-R * m.g1[1], R * m.g1[0]]) }; };
  out.wave = process.argv[4] === 'hbn' ? run({ mb: .015 }, -11 / 3, ['tri', 'copies']) : run({ th: 1.16 * D }, 0, ['ivc0', 'copies']);
}
if (part === 'rival') { // 21 cells, 7 electrons: the page's exact solve, realistic or with a band made flat
  const flat = process.argv[4] === 'flat', q = { ...gr, mb: .015, ...(flat ? { w0: 0 } : {}) }, keep = flat ? 0 : 1, m = T.edSetup(q, 10, 200, keep), secs = m.ks.map((_, K) => T.edSector(m, K)), a = BP.rival(secs), fin = T.edFinish(m, a.l.slice(0, 3).map(x => secs[x.K])), g = T.bmGeom(q), b = T.bmBuild(q), R = 2 * Math.PI / (b.g1[0] * b.g2[1] - b.g1[1] * b.g2[0]);
  out.rival = { q, keep, W: m.W, secs: secs.map(({ k, E }) => ({ k, E })), xi: [...fin.xi], SK: fin.SK, pair: fin.pair, state: BP.rival(secs, fin).state, cells: BP.cells(fin.pair, 21, [R * b.g2[1], -R * b.g2[0]], [-R * b.g1[1], R * b.g1[0]]) };
}
if (part === 'mix') { // 15 cells, 5 electrons, all four copies; argv[4] is the dielectric constant
  const q = { ...gr, mb: .015 }, m = T.edSetup(q, +process.argv[4], 200, 1, 15), secs = [...new Set(BP.tiles.flat(2).map(x => x.join('')))].flatMap(x => m.ks.map((_, K) => T.mixSector(m, x.split('').map(Number), K)));
  out.mix = { q, mix: BP.mix(secs) };
}
if (part === 'refs') { // the dressed band for each way of counting the background, and optionally the exact verdict; argv[4] w0/w1, argv[5] a reference to solve with
  const q = { ...gr, mb: .015, w0: +process.argv[4] * gr.w1 };
  out.refs = { q, bands: ['half', 'none', 'sheets'].map(ref => { const m = T.edSetup(q, 10, 200, 1, 21, ref); return { ref, ks: m.ks, eb: [...m.eb], W: m.W, sep: m.sep, Q: m.Q, lam: Array.from(m.lr, (x, i) => Math.hypot(x, m.li[i])) }; }) };
  if (process.argv[5]) { const m = T.edSetup(q, 10, 200, 1, 21, process.argv[5]), secs = m.ks.map((_, K) => T.edSector(m, K)), a = BP.rival(secs), fin = T.edFinish(m, a.l.slice(0, 3).map(x => secs[x.K])), v = BP.rival(secs, fin); out.refs.solved = { ref: process.argv[5], state: v.state, gap: v.gap, wave: v.wave, fci: v.fci }; }
}
fs.writeFileSync(process.argv[2], JSON.stringify(out));
