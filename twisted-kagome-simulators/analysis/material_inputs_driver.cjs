// Dumps what the lattice page actually uses for its materials: node material_inputs_driver.cjs <out.json>
const { chromium } = require('playwright'), fs = require('fs');
(async () => {
  const b = await chromium.launch({ args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader'] }), p = await b.newPage({ viewport: { width: 900, height: 700 } }), errs = [];
  p.on('pageerror', e => errs.push(e.message)); await p.goto('file://' + require('path').resolve(__dirname, '../twisted-kagome-weyl-hyperlattice.html')); await p.waitForTimeout(800);
  const out = await p.evaluate(async () => {
    running = false; const wait = ms => new Promise(r => setTimeout(r, ms)), OFF = { tense: false, hyper: false, sheaf: false }, o = { MATERIALS, KB, hops: COSNS, lat: {}, ev: [], dos: [] };
    for (const [m, layers] of [['cosns', 3], ['hoagge', 1], ['fesn', 2]]) {
      applyState({ material: m, ...MATERIALS[m], layers, theta: 0, radius: 4 }, { ...OFF, weyl: false }, {});
      const c = []; for (let i = 0; i < G.N; i++) { const t = G.LT[G.LY[i]]; if (Math.hypot(G.X[i] - t.sx, G.Y[i] - t.sy) > 1.3 || (layers === 3 && G.LY[i] !== 1)) continue; const n = []; for (let q = G.adj.start[i]; q < G.adj.start[i + 1]; q++) { const e = G.adj.list[q], j = G.bi[e] === i ? G.bj[e] : G.bi[e]; if (G.bOn[e]) n.push([G.bt[e], Math.hypot(G.X[i] - G.X[j], G.Y[i] - G.Y[j]), G.LY[j] - G.LY[i], G.bJ[e]]); } c.push(n); } o.lat[m] = c;
    }
    applyState({}, OFF, {}); for (let k = 0; k < 200 && !(ELT && HALL && HALL.gen === hallGen); k++)await wait(50);
    let q = 1; const R = () => (q = (q * 16807) % 2147483647, q / 2147483647 * TAU);
    for (let i = 0; i < 60; i++) { const k = [R(), R(), R()]; blochH(...k); o.ev.push([k, [...eig3()]]); }
    for (let i = 0; i < 12; i++) { const k2 = R(), kz = R(); o.dos.push([k2, kz, surfaceDOS(k2, kz, SURF.E0, .05)]); } o.E0 = SURF.E0;
    o.nodes = WEYL.nodes; o.neutral = WEYL.neutral.length; o.flicker = WEYL.flicker; o.kz = WEYL.kz; o.Cs = WEYL.Cs; o.gaps = WEYL.gaps; o.sig = Array.from(ELT.C, c => c * SIGU()); o.mu = ELT.mu1; o.occ = HALL.occ; o.dex = P.dex; return o; });
  fs.writeFileSync(process.argv[2], JSON.stringify(out)); if (errs.length) { console.log(errs); process.exitCode = 1; } await b.close();
})();
