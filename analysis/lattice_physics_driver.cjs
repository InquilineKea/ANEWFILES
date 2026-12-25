// Drives the lattice page in a real browser and dumps what check_lattice_physics.py needs: node lattice_physics_driver.cjs <out.json>
const { chromium } = require('playwright'), fs = require('fs');
(async () => {
  const b = await chromium.launch({ args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader'] }), p = await b.newPage({ viewport: { width: 900, height: 700 } }), errs = [];
  p.on('pageerror', e => errs.push(e.message)); await p.goto('file://' + require('path').resolve(__dirname, '../twisted-kagome-weyl-hyperlattice.html')); await p.waitForTimeout(800);
  const out = await p.evaluate(async () => {
    running = false; const wait = ms => new Promise(r => setTimeout(r, ms)), o = { sq: [], hall: [], mc: [] }, OFF = { tense: false, hyper: false, sheaf: false };
    for (const q of [{ layers: 1, radius: 3 }, { layers: 3, theta: 7, radius: 3, slideX: .2 }]) { applyState({ ...TOY, ...q, J: -1, T: 1 }, { ...OFF, weyl: false }, {}); for (let k = 0; k < 40; k++)isingSweep(G.N); SQ.key = ''; for (let k = 0; k < 3; k++)pushSq(); o.sq.push({ X: [...G.X], Y: [...G.Y], s: [...G.s], S: [...SQ.S], qm: SQ.qm, n: SQ.n }); }
    const hall = async q => { applyState({ ...TOY, ...q }, OFF, {}); for (let k = 0; k < 100 && !(ELT && HALL && HALL.gen === hallGen); k++)await wait(50); hallTable(); };
    for (const q of [{}, { flux: 50, dz: .5, mA: .4, tz: .1, breath: .1, dex: 3, gapSel: '23', dop: .1 }]) { await hall(q); o.hall.push({ P: { ...P }, N: ELT.N, C: ELT.C, F: ELT.F }); }
    for (const [rule, gE] of [['metropolis', 1], ['heatbath', 3]]) {
      await hall({ layers: 1, radius: 1.3, J: 1, h: .05, g: 0, gE, T: 2.2, rule }); Tcur = P.T; seedSpins(); for (let k = 0; k < 500; k++)isingSweep(G.N);
      const N = G.N, bl = []; for (let B = 0; B < 40; B++) { let m = 0, e = 0; for (let k = 0; k < 16000; k++) { isingSweep(N); energies(); m += Math.abs(E.m); e += E.tot / N; } bl.push([m / 16000, e / 16000]); }
      const bonds = []; for (let e = 0; e < G.M; e++)if (G.bOn[e] && G.bJ[e]) bonds.push([G.bi[e], G.bj[e], G.bJ[e]]);
      o.mc.push({ rule, gE, N, bonds, hf: [...G.hf], T: P.T, bl, Eel: Array.from({ length: N + 1 }, (_, q) => elE((2 * q - N) / N)), F: ELT.F, on: elOn() });
    } return o; });
  fs.writeFileSync(process.argv[2], JSON.stringify(out)); if (errs.length) { console.log(errs); process.exitCode = 1; } await b.close();
})();
