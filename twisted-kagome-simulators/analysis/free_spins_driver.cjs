// Runs the lattice page's free spins on tiny samples for check_free_spins.py: node free_spins_driver.cjs <out.json> <case number>
const { chromium } = require('playwright'), fs = require('fs');
const OFF = { tense: false, hyper: false, sheaf: false, weyl: false, moire: false }, base = { dim: 'vec', layers: 1, radius: .6, sSteps: 0, density: 0, Kint: 0 };
const CASES = [
  { n: 'exchange, field, easy axis', P: { J: -1, breath: .15, h: .4, aniso: .8, T: .6, rule: 'metropolis' }, ON: {} },
  { n: 'the same by heat bath, easy plane', P: { J: .9, breath: -.1, h: .3, aniso: -.7, T: .5, rule: 'heatbath' }, ON: {} },
  { n: 'three-body terms and a broken-rule penalty', P: { J: -.7, h: .2, aniso: .5, T: .7, Kup: .8, Kdn: -.6, constraint: 'nae', cScope: 'all', lamC: .9, rule: 'heatbath' }, ON: { hyper: true } },
  { n: 'spins gauging the sheaf', P: { J: .5, h: .3, aniso: .3, T: .6, lam: .5, gamma: .6, rule: 'metropolis' }, ON: { sheaf: true } },
  { n: 'in-sheet axes, twisted triangles', P: { J: -.8, axis: 'tri', mtwist: 15.6, h: .5, aniso: 1.2, T: .5, rule: 'heatbath' }, ON: {} },
  { n: 'electrons pushing back, three stacked spins', P: { J: 1, Jp: .7, d: .8, h: .2, aniso: .3, T: .6, radius: .3, layers: 3, theta: 0, g: 0, gE: 2, rule: 'metropolis' }, ON: { moire: true, weyl: true } }];
(async () => {
  const b = await chromium.launch({ args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader'] }), p = await b.newPage({ viewport: { width: 900, height: 700 } }), errs = [];
  p.on('pageerror', e => errs.push(e.message)); await p.goto('file://' + require('path').resolve(__dirname, '../twisted-kagome-weyl-hyperlattice.html')); await p.waitForTimeout(600);
  const out = await p.evaluate(async ([c, base, OFF, first]) => {
    running = false; applyState({ ...TOY, ...base, ...c.P }, { ...OFF, ...c.ON }, {});
    if (c.ON.weyl) { for (let k = 0; k < 200 && !(ELT && HALL && HALL.gen === hallGen); k++)await new Promise(r => setTimeout(r, 50)); hallTable(); }
    Tcur = P.T; const N = G.N, A = x => Array.from(x), bl = [], NB = 40, per = 14000;
    for (let k = 0; k < 2000; k++)isingSweep(N);
    let tg = 0, tl = 0; const hot = !hasRules() && !hasGauge() && !elOn();
    for (let q = 0; q < NB; q++) { const a = [0, 0, 0, 0]; for (let k = 0; k < per; k++) { isingSweep(3 * N); energies(); a[0] += E.tot - E.ES; a[1] += E.mv; a[2] += E.chi; a[3] += E.phase; if (hot && k % 20 === 0) { TH.key = JSON.stringify([P, ON, CPL, G.N]); TH.skip = 0; pushTherm(); } } bl.push(a.map(v => v / per)); }
    const o = { n: c.n, P: { ...P }, N, SB: A(G.SB), X: A(G.X), Y: A(G.Y), bl, therm: hot ? TH.g / TH.l : null, on: elOn(), hyperSpin,
      bonds: A(G.bi).map((i, e) => [i, G.bj[e], G.bOn[e] ? G.bJ[e] : 0, G.bt[e]]).filter(b => b[2]), ax: A(G.ex).map((v, i) => [v, G.ey[i], G.ez[i]]),
      hyp: A(G.hK).map((K, h) => [A(G.hN.subarray(G.hS[h], G.hS[h + 1])), K, G.hCon[h], G.hAct[h]]).filter(h => h[3]), tri: A(G.tri),
      sh: gaugeOn ? A(G.si).map((i, e) => [i, G.sj[e], G.sw[e], G.sw0[e]]).filter(e => e[2]) : [], v: A(G.vx).map((v, i) => [v, G.vy[i]]), el: elOn() ? Array.from({ length: 401 }, (_, q) => elE(q / 400)) : null };
    if (first) { // neutron maps of free and of locked in-sheet spins, for a direct sum
      o.sq = []; for (const q of [{ dim: 'vec', J: -1, T: .3 }, { dim: 'ising', axis: 'tri', mtwist: 12, J: -1, T: .5 }]) { applyState({ ...TOY, layers: 1, radius: 3, ...q }, OFF, {}); Tcur = P.T; for (let k = 0; k < 60; k++)isingSweep(G.N); energies(); SQ.key = ''; for (let k = 0; k < 4; k++)pushSq(); o.sq.push({ X: A(G.X), Y: A(G.Y), S: [A(G.Sx), A(G.Sy), A(G.Sz)], map: A(SQ.S), qm: SQ.qm, chk: SQ.chk }); } }
    return o; }, [CASES[+process.argv[3]], base, OFF, process.argv[3] === '0']);
  fs.writeFileSync(process.argv[2], JSON.stringify(out)); if (errs.length) { console.log(errs); process.exitCode = 1; } await b.close();
})();
