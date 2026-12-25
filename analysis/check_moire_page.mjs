// Run the moire page's own solver in Node and dump eigenvalues: node check_moire_page.mjs <page.html> <cases.json> <out.json>
import fs from 'node:fs';
const [,, page, inp, outp] = process.argv, h = fs.readFileSync(page, 'utf8');
const a = h.indexOf('function solverCore(self){'), b = h.indexOf('/* =================================================================== helpers');
const core = new Function(h.slice(a, b < 0 ? undefined : b) + ';return solverCore;')();
const out = []; const fake = { postMessage: m => out.push(m) }; core(fake);
for (const t of JSON.parse(fs.readFileSync(inp))) { fake.onmessage({ data: { ...t, cmd: 'evals', gen: 0, job: 'x', idx: 0 } }); }
fs.writeFileSync(outp, JSON.stringify(out.map(m => m.type === 'error' ? { error: m.msg } : { ev: Array.from(m.ev), sum: m.sum, ms: m.ms })));
