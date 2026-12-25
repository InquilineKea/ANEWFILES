// Run the lattice page's Weyl and surface code in Node: node check_surface_states.cjs <out.json>
const fs=require('fs');const h=fs.readFileSync(__dirname+'/../twisted-kagome-weyl-hyperlattice.html','utf8');
const a=h.indexOf('/* ------------------------------------------------------------------ Weyl spectral block */'),b=h.indexOf('function bandsOnly(');
const src=`const SQ3=Math.sqrt(3),TAU=2*Math.PI,D2R=Math.PI/180,clamp=(x,a,b)=>x<a?a:x>b?b:x;let P={},ON={weyl:true};`+h.slice(a,b)+h.slice(h.indexOf('const c3=()=>'),h.indexOf('let SURF=null;'))+`;return {set:p=>P=p,weylCompute,get:()=>WEYL,surfaceDOS,blochH,HR,HI,eig3,chernAt};`;
const M=new Function(src)();
const base={t:1,breath:0,flux:90,mA:0,tz:0,dz:.8,gapSel:'12',kzCut:0,Nk:18};
const out=[];
for(const q of [{},{gapSel:'23'},{flux:60,dz:.6,mA:.5},{flux:120,mA:1,dz:.5,tz:.2},{flux:90,breath:.15,dz:.7}]){M.set({...base,...q});M.weylCompute();const W=M.get();const nd=W.nodes.map(n=>{M.blochH(n.k1,n.k2,n.kz);return {k2:n.k2,kz:n.kz,chi:n.chi,E:M.eig3()[W.gl]};});
 console.log(JSON.stringify(q),'nodes',nd.map(n=>`${n.chi}@k2=${n.k2.toFixed(2)},kz=${n.kz.toFixed(2)},E=${n.E.toFixed(3)}`).join(' '),'Cs',W.Cs.join(''));
 out.push({q:{...base,...q},nd,kz:W.kz,Cs:W.Cs,gaps:W.gaps});}
// save DOS slices for numpy comparison
M.set(base);const sl=[];for(const kz of [0.3,1.2,2.0])for(let j=0;j<40;j++)sl.push([2*Math.PI*j/40,kz,M.surfaceDOS(2*Math.PI*j/40,kz,-1,.02)]);
const t=Date.now();for(let i=0;i<4096;i++)M.surfaceDOS(i*.01,i*.02,-1,.02);console.log('ms for 64x64',Date.now()-t);
fs.writeFileSync(process.argv[2],JSON.stringify({out,sl}));
