// Monte Carlo on the page vs exact enumeration of a small cluster with every spin coupling switched on.
// Usage: NODE_PATH=$(npm root -g) node analysis/check_monte_carlo.cjs <metropolis|heatbath> <nae|odd|even|onehot>   (needs Playwright + Chromium)
const {chromium}=require('playwright');
const [rule,con]=process.argv.slice(2);(async()=>{const errs=[];const b=await chromium.launch({args:['--use-angle=swiftshader','--enable-unsafe-swiftshader']}),p=await b.newPage({viewport:{width:900,height:700}});p.on('pageerror',e=>errs.push(e.message));await p.goto('file://'+require('path').resolve(__dirname,'../twisted-kagome-weyl-hyperlattice.html'));await p.waitForTimeout(600);
console.log(await p.evaluate(([rule,con])=>{running=false;
 applyState({...TOY,radius:.8,layers:2,theta:9.4,mtwist:8,J:-1,J2:.3,J2b:.2,J3:.25,Jd:-.35,Jp:.8,h:.2,breath:.1,Kup:.4,Kdn:-.3,Kint:.5,Krand:.6,density:.4,order:4,constraint:con,lamC:.8,lam:.3,gamma:.5,sSteps:0,T:1.1,rule,g:.5},{tense:false},{});
 const N=G.N;if(N>19)return 'N too big '+N;const B=1/P.T;let Z=0,U=0,M2=0,E0=null;for(let c=0;c<(1<<N);c++){for(let i=0;i<N;i++)G.s[i]=(c>>i)&1?1:-1;energies();if(E0===null)E0=E.tot;const w=Math.exp(-B*(E.tot-E0));Z+=w;U+=w*E.tot;M2+=w*E.m*E.m;}
 Tcur=P.T;let e=0,m=0;const bl=[];for(let i=0;i<2000;i++)isingSweep(N);for(let k=0;k<20;k++){let s=0;for(let i=0;i<20000;i++){isingSweep(2*N);energies();s+=E.tot;m+=E.m*E.m;}bl.push(s/20000);e+=s/20000/20;}
 const se=Math.sqrt(bl.reduce((a,v)=>a+(v-e)**2,0)/19/20);return `${rule} ${con} N=${N}, ${G.nH} hyperedges: exact U ${(U/Z).toFixed(4)} MC ${e.toFixed(4)} ± ${se.toFixed(4)} (${((e-U/Z)/se).toFixed(1)}σ) · m² exact ${(M2/Z).toFixed(4)} MC ${(m/4e5).toFixed(4)}`;},[rule,con]),errs.join());await b.close();})();
