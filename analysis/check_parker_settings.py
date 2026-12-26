#!/usr/bin/env python3
"""Our exact solve at the settings of Parker et al., arXiv 2112.13837 (fractional Chern insulators in magic-angle graphene).

Their model: 1.06 deg, w1 = 110 meV, hBN 30 meV on one sheet, eps = 10, gate at 250 A, background counted from half-full flat bands,
seven of eight flat bands full, the last one two thirds full. "lam" scales the total dispersion of one electron added at three
full flat bands (1 is physical). Solved here for the seven holes on 21 cells, with density waves and ARPACK (not the page's solver).

  widths                       total width against the points of their Fig. 3 (read off the plot), hole/electron identity     (10 s)
  solve .6 .25 fits            winner on a 21-cell patch where the tripled wave fits; "blocked": one where it cannot fit       (1 min)
        [twist]                other twist angle in degrees
  flat .53 0                   the same patch, with the width as seen by the holes scaled instead (0 is flat for them)         (1 min)
  ends .6 5x2                  levels in a field as seen from three full flat bands and as seen by the minority carriers       (1 min)
  field .7 6x2                 their top band with one flux quantum per 6 cells, 12 x 12 mesh: width and trace number         (1 min)
"""
import itertools, multiprocessing as mp, os, sys, time
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np, scipy.sparse as sp
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import check_magic_bench as B, check_charge_background as C, check_fractional_rival as R, check_band_in_field as F
SHAPE={'fits':((5,1),(4,5)),'blocked':((7,0),(5,3))}                     # both 21 cells and close to round
def settings(k,twist=1.06):return {**C.GR,'v':np.sqrt(3)/2*2.8*2.46,'w1':.110,'w0':k*.110,'mb':.03,'th':np.radians(twist)}


class Top(R.Band):
    """upper flat band of one copy, everything else full below it; e and lam are those of the holes (particles=False)"""
    def __init__(s,q,N=21,shape=None,lam=1.,holes=True):
        if shape:C.CL[N]=shape
        c=C.Cl(q,N,10.,250.);M=c.M;s.N,s.k,s.ix,s.Q,s.V,s.to=N,c.k,c.ix,c.Q,c.V,c.to;s.minus=[s.Q.index((-x,-y)) for x,y in s.Q];U=M[:,:,1,1]
        # filled minus half: 3 copies x (1/2 + 1/2), own copy 1/2 - 1/2; exchange only within the own copy
        s.bm=c.e[:,1];h=s.bm+.5*np.einsum('q,qk->k',s.V,abs(U)**2-abs(M[:,:,1,0])**2);own=-np.einsum('q,qk->k',s.V,abs(U)**2)
        for b,(x,y) in enumerate(s.Q):
            if x%N==0 and y%N==0:
                lo,up=(M[s.minus[b],:,i,i].sum() for i in (0,1));h=h+s.V[b]*((2*lo+up)*U[b]).real;own=own+s.V[b]*(up*U[b]).real
        s.ht=h;e=lam*(h-h.mean());s.W=np.ptp(e)
        if holes:
            neg=np.array([s.ix[-x%N,-y%N] for x,y in s.k]);s.lam=np.stack([-U[b][neg[s.to[b]]] for b in range(len(s.Q))]);s.e=-(e+own)[neg]
        else:s.lam,s.e=U,e


def verdict(s,pool=None):
    s.states(7);out=(pool.map if pool else map)(s.solve,range(21));out=list(out);low=sorted((e,K) for K,o in enumerate(out) for e in o[0]);gs=[K for _,K in low[:3]]
    at={sum(1<<i for i in t):n for n,t in enumerate(itertools.combinations(range(21),3))};rest,rho={},np.zeros((1330,1330),complex)
    if len(set(gs))<3:return 'neither',0,0,0
    for K in gs:
        r,c,x=[],[],[]
        for t in itertools.combinations(range(7),3):
            keep=(1<<s.occ[K][:,list(t)]).sum(1);c+=[at[z] for z in keep];r+=[rest.setdefault(z,len(rest)) for z in s.b[K]-keep];x.append(out[K][1]*(-1)**(sum(t)-3))
        m=sp.csr_matrix((np.concatenate(x),(r,c)),shape=(5985,1330));rho+=(m.T@m.conj()).toarray()/105
    xi=-np.log(np.maximum(np.sort(np.linalg.eigvalsh(rho))[::-1],1e-30));a,b=xi[105]-xi[104],xi[637]-xi[636]
    return 'wave' if a>.8 and a>2*b else 'Chern' if b>.8 and b>2*a else 'unclear',a,b,low[3][0]-low[2][0]


class Up(F.Field):
    """upper flat group in a field: total dispersion of one electron above three full flat bands, and its trace number"""
    def go(s,other,qc=2.05):
        cross=F.cross;P,n=s.P,s.n;gp={m:s.e[:,m].min()-s.e[:,m-1].max() for m in (P-1,P,P+1) if 0<m<2*P};s.m=m=max(gp,key=gp.get);full=s.C
        s.C=[c[:,:m] for c in full];lo=s.rho(qc);s.C=full;ex={k:lo[k]+other[k] for k in lo};s.charge=abs(ex[0,0])
        g1,g2=s.g[1],s.g[2];N1=P*n;A=F.cell(s.q)*N1**2;r=int(2.4*N1)+1;sc=np.sign(cross(g1,g2));V=lambda k:2*np.pi*14399.6/s.die*np.tanh(k*s.gate)/k/A
        U=[c[:,m:] for c in full];h=[np.diag(e[m:]).astype(complex) for e in s.e]
        for i,j in itertools.product(range(-r,r+1),repeat=2):
            q=(i*g1+j*g2)/N1;k=np.linalg.norm(q)
            if k<1e-12 or k>qc*np.linalg.norm(g1)+1e-9:continue
            for x,y in np.ndindex(n,n):
                M=s.M(U[x*n+y],full[((x+i)%n)*n+(y+j)%n],q);a,b=M[:,:m],M[:,m:];h[x*n+y]+=.5*V(k)*(b@b.conj().T-a@a.conj().T)
        for (a,b),z in ex.items():
            if a==b==0:continue
            G=a*g1+b*g2
            for x,y in np.ndindex(n,n):
                c=U[x*n+y];h[x*n+y]+=V(np.linalg.norm(G))*N1**2*np.conj(z)*(s.M(c,c,G)*np.exp(-1j*s.sg*sc*2*np.pi*(-a*y+b*x)/n)*(-1)**(a*b*P))
        s.w=np.array([np.linalg.eigvalsh((x+x.conj().T)/2) for x in h]);t=[]
        for i,j in ((1,0),(0,1),(1,1)) if g1@g2<0 else ((1,0),(0,1),(1,-1)):
            q=(i*g1+j*g2)/N1;d=0
            for x,y in np.ndindex(n,n):M=s.M(U[x*n+y],U[((x+i)%n)*n+(y+j)%n],q);d+=len(M)-(abs(M)**2).sum()
            t.append(2*d/(q@q)/((2*P-m)*n*n))
        s.T=np.mean(t)*2*np.pi/F.cell(s.q)*(1-1/P);return s                # the group holds 1 - 1/P states per cell, all with Chern number -1 in total


if __name__=='__main__':
    a=sys.argv[1:] or ['widths'];t0=time.time()
    if a[0]=='widths':
        for k,w in ((0,22.4),(.15,22.7),(.3,24.0),(.45,26.8),(.6,32.),(.75,40.)):
            s=Top(settings(k));print(f'w0/w1 {k}: total width {s.W:.1f} meV, theirs about {w}');B.report(f'w0/w1 {k}: total width, relative to their figure',abs(s.W/w-1),.03)
        C.CL[12]=((4,2),(2,4));E=[]
        for holes,n in ((True,4),(False,8)):
            s=Top(settings(.6),12,lam=.7,holes=holes);s.states(n);E.append(np.sort(np.concatenate([s.solve(K)[0] for K in range(12)])))
        B.report('12 cells: 4 holes against 8 electrons, spread of the offset (meV)',np.ptp((E[0]-E[1])[:8]),1e-6)
    elif a[0]=='solve':
        k,l,sh=float(a[1]),float(a[2]),a[3];s=Top(settings(k,float(a[4]) if len(a)>4 else 1.06),21,SHAPE[sh],l);B.report(f'K wave is {"allowed" if sh=="fits" else "blocked"} on this patch: wrong',float(((7,7) in s.ix)!=(sh=='fits')),.5)
        with mp.get_context('fork').Pool(3) as p:v=verdict(s,p)
        print(f'w0/w1 {k}, lam {l}, {sh}: {v[0]}, gap {v[3]:.2f} meV, steps {v[1]:.2f} (wave) / {v[2]:.2f} (Chern), width {s.W:.1f} meV')
        want={(.6,.25,'fits'):'wave',(.6,.25,'blocked'):'Chern',(.45,.25,'fits'):'Chern'}.get((k,l,sh)) if len(a)<5 else None
        if want:B.report('verdict as in the README: wrong',float(v[0]!=want),.5)
    elif a[0]=='flat':
        s=Top(settings(float(a[1])),21,SHAPE['fits']);s.e=s.e.mean()+float(a[2])*(s.e-s.e.mean())
        with mp.get_context('fork').Pool(3) as p:v=verdict(s,p)
        print(f'w0/w1 {a[1]}, hole width x{a[2]}: {v[0]}, gap {v[3]:.2f} meV, steps {v[1]:.2f} (wave) / {v[2]:.2f} (Chern)')
    elif a[0]=='ends':
        P,n=map(int,a[2].split('x'));q=settings(float(a[1]));lo=min(F.pair(q,P,n),key=lambda x:x.m);f=[Up(q,P,g,n=n,gate=250.).flats() for g in (1,-1)];up=f[0].go(f[1].rho())
        for t,x in (('one electron above three full flat bands',up),('minority carriers',lo)):print(f'{t}: levels about their mean',np.round((x.w-x.w.mean()).mean(0),2),f'meV, rms {x.w.std():.2f}')
        for l in (1,.31,.19):s=Top(settings(.45),21,SHAPE['fits'],l);print(f'no field, w0/w1 0.45, lam {l}: zone centre as seen by the minority carriers {s.e[s.ix[0,0]]-s.e.mean():+.2f} meV')
    else:
        P,n=map(int,a[2].split('x'));q=settings(float(a[1]));f=[Up(q,P,g,n=n,gate=250.).flats() for g in (1,-1)];x=f[0].go(f[1].rho())
        print(f'w0/w1 {a[1]}, flux 1/{P} = {F.tesla(q,P):.1f} T: width {np.ptp(x.w):.1f} meV, rms {x.w.std():.2f}, trace number {x.T:.3f}');B.report('states in the upper group: off from P - 1',abs(x.m-P-1),.5);B.report('charge above empty flat bands: off from 3 + 1/P',abs(x.charge-3-1/P),1e-6)
    print('SOME FAILED' if B.bad else 'ALL PASS',f'({time.time()-t0:.0f} s)');sys.exit(bool(B.bad))
