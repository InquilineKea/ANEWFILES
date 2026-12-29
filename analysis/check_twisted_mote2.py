#!/usr/bin/env python3
"""Twisted MoTe2 without a magnetic field: exact solve of the first hole band, after reproducing published results.

Holes in one valley of the continuum model of Wu et al., Coulomb repulsion 2 pi e^2/(eps q) (q = 0 dropped), nothing filled underneath, so
there is no background-charge choice to make. exact_solve.cpp is compiled on first use into a temporary folder. Parameter sets: reddy (arXiv
2304.12261), wang (2306.02501), jia (2311.04958, fitted at 3.7 deg), r39 and r45 (Refs. 39 and 45 in Table II of arXiv 2309.14429).

  test                                solver against operators on every state, filled/empty mirror, valleys, Chern numbers of full bands   (1 min)
  published                           absolute energies of arXiv 2309.16548 (Fig. 2) and gaps of 2304.12261 (Figs. 7, 8)                      (2 min)
  solve jia 3.7 10 1 fits [N]         winner at filling 1/3 (or 2) on a patch where the tripled wave fits, or "blocked"; N = 21 or 24      (1 min)
  chern jia 3.7 10 1 blocked          total Chern number of the three ground states over all boundary twists, 21 cells                     (2 min)
  compare jia 3.7 10                  energy per hole, blocked minus fits, after removing each patch's own image energy                    (1 min)
  second jia 3.7 10 fits 1            a second band, holding at most this many holes                                                       (1 to 4 min)
  valley jia 3.7 10 21 1 0,1 fits     lowest energy with this many holes in the other valley                                               (1 to 4 min)
"""
import os,sys,subprocess,itertools,tempfile,time
from collections import defaultdict
from math import comb,erfc,factorial as fac
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np, scipy.sparse as sp
HERE=os.path.dirname(os.path.abspath(__file__));KIN=3809.98                                                 # hbar^2/2m_e, meV A^2
SETS={'reddy':(11.2,-91.,-13.3,.62),'wang':(20.8,-107.7,-23.8,.60),'r39':(8.,-89.6,-8.5,.62),'r45':(9.2,-99.,-11.2,.62),'jia':(16.5,-105.9,-18.8,.60)}      # V, phase, w, mass
SHAPE={9:((3,0),(0,3)),12:((4,2),(2,4)),15:((5,1),(0,3)),18:((3,0),(0,6)),21:((5,1),(4,5)),24:((5,1),(1,5)),27:((6,3),(3,6)),30:((5,1),(0,6))}
class Bands:
    """moire bands of holes in one valley of AA-stacked MoTe2; energies in meV, lengths in A"""
    def __init__(s,th,par='reddy',cut=5.2):
        V,ph,w,m=SETS[par] if isinstance(par,str) else par;a=3.52/(2*np.sin(np.radians(th)/2));s.a=a;g=4*np.pi/np.sqrt(3)/a;s.gn=g
        s.g1,s.g2=g*np.array([1,0.]),g*np.array([.5,3**.5/2]);s.cell=(2*np.pi)**2/(s.g1[0]*s.g2[1]);c=int(cut)+1
        s.pw=[(l,i,j) for l in (0,1) for i in range(-c-2,c+3) for j in range(-c-2,c+3) if np.linalg.norm(i*s.g1+j*s.g2)<cut*g];s.R=c+2;at={p:n for n,p in enumerate(s.pw)};n=len(s.pw)
        s.kap=((s.g1+s.g2)/3,(2*s.g1-s.g2)/3);s.kin=KIN/m;H=np.zeros((n,n),complex);star=[(1,0),(-1,1),(0,-1)]   # g1, g3, g5
        for (l,i,j),u in at.items():
            f=np.exp(1j*np.radians(ph)*(1,-1)[l])
            for x,y in star:
                for sg in (1,-1):
                    z=at.get((l,i+sg*x,j+sg*y))
                    if z is not None:H[z,u]+=-V*(f if sg>0 else np.conj(f))
            if l==0:
                for x,y in ((0,0),(0,1),(-1,1)):                                    # w(1+exp(i g2 r)+exp(i g3 r)), layer 2 -> 1
                    z=at.get((1,i-x,j-y))
                    if z is not None:H[u,z]+=w;H[z,u]+=w
        s.H0=H;s.G=np.array([i*s.g1+j*s.g2 for _,i,j in s.pw]);s.L=np.array([p[0] for p in s.pw]);s.off=np.array(s.kap)[s.L]
    def solve(s,k,nb=1):
        q=k+s.G-s.off;w,v=np.linalg.eigh(s.H0+np.diag(s.kin*(q*q).sum(1)));return w[:nb],v[:,:nb]
    def grid(s,v):
        o=np.zeros((2,2*s.R+1,2*s.R+1),complex)
        for z,(l,i,j) in enumerate(s.pw):o[l,i+s.R,j+s.R]=v[z]
        return o
    def chern(s,n=18,b=0):
        """link-variable Chern number and mean/std of Berry curvature, trace excess"""
        u=[[s.solve(i/n*s.g1+j/n*s.g2,b+1)[1][:,b] for j in range(n)] for i in range(n)];gr=[[s.grid(x) for x in r] for r in u]
        def at(i,j):
            a,i=divmod(i,n);b_,j=divmod(j,n);x=np.zeros_like(gr[0][0]);D=x.shape[1];x[:,:D-a or None,:D-b_ or None]=gr[i][j][:,a:,b_:];return x
        F=np.zeros((n,n))
        for i in range(n):
            for j in range(n):p=[at(i,j),at(i+1,j),at(i+1,j+1),at(i,j+1)];F[i,j]=np.angle(np.prod([np.vdot(p[t],p[(t+1)%4]) for t in range(4)]))
        return F.sum()/2/np.pi,F*n*n/2/np.pi
def solver():
    p=os.path.join(tempfile.gettempdir(),f'exact_solve_{os.getuid()}');src=os.path.join(HERE,'exact_solve.cpp')
    if not os.path.exists(p) or os.path.getmtime(p)<os.path.getmtime(src):subprocess.run(['g++','-O3','-march=native','-fopenmp','-o',f'{p}.{os.getpid()}',src],check=True);os.replace(f'{p}.{os.getpid()}',p)
    return p
class Patch:
    """N cells with periodic boundary L1,L2 = rows of shape; tw = boundary twist in turns"""
    def __init__(s,B,N,eps=10.,nb=1,tw=(0,0),shape=None,gate=None,qc=4.):
        s.B,s.N,s.nb,s.eps=B,N,nb,eps;(a,b),(c,d)=shape or SHAPE[N];assert a*d-b*c==N;s.T=np.array([[d,-c],[-b,a]]);s.tw=tw           # k-lattice vectors (rows, /N)
        s.k=sorted({((d*m-b*n)%N,(-c*m+a*n)%N) for m in range(N) for n in range(N)});assert len(s.k)==N;s.ix={k:i for i,k in enumerate(s.k)}
        s.add=np.array([[s.ix[(p[0]+r[0])%N,(p[1]+r[1])%N] for r in s.k] for p in s.k]);t=tw[0]*s.T[0]+tw[1]*s.T[1]
        s.kc=(np.array(s.k)+t)/N;s.kv=s.kc@np.array([B.g1,B.g2]);w,C=[],[]
        for k in s.kv:x,v=B.solve(k,nb);w.append(x);C+=[B.grid(v[:,i]) for i in range(nb)]
        s.e=np.array(w).ravel();s.C=np.array(C);s.mom=np.repeat(np.arange(N),nb);s.band=np.tile(np.arange(nb),N);s.No=N*nb
        r=s.r=int(qc)+3;R=B.R;D=2*R+1;F=s.C.reshape(s.No,-1);s.lam=np.zeros((2*r+1,2*r+1,s.No,s.No),complex)                            # <u_i| p -> p+G |u_j>
        for x in range(-r,r+1):
            for y in range(-r,r+1):
                S=np.zeros_like(s.C);X=slice(max(0,-x),D-max(0,x));Y=slice(max(0,-y),D-max(0,y));S[:,:,X,Y]=s.C[:,:,slice(max(0,x),D-max(0,-x)),slice(max(0,y),D-max(0,-y))];s.lam[x+r,y+r]=F.conj()@S.reshape(s.No,-1).T
        A=N*B.cell;G=np.array([[x*B.g1+y*B.g2 for y in range(-r,r+1)] for x in range(-r,r+1)]);kk=np.repeat(s.kv,nb,0);q=np.linalg.norm(kk[None,None,None,:]-kk[None,None,:,None]+G[:,:,None,None],axis=-1)
        s.V=np.where((q>1e-9)&(q<qc*B.gn+1e-9),2*np.pi*14399.645/eps/np.maximum(q,1e-9)/A*(np.tanh(q*gate) if gate else 1),0)
        s.pairs=[[] for _ in range(N)]
        for i in range(s.No):
            for j in range(i+1,s.No):s.pairs[s.add[s.mom[i],s.mom[j]]].append((i,j))
        s.W=[s.block(P) for P in s.pairs]
    def block(s,P):
        """W[(i<j),(k<l)], coefficient of c+_i c+_j c_l c_k"""
        P=np.array(P);i,j=P[:,:1],P[:,1:];k,l=i.T,j.T;K=np.array(s.k)[s.mom];r=s.r;n=2*r+1
        def U(k,l):
            um=(K[k]+K[l]-K[i]-K[j]);assert (um%s.N==0).all();um=um//s.N;o=0
            for x in range(n):
                for y in range(n):
                    X,Y=x+um[...,0],y+um[...,1];ok=(X>=0)&(X<n)&(Y>=0)&(Y<n);o=o+s.V[x,y][i,k]*s.lam[x,y][i,k]*np.where(ok,s.lam[X%n,Y%n,l,j].conj(),0)
            return o
        w=U(k,l)-U(l,k);return (w+w.conj().T)/2
    def flip(s):
        """swap filled and empty in a single band: returns energy of the full band; e, W now describe the empty states"""
        assert s.nb==1;full=np.zeros(s.N);off=0
        for P,W in zip(s.pairs,s.W):
            for t,(i,j) in enumerate(P):x=W[t,t].real;full[i]+=x;full[j]+=x;off+=x
        E=s.e.sum()+off;s.e=-(s.e+full);s.W=[w.conj() for w in s.W];s.neg=True;return E
    def ed(s,Ne,nev=4,it=160,up=-1,sec=(),threads=None):
        f=os.path.join(tempfile.gettempdir(),f'mote2_{os.getpid()}')
        with open(f+'.in','wb') as o:
            np.array([s.No,Ne,s.N],np.int32).tofile(o);s.mom.astype(np.int32).tofile(o);s.band.astype(np.int32).tofile(o);s.add.astype(np.int32).tofile(o);s.e.astype(float).tofile(o)
            for w in s.W:w.astype(complex).tofile(o)
        subprocess.run([solver(),f+'.in',f+'.out',str(nev),str(it),str(up),*map(str,sec)],check=True,env={**os.environ,**({'OMP_NUM_THREADS':str(threads)} if threads else {})});b=open(f+'.out','rb').read();os.remove(f+'.in');os.remove(f+'.out');p=0;r={}
        while p<len(b):
            K,n=np.frombuffer(b,np.int32,2,p);p+=8;res=np.frombuffer(b,float,1,p)[0];p+=8;e=np.frombuffer(b,float,nev,p);p+=8*nev;bs=np.frombuffer(b,np.uint64,n,p);p+=8*n;v=np.frombuffer(b,complex,n*nev,p).reshape(nev,n);p+=16*n*nev;r[int(K)]=dict(E=e,b=bs,v=v,res=res)
        return r
def low(r,n=3):
    L=sorted((e,K,j) for K,o in r.items() for j,e in enumerate(o['E']) if e<1e8);return L[:n],(L[n][0]-L[n-1][0] if len(L)>n else 0),L[n-1][0]-L[0][0],L
laugh=lambda N,NA:N*fac(N-2*NA-1)//fac(NA)//fac(N-3*NA)
def steps(x,N,NA,Ne):
    a,b=3*comb(Ne,NA),laugh(N,NA);return x[a]-x[a-1],x[b]-x[b-1]
def pick(x):a,b=x;return 'WAVE' if a>.8 and a>2*b else 'CHERN' if b>.8 and b>2*a else 'unclear'
def pes(s,r,gs,NA,Ne):
    """entanglement of NA particles with the rest, equal mixture of the listed states: sorted -log p, one momentum block at a time"""
    lab=defaultdict(list)
    for t in itertools.combinations(range(s.No),NA):
        K=s.ix[(0,0)]
        for i in t:K=s.add[K,s.mom[i]]
        lab[K].append(sum(1<<i for i in t))
    at={K:{z:n for n,z in enumerate(v)} for K,v in lab.items()};where={z:(K,n) for K,v in at.items() for z,n in v.items()};rho={K:0 for K in at};combs=list(itertools.combinations(range(Ne),NA))
    for _,K0,j in gs:
        b,v=r[K0]['b'],r[K0]['v'][j];occ=np.zeros((len(b),Ne),np.uint64);cnt=np.zeros(len(b),int)
        for i in range(s.No):o=(b>>np.uint64(i)&np.uint64(1)).astype(bool);occ[o,cnt[o]]=i;cnt[o]+=1
        A,Q,X=[],[],[]
        for c in combs:
            keep=np.zeros(len(b),np.uint64)
            for z in c:keep|=np.uint64(1)<<occ[:,z]
            A.append(keep);Q.append(b^keep);X.append(v*(-1)**((sum(c)-NA*(NA-1)//2)%2))
        A,Q,X=map(np.concatenate,(A,Q,X));ua,ia=np.unique(A,return_inverse=True);kk=np.array([where[int(z)] for z in ua])
        for K in at:
            o=kk[ia,0]==K
            if not o.any():continue
            _,q=np.unique(Q[o],return_inverse=True);m=sp.csr_matrix((X[o],(kk[ia[o],1],q)),shape=(len(at[K]),q.max()+1));rho[K]=rho[K]+(m@m.conj().T).toarray()/len(combs)/len(gs)
    return np.sort(-np.log(np.maximum(np.concatenate([np.linalg.eigvalsh(z) for z in rho.values() if not np.isscalar(z)]),1e-30)))
def ferm(b,perm):
    """occupation strings with orbital i renamed perm[i]: new strings and signs"""
    n=len(perm);new=np.zeros_like(b);sg=np.zeros(len(b),int)
    for i in range(n):
        o=(b>>np.uint64(i)&np.uint64(1)).astype(bool);new[o]|=np.uint64(1<<int(perm[i]))
        for j in range(i+1,n):
            if perm[j]<perm[i]:sg+=o&(b>>np.uint64(j)&np.uint64(1)).astype(bool)
    return new,1-2*(sg%2)
class Grid:
    """the same few lowest states at every boundary twist, for their total Chern number"""
    def __init__(g,B,N,eps,ne,flip,n=(6,6),shape=None,nst=3,gate=None,it=110):
        g.n=n;g.N=N;g.ne=ne;g.flip=flip;g.st={};g.lev={}
        for i in range(n[0]):
            for j in range(n[1]):
                s=Patch(B,N,eps,1,(i/n[0],j/n[1]),shape,gate);E=s.flip() if flip else 0;r=s.ed(ne,nst+2,it);L=low(r,nst)[3];g.st[i,j]=(s,r,L);g.lev[i,j]=[(e+E,K) for e,K,_ in L[:nst+4]];g.res=max(getattr(g,'res',0),max(r[K]['res'] for _,K,_ in L[:nst]))
        g.nst=nst
    def link(g,a,b):
        """overlap matrix between the groups at grid points a and b (neighbours); wraps by renaming orbitals"""
        n=g.n;aw=(a[0]%n[0],a[1]%n[1]);bw=(b[0]%n[0],b[1]%n[1]);s,r,L=g.st[aw];t,q,M=g.st[bw];N=g.N
        # following orbital i from twist a to twist b: k_i + (b//n - a//n).T
        A=np.array([a[0]//n[0],a[1]//n[1]])@s.T;Bv=np.array([b[0]//n[0],b[1]//n[1]])@s.T;perm=np.zeros(N,int);ov=np.zeros(N,complex);R=s.B.R;D=2*R+1
        for i,k in enumerate(s.k):
            x=np.array(k)-A+Bv;f=x//N;perm[i]=t.ix[tuple(x%N)]
            # same physical momentum change: k_j + f N = k_i - A + B, plane wave Gs of s continues as Gt = Gs - f
            C=s.C[i];E=t.C[perm[i]];X=slice(max(0,-f[0]),D-max(0,f[0]));Y=slice(max(0,-f[1]),D-max(0,f[1]))
            ov[i]=np.vdot(C[:,X,Y],E[:,slice(max(0,f[0]),D-max(0,-f[0])),slice(max(0,f[1]),D-max(0,-f[1]))])
        if g.flip:ov=ov.conj()
        W=np.zeros((g.nst,g.nst),complex);cache={}
        for x,(_,K,p) in enumerate(L[:g.nst]):
            if K not in cache:
                b0=r[K]['b'];nw,sg=ferm(b0,perm);w=np.ones(len(b0),complex)
                for i in range(N):o=(b0>>np.uint64(i)&np.uint64(1)).astype(bool);w[o]*=ov[i]
                cache[K]=(nw,sg*w)
            nw,w=cache[K]
            for y,(_,K2,p2) in enumerate(M[:g.nst]):
                bb=q[K2]['b'];z=np.searchsorted(bb,nw);z[z==len(bb)]=0
                if bb[z[0]]!=nw[0]:continue
                W[x,y]=(r[K]['v'][p].conj()*w*q[K2]['v'][p2][z]).sum()
        return W
    def chern(g):
        n=g.n;F=0;worst=1;big=0
        for i in range(n[0]):
            for j in range(n[1]):
                c=[(i,j),(i+1,j),(i+1,j+1),(i,j+1)];M=[g.link(c[k],c[(k+1)%4]) for k in range(4)];worst=min(worst,min(np.linalg.svd(m)[1].min() for m in M));f=np.angle(np.prod([np.linalg.det(m) for m in M]));big=max(big,abs(f));F+=f
        return F/2/np.pi,worst,big
    def gaps(g):
        """direct gap over all twists and the spread of the group"""
        k=g.nst;return min(v[k][0]-v[k-1][0] for v in g.lev.values()),min(v[k][0] for v in g.lev.values())-max(v[k-1][0] for v in g.lev.values()),max(v[k-1][0]-v[0][0] for v in g.lev.values())
def image(B,shape,eps):
    """energy of one unit charge with its own periodic images in a neutralising sheet, bare Coulomb (Ewald), meV; half of it belongs to each particle"""
    a=B.a;A=np.array([[1,0],[-.5,3**.5/2]])*a;L=np.array(shape)@A;S=abs(np.linalg.det(L));G=2*np.pi*np.linalg.inv(L).T;e2=14399.645/eps
    def f(al):
        r=[np.linalg.norm(i*L[0]+j*L[1]) for i in range(-12,13) for j in range(-12,13) if i or j];g=[np.linalg.norm(i*G[0]+j*G[1]) for i in range(-12,13) for j in range(-12,13) if i or j]
        return sum(erfc(al*x)/x for x in r)+2*np.pi/S*sum(erfc(x/2/al)/x for x in g)-2*al/np.pi**.5-2*np.pi**.5/(S*al)
    x,y=f(1.8/S**.5),f(2.4/S**.5);assert abs(x-y)<1e-9*abs(x)+1e-12,(x,y);return e2*x
class Valleys(Patch):
    """lowest band of both valleys (band label 0 = K, 1 = K'); K' is the time reverse: u'(k) = conj u(-k). Opposite valleys only see each other's density"""
    def __init__(s,B,N,eps,shape,gate=None):
        one=Patch(B,N,eps,1,(0,0),shape,gate);s.B,s.N,s.nb,s.eps,s.k,s.ix,s.add=B,N,2,eps,one.k,one.ix,one.add;s.No=2*N;s.mom=np.repeat(np.arange(N),2);s.band=np.tile([0,1],N);r=s.r=one.r;n=2*r+1
        neg=[];sh=[]
        for k in one.k:q=tuple((-np.array(k))%N);neg.append(one.ix[q]);sh.append((-np.array(k)-np.array(q))//N)          # -k = q + sh*N
        s.lam=np.zeros((n,n,s.No,s.No),complex);s.V=np.zeros((n,n,s.No,s.No));s.e=np.zeros(s.No);s.e[::2]=one.e;s.e[1::2]=one.e[neg]
        for x in range(n):
            for y in range(n):
                s.lam[x,y][::2,::2]=one.lam[x,y]
                for a in (0,1):
                    for b in (0,1):s.V[x,y][a::2,b::2]=one.V[x,y]
        # rho'_{ij}(G) with j = i+q+G : <u'_i|..|u'_j> = conj of <u_{-i}| at -q-G |u_{-j}>
        for i in range(N):
            for j in range(N):
                d=sh[j]-sh[i]
                for x in range(n):
                    for y in range(n):
                        X,Y=2*r-x+d[0],2*r-y+d[1]
                        if 0<=X<n and 0<=Y<n:s.lam[x,y][2*i+1,2*j+1]=one.lam[X,Y][neg[i],neg[j]].conj()
        s.pairs=[[] for _ in range(N)]
        for i in range(s.No):
            for j in range(i+1,s.No):s.pairs[s.add[s.mom[i],s.mom[j]]].append((i,j))
        s.W=[s.block(P) for P in s.pairs]
    def sector(s,Ne,flips,nev=2,it=200,sec=(),h=60.):
        """lowest levels with exactly `flips` holes in valley K' (a valley field h pushes the others up, then is subtracted): [(E,K)], worst residual, worst impurity"""
        e=s.e.copy();s.e[1::2]-=h;r=s.ed(Ne,nev,it,flips,sec);s.e=e;m=np.uint64(int('10'*s.N,2));out=[];bad=0
        for K,o in r.items():
            c=np.array([bin(int(z&m)).count('1') for z in o['b']])
            for x,v in zip(o['E'],o['v']):
                if x<1e8:bad=max(bad,1-(abs(v)**2)[c==flips].sum());out.append((x+h*flips,K))
        return sorted(out),max(o['res'] for o in r.values()),bad
FITS={12:((4,2),(2,4)),21:((5,1),(4,5)),24:((5,4),(-1,4)),27:((6,3),(3,6))};BLOCKED={21:((7,0),(5,3)),24:((6,3),(2,5)),27:((6,5),(-3,2))}
shape=lambda N,w:{'fits':FITS,'blocked':BLOCKED}[w][N]

def test():
    B=Bands(2.);print('image energy of a hexagonal lattice, e^2 sqrt(density): %.5f (known -1.96052)'%(image(B,((1,0),(0,1)),1.)/2/14399.645*np.sqrt(3**.5/2)*B.a))
    for p,t in (('reddy',2.),('reddy',3.7),('wang',3.7),('jia',3.7)):print(p,t,'Chern number of the first band %.4f'%Bands(t,p).chern(12)[0])
    for N,nb,Ne,sh in ((6,1,3,((2,0),(0,3))),(4,2,3,((2,0),(0,2)))):                     # density waves as operators on every occupation, twisted boundary
        B=Bands(3.,'wang');s=Patch(B,N,8.,nb,(.13,.37),sh);No=s.No;Z,a,one,c=sp.diags([1.,-1.]),sp.csr_matrix([[0,1.],[0,0]]),sp.identity(2),[]
        for i in range(No):
            m=sp.identity(1)
            for j in range(No):m=sp.kron(a if j==i else Z if j<i else one,m,format='csr')
            c.append(m)
        H=sum(e*x.T@x for e,x in zip(s.e,c)).astype(complex);r=s.r;Q={}
        for x,y,i,j in itertools.product(range(2*r+1),range(2*r+1),range(No),range(No)):
            if s.V[x,y][i,j]>0:Q.setdefault(tuple(np.array(s.k[s.mom[j]])-s.k[s.mom[i]]+N*np.array([x-r,y-r])),[s.V[x,y][i,j],[]])[1].append((s.lam[x,y][i,j],i,j))
        for V,t in Q.values():
            A=sum(l*(c[i].T@c[j]) for l,i,j in t);H=H+V/2*(A@A.conj().T-sum(l*np.conj(m)*(c[i].T@c[u]) for l,i,j in t for m,u,w in t if j==w))
        f=np.where(np.isclose(sum(x.T@x for x in c).diagonal(),Ne))[0];w=np.linalg.eigvalsh(H.tocsr()[f][:,f].toarray());E=np.sort(np.concatenate([o['E'] for o in s.ed(Ne,6,200).values()]))[:12]
        print(f'{N} cells, {nb} band(s): solver against operators %.0e meV'%abs(E-w[:12]).max())
    B=Bands(3.);s=Patch(B,12,10.);a=np.sort(np.concatenate([o['E'] for o in s.ed(8,4).values()]));E=s.flip();b=np.sort(np.concatenate([o['E'] for o in s.ed(4,4).values()]))+E;print('8 holes against 4 empty states: %.0e meV'%abs(a[:20]-b[:20]).max())
    B=Bands(3.7,'jia');sh=((3,0),(0,3));s=Valleys(B,9,10.,sh);a=np.sort(np.concatenate([o['E'] for o in Patch(B,9,10.,1,(0,0),sh).ed(3,3).values()]))[:9];u,d=(s.sector(3,f,3)[0] for f in (1,2))
    print('valleys: all in either one %.0e meV, one against two of three turned %.0e meV'%(max(abs(np.array([x for x,_ in s.sector(3,f,3)[0]])[:9]-a).max() for f in (0,3)),max(abs(x[0]-y[0]) for x,y in zip(u[:9],d[:9]))))
    B=Bands(2.)
    for t,g in (('full band, want -1',Grid(B,9,10.,9,False,(4,4),nst=1)),('one hole, all 9 states, want -1',Grid(B,9,10.,1,False,(4,4),nst=9)),('8 holes of 12 at 2 deg, want -2',Grid(B,12,10.,8,False,(6,6),it=160))):print('total Chern number,',t,'%.4f (weakest link %.2f)'%g.chern()[:2])

def published():
    B=Bands(2.5)
    for nb,E in ((1,-71.7),(2,-73.7),(3,-74.2)):s=Patch(B,12,5.,nb,gate=50.);L=low(s.ed(4,2))[3];print(f'12 cells, 2.5 deg, eps 5, {nb} band(s): %.2f meV; plot in 2309.16548 reads {E}'%(L[0][0]+6*2*np.pi*14399.645/5*50/(12*B.cell)),flush=True)
    for th,eps,n,w in ((1.8,10,1,'gap 2.0'),(2.,10,2,'gap 2.2'),(2.5,10,1,'fourth level 1.4'),(2.5,10,2,'fourth level 1.25')):
        s=Patch(Bands(th),27,eps)
        if n==2:s.flip()
        r=s.ed(9,4 if n==2 or th<2 else 2,130,sec=[s.ix[k] for k in ((0,0),(9,9),(18,18))],threads=4);print(f'27 cells, {th} deg, eps {eps}, n={n}/3: gap %.2f, fourth level above the lowest %.2f meV; read from 2304.12261: {w}'%(low(r)[1],low(r)[1]+low(r)[2]),[s.k[K] for _,K,_ in low(r)[0]],flush=True)

def solve(par,th,eps,n,w,N=21):
    N=int(N);s=Patch(Bands(float(th),par),N,float(eps),1,(0,0),shape(N,w));assert ((N//3,N//3) in s.ix)==(w=='fits')
    if n=='2':s.flip()
    r=s.ed(N//3,3,160);gs,gap,sp,_=low(r);x=steps(pes(s,r,gs,3,N//3),N,3,N//3);print(par,th,eps,f'n={n}/3, {N} cells, wave {w}: gap %.2f spread %.2f meV, step wave %.2f / Chern %.2f:'%(gap,sp,*x),pick(x),'| residual %.0e'%max(r[K]['res'] for _,K,_ in gs))

def chern(par,th,eps,n,w):
    g=Grid(Bands(float(th),par),21,float(eps),7,n=='2',(3,3),shape(21,w),it=160);c=g.chern();C=c[0]-3 if n=='2' else c[0]                # empty states: 3 full bands of -1 each, plus theirs
    print(par,th,eps,f'n={n}/3, wave {w}: holes, total Chern number of three states %.4f'%C,'| weakest link %.2f, largest flux %.2f of pi'%(c[1],c[2]/np.pi),'| smallest gap at any twist %.2f, spread %.2f meV'%(g.gaps()[0],g.gaps()[2]))

def compare(par,th,eps):
    E=[]
    for w in ('fits','blocked'):B=Bands(float(th),par);s=Patch(B,21,float(eps),1,(0,0),shape(21,w));E.append(np.mean([e for e,_,_ in low(s.ed(7,3,160))[0]])/7+image(B,shape(21,w),float(eps))/2)
    print(par,th,eps,'n=1/3, mean of three states, blocked minus fits: %+.3f meV per hole'%(E[1]-E[0]))

def second(par,th,eps,w,up):
    s=Patch(Bands(float(th),par),21,float(eps),2,(0,0),shape(21,w));r=s.ed(7,2,200,int(up),[s.ix[k] for k in (((0,0),(7,7),(14,14)) if w=='fits' else ((0,0),(0,7),(0,14)))],4);gs,gap,sp,L=low(r);x=steps(pes(s,r,gs,3,7),21,3,7);m=int('10'*21,2)
    print(par,th,eps,f'n=1/3, wave {w}, at most {up} holes in band 2: energy %.3f gap (these three momenta) %.2f spread %.2f meV, steps %.2f / %.2f'%(L[0][0],gap,sp,*x),pick(x),'| holes in band 2: %.2f'%(sum(sum(bin(int(z)&m).count('1')*abs(c)**2 for z,c in zip(r[K]['b'],r[K]['v'][j])) for _,K,j in gs)/3))

def valley(par,th,eps,N,n,flips,w='fits'):
    N=int(N);s=Valleys(Bands(float(th),par),N,float(eps),SHAPE[N] if N in (9,15,18) else shape(N,w))
    for f in flips.split(','):x,res,bad=s.sector(N*int(n)//3,int(f),1,160);print(par,th,eps,f'n={n}/3, {N} cells, {w}, {f} holes in the other valley: %.3f meV (residual %.0e)'%(x[0][0],res),flush=True)

if __name__=='__main__':
    a=sys.argv[1:];F={f.__name__:f for f in (test,published,solve,chern,compare,second,valley)}
    if not a or a[0] not in F:sys.exit(__doc__)
    F[a[0]](*a[1:])
