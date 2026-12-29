#!/usr/bin/env python3
"""The moire page's flat band in a magnetic field, without the many-electron solve.

One flux quantum per P moire cells: the tunnelling's guiding-centre part is then a pair of phases, and one matrix in Landau
levels per momentum gives the bands. The flat pair is dressed by the charge background as on the page, both valleys included
(valley K' in a field B is valley K in -B). "Lower band" means the group below the gap before dressing.

  python3 check_band_in_field.py test        free levels, an exact identity for the overlaps, number of states   (seconds)
  python3 check_band_in_field.py limit       band energy per cell runs into the zero-field value                  (1-2 min)
  python3 check_band_in_field.py 6x2 [.82]   one field: P x mesh points, w0/w1; both directions                   (1-2 min)
  python3 check_band_in_field.py 4x2 .82 sheets   the same with the charge counted from two separate sheets,
                                            lower band before and after dressing, helpful direction only     (2-3 min)
  python3 check_band_in_field.py zero [.82]  the same numbers without a field                                     (10 s)
"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_magic_bench as B
GR=dict(a=2.46,v=2.1354*2.46,w0=.82*.0975,w1=.0975,th=np.radians(1.08),eps=0,phi=0,pois=.16,beta=3.14,ga=1,scal=0,nL=2,mb=.015,mt=0,V=0,L=3.1)
cross=lambda u,v:u[0]*v[1]-u[1]*v[0]
def cell(q):
    g=B.frame(q)[3];return (2*np.pi)**2/abs(cross(g[1],g[2]))
def tesla(q,P):return 413566.77/cell(q)/P
class Field:
    """one valley, one flux quantum per P moire cells; s=+1 or -1 is the direction of the field (valley K' at +B is K at -B)"""
    def __init__(s,q,P,sg=1,n=2,L=None,die=10.,gate=200.):
        s.q,s.P,s.sg,s.n,s.die,s.gate=q,P,sg,n,die,gate;_,_,p,g=B.frame(q);s.g=g;s.q0=p[0][0]-p[1][0];s.l2=2*np.pi*P/abs(cross(g[1],g[2]));l=np.sqrt(s.l2)
        kc=(L or q['L'])*np.linalg.norm(g[1]);N=s.N=int(round(kc*kc*s.l2/2))+2;s.nA,s.nB=(N,N+1) if sg>0 else (N+1,N)
        pad=int(1.9*N)+60;m=np.arange(1,pad);a=np.diag(np.sqrt(m),1);lam,U=np.linalg.eigh(1j*(a.T-a));s.lam,s.U=lam,U[:N+1]   # D(r)=U exp(-i r lam) U+
        s.off=np.cumsum([0,s.nA,s.nB,s.nA,s.nB]);d=s.off[-1];H=np.zeros((d,d),complex);low=np.diag(np.sqrt(np.arange(1,N+2)),1)[:N+1,:N+1]
        for L_ in (0,1):
            th=(-1,1)[L_]*q['th']/2;o=low if sg>0 else low.T;h=q['v']*np.sqrt(2/s.l2)*np.exp(1j*th)*o[:s.nA,:s.nB];i,j=s.sl(L_,0),s.sl(L_,1);H[i,j]=h;H[j,i]=h.conj().T
            mass=q['mb'] if L_==0 else q['mt'];H[i,i]+=mass*np.eye(s.nA);H[j,j]-=mass*np.eye(s.nB)
        s.H0=H;s.T=[]
        for c in range(3):
            f=np.exp(2j*np.pi*c/3);t=np.array([[q['w0'],q['w1']*f],[q['w1']/f,q['w0']]]);qs=s.q0+g[c];D=s.D(-qs)*np.exp(.5j*sg*s.l2*cross(g[c],s.q0));X=np.zeros((d,d),complex)
            for x in (0,1):
                for y in (0,1):i,j=s.sl(0,x),s.sl(1,y);X[i,j]=t[x,y]*D[:(s.nA,s.nB)[x],:(s.nA,s.nB)[y]]
            s.T.append(X)
    def sl(s,l,x):return slice(s.off[2*l+x],s.off[2*l+x+1])
    def ang(s,q):
        al=np.sqrt(s.l2/2)*(q[0]-1j*s.sg*q[1]);return abs(al),np.exp(1j*np.angle(al)*np.arange(s.N+1))
    def D(s,q):
        r,ph=s.ang(q);return ph[:,None]*((s.U*np.exp(-1j*r*s.lam))@s.U.conj().T)*ph.conj()
    def H(s,x,y):
        """k=(x g1+y g2)/(P n): phases of the two guiding-centre translations"""
        sc=np.sign(cross(s.g[1],s.g[2]));t=[0,-s.sg*sc*2*np.pi*y/s.n,s.sg*sc*2*np.pi*x/s.n];H=s.H0.copy()
        for c in range(3):X=s.T[c]*np.exp(-1j*t[c]);H+=X+X.conj().T
        return H
    def flats(s):
        s.C,s.e,s.rem=[],[],[]
        for x in range(s.n):
            for y in range(s.n):
                w,v=np.linalg.eigh(s.H(x,y));c=len(w)//2;P=s.P;s.C.append(v[:,c-P:c+P]);s.e.append(w[c-P:c+P]*1e3);s.rem.append([w[c-P]-w[c-P-1],w[c+P]-w[c+P-1]])
        s.e=np.array(s.e);s.rem=np.array(s.rem).min(0)*1e3;return s
    def pack(s,C):
        """vector pieces rotated so that a density wave is a diagonal in between"""
        return [(l,C[s.sl(l,x)],(s.nA,s.nB)[x]) for l in (0,1) for x in (0,1)]
    def M(s,C1,C2,q):
        """<C1| exp(-i q r) |C2>, C2 living at k+q"""
        r,ph=s.ang(-q);e=np.exp(-1j*r*s.lam);out=0
        for l in (0,1):
            f=np.exp(1j*s.sg*s.l2*cross(q,s.q0)) if l else 1.
            for x in (0,1):
                m=(s.nA,s.nB)[x];i=s.sl(l,x);p=ph[:m,None]
                out=out+f*(((C1[i]*p.conj()).conj().T@s.U[:m])*e)@(s.U[:m].conj().T@(p.conj()*C2[i]))
        return out
    def rho(s,qc=2.05):
        """<exp(-iGr)> of all flat states, per cell"""
        g1,g2=s.g[1],s.g[2];sc=np.sign(cross(g1,g2));r={}
        for a in range(-3,4):
            for b in range(-3,4):
                G=a*g1+b*g2
                if np.linalg.norm(G)>qc*np.linalg.norm(g1)+1e-9:continue
                t=0
                for x in range(s.n):
                    for y in range(s.n):
                        th=s.sg*sc*2*np.pi*(-a*y+b*x)/s.n;C=s.C[x*s.n+y];t+=np.trace(s.M(C,C,G))*np.exp(-1j*th)*(-1)**(a*b*s.P)
                r[a,b]=t/(s.P*s.n**2)
        return r
    def dress(s,back,qc=2.05):
        """one electron added to empty flat bands; back: density of all flat states of both valleys, per cell"""
        g1,g2=s.g[1],s.g[2];N1=s.P*s.n;A=cell(s.q)*N1**2;R=int(2.4*N1)+1;gn=np.linalg.norm(g1);h=[np.diag(e-s.e.mean()).astype(complex) for e in s.e];sc=np.sign(cross(g1,g2))
        V=lambda k:2*np.pi*14399.6/s.die*np.tanh(k*s.gate)/k/A
        # integrand of the q sum depends on the target only through its reduced momentum
        for i in range(-R,R+1):
            for j in range(-R,R+1):
                q=(i*g1+j*g2)/N1;k=np.linalg.norm(q)
                if k<1e-12 or k>qc*gn+1e-9:continue
                for x in range(s.n):
                    for y in range(s.n):
                        m=s.M(s.C[x*s.n+y],s.C[((x+i)%s.n)*s.n+(y+j)%s.n],q);h[x*s.n+y]+=.5*V(k)*(m@m.conj().T)
        for (a,b),z in back.items():
            if a==b==0:continue
            G=a*g1+b*g2
            for x in range(s.n):
                for y in range(s.n):
                    th=s.sg*sc*2*np.pi*(-a*y+b*x)/s.n;C=s.C[x*s.n+y];h[x*s.n+y]-=V(np.linalg.norm(G))*N1**2*np.conj(z)*(s.M(C,C,G)*np.exp(-1j*th)*(-1)**(a*b*s.P))
        s.h=[(x+x.conj().T)/2+s.e.mean()*np.eye(len(x)) for x in h];P=s.P
        gp={m:s.e[:,m].min()-s.e[:,m-1].max() for m in (P-1,P,P+1) if 0<m<2*P};s.m=m=max(gp,key=gp.get);s.gap=gp[m]
        w=[np.linalg.eigh(x[:m,:m]) for x in s.h];s.w=np.array([x[0] for x in w]);s.Cd=[c[:,:m]@x[1] for c,x in zip(s.C,w)];s.W=np.ptp(s.w);s.mix=np.mean([np.linalg.norm(x[:m,m:])**2/m for x in s.h])**.5;return s
    def geo(s):
        """lower group, first shell of the mesh of 1/N1: trace condition (1 is ideal), and band density at the first star of G over the total"""
        g1,g2=s.g[1],s.g[2];n,m,P=s.n,s.m,s.P;t=[]
        for i,j in ((1,0),(0,1),(1,1)) if g1@g2<0 else ((1,0),(0,1),(1,-1)):
            q=(i*g1+j*g2)/(P*n);d=0
            for x in range(n):
                for y in range(n):
                    X,Y=x+i,y+j;M=s.M(s.Cd[x*n+y][:,:m],s.Cd[(X%n)*n+Y%n][:,:m],q);d+=m-(abs(M)**2).sum()
            t.append(2*d/(q@q)/(m*n*n))
        s.T=np.mean(t)*2*np.pi*(m/P)/cell(s.q);C=s.C;s.C=[c[:,:m] for c in s.Cd];r=s.rho(1.05);s.C=C;s.r=np.mean([abs(z) for k,z in r.items() if k!=(0,0)])/abs(r[0,0]);s.n0=abs(r[0,0]);return s
    def identity(s,q,a=0,b=0):
        """exact: E_a M_ab - M_ab E_b = -v <a| sigma.q exp(-iqr) |b>"""
        g1,g2=s.g[1],s.g[2];c=np.linalg.solve(np.array([g1,g2]).T,q)*s.P*s.n
        w1,v1=np.linalg.eigh(s.H(a,b));w2,v2=np.linalg.eigh(s.H(a+c[0],b+c[1]));h=len(w1)//2;J=slice(h-12,h+12);w1,v1,w2,v2=w1[J],v1[:,J],w2[J],v2[:,J];X=np.zeros_like(v1)
        for l in (0,1):
            x=B.rot((-1,1)[l]*s.q['th']/2).T@q;A,Bb=s.sl(l,0),s.sl(l,1);k=min(s.nA,s.nB);X[A][:k]=s.q['v']*(x[0]-1j*x[1])*v1[Bb][:k];X[Bb][:k]=s.q['v']*(x[0]+1j*x[1])*v1[A][:k]
        M=s.M(v1,v2,q);L=w1[:,None]*M-M*w2[None];R=-s.M(X,v2,q);return abs(L-R).max(),abs(L).max(),abs(M).max()
class Cl:
    """flat pair without a field, k = (x g1 + y g2)/N with integer x, y"""
    def __init__(s,q,N,die=10.,gate=200.,qc=2.05):
        s.N=N;n0=round(N**.5);(a,b),(c,d)=(n0,0),(0,n0)
        s.k=sorted({((d*m-b*n)%N,(-c*m+a*n)%N) for m in range(N) for n in range(N)});assert len(s.k)==N
        s.ix={k:i for i,k in enumerate(s.k)};s.add=np.array([[s.ix[(p[0]+r[0])%N,(p[1]+r[1])%N] for r in s.k] for p in s.k])
        _,_,p,g=B.frame(q);g1,g2=g[1],g[2];s.g=(g1,g2);gam=p[0][0]-(g1+g2)/3;cut=q['L']*np.linalg.norm(g1)+1e-9;R=10;D=2*R+1
        pw=[(l,i,j) for l in range(2) for i in range(-9,10) for j in range(-9,10) if np.linalg.norm(i*g1+j*g2)<cut];u=np.zeros((N,2,2,D,D,2),complex);e=np.zeros((N,2))
        for t,(i,j) in enumerate(s.k):
            sh=min(((x,y) for x in (0,-1) for y in (0,-1)),key=lambda z:round(np.linalg.norm((i/N+z[0])*g1+(j/N+z[1])*g2),9))
            w,v=np.linalg.eigh(B.ham(q,gam+(i/N+sh[0])*g1+(j/N+sh[1])*g2));n=len(w)//2;e[t]=w[n-1:n+1]*1e3
            for z,(l,x,y) in enumerate(pw):u[t,:,l,x+sh[0]+R,y+sh[1]+R]=v[2*z:2*z+2,n-1:n+1].T
        s.e=e-e.mean();s.A=(2*np.pi)**2/abs(g1[0]*g2[1]-g1[1]*g2[0])
        r=3;Q=[(x+N*i,y+N*j) for x,y in s.k for i in range(-r,r+1) for j in range(-r,r+1)];s.Q=[z for z in Q if np.linalg.norm((z[0]*g1+z[1]*g2)/N)<qc*np.linalg.norm(g1)+1e-9]
        s.M=np.zeros((len(s.Q),N,2,2),complex);s.to=np.zeros((len(s.Q),N),int)
        for b,(x,y) in enumerate(s.Q):
            for t,(i,j) in enumerate(s.k):
                (gx,i2),(gy,j2)=divmod(i+x,N),divmod(j+y,N);t2=s.ix[i2,j2];s.to[b,t]=t2
                A=u[t][:,:,max(0,-gx):D-max(0,gx),max(0,-gy):D-max(0,gy)];C=u[t2][:,:,max(0,gx):D-max(0,-gx),max(0,gy):D-max(0,-gy)];s.M[b,t]=np.tensordot(A.conj(),C,((1,2,3,4),)*2)
        k=np.array([np.linalg.norm((x*g1+y*g2)/N) for x,y in s.Q]);s.q=k;s.V=2*np.pi*14399.6/die*np.tanh(k*gate)/np.maximum(k,1e-12);s.V[k<1e-12]=0;s.V/=s.A*N
        # one electron added to empty flat bands, densities counted from half filling
        h=np.array([np.diag(x) for x in s.e]).astype(complex);h+=.5*np.einsum('q,qkij,qklj->kil',s.V,s.M,s.M.conj())
        for b,(x,y) in enumerate(s.Q):
            if x%N==0 and y%N==0 and k[b]>1e-9:
                m=s.Q.index((-x,-y));rho=-2*np.trace(s.M[m],axis1=1,axis2=2).sum();h+=s.V[b]*rho*s.M[b]
        s.h=h
    def band(s,which=0):
        w,v=np.linalg.eigh(s.h);s.w=w;s.lam=np.einsum('ki,qkij,qkj->qk',v[:,:,which].conj(),s.M,v[s.to][:,:,:,which]);s.eb=w[:,which];s.vb=v;return s
class Zero:
    """same quantities without a field, N1 x N1 mesh"""
    def __init__(s,q,N1,die=10.,bare=True):
        N=N1*N1;c=Cl(q,N,die).band();s.c=c;s.full=np.ptp(c.w[:,0]);s.gapdir=(c.w[:,1]-c.w[:,0]).min();s.weight=(abs(c.vb[:,0,0])**2).mean();s.low=(abs(c.vb[:,0,0])**2).min()
        if bare:c.lam=c.M[:,:,0,0];c.eb=c.h[:,0,0].real
        s.W=np.ptp(c.eb);g1,g2=c.g;t=[]
        for i,j in ((1,0),(0,1),(1,1)) if g1@g2<0 else ((1,0),(0,1),(1,-1)):
            b=c.Q.index((i*N1,j*N1));q_=(i*g1+j*g2)/N1;t.append(2*(1-abs(c.lam[b])**2).mean()/(q_@q_))
        s.T=np.mean(t)*2*np.pi/cell(q);r=[abs(c.lam[c.Q.index((i*N,j*N))].mean()) for i,j in (((1,0),(0,1),(1,1)) if g1@g2<0 else ((1,0),(0,1),(1,-1)))];s.r=np.mean(r)
class FS(Field):
    """charge counted from two uncoupled neutral sheets in the same field"""
    def __init__(s,*a,**k):
        super().__init__(*a,**k);N=s.N;pad=int(3.4*N)+60;m=np.arange(1,pad);b=np.diag(np.sqrt(m),1);s.lam,U=np.linalg.eigh(1j*(b.T-b));s.U=U[:N+1]
        z=Field({**s.q,'w0':0,'w1':0,'mb':0,'mt':0},*a[1:],**k);w,v=np.linalg.eigh(z.H0);f=np.where(abs(w)<1e-7,.5,w<0);s.ref=(v*f)@v.conj().T
    def flats(s):
        super().flats();s.X=[]
        for x in range(s.n):
            for y in range(s.n):w,v=np.linalg.eigh(s.H(x,y));c=len(w)//2;v=v[:,:c-s.P];s.X.append(v@v.conj().T-s.ref)
        s.excess=np.trace(s.X[0]).real/s.P;return s
    def left(s,C,q):
        """C+ exp(-iqr) as rows in the full basis"""
        r,ph=s.ang(-q);e=np.exp(-1j*r*s.lam);o=np.zeros((C.shape[1],s.off[-1]),complex)
        for l in (0,1):
            f=np.exp(1j*s.sg*s.l2*cross(q,s.q0)) if l else 1.
            for x in (0,1):
                m=(s.nA,s.nB)[x];i=s.sl(l,x);p=ph[:m];o[:,i]=f*((((C[i]*p.conj()[:,None]).conj().T@s.U[:m])*e)@s.U[:m].conj().T)*p.conj()
        return o
    def rhoD(s,qc):
        g1,g2=s.g[1],s.g[2];sc=np.sign(cross(g1,g2));r={};I=np.eye(s.off[-1])
        for a in range(-6,7):
            for b in range(-6,7):
                G=a*g1+b*g2;k=np.linalg.norm(G)
                if k<1e-9 or k>qc*np.linalg.norm(g1)+1e-9:continue
                O=s.left(I,G);t=0
                for x in range(s.n):
                    for y in range(s.n):t+=(O*s.X[x*s.n+y].T).sum()*np.exp(-1j*s.sg*sc*2*np.pi*(-a*y+b*x)/s.n)*(-1)**(a*b*s.P)
                r[a,b]=t/(s.P*s.n**2)
        return r
    def dressS(s,back,qc=4.):
        g1,g2=s.g[1],s.g[2];n=s.n;N1=s.P*n;A=cell(s.q)*N1**2;R=int(1.2*qc*N1)+1;gn=np.linalg.norm(g1);sc=np.sign(cross(g1,g2));V=lambda k:2*np.pi*14399.6/s.die*np.tanh(k*s.gate)/k/A;h=[np.diag(e).astype(complex) for e in s.e]
        for i in range(-R,R+1):
            for j in range(-R,R+1):
                q=(i*g1+j*g2)/N1;k=np.linalg.norm(q)
                if k<1e-12 or k>qc*gn+1e-9:continue
                for x in range(n):
                    for y in range(n):L=s.left(s.C[x*n+y],q);h[x*n+y]-=V(k)*(L@s.X[((x+i)%n)*n+(y+j)%n])@L.conj().T
        for (a,b),z in back.items():
            G=a*g1+b*g2
            for x in range(n):
                for y in range(n):C=s.C[x*n+y];h[x*n+y]+=V(np.linalg.norm(G))*N1**2*2*np.conj(z)*s.M(C,C,G)*np.exp(-1j*s.sg*sc*2*np.pi*(-a*y+b*x)/n)*(-1)**(a*b*s.P)
        s.h=[(x+x.conj().T)/2 for x in h];P=s.P;gp={m:s.e[:,m].min()-s.e[:,m-1].max() for m in (P-1,P,P+1) if 0<m<2*P};s.m=m=max(gp,key=gp.get);return s
    def look(s):
        m=s.m;w=[np.linalg.eigh(x[:m,:m]) for x in s.h];s.w=np.array([x[0] for x in w]);s.Cd=[c[:,:m]@x[1] for c,x in zip(s.C,w)];s.geo();o=f'projected rms {s.w.std():.2f} trace {s.T:.3f} mean per cell {s.w.mean()*m/s.P:.3f}'
        w=[np.linalg.eigh(x) for x in s.h];e=np.array([x[0] for x in w]);s.Cd=[c@x[1] for c,x in zip(s.C,w)];s.geo();return o+f' | dressed rms {e[:,:m].std():.2f} trace {s.T:.3f} gap {e[:,m].min()-e[:,m-1].max():.2f} direct {(e[:,m]-e[:,m-1]).min():.2f}'


def pair(q,P,n):
    f=[Field(q,P,g,n=n).flats() for g in (1,-1)];r=[x.rho() for x in f];b={k:r[0][k]+r[1][k] for k in r[0]};return [x.dress(b) for x in f]
def report(t,v,lim):
    global bad;bad|=not v<lim;print(f"{'pass' if v<lim else 'FAIL'}  {t:62s} {v:.2e}  (limit {lim:.0e})",flush=True)


if __name__=='__main__':
    bad=False;a=sys.argv[1] if len(sys.argv)>1 else 'test';cor=float(sys.argv[2]) if len(sys.argv)>2 else .82;q={**GR,'w0':cor*GR['w1']}
    if a=='test':
        z={**GR,'w0':0,'w1':0,'mb':0};f=Field(z,6);w=np.linalg.eigvalsh(f.H(0,0));w=w[w>1e-6][:12:2];report('Landau levels of free sheets (relative)',abs(w/(z['v']*np.sqrt(2*np.arange(1,7)/f.l2))-1).max(),1e-10)
        for sg in (1,-1):
            f=Field(GR,4,sg,L=4.);g=f.g
            for k in (.13*g[1]+.21*g[2],-.9*g[1]+.4*g[2]):report(f'overlaps: E M - M E = -v sigma.q exp(-iqr), field {sg:+d} (eV)',f.identity(k,.3,.7)[0],1e-6)
        for P in (4,6):
            for sg in (1,-1):
                e=Field(GR,P,sg).flats().e;gp={m:e[:,m].min()-e[:,m-1].max() for m in (P-1,P,P+1)};report(f'states below the gap at 1/{P}, field {sg:+d}: off from {P}{sg:+d}',abs(max(gp,key=gp.get)-P-sg),.5)
    elif a=='limit':
        import multiprocessing as mp
        def one(P):
            if P:return sum(x.w.mean()*x.m/P/2 for x in pair(GR,P,12//P))
            c=Zero(GR,12).c;_,_,p,g=B.frame(GR);gam=p[0][0]-(g[1]+g[2])/3;e=[]
            for i in range(12):
                for j in range(12):w=np.linalg.eigvalsh(B.ham(GR,gam+(i*g[1]+j*g[2])/12));e.append(w[len(w)//2-1:len(w)//2+1])
            return c.eb.mean()+np.mean(e)*1e3
        with mp.get_context('fork').Pool(3) as pool:z,x,y=pool.map(one,(0,6,12),1)
        print(f'energy per cell (meV): no field {z:.3f}, 4.67 T {x:.3f}, 2.34 T {y:.3f}');report('B squared extrapolation to zero field (meV)',abs(y-(x-y)/3-z),.1)
    elif a=='zero':z=Zero(q,12);print(f'w0/w1 {cor}, no field: rms width {z.c.eb.std():.2f} meV, trace {z.T:.3f}, ripple {z.r:.3f}')
    elif len(sys.argv)>3:
        P,n=map(int,a.split('x'));f=[FS(q,P,g,n=n).flats() for g in (-1,1)];r=[x.rhoD(4.) for x in f];x=f[0].dressS({k:r[0][k]+r[1][k] for k in r[0]});print(f'sheets, w0/w1 {cor}, {-tesla(q,P):+.2f} T, mesh {P*n}:',x.look())
    else:
        P,n=map(int,a.split('x'))
        for x in pair(q,P,n):x.geo();print(f'w0/w1 {cor}, {x.sg*tesla(q,P):+.2f} T: rms width {x.w.std():.2f} meV, trace {x.T:.3f}, ripple {x.r:.3f}, states per cell {x.n0:.3f}',flush=True)
    if a in ('test','limit'):print('SOME FAILED' if bad else 'ALL PASS')
    sys.exit(bad)
