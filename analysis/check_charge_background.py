#!/usr/bin/env python3
"""Does the winner on the moire page depend on what the background charge is counted from?

Rebuilds the dressed flat band in numpy for each choice from full plane-wave density matrices (the page sums the half-filled
case from the flat pair alone), and compares with the page's own numbers on its 21-cell patch.

  python3 check_charge_background.py band           both routes, page against numpy at w0/w1 = 0.5 and 0.82       (30 s)
  python3 check_charge_background.py solve .5 half   the page's exact verdict for one choice: half, sheets or none  (1 min)
  python3 check_charge_background.py table           width of the dressed band for five choices                     (1 min)
"""
import json, os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import check_magic_bench as B
GR=dict(a=2.46,v=2.1354*2.46,w0=.82*.0975,w1=.0975,th=np.radians(1.08),eps=0,phi=0,pois=.16,beta=3.14,ga=1,scal=0,nL=2,mb=.015,mt=0,V=0,L=3.1)
CL={21:((5,1),(4,5)),15:((5,1),(0,3)),12:((4,2),(2,4))}


class Cl:
    """flat pair on a tilted cluster: k = (x g1 + y g2)/N with integer x, y"""
    def __init__(s,q,N,die=10.,gate=200.,qc=2.05):
        s.N=N;(a,b),(c,d)=CL[N];assert a*d-b*c==N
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


class Bg(Cl):
    """one electron on empty flat bands, charge counted from
       half     the flat pair half full (as on the page)
       neutral  the coupled sheets at neutrality, hBN included
       neutral0 the coupled sheets at neutrality, without hBN
       sheets   two uncoupled neutral sheets
       none     empty flat bands: the undressed band
       remote states are kept in all of them; qf: cutoff of the repulsion in units of |g1|"""
    def __init__(s,q,N,ref='half',die=10.,gate=200.,qc=2.05,qf=None):
        super().__init__(q,N,die,gate,qc);s.old=s.h.copy();s.ref=ref;_,_,p,g=B.frame(q);g1,g2=g[1],g[2];gn=np.linalg.norm(g1);gam=p[0][0]-(g1+g2)/3;cut=q['L']*gn+1e-9;qf=qf or 2*q['L']
        pw=[(l,i,j) for l in range(2) for i in range(-9,10) for j in range(-9,10) if np.linalg.norm(i*g1+j*g2)<cut];at={w:n for n,w in enumerate(pw)};n0=len(pw)
        half=lambda w:np.where(abs(w)<1e-7,.5,w<0)
        def st(q,k):w,v=np.linalg.eigh(B.ham(q,k));return w,v
        D=np.zeros((N,2*n0,2*n0),complex);F=np.zeros((N,2*n0,2),complex);sh=[];E=np.array([np.diag(x) for x in s.e]).astype(complex)
        for t,(i,j) in enumerate(s.k):
            z=min(((x,y) for x in (0,-1) for y in (0,-1)),key=lambda z:round(np.linalg.norm((i/N+z[0])*g1+(j/N+z[1])*g2),9));sh.append(z);k=gam+(i/N+z[0])*g1+(j/N+z[1])*g2
            w,v=st(q,k);F[t]=v[:,n0-1:n0+1]
            if ref=='none':continue
            occ=np.zeros(2*n0);occ[:n0-1]=1
            if ref in('half','neutral'):R=(v*np.r_[np.ones(n0-1),[.5,.5] if ref=='half' else [1,0],np.zeros(n0-1)])@v.conj().T
            else:
                w,u=st({**q,'mb':0,'mt':0,**({'w0':0,'w1':0} if ref=='sheets' else {})},k)
                f=half(w) if ref=='sheets' else np.arange(2*n0)<n0
                if ref=='neutral0' and w[n0]-w[n0-1]<1e-6:f=f.astype(float);f[n0-1:n0+1]=.5
                R=(u*f)@u.conj().T
            D[t]=(v*occ)@v.conj().T-R
        s.excess=np.trace(D,axis1=1,axis2=2).real.mean();h=E.copy();mem={}
        def shift(dx,dy):
            if (dx,dy) not in mem:
                a=np.array([(at[w],at[w[0],w[1]+dx,w[2]+dy]) for w in pw if (w[0],w[1]+dx,w[2]+dy) in at],int).reshape(-1,2);mem[dx,dy]=((a[:,:1]*2+[0,1]).ravel(),(a[:,1:]*2+[0,1]).ravel())
            return mem[dx,dy]
        V=lambda k:2*np.pi*14399.6/die*np.tanh(k*gate)/k/s.A/N;r=int(qf/.8)+2
        if ref!='none':
            for t,(i,j) in enumerate(s.k):
                for u,(a,b) in enumerate(s.k):
                    for x in range(-r,r+1):
                        for y in range(-r,r+1):
                            # momentum k + q = k_u + (x,y); amplitudes sit at total index = reduced-frame index + sh
                            k=np.linalg.norm(((a-i)/N+x)*g1+((b-j)/N+y)*g2)
                            if k<1e-9 or k>qf*gn+1e-9:continue
                            I,J=shift(sh[t][0]-sh[u][0]+x,sh[t][1]-sh[u][1]+y)
                            if len(I):f=F[t][I];h[t]-=V(k)*f.conj().T@(D[u][J][:,J]@f)
            for x in range(-r,r+1):
                for y in range(-r,r+1):
                    k=np.linalg.norm(x*g1+y*g2);I,J=shift(x,y)
                    if k<1e-9 or k>qf*gn+1e-9 or not len(I):continue
                    rho=4*sum(D[u][I,J].sum() for u in range(N))
                    h+=V(k)*rho*np.array([F[t][I].conj().T@F[t][J] for t in range(N)])
        s.h=h;s.herm=abs(h-h.conj().transpose(0,2,1)).max()

def page(*a):
    f=tempfile.mktemp(suffix='.json');subprocess.run(['node',HERE+'/magic_bench_driver.cjs',f,'refs',*a],check=True);d=json.load(open(f));os.remove(f);return d['refs']
bad=False
def report(t,v,lim):
    global bad;bad|=not v<lim;print(f"{'pass' if v<lim else 'FAIL'}  {t:66s} {v:.2e}  (limit {lim:.0e})",flush=True)


if __name__=='__main__':
    a=sys.argv[1:] or ['band']
    if a[0]=='band':
        s=Bg(GR,21,'half',qf=2.05);report('half: flat pair alone against full density matrices (meV)',abs(s.h-s.old).max(),1e-9)
        for cor in ('.5','.82'):
            for b in page(cor)['bands']:
                s=Bg({**GR,'w0':float(cor)*GR['w1']},21,b['ref'],qf=2.05 if b['ref']=='half' else 4.).band();ix=[s.ix[tuple(k)] for k in b['ks']];q=[s.Q.index(tuple(z)) for z in b['Q']]
                report(f"w0/w1 {cor}, {b['ref']}: band energies (meV)",abs(np.array(b['eb'])-s.eb[ix]).max(),1e-6)
                report(f"w0/w1 {cor}, {b['ref']}: overlaps",abs(np.array(b['lam']).reshape(len(q),-1)-abs(s.lam[q][:,ix])).max(),1e-6)
                if b['ref']=='sheets':report(f"w0/w1 {cor}, sheets: excess is one missing electron per cell and copy",abs(s.excess+1),1e-9)
    elif a[0]=='solve':
        v=page(a[1],a[2])['solved'];print(f"w0/w1 {a[1]}, counted from {v['ref']}: {v['state']}, gap {v['gap']:.2f} meV, steps {v['wave']:.2f} (wave) / {v['fci']:.2f} (Chern)")
        want={('.5','half'):'wave',('.5','sheets'):'fci',('.82','half'):'wave',('.82','sheets'):'wave',('.82','none'):'wave'}.get((a[1],a[2]))
        if want:report('verdict as in the README',v['state']!=want,.5)
    else:
        for ref in ('half','neutral0','neutral','sheets','none'):
            s=Bg(GR,21,ref,qf=2.05 if ref=='half' else 4.).band();print(f'{ref:9s} width {np.ptp(s.eb):5.1f} meV, rms {s.eb.std():5.2f}, closest approach of the upper band {(s.w[:,1]-s.w[:,0]).min():.2f}, overlap with the undressed lower band {(abs(s.vb[:,0,0])**2).mean():.2f}',flush=True)
    if a[0]!='table':print('SOME FAILED' if bad else 'ALL PASS')
    sys.exit(bad)
