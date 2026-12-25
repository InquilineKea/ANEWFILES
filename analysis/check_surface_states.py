"""Fermi arcs of the lattice page against numpy: (1) decimation vs a 700-cell slab, (2) net edge modes of a ribbon vs C(kz).

Usage: python analysis/check_surface_states.py   (needs node on PATH; under a minute)
"""
import json, os, subprocess, tempfile
from pathlib import Path

import numpy as np

HERE=Path(__file__).parent;tmp=os.path.join(tempfile.mkdtemp(),"surf.json")
subprocess.run(["node",str(HERE/"check_surface_states.cjs"),tmp],check=True)
D=json.load(open(tmp))
def bloch(p,k1,k2,kz):
    H=np.zeros((3,3),complex);tu=p['t']*(1-p['breath']);td=p['t']*(1+p['breath']);f=np.radians(p['flux'])/3
    H[1,0]=-tu*np.exp(1j*f)-td*np.exp(1j*(f+k1));H[2,1]=-tu*np.exp(1j*f)-td*np.exp(1j*(f-(k1-k2)));H[0,2]=-tu*np.exp(1j*f)-td*np.exp(1j*(f-k2))
    H=H+H.conj().T;c=np.cos(kz);H[0,0]=p['mA']+2*(p['tz']+p['dz'])*c;H[1,1]=H[2,2]=2*(p['tz']-p['dz']/2)*c;return H
def h01(p,k2,kz):
    q=2*np.pi*np.arange(4)/4;Hs=[bloch(p,x,k2,kz) for x in q]
    return sum(Hs)/4,sum(h*np.exp(-1j*x) for h,x in zip(Hs,q))/4
def ribbon(p,k2,kz,n):
    H0,H1=h01(p,k2,kz);return np.kron(np.eye(n),H0)+np.kron(np.eye(n,k=1),H1)+np.kron(np.eye(n,k=-1),H1.conj().T)
# 1) decimation vs brute-force inverse of a thick slab
p=D['out'][0]['q'];mx=0
for k2,kz,(l,r) in D['sl'][::4]:
    # grow the slab cell by cell
    H0,H1=h01(p,k2,kz);z=(-1+.02j)*np.eye(3);g=np.linalg.inv(z-H0);h=g.copy()
    for _ in range(700): g=np.linalg.inv(z-H0-H1@g@H1.conj().T);h=np.linalg.inv(z-H0-H1.conj().T@h@H1)
    L,R=-np.trace(g).imag/np.pi,-np.trace(h).imag/np.pi
    mx=max(mx,abs(L-l),abs(R-r))
print('decimation vs 700-cell slab, max diff',mx)
# 2) bulk-boundary: net edge-mode count from ribbon spectral flow vs Chern number per kz plane
tot=ok=0
for c in D['out']:
    p=c['q'];gl=0 if p['gapSel']=='12' else 1
    for kz,C,gap in list(zip(c['kz'],c['Cs'],c['gaps']))[1::5]:
        if gap<.15: continue
        n=30;ks=np.linspace(0,2*np.pi,161);prev=None;net=0
        ev=np.array([[np.linalg.eigvalsh(bloch(p,x,y,kz)) for x in np.linspace(0,2*np.pi,24)] for y in np.linspace(0,2*np.pi,24)])
        lo,hi=ev[...,gl].max(),ev[...,gl+1].min()
        if hi-lo<.05: continue
        E=(lo+hi)/2;N=[]
        # flow of states localised on the left half through E
        cnt=0
        for k2 in ks:
            w,v=np.linalg.eigh(ribbon(p,k2,kz,n));left=(np.abs(v[:3*n//2])**2).sum(0)
            sel=[(a,b) for a,b in zip(w,left) if lo<a<hi and b>.8]
            below=sum(1 for a,b in sel if a<E);N.append(sel)
        for s0,s1 in zip(N,N[1:]):
            for a,_ in s0:
                if not s1: continue
                b=min(s1,key=lambda q:abs(q[0]-a))[0]
                if abs(a-b)<.3*(hi-lo) and (a<E)!=(b<E): net+=1 if b>a else -1
        tot+=1;ok+=abs(net)==abs(C);print(p['flux'],p['gapSel'],round(kz,2),'C',C,'net',net) if abs(net)!=abs(C) else None
print('planes where |net edge modes| = |C|:',ok,'of',tot)
