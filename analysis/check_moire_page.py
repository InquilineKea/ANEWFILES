"""Moire page solver (run in Node from the HTML) against numpy, plus the sixfold symmetry of the twist centre.

Usage: python analysis/check_moire_page.py   (needs node on PATH; a few seconds)
"""
import json, subprocess, sys, tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
from kagome_core import *
page=str(HERE.parent/'twisted-kagome-moire-bands.html');S=tempfile.mkdtemp()
base=dict(t=1,breath=0,flux=0,tp=.267,gamma=20,d=.9,corr=0,sx=0,sy=0,V=0)
P=[dict(m=1),dict(m=2),dict(m=3),dict(m=2,breath=.15,flux=60,tp=-.4,gamma=10,corr=.1,sx=.2,sy=.1,V=.2),dict(m=1,gamma=8,d=.8,flux=167),dict(m=2,breath=.1,flux=60)]
ks=[[0,0],[.13,-.07],[.31,.22]]
cases=[dict(p={**base,**q},k=k) for q in P for k in ks]
json.dump(cases,open(S+'/c.json','w'))
subprocess.run(['node',str(HERE/'check_moire_page.mjs'),page,S+'/c.json',S+'/o.json'],check=True)
o=json.load(open(S+'/o.json'));mx=0
for c,r in zip(cases,o):
    if 'error' in r: print(c,r);continue
    sc=moire_build(MoireParams.page(**c['p']));e=np.linalg.eigvalsh(moire_hk(sc,c['k']));mx=max(mx,np.abs(e-np.array(r['ev'])).max())
print('JS vs numpy, max eigenvalue difference over',len(cases),'solves:',mx,'| max sum-rule error',max(r['sum'] for r in o))
R=np.array([[.5,-SQ3/2],[SQ3/2,.5]])
for c in ('hex','site'):
    for m in (1,2,3):
        sc=moire_build(MoireParams.page(m=m,centre=c));k=np.array([.17,.05]);e=np.linalg.eigvalsh(moire_hk(sc,k));e6=np.linalg.eigvalsh(moire_hk(sc,R@k));print(c,'centre m',m,'|E(k)-E(C6 k)| =',np.abs(e-e6).max())
