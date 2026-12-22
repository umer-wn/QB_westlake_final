"""python probe.py /path/to/wormneuroatlas/data"""
import csv
import sys
import json
from pathlib import Path
import numpy as np
import scipy.linalg as la
import h5py
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'worm_trace'))
from analyze import load, TIMES

data = Path(sys.argv[1])
names, F, valid, K = load(data)
assert len(names)==178 and np.count_nonzero(F)==1150
rng=np.random.default_rng(80231)

def save(file,headers,rows):
    with (here/file).open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(headers.split())
        w.writerows(rows)

def leading(m):
    z,v=la.eig(m)
    o=np.argsort(-abs(z))[:2]
    return z[o],v[:,o]

def holm(p):
    order=p.ravel().argsort()
    return np.minimum(1,np.maximum.accumulate(p.ravel()[order]*np.arange(p.size,0,-1)))[order.argsort()].reshape(p.shape)

groups={
    'Pharynx':np.isin(names,'I1L I1R I2L I2R I3 I4 I5 I6 M1 M2L M2R M3L M3R M4 M5 MCL MCR MI NSML NSMR'.split()),
    'Amphid':np.array([n[:3] in 'ADF ADL AFD ASE ASG ASH ASI ASJ ASK AWA AWB AWC'.split() for n in names]),
    'Premotor':np.array([n[:3] in 'AVA AVB AVD AVE PVC'.split() for n in names])
}
G=np.stack(list(groups.values())).astype(float)
z,v=leading(F)
assert np.allclose(z,[1.411395,1.307065])
v=v.real
mass=G@(v**2)
# Columns are stimulus response profiles. Center across active source columns.
X=F[:,np.any(F!=0,axis=0)]
X=X-X.mean(axis=1,keepdims=True)
var=((v.T@X)**2).sum(axis=1)/(X**2).sum()
Q=la.orth(v)
pair=((Q.T@X)**2).sum()/(X**2).sum()
pca=la.svdvals(X)**2/(X**2).sum()
save('cells.csv','name group v1 v2',zip(names,[next((g for g,x in groups.items() if x[i]),'other') for i in range(len(names))],*v.T))
print('groups',G.sum(1),mass,'sources',X.shape,var,pair,pca[:2],v[:,0]@v[:,1],flush=True)
summary=dict(n_sources=X.shape[1],eigen=z.real.tolist(),projection=var.tolist(),joint=pair,pca=pca[:2].tolist(),
             pair_dot=v[:,0]@v[:,1],share=(G@(F**2).sum(axis=1)/(F**2).sum()).tolist())
rows,cols=F.nonzero()
scores=[]
for axis in (rows,cols):
    indices=[np.flatnonzero(axis==i) for i in np.unique(axis)]
    B=F.copy()
    values=F[rows,cols]
    null=[]
    for _ in range(999):
        perm=values.copy()
        for idx in indices:
            perm[idx]=rng.permutation(values[idx])
        B[rows,cols]=perm
        null.append(G@abs(leading(B)[1])**2)
    scores.append(null)
    print('null',(1+np.sum(null>=mass,axis=0))/1000,flush=True)
scores=np.array(scores)
p=(1+(scores>=mass).sum(axis=1))/1000
# Require support under both nulls, then correct the six mode by group tests.
adjusted=holm(p.max(axis=0))
save('groups.csv','group n mode mass row_median col_median row_p col_p both_holm',
     ([label,int(G[g].sum()),m+1,mass[g,m],*np.median(scores[:,:,g,m],axis=1),*p[:,g,m],adjusted[g,m]]
      for g,label in enumerate(groups) for m in range(2)))
save('permutations.csv','shuffle draw ph1 ph2 am1 am2 pm1 pm2',
     ([label,i+1,*s.ravel()] for a,label in enumerate(['row','column']) for i,s in enumerate(scores[a])))
# Project the available time-resolved map onto these input vectors. Never iterate F.
def retention(H,vec):
    Y=H@vec
    energy=(Y**2).sum(axis=1)
    parallel=(Y@vec)**2
    r=TIMES>=10
    return [energy[r].sum()/energy.sum(),parallel.sum()/energy.sum(),parallel[r].sum()/energy.sum()]
cap=np.percentile(abs(K).max(0)[abs(K).max(0)>0],95)
limited=K*np.minimum(1,cap/np.maximum(abs(K).max(0),1e-12))
keep=abs(K).max(axis=(0,1))>0
summary['input_support']=(v[keep]**2).sum(0).tolist()
checks=[]
for label,H in [('raw',K),('capped',limited)]:
    for m,vec in enumerate(v.T):
        obs=retention(H,vec)
        # same set of input weights permuted among sources with nonzero kernels
        random=[]
        for _ in range(300):
            shuffled=vec.copy()
            shuffled[keep]=rng.permutation(vec[keep])
            random.append(retention(H,shuffled))
        checks.append([label,m+1,*obs,*np.median(random,axis=0),*((1+np.sum(np.array(random)>=obs,axis=0))/301)])
save('retention.csv','version mode late aligned late_aligned median_late median_aligned median_late_aligned p_late p_aligned p_late_aligned',checks)
(here/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(summary,checks)
