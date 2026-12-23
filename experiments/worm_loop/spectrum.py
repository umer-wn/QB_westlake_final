"""Full 178-coordinate tests, no truncation or feedback normalization."""
import csv,sys
from pathlib import Path
import numpy as np
import scipy.linalg as la
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'worm_trace'))
from analyze import load,TIMES
names,F,_,K=load(Path(sys.argv[1]))
N=len(names)
assert N==178
z,V=la.eig(F)
idx=abs(z).argsort()[::-1][:2]
assert not z[idx].imag.any()
v=V[:,idx].real
v*=np.sign(v[np.argmax(abs(v),axis=0),np.arange(2)])
rng=np.random.default_rng(9281)
norm=lambda a:np.linalg.norm(a,axis=0)
def cosine(a,b):
    return abs(b@a)/np.maximum(1e-100,norm(a))

records=[]
summary=[]
states=[]
for j in range(2):
    noise=rng.normal(size=(N,100))
    noise/=norm(noise)
    u=v[:,j]
    X=np.column_stack([u[:,None]+s*noise for s in [0,.01,.1,.5]])
    X/=norm(X)
    # Reference output under the published filters for a one-second pulse.
    H=K@X[:,200:300]
    for t,y in zip(TIMES[1:],H[1:]):
        records.append(['kernel',j+1,t,*np.median([norm(y),cosine(y,u),cosine(y,v[:,0])],axis=1)])
    L=X[:,200:300]
    for t in range(151):
        records.append(['linear',j+1,t,*np.median([norm(L),cosine(L,u),cosine(L,v[:,0])],axis=1)])
        L=F@L
    for gain in [.6,.74,1.,1.2]:
        A=F*gain
        Y=X.copy()
        for t in range(601):
            if t<=150 or t==600:
                y=Y[:,200:300]
                records.append([f'tanh{gain}',j+1,t,*np.median([norm(y),cosine(y,u),cosine(y,v[:,0])],axis=1)])
            if t<600:
                Y=np.tanh(A@Y)
        residual=norm(np.tanh(A@Y)-Y)
        for k,s in enumerate([0,.01,.1,.5]):
            sl=slice(k*100,(k+1)*100)
            y=Y[:,sl]
            summary.append([j+1,gain,s,np.median(norm(y)),np.median(cosine(y,u)),
                np.median(cosine(y,v[:,0])),sum(residual[sl]<1e-8),sum((v[:,0]@y)>0),max(residual[sl])])
        if gain==1:
            x=Y[:,200]
            J=(1-x*x)[:,None]*A
            print('endpoint',j+1,norm(x),max(abs(la.eigvals(J))),residual[200])
            states.append(x)
            # Perturb the endpoint in all coordinates and measure actual return.
            Z=x[:,None]+noise*norm(x)*.1
            for _ in range(300):
                Z=np.tanh(A@Z)
            print('return count',sum(norm(Z-x[:,None])<1e-7))
R=rng.normal(size=(N,500))
R/=norm(R)
for _ in range(600):
    R=np.tanh(F@R)
print("random basins +/-", [int(sum(np.minimum(norm(R-x[:,None]),norm(R+x[:,None]))<1e-7)) for x in states], "fixed",sum(norm(np.tanh(F@R)-R)<1e-8))
print("state cosine",cosine(states[0],states[1]/norm(states[1])))
for name,header,data in [('trajectories','model mode time norm cos_input cos_v1',records),
                         ('endpoints','mode gain noise norm cos_input cos_v1 fixed_count positive_v1 max_residual',summary),
                         ('vectors','cell v1 v2 endpoint1 endpoint2',zip(names,*v.T,*states))]:
    with (out/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(data)
print(z[idx])
