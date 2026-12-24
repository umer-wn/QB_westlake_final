from pathlib import Path
import csv
from scipy.sparse import csr_matrix
import numpy as np
out=Path(__file__).resolve().parent
data=np.load(out.parent/'worm_feedback/net.npz')
F=csr_matrix(data['origin_all']/.68)
v=np.genfromtxt(out.parent/'worm_loop/vectors.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
assert np.array_equal(v['cell'],data['names'])
a=int(data['source'])
ids=data['motor']
E=np.stack([v['endpoint1'],v['endpoint2'],-v['endpoint1'],-v['endpoint2']])
names=np.array(['A','B','-A','-B'])
def classify(X):
    d=np.linalg.norm(E[:,:,None]-X[None,:,:],axis=1)
    assert d.min(0).max()<1e-6
    return names[d.argmin(0)]
salt=np.loadtxt(out.parent/'worm_modes/salt.csv',delimiter=',',skiprows=1)
base,on=[salt[(salt[:,0]>=i)&(salt[:,0]<i+6),1:].mean(0) for i in [-6,0]]
N=500
rng=np.random.default_rng(938)
theta=rng.uniform(-np.pi,np.pi,N)
turn=rng.random((900,N))
angle=rng.uniform(-np.pi,np.pi,(900,N))
wander=rng.normal(0,.08,(900,N))
R=np.random.default_rng(459).normal(size=(178,N))
R/=np.linalg.norm(R,axis=0)
starts={'A':E[0],'B':E[1],'random':R,'v1':v['v1'],'v2':v['v2']}
rows=[]
samples=[]
paths=[]
cloud=[]
for key,s in starts.items():
    start=np.repeat(s[:,None],N,axis=1) if s.ndim==1 else s.copy()
    resting=start.copy()
    for _ in range(200):resting=np.tanh(F@resting)
    unforced=classify(resting)
    for goal in [45,55]:
        for warm in ([0] if key in ['A','B'] else [0,200]):
            X=(resting if warm else start).copy()
            ref=X.copy()
            x=np.zeros(N)
            y=x.copy()
            h=theta.copy()
            m=x+50
            count=x.copy()
            err=[]
            for i in range(900):
                x+=.2*np.cos(h)
                y+=.2*np.sin(h)
                c=50+.2*x
                u=np.clip((m-c)/.08,0,1)
                m+=(1-np.exp(-.5))*(c-m)
                X[a]+=.1*u
                X=np.tanh(F@X)
                if warm==0 and i<200 and key not in ['A','B']:
                    ref=np.tanh(F@ref)
                drive=np.clip((X[ids]-ref[ids]).mean(0)/.01,0,1)
                side=(c>goal).astype(int)
                rate=base[side]+drive*(on[side]-base[side])
                fire=turn[i]<-np.expm1(-rate)
                h+=wander[i]+fire*angle[i]
                count+=fire
                err.append(abs(c-goal))
                if not warm:
                    cloud.append(np.stack([x[:20],y[:20],fire[:20]],axis=-1))
                    paths.append([key,goal,i+1,x[0],y[0],int(fire[0]),drive[0],np.mean(abs(c-goal)),*np.linalg.norm(E-X[:,0],axis=1)])
            for _ in range(200):X=np.tanh(F@X)
            end=classify(X)
            rows.append([key,goal,warm,err[-1].mean(),np.mean(err[-1]<1),count.mean(),sum(end!=unforced),*[sum(end==k) for k in names]])
            samples.extend([key,goal,warm,i,unforced[i],end[i],c[i],count[i]] for i in range(N))
            print(rows[-1],flush=True)
for filename,header,records in [('results','start target warm error hit turns changed A B negA negB',rows),('samples','start target warm id control end salt turns',samples),('paths','start target t x y event motor error dA dB dnegA dnegB',paths)]:
    with (out/(filename+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(records)
np.savez_compressed(out/'cloud.npz',xy=np.array(cloud,dtype=np.float32).reshape(5,2,900,20,3))
