from pathlib import Path
import sys,csv
import numpy as np
import h5py
from scipy.sparse import csr_matrix
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'worm_trace'))
from analyze import load,anatomy
p=Path(sys.argv[1])
n,F,_,_=load(p)
W=csr_matrix(F)
s=np.genfromtxt(out.parent/'worm_loop/vectors.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
assert np.array_equal(s['cell'],n)
A,B=s['endpoint1'],s['endpoint2']
E=np.stack([A,B,-A,-B])
labels=np.array(['A','B','-A','-B'])
assert np.max(abs(np.tanh(E@F.T)-E))<1e-10
def save(name,head,rows):
    with (out/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        w.writerows(rows)
with h5py.File(p/'funatlas.h5') as h:
    ids=h['neuron_ids'][:].astype(str)
    q=h['wt/q'][:]
    np.fill_diagonal(q,np.nan)
    a=h['wt/dFF'][:]
idx=list(ids).index
focus='AIAL AIAR AVBL AVBR NSML NSMR AIYL AIYR RIBL RIBR'.split()
save('coverage','cell in_q out_q in_sig out_sig',([k,np.isfinite(q[i]).sum(),np.isfinite(q[:,i]).sum(),sum(q[i]<.05),sum(q[:,i]<.05)] for k in focus for i in [idx(k)]))
save('links','source target mean q',([k,l,a[idx(l),idx(k)],q[idx(l),idx(k)]] for k in focus+['AWCON'] for l in focus if k!=l))
C,G,_=anatomy(p,ids)
sel=[idx(k) for k in n]
js=[idx('AIAL'),idx('AIAR')]
chem=C[sel][:,js].sum(1)
gap=G[sel][:,js].sum(1)
save('proxy','target chemical gap',zip(n,chem,gap))
rng=np.random.default_rng(581)
def unit(x):
    return x/max(abs(x))
vectors={'missing':np.zeros(len(n)),'chem+':unit(chem),'chem-':-unit(chem),'gap+':unit(gap),'both+':unit(chem+gap),'mixed':unit(gap-chem)}
for i in range(100):
    vectors['random'+str(i)]=unit(gap+chem*rng.choice([-1,1],size=len(n)))
def classify(x):
    dist=np.linalg.norm(E[:,:,None]-x[None,:,:],axis=1)
    return np.where(dist.min(0)<1e-6,labels[dist.argmin(0)],'other')
def step(x,u,dt):
    return x+dt*(np.tanh(W@x+u)-x)
tests=[]
for dt in [1.,.1]:
    for start,x0 in zip(labels,E):
        for length in [1,5,20]:
            pars=[(k,amp) for k in vectors for amp in [.1,.5,1,2,5]]
            U=np.stack([vectors[k]*a for k,a in pars],axis=1)
            X=np.repeat(x0[:,None],len(pars),axis=1)
            for _ in range(round(length/dt)):X=step(X,U,dt)
            delta=X-x0[:,None]
            for _ in range(round(80/dt)):
                X=step(X,0,dt)
                if np.max(abs(np.tanh(W@X)-X))<1e-10:break
            for i,(k,amp) in enumerate(pars):
                tests.append([dt,start,k,amp,length,np.linalg.norm(delta[:,i]),delta[list(n).index('AVBR'),i],delta[list(n).index('NSMR'),i]])
            for row,end in zip(tests[-len(pars):],classify(X)):row.append(end)
save('stim','dt start input amplitude duration distance dAVBR dNSMR end',tests)
print('stim',[(r[1:5],r[-1]) for r in tests if r[1]!=r[-1]][:5],sum(r[1]!=r[-1] for r in tests),flush=True)
probes=[]
groups=[[k] for k in n]+[['NSML','NSMR'],['M3L','M3R'],['MCL','MCR'],['NSML','NSMR','M3L','M3R','MCL','MCR'],['AVBL','AVBR'],['AVAL','AVAR'],['M2L','M2R']]
for dt in [1.,.1]:
    for start,x0 in zip(labels,E):
        for level in [1.,-1.]:
            X=np.repeat(x0[:,None],len(groups),axis=1)
            pairs=np.array([(list(n).index(k),i) for i,g in enumerate(groups) for k in g]).T
            for _ in range(round(20/dt)):
                X[tuple(pairs)]=level
                X=step(X,0,dt)
            D=X-x0[:,None]
            for _ in range(round(100/dt)):X=step(X,0,dt)
            for i,end in enumerate(classify(X)):
                probes.append([dt,start,'+'.join(groups[i]),level,end,*D[[list(n).index(k) for k in ['AVBR','AIYL','AIYR','RIBR']],i]])
save('clamp','dt start cells level end AVBR AIYL AIYR RIBR',probes)
print('switches',[(r[1],r[2],r[3],r[4]) for r in probes if r[0]==1 and r[1] in ['A','B'] and r[1]!=r[4]][:30])
print('avb',F[list(n).index('AVBR'),list(n).index('AWCON')])
import matplotlib.pyplot as plt
controls=[]
for key in ['both+','gap+']:
    u=vectors[key]
    U=np.stack([u]+[rng.permutation(u) for _ in range(300)],axis=1)
    for start,x0 in zip(labels,E):
        X=np.repeat(x0[:,None],301,axis=1)
        for _ in range(20):X=step(X,5*U,1)
        for _ in range(150):X=step(X,0,1)
        result=classify(X)
        controls.append([key,start,result[0],*[(result[1:]==k).sum() for k in labels]])
print(controls)
save('permutation','template initial final A B minusA minusB',controls)
fig,axes=plt.subplots(1,3,figsize=(13,3.8),layout='constrained')
curves=[]
for ax,(start,k,title) in zip(axes,[(B,'both+','AIA proxy   /   B start'),(-B,'both+','AIA proxy   /   −B start'),(B,'NSM','NSM clamp   /   B start')]):
    x=start.copy()
    T=[]
    for t in range(81):
        T.append([*np.linalg.norm(E-x,axis=1),*x[[list(n).index(q) for q in ['NSMR','AVBR','M3L']]]])
        u=0
        if 10<=t<30:
            if k=='NSM':x[np.char.startswith(n,'NSM')]=1
            else:u=5*vectors[k]
        x=step(x,u,1)
    curves.extend([[title,t,*vals] for t,vals in enumerate(T)])
    ax.axvspan(10,30,color='#eef1f3')
    for j,col in enumerate(['#29668e','#b85b39','#659784','#9275a7']):
        ax.plot(np.array(T)[:,j],label=labels[j],color=col,lw=2)
    ax.set(title=title,xlabel='Iteration',ylim=(-.5,15))
    ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Distance to fixed point')
axes[0].legend(ncol=4,frameon=False,loc='center right')
save('trajectories','condition time dA dB dminusA dminusB NSMR AVBR M3L',curves)
fig.savefig(out/'switch.png',dpi=180)
