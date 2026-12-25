from pathlib import Path
import numpy as np, csv, itertools
from scipy.sparse import csr_matrix
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
d=np.load(out.parent/'worm_feedback/net.npz')
n=list(d['names'])
W=csr_matrix(d['origin_all']/.68)
s=np.genfromtxt(out.parent/'worm_loop/vectors.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
assert np.array_equal(n,s['cell'])
A,B=s['endpoint1'],s['endpoint2']
E=np.stack([A,B,-A,-B])
assert np.max(abs(np.tanh(W@E.T)-E.T))<1e-10
def ids(g): return [n.index(k) for k in g.split()]
ph=[i for i in 'I1L I1R I2L I2R I3 I4 I5 I6 M1 M2L M2R M3L M3R M4 M5 MCL MCR MI NSML NSMR'.split() if i in n]
trio='I2L I2R M1'
groups='M3L M3R I3 I2R MI I4 M1 I2L NSML NSMR'.split()+['NSML NSMR','I2L I2R','I2L M1','I2R M1',trio]
def stim(gs):
    U=np.zeros((len(n),len(gs)))
    for i,g in enumerate(gs): U[ids(g),i]=1
    return U
def final(X):
    for t in range(100): X=np.tanh(W@X)
    r=np.array([np.linalg.norm(X-e[:,None],axis=0) for e in E])
    return np.where(r.min(0)<1e-6,r.argmin(0),4)
def save(name,head,rows):
    with (out/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split());w.writerows(rows)
amps=np.arange(1,33)/8
times=[1,2,3,4,5,7,10,14,20,30,50]
rows=[]
for sign,x in [(1,B),(-1,A)]:
    U=np.repeat(stim(groups),len(amps),axis=1)*np.tile(amps,len(groups))*sign
    X=x[:,None]
    for t in range(1,51):
        X=np.tanh(W@X+U)
        if t in times:
            for i,k in enumerate(final(X)):
                rows.append((groups[i//len(amps)],sign,t,amps[i%len(amps)],'A B -A -B other'.split()[k]))
save('grid','cells sign duration amplitude end',rows)
for g in groups:
 print(g,[min([a for h,b,t,a,k in rows if h==g and b==sign and t==T and k==target]+[np.inf]) for sign,target in [(1,'A'),(-1,'B')] for T in [4,20]])
comb=[' '.join(g) for g in itertools.combinations(ph,3)]
assert len(comb)==969
U=stim(comb)
res=[]
for mode,amp,T in [('clamp',1,2),('add',1,4),('add',2,4),('add',1,20)]:
    X=B[:,None]
    for t in range(T):
        X=np.tanh(W@np.where(U,1,X)) if mode=='clamp' else np.tanh(W@X+amp*U)
    ok=final(X)==0
    print(mode,amp,T,ok.sum(),ok[comb.index(trio)])
    res.extend((mode,amp,T,g,int(y)) for g,y in zip(comb,ok))
save('controls','mode amplitude duration cells to_A',res)
rng=np.random.default_rng(2026)
ns=ids('NSML NSMR')
diag=[]
for g in [trio,'I2L I2R','I2L M1','I2R M1','I2R','M1','NSML NSMR','none']:
 for hold in [False,True] if g==trio else [False]:
    for sigma in [0,.05,.15]:
        X=np.tile(B[:,None],(1,200))
        U=stim([g]) if g!='none' else np.zeros((len(n),1))
        for t in range(4):
            X=np.tanh(W@X+1.75*U+sigma*rng.normal(size=X.shape))
            if hold:X[ns]=B[ns,None]
        ok=final(X)==0
        diag.append((g,hold,sigma,int(ok.sum())))
print(diag)
save('noise','cells hold_NSM sigma to_A_of_200',diag)
fig,axes=plt.subplots(1,3,figsize=(13,5),layout='constrained',gridspec_kw={'width_ratios':[1,1,1.2]})
for ax,sign,target in zip(axes,[1,-1],['A','B']):
    for i,g in enumerate(groups):
        S=[min([a for h,b,t,a,k in rows if h==g and b==sign and t==T and k==target]+[np.inf]) for T in times]
        if i==0:Z=[]
        Z.append(S)
    im=ax.imshow(Z,aspect='auto',cmap='viridis_r',vmin=0,vmax=4)
    ax.set(xticks=range(len(times)),xticklabels=times,yticks=range(len(groups)),yticklabels=groups if sign==1 else [],xlabel='Pulse duration (steps)',title='B → A   /   positive' if sign==1 else 'A → B   /   negative',facecolor='#e4e7eb')
fig.colorbar(im,ax=axes[:2],shrink=.7,label='Minimum tested amplitude |u|    ·    grey = no switch')
ax=axes[2]
ax.axvspan(0,4,color='#dee8ef')
trace=[]
for g,a,col in [(trio,1.75,'#117b73'),(trio,1.25,'#bc623f'),('I2R M1',1.75,'#65758b')]:
    x=B.copy()
    vals=[]
    for t in range(31):
        p=(x-B)@(A-B)/np.sum((A-B)**2)
        vals.append(p)
        trace.append((g,a,t,p,x[ns].mean()))
        x=np.tanh(W@x+(t<4)*a*stim([g])[:,0])
    ax.plot(vals,color=col,label=g+'   '+str(a))
ax.set(title='Release after step 4',xlabel='Model step',ylabel='Projection along B → A',yticks=[0,.5,1],yticklabels=['B','0.5','A'])
ax.legend(frameon=False,fontsize=9,loc='center right')
save('trace','cells amplitude step projection NSM_mean',trace)
fig.savefig(out/'switch.png',dpi=180)
tests=[]
for g in [trio,'I2L I2R','I2L M1','I2R M1','I2L','I2R','M1']:
    a=1.75*np.sqrt(3/len(g.split()))
    X=B[:,None]
    for _ in range(4): X=np.tanh(W@X+a*stim([g]))
    tests.append((g,a,int(final(X)[0]==0)))
print(tests)
save('matched','cells amplitude to_A',tests)
X=B[:,None]
for _ in range(4): X=np.tanh(W@X+1.75*stim(comb))
ok=final(X)==0
print('matched trios',ok.sum())
save('trios175','cells to_A',zip(comb,ok.astype(int)))
from PIL import Image
fig.set_dpi(96)
frames=[]
for t in range(31):
    for l in ax.lines:
        l.set_data(range(t+1),[r[3] for r in trace if r[0]+'   '+str(r[1])==l.get_label() and r[2]<=t])
    ax.set_title(('Pulse on' if t<4 else 'Released')+f'   /   step {t:02d}')
    fig.canvas.draw()
    frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba()).copy()).convert('RGB'))
frames[0].save(out/'switch.gif',save_all=True,append_images=frames[1:],duration=[200]*30+[1700],loop=0)
