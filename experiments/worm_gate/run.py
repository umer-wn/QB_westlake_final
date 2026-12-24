from pathlib import Path
import numpy as np
from scipy.linalg import eig
from scipy.stats import rankdata
from scipy.sparse import csr_matrix
import csv
import matplotlib.pyplot as plt

out=Path(__file__).resolve().parent
data=np.load(out.parent/'worm_feedback/net.npz')
n=data['names']
F=data['origin_all']/.68
W=csr_matrix(F)
def read(file):
    return np.genfromtxt(out.parent/file,delimiter=',',names=True,dtype=None,encoding='utf8')
v=read('worm_loop/vectors.csv')
assert np.array_equal(n,v['cell'])
A,B=v['endpoint1'],v['endpoint2']
E=np.stack([A,B,-A,-B])
labels=np.array(['A','B','-A','-B'])
assert np.max(abs(np.tanh(E@F.T)-E))<1e-10
z,L,R=eig(F,left=True,right=True)
k=np.argsort(-abs(z))[:2]
assert np.all(z[k].real>1) and np.all(z[k].imag==0)
L,R=L[:,k].real,R[:,k].real
L*=np.sign(A@L)
R*=np.sign((L*R).sum(0))
print(z[k],E@L)
scores=np.abs(np.column_stack([L,R]))
ranks=rankdata(-scores.round(12),axis=0)
ph=np.isin(n,'I1L I1R I2L I2R I3 I4 I5 I6 M1 M2L M2R M3L M3R M4 M5 MCL MCR MI NSML NSMR'.split())
c=read('worm_switch/clamp.csv')
events=[[] for i in n]
def save(file,header,rows):
    with (out/file).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
rows=[]
for j,x in enumerate(E):
    for sign in [1,-1]:
        X=np.repeat(x[:,None],len(n),axis=1)
        for t in range(120):
            if t<20: np.fill_diagonal(X,sign)
            X=np.tanh(W@X)
        dist=np.linalg.norm(X.T[:,None,:]-E,axis=2)
        assert dist.min(axis=1).max()<1e-6
        ends=labels[dist.argmin(1)]
        for dt in [1,.1]:
            sub=c[(c['dt']==dt)&(c['start']==labels[j])&(c['level']==sign)&np.isin(c['cells'],n)]
            assert np.array_equal(n,sub['cells'])
            if dt==1: assert np.array_equal(ends,sub["end"])
            else: print('dt differences',sum(ends!=sub['end']))
        for i in np.where(ends!=labels[j])[0]:
            rows.append([n[i],labels[j],sign,ends[i],sub['end'][i]])
            if j<2: events[i].append(f'{labels[j]}({sign:+d})->{ends[i]}')
save('events.csv','cell start level end end_dt0.1',rows)
save('cells.csv','cell pharynx A B L1 L2 R1 R2 rankL1 rankL2 rankR1 rankR2 switches_from_A_or_B',
     ([name,int(ph[i]),A[i],B[i],*L[i],*R[i],*ranks[i],' '.join(events[i])] for i,name in enumerate(n)))
group=np.array([0 if not e else 2 if '-A' in ' '.join(e) else 1 for e in events])
for i in np.where((group>0)|np.isin(n,['AVBL','AVBR','NSML','NSMR']))[0]:
    print(n[i],events[i],ranks[i],L[i].round(4),E[:2,i].round(5))
for g in [1,2]:
    for mask in [np.ones(len(n),bool),ph if g==1 else ~ph]:
        a=group==g
        b=mask&~a
        print(g,mask.sum(),((ranks[a,None,:]<ranks[b]).astype(float)+.5*(ranks[a,None,:]==ranks[b])).mean((0,1)))
fig,(ax,bx)=plt.subplots(1,2,figsize=(10,5),layout='constrained')
colors=['#bec6ce','#117c77','#b45432']
for g,title in enumerate(['No switch','A ↔ B or B → A','B → −A']):
    mask=group==g
    ax.scatter(*L[mask].T,c=colors[g],s=22 if not g else 52,label=title,alpha=.85)
ax.set(xlabel='Left eigenvector 1',ylabel='Left eigenvector 2',title='Input weights per neuron')
ax.legend(frameon=False,loc='upper right')
for j,label in enumerate(['A','B','−A','−B']):
    x,y=E[j]@L
    bx.scatter(x,y,s=80,c='#344760')
    bx.text(x+.2,y,label,va='center')
for j,h,g in [(1,0,1),(1,2,2)]:
    bx.annotate('',xy=E[h]@L,xytext=E[j]@L,arrowprops=dict(arrowstyle='<->' if g==1 else '->',color=colors[g],lw=2,shrinkA=7,shrinkB=7))
bx.set(xlim=(-4.3,4.3),ylim=(-5,5),xlabel='Projection onto left eigenvector 1',ylabel='Projection onto left eigenvector 2',title='Endpoints after release from A or B')
for a in (ax,bx):
    a.axhline(0,color='#dde2e8',zorder=0)
    a.axvline(0,color='#dde2e8',zorder=0)
    a.spines[['top','right']].set_visible(False)
fig.savefig(out/'modes.png',dpi=180)
