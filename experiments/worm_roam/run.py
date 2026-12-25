from pathlib import Path
import csv,sys,h5py,numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import csr_matrix
p=Path(__file__).resolve().parent
d=np.load(p.parent/'worm_feedback/net.npz')
n=list(d['names'])
F=d['origin_all']/.68
W=csr_matrix(F)
v=np.genfromtxt(p.parent/'worm_loop/vectors.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
assert list(v['cell'])==n
A,B=v['endpoint1'],v['endpoint2']
names='M3L M3R I3 I2R MI I4 M1'.split()+['NSML NSMR','AIYL AIYR','RIBL RIBR','AVBL AVBR','sham']
markers='NSML NSMR AIYL AIYR RIBR AVBR RIBL AVBL'.split()
idx=[n.index(i) for i in markers]
def save(file,header,rows):
 with open(p/(file+'.csv'),'w') as f:
    w=csv.writer(f,lineterminator='\n'); w.writerow(header.split());w.writerows(rows)
with h5py.File(sys.argv[1]) as h:
 ids=list(h['neuron_ids'][:].astype(str))
 q=h['wt/q'][:];r=h['wt/dFF'][:]
 raw=[]
 for g in names[:8]:
    for source in g.split():
        for target in markers:
            if source==target:continue
            i,j=ids.index(target),ids.index(source)
            raw.append([source,target,r[i,j],q[i,j],len(h['wt/dFF_all'][i,j])])
save('raw','source target dFF q samples',raw)
for g in names[:7]:
 a=[row for row in raw if row[0]==g and row[1] in markers[2:]]
 print(g,sum(np.isfinite(row[3]) for row in a),[row[1] for row in a if row[3]<.05])
print('markers A-B',A[idx]-B[idx])
rows=[];summary=[]
U=np.zeros((len(n),len(names)))
for j,g in enumerate(names[:-1]):U[[n.index(i) for i in g.split()],j]=1
for sign,x in [(1,B),(-1,A)]:
 for a in [0.5,1,1.5,2,3,4]:
    X=np.tile(x[:,None],(1,len(names)))
    changes=[]
    for t in range(1,121):
        X=np.tanh(W@X+(sign*a if t<=20 else 0)*U)
        delta=(X[idx]-x[idx,None]).T
        if t<=20:changes.append(delta)
        if a==2:
            rows.extend([g,sign,t,*line] for g,line in zip(names,delta))
    for g,y,line in zip(names,X.T,np.mean(changes,axis=0)):
        end=next((l for l,e in zip(['A','B','-A','-B'],[A,B,-A,-B]) if np.linalg.norm(y-e)<1e-6),'?')
        summary.append([g,sign,a,end,*line])
        if a==2: print(g,sign,end,np.round(line[:6],5))
save('scan','group sign amp end '+' '.join(markers),summary)
save('traces','group sign step '+' '.join(markers),rows)
fig,axes=plt.subplots(1,2,figsize=(10,5.6),layout='constrained')
for ax,sign in zip(axes,[1,-1]):
 sub=[row for row in summary if row[1]==sign and row[2]==2]
 z=np.array([row[4:10] for row in sub])*sign*[1,1,-1,-1,-1,-1]
 from matplotlib.colors import SymLogNorm
 im=ax.imshow(z,norm=SymLogNorm(.001,vmin=-2,vmax=2),cmap='BrBG',aspect='auto')
 ax.set(xticks=range(6),xticklabels=markers[:6],yticks=range(len(names)),yticklabels=[row[0]+'   → '+row[3] for row in sub],title='B start   /   +2' if sign==1 else 'A start   /   −2')
 ax.tick_params(labelsize=9)
 for i,j in np.ndindex(z.shape):
    ax.text(j,i,'+' if z[i,j]>1e-8 else '−' if z[i,j]<-1e-8 else '·',ha='center',va='center',color='white' if abs(z[i,j])>.03 else '#222')
fig.suptitle('Mean response during pulse    /    + agrees with predicted shift    − opposite    · negligible')
fig.savefig(p/'readout.png',dpi=180)
reverse=[]
for g in names[8:11]+['AIYL AIYR RIBL RIBR AVBL AVBR']:
 for sign,x in [(1,A),(-1,B)]:
    for amp in [.5,1,1.5,2,3,4]:
        u=np.zeros(len(n));u[[n.index(k) for k in g.split()]]=amp*sign
        y=x.copy()
        for t in range(120):y=np.tanh(W@y+(t<20)*u)
        reverse.append([g,sign,amp,np.linalg.norm(y-x),next((l for l,e in zip(["A","B","-A","-B"],[A,B,-A,-B]) if np.linalg.norm(y-e)<1e-6),"?")])
save('reverse','group sign amp distance_from_start end',reverse)
print(max(r[-1] for r in reverse))
