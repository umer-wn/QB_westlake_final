"""Run with the wormneuroatlas data directory and Luo et al. Supplement 2 PDF."""
from pathlib import Path
import sys, csv, json
import h5py
import numpy as np
import scipy.linalg as la
from scipy.cluster.hierarchy import linkage, cut_tree
from scipy.spatial.distance import pdist, squareform
from scipy.stats import kruskal
from salt import extract
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
trace=here.parent/'worm_trace'
sys.path.insert(0,str(trace))
from analyze import load, anatomy, TIMES
folder=Path(sys.argv[1])
rng=np.random.default_rng(62028)
results={}

def save(name,header,rows):
    with (here/name).open('w') as stream:
        out=csv.writer(stream,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)

def dominant(A,pair=False):
    z,L,V=la.eig(A,left=True)
    i=np.argmax(abs(z))
    if pair:
        return V[:,np.argsort(-abs(z))[:2]]
    v,l=V[:,i],L[:,i]
    v=v*np.sign(v[abs(v).argmax()].real)
    l=l*np.sign(np.vdot(l,v).real)
    return z[i],v,l

def cos(x,y):
    return abs(np.vdot(x,y))/la.norm(x)/la.norm(y)

mu=np.repeat([.2,-.8],[160,40])/np.sqrt(200)
for i in range(68):
    X=rng.normal(size=(200,200))*.75/np.sqrt(200)
W=X+mu
W-=W.mean()
z,v,l=dominant(W)
assert np.isclose(z,1.04231178)
v=v.real
x=.1*v/abs(v).max()
for _ in range(500):
    x=np.tanh(W@x)
results['ei']=dict(eigen=z.real,common=cos(v,np.ones(200)),left_mu=cos(l,mu),
                   positive=int(sum(v>0)),endpoint=cos(v,x),
                   jacobian=max(abs(la.eigvals((1-x*x)[:,None]*W))))
save('ei.csv','index group right left endpoint',zip(range(200),'E'*160+'I'*40,v,l.real,x))
names,F,valid,k=load(folder)
C,_,_=anatomy(folder,names)
z,v,l=dominant(F)
assert z.imag==0
v,l=v.real,l.real
print(results,z,flush=True)
def top(v):
    return {names[j]:round(v[j],4) for j in abs(v).argsort()[:-9:-1]}
results['worm']=dict(eigen=z.real,right=top(v),left=top(l),participation=1/sum(v**4),
                     condition=1/abs(l@v))
print(results['worm'],flush=True)
rng=np.random.default_rng(20261221)
with h5py.File(folder/'funatlas.h5') as h:
    ids=h['neuron_ids'][:].astype(str)
    pos=np.array([list(ids).index(n) for n in names])
    q=h['wt/q'][:]
    a=h['wt/dFF'][:]
    for threshold in [.01,.025,.075,.10]:
        B=np.where((q<threshold)&np.isfinite(a),a,0)
        np.fill_diagonal(B,0)
        u,w,b=dominant(B)
        results[str(threshold)]=[abs(u),cos(np.bincount(pos,weights=v,minlength=len(ids)),w)]
    rows,cols=np.nonzero(F)
    draws=[]
    for i,j in zip(pos[rows],pos[cols]):
        samples=h['wt/dFF_all'][i,j]
        samples=samples[np.isfinite(samples)]
        assert np.isclose(samples.mean(),a[i,j]),(samples.mean(),a[i,j])
        draws.append(rng.choice(samples,(300,len(samples))).mean(1))
    source=list(names).index('ASER')
    pathway=[]
    for start,end in [('ASER','AIBL'),('ASER','AIBR'),('ASER','AVAR'),('ASER','RMDDR'),
                      ('ASER','RMDDL'),('AIBL','AVAL'),('AIBL','AVAR'),('AVAL','VA1'),('AVAR','VA1')]:
        j,i=map(list(names).index,[start,end])
        pathway.append([start,end,C[i,j],a[pos[i],pos[j]],q[pos[i],pos[j]],np.any(k[:,i,j])])
    print(pathway,flush=True)
    save('path.csv','from to chemical dFF q available_kernel',pathway)
B=F.copy()
B[list(names).index('AIBL'),source]=0
results['without_edge']=abs(dominant(B)[0])
drop=[]
for j in range(len(names)):
    keep=np.arange(len(names))!=j
    u,w,b=dominant(F[keep][:,keep])
    drop.append([abs(u),cos(v[keep],w),cos(l[keep],b)])
drop=np.array(drop)
save('worm.csv','cell right left rho_without right_cos_without left_cos_without',zip(names,v,l,*drop.T))
results['drop']=dict(worst=names[drop[:,1].argmin()],min=drop[:,1].min(),
                     median=np.median(drop[:,1]),ASER=drop[source].tolist())
basis=dominant(F,True)
save('second.csv','cell real imag',zip(names,basis[:,1].real,basis[:,1].imag))
boot=[]
for draw in np.array(draws).T:
    B[rows,cols]=draw
    u,w,b=dominant(B)
    pair=dominant(B,True)
    agreement=abs(basis.conj().T@pair)
    switch=agreement.trace()<agreement[0,1]+agreement[1,0]
    boot.append([abs(u),cos(v,w),cos(l,b),agreement[1,1],
                 agreement[0,int(switch)],agreement[1,int(not switch)],
                 np.cos(la.subspace_angles(basis,pair).max()),int(switch)])
save('bootstrap.csv','rho right_cos left_cos second_cos first_matched second_matched plane_min_cos swap',boot)
results['swaps']=int(np.sum(np.array(boot)[:,-1]))
results['resample']=np.percentile(boot,[2.5,50,97.5],axis=0).tolist()
print(results,flush=True)


ph=np.isin(names,'I1L I1R I2L I2R I3 I4 I5 I6 M1 M2L M2R M3L M3R M4 M5 MCL MCR MI NSML NSMR'.split())
results['pharynx']=[int(ph.sum()),sum(v[ph]**2),sum(l[ph]**2)]
nulls=[]
for axis in [0,1]:
    groups=[np.flatnonzero(ii==i) for ii in [[rows,cols][axis]] for i in np.unique(ii)]
    scores=[]
    for _ in range(300):
        values=F[rows,cols].copy()
        for g in groups:
            values[g]=rng.permutation(values[g])
        B[rows,cols]=values
        u,w,b=dominant(B)
        scores.append(sum(abs(w[ph])**2))
    nulls.append(scores)
    results[['row','column'][axis]]=[np.median(scores),(1+sum(scores>=results['pharynx'][1]))/301]
print(results['pharynx'],results['row'],results['column'],flush=True)
save('null.csv','row column',zip(*nulls))
data=np.load(trace/'curves.npz')
cells,Y,late=data['eligible'],data['relative'].T,data['late']
def label(n):
    if n[:3] in 'ADF ADL AFD ASE ASG ASH ASI ASJ ASK AWA AWB AWC'.split():
        return 'Sensory'
    if n[:3] in 'ADA AIM AIY AIZ AVA AVB AVD AVE AVJ AVK RIA RIB RIG'.split():
        return 'Inter'
    if n in 'DB2 VA1 VB1 VB2 RMEL URAVL M1 M2L'.split():
        return 'Motor'
    return 'Other'
types=np.array(list(map(label,cells)))
groups=['Sensory','Inter','Motor']
samples=[late[types==group] for group in groups]
results['types']=[[len(x),np.median(x)] for x in samples]
results['kw']=kruskal(*samples).pvalue
results['late']=np.percentile(late,[10,50,90]).tolist()
results['aser_late']=late[cells=='ASER'][0]
tree=linkage(Y,method='ward')
D=squareform(pdist(Y))
clusters=cut_tree(tree,n_clusters=[2,3,4,5])
for i,c in enumerate(clusters.T):
    same=c[:,None]==c
    within=(same*D).sum(1)/(same.sum(1)-1).clip(1)
    between=np.min([np.where(c==j,np.inf,D[:,c==j].mean(1)) for j in set(c)],axis=0)
    results['k'+str(i+2)]=[np.where(same.sum(1)>1,(between-within)/np.maximum(within,between),0).mean(),
                           np.bincount(c).tolist()]
table=np.array([np.bincount(clusters[types==g,1],minlength=3) for g in groups])
results['table']=table.tolist()
save('timing.csv','cell group late k2 k3',zip(cells,types,late,*clusters[:,:2].T))
print(results['types'],results['kw'],results['table'],flush=True)


spectrum,V=la.eig(F)
records=[]
for j in abs(spectrum).argsort()[::-1]:
    w=V[:,j]
    records.append([spectrum[j].real,spectrum[j].imag,abs(spectrum[j]),sum(abs(w[ph])**2),
                    *names[abs(w).argsort()[:-6:-1]]])
save('spectrum.csv','real imag modulus pharynx top1 top2 top3 top4 top5',records)
t,out=extract(sys.argv[2])
save('salt.csv','seconds rate25 rate75',zip(t[::50].round(2),out[25][::50],out[75][::50]))
for c,y in out.items():
    results[str(c)+'mM']=[y[(t>=-6)&(t<0)].mean(),y[(t>=0)&(t<6)].mean()]
(here/'results.json').write_text(json.dumps(results,indent=2)+'\n')
blue,red,grey='#387893','#bc6949','#7e8d99'
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#ccd3da',
                     'axes.titleweight':'bold','axes.titlepad':14,'font.size':11,'text.color':'#203646'})
fig,axes=plt.subplots(2,3,figsize=(15,8),layout='constrained')
a,b,c,d,e,f=axes.flat
a.scatter(spectrum.real,spectrum.imag,s=14,color=grey,alpha=.65)
a.scatter(z.real,0,s=58,color=red)
a.annotate('1.411',(z.real,0),xytext=(-22,16),textcoords='offset points')
a.set(xlabel='Real',ylabel='Imaginary',title='A    WT response spectrum')
ix=abs(v).argsort()[-8:]
b.barh(names[ix],v[ix],color=blue)
b.set(title='B    Leading right eigenvector',xlabel='Loading   /   unit norm')
for scores,color,label in zip(nulls,[blue,grey],['Row shuffle','Column shuffle']):
    c.hist(scores,bins=np.linspace(0,1,31),color=color,alpha=.68,label=label)
c.axvline(sum(v[ph]**2),color=red,lw=2,label='Observed')
c.set(title='C    Pharyngeal concentration',xlabel='Fraction of squared loading',ylabel='Count')
c.legend(frameon=False)
d.scatter(v**2,drop[:,1],s=19,color=blue,alpha=.6)
for n in ['ASER','M3L','M2R']:
    j=list(names).index(n)
    d.scatter(v[j]**2,drop[j,1],color=red)
    d.annotate(n,(v[j]**2,drop[j,1]),xytext=(6 if n!='M2R' else -32,-14 if n!='M3L' else 7),textcoords='offset points')
d.set(title='D    Remove one cell',xlabel='Squared right loading',ylabel='Direction retained   /   |cos|',ylim=(.50,1.04))
for i,g in enumerate(groups):
    y=samples[i]
    e.scatter(i+rng.uniform(-.16,.16,len(y)),y,color=blue,alpha=.72)
    e.hlines(np.median(y),i-.25,i+.25,color=red,lw=2)
e.set(yscale='log',xticks=range(3),xticklabels=groups,title='E    Pulse response by cell type',ylabel='Energy fraction after 10 s')
f.axvspan(0,6,color=grey,alpha=.17)
for (salt,color) in [(25,blue),(75,red)]:
    f.plot(t,out[salt],color=color,lw=2.5,label=str(salt)+' mM')
f.legend(frameon=False,loc='lower right')
f.set(title='F    ASER stimulation, 0–6 s',xlabel='Time (s)     /     Luo et al. Fig. S2E',ylabel='Turning rate (1/s)',ylim=(0,.145))
fig.savefig(here/'modes.png',dpi=175)
