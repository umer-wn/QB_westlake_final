"""Pair EM connectivity with experimental filters, then probe them in silico."""
import csv
import json
from hashlib import sha256
from pathlib import Path
import sys

import h5py
import numpy as np
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
TIMES = np.arange(0,30.01,.25)
HASHES = {
    "funatlas.h5":"53a99055667b853e1d3d6be573ec2613d38c9f6989f302ec38ecd38dd50c7975",
    "aconnectome_witvliet_2020_7.csv":"1370d2a7e26a17e0765edfa834c95ca59ab44d8587efb5fda330432233074165",
    "aconnectome_witvliet_2020_8.csv":"530a6d6b1c0c621d70a019e478ac79c8107cde475b55e79f225582f77b342ce4"
}


def anatomy(folder,names):
    chem,gap=np.zeros((2,len(names),len(names)),int)
    lookup={name:i for i,name in enumerate(names)}
    seen=set()
    for name in list(HASHES)[1:]:
        junction=np.zeros_like(gap)
        with (folder/name).open() as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                source,target=row['pre'],row['post']
                seen.update([source,target])
                if source in lookup and target in lookup and source!=target:
                    i,j=lookup[target],lookup[source]
                    matrix=chem if row['type']=='chemical' else junction
                    matrix[i,j]+=int(row['synapses'])
        gap+=np.maximum(junction,junction.T)
    return chem,gap,np.isin(names,list(seen))


def pulse(k):
    # Analytical convolution with unit upstream activity on [0,1) s.
    rate,weight,power,_=k.reshape(-1,4).astype(np.longdouble).T
    assert (power==0).all() and (rate>0).all()
    start=np.maximum(0,TIMES-1)
    width=np.minimum(1,TIMES)
    area=-np.expm1(-rate[:,None]*width)/rate[:,None]
    return np.asarray((weight[:,None]*np.exp(-rate[:,None]*start)*area).sum(0),float)


def load(folder):
    for name,digest in HASHES.items():
        assert sha256((folder/name).read_bytes()).hexdigest()==digest
    with h5py.File(folder/'funatlas.h5') as f:
        names=f['neuron_ids'][:].astype(str)
        a,q=f['wt/dFF'][:],f['wt/q'][:]
        valid=np.isfinite(a)&np.isfinite(q)&~np.eye(len(names),dtype=bool)
        keep=valid&(q<.05)&(a!=0)
        active=keep.any(0)|keep.any(1)
        subset=np.ix_(active,active)
        names=names[active]
        mask=keep[subset]
        kernels=f['wt/kernels'][:][subset]
        response=np.zeros((len(TIMES),len(names),len(names)))
        for i,j in np.argwhere(mask):
            response[:,i,j]=pulse(kernels[i,j])
    return names,np.where(mask,a[subset],0),valid[subset],response


def graph_stats(edges):
    _,labels=connected_components(edges,connection='strong')
    return dict(directed=int(edges.sum()),reciprocal=int((edges&edges.T).sum()//2),
                largest_scc=int(np.bincount(labels).max()))


def test_inputs(k,eligible):
    # 50 separate codebooks of eight nonoverlapping four-cell perturbations.
    rng=np.random.default_rng(20261222)
    trials=50
    inputs=np.zeros((trials,8,k.shape[2]))
    for group in inputs:
        group[np.arange(8)[:,None],rng.choice(eligible,(8,4),replace=False)]=.5
    states=(inputs.reshape(-1,k.shape[2])@k.transpose(2,0,1).reshape(k.shape[2],-1))
    states=states.reshape(trials,8,len(k),k.shape[1]).transpose(0,2,1,3)
    states-=states.mean(2,keepdims=True)
    strength=np.sqrt((states**2).mean(axis=(2,3)))
    ratios=strength/strength.max(1,keepdims=True)
    # Exact nearest-template distances, with independent Gaussian observation noise.
    # Work in the eight-dimensional span via the template Gram matrix.
    gram=states@states.swapaxes(-1,-2)
    val,vec=np.linalg.eigh(gram)
    basis=vec*np.sqrt(val.clip(min=0))[...,None,:]
    scores=gram-.5*np.diagonal(gram,axis1=-2,axis2=-1)[:,:,None,:]
    summary={}
    for noise in [.5,1.,2.]:
        correct=np.zeros(scores.shape[:2])
        for _ in range(20):
            err=rng.normal(size=basis.shape)@basis.swapaxes(-1,-2)
            votes=scores+err*noise*strength.max(1)[:,None,None,None]
            correct+=(votes.argmax(3)==np.arange(8)).mean(2)/20
        summary[str(noise)]=correct.mean(0)
    return ratios,summary


def main(folder):
    names,a,valid,k=load(folder)
    chem,gap,matched=anatomy(folder,names)
    mask=a!=0
    paired=matched[:,None]&matched[None,:]
    wired=(chem+gap)>0
    supported=np.max(abs(k),0)>1e-9
    assert len(names)==178 and mask.sum()==1150 and np.isfinite(k).all()
    print(names[~matched],supported.sum(),abs(k).max(),np.percentile(abs(k).max(0)[supported],[50,95,99]))
    stats=dict(chemical=graph_stats(chem>0),functional=graph_stats(mask),
               electrical_pairs=int((gap>0).sum()//2),matched=int(matched.sum()),
               paired_effects=int((mask&paired).sum()),direct_effects=int((mask&wired).sum()),
               kernels=int(supported.sum()))
    for key,select in [('direct',valid&wired),('other',valid&~wired&paired)]:
        stats[key]=[int((mask&select).sum()),int(select.sum())]
    eligible=np.where(supported.sum(0)>=3)[0]
    stats['eligible']=len(eligible)
    original=k.copy()
    peak=abs(k).max(0)
    # Robustness to extreme amplitudes of fitted filters.
    cap=np.percentile(peak[supported],95)
    robust=k*np.minimum(1,cap/np.maximum(peak,1e-12))
    output={}
    shared=k*paired
    common=np.where((supported&paired).sum(0)>=3)[0]
    stats['common_sources']=len(common)
    stats['peak_cap']=float(cap)
    for key,transfer,pool in [('raw',original,eligible),('capped',robust,eligible),('shared',shared,common)]:
        ratios,accuracy=test_inputs(transfer,pool)
        output[key]=ratios
        for noise,curve in accuracy.items():
            output[key+noise]=curve
    norm=np.linalg.norm(k,axis=1)
    relative=norm[:,eligible]/norm[:,eligible].max(0)
    late=(relative[TIMES>=10]**2).sum(0)/(relative**2).sum(0)
    order=eligible[late.argsort()]
    stats['fast']=names[order[:5]].tolist()
    stats['slow']=names[order[-5:]].tolist()
    stats['late_fraction']=np.percentile(late,[10,50,90]).tolist()
    stats['mean_curve_peak']=float(TIMES[output['raw'].mean(0).argmax()])
    sub=k[:, :,eligible]
    def directions(lo,hi):
        flat=sub[(TIMES>=lo)&(TIMES<hi)].reshape(-1,len(eligible))
        _,v=np.linalg.eigh(flat.T@flat)
        return v[:,-5:]
    early=directions(0,3)
    slow=directions(10,20)
    stats['overlap']=float(np.linalg.norm(early.T@slow)**2/5)
    stats['top5early']=names[eligible[np.sum(early**2,axis=1).argsort()[-5:]]].tolist()
    stats['top5late']=names[eligible[np.sum(slow**2,axis=1).argsort()[-5:]]].tolist()
    sub=robust[:,:,eligible]
    stats['overlap_capped']=float(np.linalg.norm(directions(0,3).T@directions(10,20))**2/5)
    print(stats)
    for t in [1,2,5,10,15,20,30]:
        print(t,[round(float(v[...,4*t].mean()),4) for v in output.values()])
    np.savez_compressed(HERE/'curves.npz',times=TIMES,relative=relative,late=late,
                        eligible=names[eligible],**output)
    (HERE/'stats.json').write_text(json.dumps(stats,indent=2))
    edges=[]
    for i,j in np.argwhere(mask|wired):
        trace=k[:,i,j]
        edges.append([int(j),int(i),int(chem[i,j]),int(gap[i,j]),round(a[i,j],7),
                      [float(f'{v:.6g}') for v in trace] if supported[i,j] else []])
    payload=dict(names=names.tolist(),matched=matched.tolist(),edges=edges,eligible=eligible.tolist())
    template=(HERE/'template.html').read_text()
    (HERE/'index.html').write_text(template.replace('/*PAYLOAD*/',json.dumps(payload,separators=(',',':'))))


if __name__=='__main__':
    main(Path(sys.argv[1]))
