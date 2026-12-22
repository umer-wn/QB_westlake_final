"""Empirical sign organization and spectral tests on measured evoked responses."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
HASH = '53a99055667b853e1d3d6be573ec2613d38c9f6989f302ec38ecd38dd50c7975'
SEED = 20261221


def read(path, group):
    if sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("Expected WormNeuroAtlas 0.0.7.3 funatlas.h5")
    with h5py.File(path) as f:
        names = f['neuron_ids'][:].astype(str)
        a, q = f[group+'/dFF'][:], f[group+'/q'][:]
    observed = np.isfinite(q) & np.isfinite(a) & ~np.eye(len(a),dtype=bool)
    return names,a,q,observed


def consistency(values, index):
    # Probability of opposite signs in an unordered pair sharing a source.
    pos = np.bincount(index,weights=values>0)
    neg = np.bincount(index,weights=values<0)
    count = pos+neg
    return 1 - 2*(pos@neg)/(count@(count-1))


def test(a,q,observed,cutoff,rng,reps):
    support = observed & (q<cutoff) & (a!=0)
    row,col = np.where(support)
    values = a[row,col]
    usable = support.any(0) & support.any(1)
    core = usable[row] & usable[col]
    ii,jj = usable.cumsum()[row[core]]-1,usable.cumsum()[col[core]]-1
    mat = np.zeros((usable.sum(),)*2)
    def spectral(v):
        mat[ii,jj] = v[core]
        e = np.linalg.eigvals(mat)
        return np.max(abs(e)), np.max(e.real)
    def permute(index,groups):
        # Sorting by stratum and independent random keys reassigns observed weights.
        return values[np.lexsort((rng.random(len(index)),index))[groups]]
    def ranks(index):
        return index.argsort(kind="stable").argsort()
    ri,ci = ranks(row),ranks(col)
    actual = [consistency(values,col),consistency(values,row),*spectral(values)]
    null = []
    for _ in range(reps):
        by_row = permute(row,ri)
        by_col = permute(col,ci)
        null.append([consistency(by_row,col),consistency(by_col,row),
                     *spectral(by_row),*spectral(by_col)])
    null = np.array(null)
    out = dict(measured=int(observed.sum()),edges=len(row),positive=int((values>0).sum()),
               sources=len(np.unique(col)),targets=len(np.unique(row)),core=int(usable.sum()))
    for j,key in enumerate(['source','target','row_radius','row_real','col_radius','col_real']):
        value = actual[j if j<4 else j-2]
        draws = null[:,j]
        out[key]=dict(value=value,mean=draws.mean(),interval=np.percentile(draws,[2.5,97.5]).tolist(),
                      p_upper=(1+int(sum(draws>=value)))/(1+reps))
    return out,null,support


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('file',type=Path)
    path = parser.parse_args().file
    report = {}
    arrays = {}
    for group in ['wt','unc31']:
        names,a,q,observed = read(path,group)
        for cutoff in [.05,.01,.1]:
            key = group+str(cutoff)
            rng = np.random.default_rng([SEED,int(cutoff*100),int(group=='wt')])
            out,null,mask = test(a,q,observed,cutoff,rng,999)
            report[key] = out
            arrays[key] = null
            print(key,[(k,round(v['value'],4),round(v['mean'],4),v['p_upper'])
                       for k,v in out.items() if isinstance(v,dict)],flush=True)
            if cutoff==.05:
                active = mask.any(0)|mask.any(1)
                mat = np.where(mask,a,0)[np.ix_(active,active)]
                arrays[group+'_eig'] = np.linalg.eigvals(mat)
                arrays[group+'_sv'] = np.linalg.svd(mat,compute_uv=False)
                with (HERE/(group+'_sources.csv')).open('w') as stream:
                    writer = csv.writer(stream,lineterminator='\n')
                    writer.writerow(['stimulated','tested','positive','negative'])
                    for j in np.where(mask.any(0))[0]:
                        v = a[mask[:,j],j]
                        writer.writerow([names[j],observed[:,j].sum(),sum(v>0),sum(v<0)])
    (HERE/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    np.savez_compressed(HERE/'null.npz',**arrays)


if __name__=='__main__':
    main()
