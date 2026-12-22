"""Controls for heterogeneous observation counts and prolific sources."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from run import read, consistency, HERE, SEED


def measure(positive, columns):
    pos = np.bincount(columns[positive], minlength=300)
    neg = np.bincount(columns[~positive], minlength=300)
    count = pos+neg
    use = count>1
    same = 1-2*pos[use]*neg[use]/(count[use]*(count[use]-1))
    return [consistency(np.where(positive,1.,-1.), columns), same.mean()]


def main(path):
    names,a,q,measured = read(path, 'wt')
    with h5py.File(path) as f:
        n = f['wt/occ1'][:]
    rng = np.random.default_rng(SEED+1)
    mask = measured & (q<.05) & (a!=0)
    popular = np.argsort(-mask.sum(0))[:5]
    results = {}
    for mode in ['original','drop_five','exact_count','repeat_only','unthresholded']:
        use = mask.copy()
        if mode=='drop_five':
            use[:,popular]=False
        if mode=='repeat_only':
            use &= n>=5
        if mode=='unthresholded':
            use = measured & (a!=0)
        i,j = np.where(use)
        sign = a[i,j]>0
        actual = measure(sign,j)
        group = i if mode!='exact_count' else i*(n.max()+1)+n[i,j]
        rank = group.argsort(kind='stable').argsort()
        null = []
        for _ in range(999):
            order = np.lexsort((rng.random(len(i)),group))[rank]
            assert np.array_equal(group[order],group)
            null.append(measure(sign[order],j))
        null = np.array(null)
        count = use.sum(0)
        results[mode]=dict(edges=len(i),sources=int(sum(count>=2)),pairs=int((count@(count-1))//2),
                           actual=actual,mean=null.mean(0).tolist(),
                           p=((1+(null>=actual).sum(0))/1000).tolist())
        print(mode,results[mode])
    (HERE/'sensitivity.json').write_text(json.dumps(results,indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
