"""Continuous Hebbian Hopfield network, nested pattern sets. Requires NumPy."""
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
N, P, REPS, G, SEED = 128, 16, 10, 1.5, 20261209


def banks(rep):
    rng = np.random.default_rng(SEED+rep)
    iid = rng.choice([-1., 1.], (P, N))
    h = np.ones((1, 1))
    while len(h)<N:
        h = np.block([[h,h],[h,-h]])
    ortho = h[rng.permutation(N)[:P]][:,rng.permutation(N)]*rng.choice([-1,1],N)
    masks = np.ones((P, 4, N))
    for row in masks.reshape(-1,N):
        row[rng.choice(N,16,replace=False)] = -1
    return iid, ortho, masks


def solve(x, masks, dt=.25, return_state=False):
    p = len(x)
    target = np.repeat(x,4,axis=0)
    cue = target*masks[:p].reshape(-1,N)
    r = cue.copy()
    a = x.T.copy()*G/N
    def response(r):
        return np.tanh(r.dot(a).dot(x))
    for _ in range(round(2000/dt)):
        diff = response(r)-r
        if np.max(abs(diff))<1e-10:
            break
        r += dt*diff
    if return_state:
        return r
    y = response(r)
    settled = np.max(abs(y-r),axis=1)<1e-6
    # Nontrivial eigenvalues of D W are those of X D X^T g/N.
    stable = np.array([np.linalg.eigvalsh((x*(1-u*u)).dot(a))[-1]<1-1e-7 for u in y])
    match = np.min(r*target,axis=1)>0
    amplitude = np.mean(r*target,axis=1)
    ok = settled & stable & match & (amplitude>.5)
    hits = ok.reshape(p,4).sum(axis=1)
    eig = np.linalg.eigvalsh(x.dot(a))[::-1]
    assert np.allclose(np.linalg.eigvalsh(a.dot(x))[::-1],np.r_[eig,np.zeros(N-p)],atol=1e-10)
    return dict(eig=eig.tolist(), k=int(sum(eig>1+1e-9)), recalled=int(sum(hits>=3)),
                hits=hits.tolist(), pending=int(sum(~settled)),
                firstOk=ok[::4].tolist(), firstSettled=settled[::4].tolist(),
                final=np.copysign(np.ceil(abs(r[::4])*1000),r[::4]).astype(int).tolist())


def main():
    data = dict(iid=[],orth=[])
    for rep in range(REPS):
        iid, orth, masks = banks(rep)
        for key,x in [('iid',iid),('orth',orth)]:
            rows = [solve(x[:p],masks) for p in range(1,P+1)]
            assert rows[0]['recalled']==1
            if key=='orth':
                assert all(np.allclose(row['eig'],G) for row in rows)
            data[key].append(dict(target=x.astype(int).tolist(),
                                  cue=(x*masks[:,0]).astype(int).tolist(),rows=rows))
        print('Completed bank',rep+1,flush=True)
    (OUT/'results.js').write_text('const banks='+json.dumps(data,separators=(',',':'))+';\n')
    for key,banks_ in data.items():
        for p in [1,2,4,8,12,16]:
            rows=[b['rows'][p-1] for b in banks_]
            print(key,p,*(np.mean([r[k] for r in rows]) for k in ('k','recalled','pending')))


if __name__=='__main__':
    main()
