"""Time-resolved and fixed low-rank transfer in the original PCA coordinates."""
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / '01_time'
sys.path.insert(0, str(BASE))
from time_fit import project20, run


def spectra(matrices):
    return np.linalg.eigvals(matrices), np.linalg.svd(matrices, compute_uv=False)


def decompose(matrices):
    d = matrices * np.eye(20)
    left, s, right = np.linalg.svd(matrices-d)
    low = (left[..., :2] * s[..., None, :2]) @ right[..., :2, :]
    return low, left[..., :2], right[..., :2, :].swapaxes(-1,-2)


def main():
    rng = np.random.default_rng(20261221)
    data = np.load(BASE/'maps.npz')
    records = json.loads((BASE/'scores.json').read_text())
    sessions = json.loads((run.HERE/'results.json').read_text())['sessions']
    times = run.STARTS[run.STARTS>=100]
    rows, matrices, static = [], [], []
    with ZipFile(run.ARCHIVE) as archive:
        for rec in sessions:
            name = rec['session']
            rates, labels, info = run.read_session(archive, name+'.mat')
            assert rec['sha256']==info['sha256']
            split = run.stratify(labels, np.random.default_rng([run.SEED,int(name)]))
            votes = {}
            for k in range(5):
                idx = len(matrices)
                ref = records[idx]
                assert (ref['session'],ref['fold']) == (name,k+1)
                mask = split==k
                all_rates = rates[:,run.STARTS>=100]
                train = all_rates[~mask]
                x, z, _ = project20(train[:,:25], all_rates)
                fixed, _ = run.fit(x,ref['fixed_penalty'])
                low, u, v = decompose(fixed)
                static.append([fixed, fixed*np.eye(20), low, fixed-low, fixed*np.eye(20)+low])
                seq = np.stack([run.regress(z[~mask,t],z[~mask,t+1],ref['vary_penalty'])[0]
                                for t in range(len(times)-1)])
                np.testing.assert_allclose(seq[:24],data['A'][idx],atol=1e-7)
                matrices.append(seq)
                def decode(key, features):
                    weights = run.readout(features[~mask],features[mask])
                    scores = weights @ np.eye(8)[labels[~mask]]
                    votes.setdefault(key,np.zeros(len(labels),int))[mask]=scores.argmax(1)
                for period, selection in [('early',times<300), ('late',(times>=1000)&(times<1300)),
                                          ('end',times>=1350)]:
                    state = z[:,selection].mean(1)
                    for key, basis in [('input',v),('output',u),('pc',np.eye(20)[:,:2]),
                                       ('full',np.eye(20)), ('drop_input',np.eye(20)-v@v.T)]:
                        decode(period+'_'+key,state@basis)
                    for draw in range(30):
                        basis = np.linalg.qr(rng.normal(size=(20,2)))[0]
                        decode(period+'_random'+str(draw),state@basis)
                        if period=='late':
                            decode('remove'+str(draw),state-(state@basis)@basis.T)
                _, us, vs = decompose(seq)
                for t in range(len(seq)):
                    decode('in'+str(t),z[:,t]@vs[t])
                    decode('out'+str(t),z[:,t+1]@us[t])
                    decode('all'+str(t),z[:,t+1])
            scores = {key:run.balanced(labels,pred) for key,pred in votes.items()}
            rows.append(dict(session=name,**scores))
            print(name, flush=True)
    a = np.array(matrices)
    low, _, _ = decompose(a)
    fixed = np.array(static)
    eig,s = spectra(fixed)
    e_t,s_t = spectra(a)
    le,ls = spectra(low)
    np.savez_compressed(HERE/'real.npz', fixed=fixed, eig=eig, s=s, times=times[:-1],
                        extra=a[:,24:], e_t=e_t,s_t=s_t, le=le,ls=ls)
    (HERE/'readout.json').write_text(json.dumps(rows,indent=2,allow_nan=False))


if __name__ == '__main__':
    main()
