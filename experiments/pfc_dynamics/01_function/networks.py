"""Paired recovery and time-resolved spectra in networks with fixed weights."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import hadamard

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / '01_time'))
from memory import N, evolve, simulate
from time_fit import project20, estimate, GROUPS, diagnostics

MODELS = ['iid','RA','EI','H','iid+H','RA+H','EI+H','EI50+H','EIpower+H','shuffle+H','powerShuffle+H','matchedIID+H']


def backgrounds(x):
    # Population balance, with no per-row correction. Sender types are columns.
    result = {'iid': x, 'H':np.zeros_like(x)}
    scale = np.sqrt(N)
    signs = np.where(np.arange(N)<.75*N,1.,-3.)/np.sqrt(3)
    result['RA'] = x + .5*signs/scale
    half_sd = np.sqrt(1-2/np.pi)
    result['EI'] = abs(x)*signs/half_sd
    result['EI50'] = abs(x)*np.where(np.arange(N)<N//2,1.,-1.)/half_sd
    result['EIpower'] = abs(x)*signs
    rng = np.random.default_rng(20261222)
    result['shuffle'] = rng.permuted(result['EI'],axis=1)
    result['powerShuffle'] = result['shuffle']*half_sd
    result['matchedIID'] = x*half_sd
    return result


def trace(w, patterns, order, linear=False):
    labels = np.repeat(np.arange(8),64)
    cues = patterns[labels]*np.where(order<32,-1,1)
    if linear:
        step = .75*np.eye(N)+.25*w
        states = [cues]
        for _ in range(24):
            states.append(states[-1]@step.T)
        path = np.stack(states,axis=1)
    else:
        path = evolve(w,cues,24)
    mask = np.arange(len(path))%4==0
    x,y,_ = project20(path[~mask],path[mask])
    maps,_ = estimate(x,GROUPS['vary'],.01)
    gains = diagnostics(maps,y,labels[mask])
    # One paired trajectory per network for the exact Jacobian of one Euler step.
    slope = 1 - np.tanh(path[0,:-1] @ w.T)**2
    if linear:
        slope = np.ones_like(slope)
    jac = .75*np.eye(N)+.25*slope[:,:,None]*w
    return (np.linalg.eigvals(w),np.linalg.svd(w,compute_uv=False),
            np.linalg.eigvals(jac),np.linalg.svd(jac,compute_uv=False),
            np.linalg.eigvals(maps),np.linalg.svd(maps,compute_uv=False),gains)


def main():
    results, curves, controls = [], [], []
    for seed in range(20261209,20261219):
        rng = np.random.default_rng(seed)
        bank = rng.choice([-1.,1.],(16,N))
        ortho = hadamard(N)[rng.permutation(N)[:16]]*rng.choice([-1.,1.],N)
        x = rng.normal(size=(N,N))/np.sqrt(N)
        backgrounds_by_name = backgrounds(x)
        rank = rng.random((16,4,N)).argsort().argsort()
        order = rng.random((512,N)).argsort().argsort()
        controls.append(trace(.4*backgrounds_by_name["EI"],bank[:8],order,linear=True))
        for family,patterns in [('independent',bank[:8]),('orthogonal',ortho[:8])]:
            hebb = 1.5*(patterns.T@patterns)/N
            for model in MODELS:
                bg = backgrounds_by_name[model.split('+')[0]]
                for g in ([0.] if model=='H' else [.4,.8]):
                    w = g*bg + (hebb if model.endswith('H') else 0)
                    outcome = simulate(w,patterns,rank)
                    row = dict(seed=seed,family=family,model=model,g=g,recall=outcome,
                               norm=np.linalg.norm(w),k=int((np.linalg.eigvals(w).real>1+1e-9).sum()))
                    if family=='independent' and g!=.8:
                        row['index'] = len(curves)
                        curves.append(trace(w,patterns,order))
                    results.append(row)
        print(seed,flush=True)
    names = ['we','ws','je','js','ae','ass','gains']
    np.savez_compressed(HERE/'simulation.npz',**dict(zip(names,map(np.array,zip(*curves)))))
    np.savez_compressed(HERE/"linear.npz",**dict(zip(names,map(np.array,zip(*controls)))))
    (HERE/'recovery.json').write_text(json.dumps(results,indent=1,default=float,allow_nan=False))


if __name__=='__main__':
    main()
