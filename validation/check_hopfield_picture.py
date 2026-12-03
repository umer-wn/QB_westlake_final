"""Check the scalar animation against the full matrix, including the second kick."""
import json
from pathlib import Path
import subprocess
import numpy as np

folder = Path(__file__).resolve().parents[1]/'experiments'/'hopfield_picture'
source = """
const {track,heart}=require('./model.js');
const cases=[track(.8),track(1.5),track(1.5,96,160),track(1),track(1.5,128,0)];
console.log(JSON.stringify({heart,cases}));
"""
data = json.loads(subprocess.check_output(['node', '-e', source], cwd=folder))
p = np.array(data['heart'])
assert len(p)==256 and set(p)=={-1,1}
worst = 0.
for case in data['cases']:
    g = case['g']
    W = g*np.outer(p,p)/256
    assert np.allclose(np.linalg.eigvalsh(W), [0]*255+[g])
    def rhs(r):
        return -r + np.tanh(np.einsum('ij,j->i',W,r))
    frames = case['frames']
    r = np.array(frames[0]['r'],dtype=float)
    assert np.sum(r != p)==case['damage']
    for k,q in enumerate(frames):
        if k==64:
            mask = np.array(frames[k-1]['r'])*q['r'] < 0
            assert sum(mask)==case['kick']
            r[mask]*=-1
        elif k:
            interval = q['t']-frames[k-1]['t']
            steps = int(np.ceil(interval/.02))
            dt = interval/steps
            for _ in range(steps):
                a=rhs(r)
                b=rhs(r+dt*a/2)
                c=rhs(r+dt*b/2)
                d=rhs(r+dt*c)
                r+=dt*(a+2*b+2*c+d)/6
        worst=max(worst,np.max(np.abs(r-q['r'])))
        assert abs((np.array(q['r'])*p).mean()-q['m'])<1e-12
    star=case['star']
    assert abs(np.tanh(g*star)-star)<1e-12
    if g>1:
        assert g*(1-star**2)<1
    print(g,case['damage'],case['kick'],frames[-1]['m'])
assert worst<1e-6, worst
assert np.min(p*data['cases'][1]['frames'][-1]['r'])>.85
assert np.max(p*data['cases'][2]['frames'][-1]['r'])<-.85
print('Maximum pixel error',worst)
