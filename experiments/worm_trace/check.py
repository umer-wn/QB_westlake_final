"""Cross-check exported graph, analytical pulse integral and readout at zero."""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from scipy.integrate import quad

from analyze import HERE, TIMES

text=(HERE/'index.html').read_text()
graph=json.loads(text.split('const data=')[1].split(';')[0])
names=graph['names']
edges=graph['edges']
assert len(names)==178 and sum(graph['matched'])==145
assert sum(e[2]>0 for e in edges)==1792
assert sum(e[3]>0 for e in edges)==614
assert sum(e[4]!=0 for e in edges)==1150
assert all(len(e[-1]) in (0,121) for e in edges)
curves=np.load(HERE/'curves.npz')
assert np.allclose(curves['raw1.0'][0],.125)
assert np.allclose(curves['raw'].max(1),1)
with h5py.File(Path(sys.argv[1])/'funatlas.h5') as f:
    ids=f['neuron_ids'][:].astype(str).tolist()
    samples=[e for e in edges if e[-1]]
    assert len(samples)==978
    for j,i,_,_,_,trace in samples[::79]:
        terms=f['wt/kernels'][ids.index(names[i]),ids.index(names[j])].reshape(-1,4)
        g,w=terms[:,:2].astype(np.longdouble).T
        for t in (1,5,10):
            val=quad(lambda u:np.sum(w*np.exp(-g*u)),t-1,t,epsabs=1e-7)[0]
            np.testing.assert_allclose(trace[4*t],val,atol=2e-6,rtol=1e-5)
print('Graph, pulse and zero-input checks passed')
