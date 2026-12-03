"""Check the full load scan and a counterexample with exactly known fixed points."""
import itertools
import json
from run import OUT, banks, solve, np, G, P

data = json.loads((OUT/'results.js').read_text().split('=',1)[1].strip().rstrip(';'))
pending = changes = 0
for key,group in data.items():
    for idx,bank in enumerate(group):
        iid,orth,masks = banks(idx)
        x = iid if key=='iid' else orth
        for p,row in enumerate(bank['rows'],1):
            assert row['k']==sum(z>1+1e-9 for z in row['eig'])
            assert row['recalled']==sum(k>=3 for k in row['hits'])
            pending+=row['pending']
            half=solve(x[:p],masks,.125)
            changes+=int(half['recalled']!=row['recalled'])
            if key=='orth':
                assert row['k']==row['recalled']==p
print('Unsettled trials:',pending,'Count changes with half step:',changes)
assert pending == changes == 0
assert data['iid'][0]['rows'][7]['k']==8 and data['iid'][0]['rows'][7]['recalled']==2

# Four orthogonal patterns over four blocks, 32 cells each.
H=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])
X=np.repeat(H,32,axis=1)
W=G*X.T.dot(X)/128
assert np.count_nonzero(np.linalg.eigvalsh(W)>1)==4
a=1.
for _ in range(100):
    a=np.tanh(G*a)
for signs in itertools.product([-1,1],repeat=4):
    r=a*np.repeat(signs,32)
    assert np.max(abs(np.tanh(W.dot(r))-r))<1e-12
    assert np.linalg.eigvalsh((1-a*a)*W-np.eye(128))[-1]<0
print('Four growing modes, 16 verified stable equilibria.')
