"""Full coordinates, nonlinear equilibria and local pulse tests."""
from pathlib import Path
import sys,csv
import numpy as np
import scipy.linalg as la
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'worm_trace'))
from analyze import load

def save(name,head,records):
    with (out/(name+'.csv')).open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(head.split())
        w.writerows(records)

def remove(J):
    z,L,R=la.eig(J,left=True)
    real=np.flatnonzero((abs(z.imag)<1e-10)&(abs(z)>.01))
    slow=real[np.argsort(-abs(z[real]))[:2]]
    assert np.allclose(sorted(abs(z[slow])),sorted(abs(z))[-2:])
    # Two faster real roots close to modulus 0.25. Avoid ill-conditioned pairs.
    strength=abs((L.conj()*R).sum(0))
    pool=real[(strength[real]>.01)&(abs(z[real])<.4)]
    fast=pool[np.argsort(abs(abs(z[pool])-.25))[:2]]
    assert len(fast)==2
    result={'all':J}
    for key,idx in [('slow',slow),('fast',fast)]:
        H=J.copy()
        for i in idx:
            d=np.vdot(L[:,i],R[:,i])
            H-=(z[i]*np.outer(R[:,i],L[:,i].conj())/d).real
        assert la.norm(H@R[:,idx])<1e-7
        assert np.linalg.matrix_rank(H)==np.linalg.matrix_rank(J)-2
        print(key,z[idx])
        result[key]=H
    return result

if __name__=='__main__':
    names,F,_,_=load(Path(sys.argv[1]))
    N=len(names)
    assert N==178
    V=np.genfromtxt(out.parent/'worm_loop/vectors.csv',delimiter=',',dtype=None,encoding='utf8',names=True)
    assert np.array_equal(names,V['cell'])
    z=la.eigvals(F)
    rng=np.random.default_rng(851)
    X=rng.normal(size=(N,300))
    X/=la.norm(X,axis=0)
    gains=[.6,.74,.77,.8,.85,.9,1,1.03,1.1,1.15,1.2,1.25,1.3]
    records=[]
    branches=[]
    for g in gains:
        Y=np.column_stack([V['v1'],V['v2'],X])
        A=g*F
        for _ in range(1200):
            Y=np.tanh(A@Y)
        Y1=np.tanh(A@Y)
        err=la.norm(Y-Y1,axis=0)
        cyc=la.norm(Y-np.tanh(A@Y1),axis=0)
        centers=[]
        counts=[]
        for i,y in enumerate(Y.T):
            if err[i]>=1e-8:
                continue
            for k,c in enumerate(centers):
                if min(la.norm(y-c),la.norm(y+c))<1e-5:
                    break
            else:
                k=len(centers)
                centers.append(y)
                counts.append(0)
            counts[k]+=int(i>=2)
        radii=[max(abs(la.eigvals((1-x*x)[:,None]*A))) for x in centers]
        for k,(x,rho,num) in enumerate(zip(centers,radii,counts)):
            branches.append([g,k+1,num,la.norm(x),rho,*x])
        records.append([g,sum((g*z.real>1)&(abs(z.imag)<1e-9)),sum(abs(g*z)>1),
                        sum(rho<1 and la.norm(x)>1e-5 for x,rho in zip(centers,radii)),
                        sum(err[2:]<1e-8),sum((err[2:]>=1e-8)&(cyc[2:]<1e-8)),*counts[:2],*([0]*(2-len(counts[:2])))])
        print(records[-1],flush=True)
    save('gains','gain positive_gt1 modulus_gt1 stable_nonzero_pairs fixed period2 basin1 basin2',records)
    save('states','gain pair count norm radius '+' '.join(names),branches)
    matrices={}
    rows=[]
    a=list(names).index('ASER')
    motor=[list(names).index(x) for x in ['AVAR','RMDDL','RMDDR']]
    for label,J in [('origin',.68*F),('A',(1-V['endpoint1']**2)[:,None]*F),('B',(1-V['endpoint2']**2)[:,None]*F)]:
        print(label)
        for key,M in remove(J).items():
            matrices[label+'_'+key]=M
            T=np.eye(N)
            for step in range(41):
                rows.append([label,key,step,la.norm(T)/np.sqrt(N),la.norm(T[:,a]),la.norm(T[motor,a]),*T[motor,a]])
                T=M@T
    save('pulse','state removed step rms ASER_norm motor_norm AVAR RMDDL RMDDR',rows)
    np.savez_compressed(out/'net.npz',**matrices,source=a,motor=motor,names=names)
