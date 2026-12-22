"""Reconstruct global and local pulse-to-output systems. Run with wormneuroatlas/data."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from era import factors, truncate, simulate, decompose, error, balance

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'worm_trace'))
from analyze import load, TIMES


def save(file, header, rows):
    with (here/(file+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def stats(Y,P,n,mask):
    y,p=Y[n:],P[n:]
    return [error(Y[:n],P[:n]),error(y,p),error(y[:,mask],p[:,mask]),
            error(y,np.broadcast_to(Y[n-1],y.shape))]


def network(K,names):
    # Each sample is the response to one complete 1-second input bin.
    G=K[4::4]
    rows=[]
    modes=[]
    ranks=[10,20,40,80,120,160]
    for n,scaling in [(20,'balanced'),(16,'balanced'),(20,'raw')]:
        Y=balance(G,n)[0] if scaling=='balanced' else G
        mask=abs(Y[:n]).max(0)>0
        f=factors(Y,n//2,max(ranks))
        for r in ranks:
            A,B,C=truncate(f,r)
            z,t,D,E=decompose(A,B,C,1.)
            P=simulate(A,B,C,len(Y))
            rows.append([scaling,n,r,max(abs(z)),sum(abs(z)>=1),sum(t>=3),*stats(Y,P,n,mask)])
            if scaling=='balanced' and n==20 and r==20:
                np.savez_compressed(here/'global20.npz',A=A,B=B,C=C,names=names,
                                    source_scale=balance(G,n)[1],target_scale=balance(G,n)[2])
                for i,x in enumerate(z):
                    modes.append([x.real,x.imag,abs(x),t[i] if t[i]>0 else '',
                                  *names[abs(E[:,i]).argsort()[:-4:-1]]])
    save('global_fit','scaling train_end rank radius unstable slow train_error tail_error observed_tail_error hold_last',rows)
    save('global_modes','real imag modulus tau top1 top2 top3',modes)
    # Shuffle complete traces only inside the original nonzero locations.
    rng=np.random.default_rng(7301)
    null=[]
    for axis in ['original','row','column']:
        base=G.swapaxes(1,2) if axis=='column' else G
        support=[np.flatnonzero(x) for x in abs(base[:20]).max(0)>0]
        for it in range(1 if axis=='original' else 99):
            M=base.copy()
            if axis!='original':
                for i,idx in enumerate(support):
                    M[:,i,idx]=base[:,i,rng.permutation(idx)]
            if axis=='column':
                M=M.swapaxes(1,2)
            Y=balance(M,20)[0]
            A,B,C=truncate(factors(Y,10,60),20)
            z,t,_,_=decompose(A,B,C,1.)
            pred=simulate(A,B,C,len(Y))
            null.append([axis,it,abs(z[0]),sum(t>=3),sum(abs(z)>=1),error(Y[20:],pred[20:])])
    save('shuffle','shuffle draw radius slow unstable tail_error',null)
    print('network',rows[1],rows[5],null[0])
    for key in ['row','column']:
        v=np.array([x[2:] for x in null if x[0]==key])
        print(key,np.percentile(v,[5,50,95],axis=0), (1+(v[:,3]<=null[0][-1]).sum())/100)


def local(K,names):
    cells=['AVAR','RMDDL','RMDDR']
    j=list(names).index('ASER')
    ids=[list(names).index(x) for x in cells]
    Y=K[4:,ids,j,None]
    assert Y.shape==(117,3,1)
    times=TIMES[4:]
    fits=[]
    sensitivity=[]
    split=[]
    cases=[(48,1),(60,1),(72,1),(80,1),(40,2)]
    for n,stride in cases:
        y=Y[::stride]
        dt=.25*stride
        f=factors(y,n//2,12,exact=True)
        for r in range(2,13):
            A,B,C=truncate(f,r)
            z,t,D,E=decompose(A,B,C,dt)
            pred=simulate(A,B,C,len(y))
            tr,te,_,last=stats(y,pred,n,np.ones((3,1),bool))
            fits.append([dt,1+(n-1)*dt,r,abs(z[0]),tr,te,last,sum(t>=3)])
            slow=t>=3
            fast=(E[:,~slow]@(D[~slow]*z[~slow,None]**np.arange(len(y)))).real.T
            if n==80 and stride==1 and abs(z[0])<1:
                for cutoff in [1.5,2.,2.5,3.,5.,10.]:
                    mask=t>=cutoff
                    tail=(E[:,mask]@(D[mask,0]*z[mask]**36)).real
                    rest=pred[36,:,0]-tail
                    split.append([r,cutoff,*tail,*rest,np.linalg.norm(rest)/np.linalg.norm(pred[36])])
            if abs(z[0])<1:
                for delay in [5,10,15]:
                    i=int((delay-1)/dt)
                    sensitivity.append([dt,1+(n-1)*dt,r,delay,te,np.linalg.norm(fast[i])/np.linalg.norm(pred[i])])
    save('cutoffs','rank cutoff slow_AVAR slow_RMDDL slow_RMDDR rest_AVAR rest_RMDDL rest_RMDDR residual_ratio',split)
    save('local_fit','dt train_end rank radius train_error tail_error hold_last slow',fits)
    save('sensitivity','dt train_end rank delay tail_error fast_full_ratio',sensitivity)
    n=80
    # Smallest stable local model below 1% reconstruction error on training data.
    main=[x for x in fits if x[0]==.25 and x[1]==20.75 and x[3]<1 and x[4]<.01][0]
    r=main[2]
    A,B,C=truncate(factors(Y,n//2,r,exact=True),r)
    z,t,D,E=decompose(A,B,C,.25)
    np.savez(here/'aser.npz',A=A,B=B,C=C,dt=.25,names=cells)
    residues=E*D[:,0]
    save('modes','real imag modulus tau abs_AVAR abs_RMDDL abs_RMDDR',
         ([x.real,x.imag,abs(x),t[i],*abs(residues[:,i])] for i,x in enumerate(z)))
    save('A',' '.join('z'+str(i+1) for i in range(r)),A)
    def part(mask):
        return (residues[:,mask]@z[mask,None]**np.arange(len(Y))).T.real
    full=simulate(A,B,C,len(Y))[:,:,0]
    slow=part(t>=3)
    fast=part(t<3)
    veryfast=part(t<1)
    medium=part((t>=1)&(t<3))
    assert np.allclose(full,slow+fast) and np.allclose(fast,veryfast+medium)
    save('curves','cell seconds reference prediction slow fast medium veryfast',
         ([name,time,Y[i,k,0],full[i,k],slow[i,k],fast[i,k],medium[i,k],veryfast[i,k]]
          for k,name in enumerate(cells) for i,time in enumerate(times)))
    # Compare a common probe alone vs the probe plus a prior pulse.
    # Probe cancels by linearity. Equal priors, isotropic independent Gaussian readout noise.
    history=[]
    for label,M in [('kernel',Y[:,:,0]),('full',full),('remove_slow',fast),
                    ('remove_fast',slow),('remove_medium',full-medium),('remove_veryfast',full-veryfast)]:
        for i,time in enumerate(times):
            dist=np.linalg.norm(M[i])
            history.append([label,time,dist,*[ndtr(dist/(2*s)) for s in [.005,.01,.02]]])
    save('history','model delay distance sigma005 sigma010 sigma020',history)
    print('local',main,z,t)
    for x in history:
        if x[1] in [5,10] and x[0] in ['full','remove_slow','kernel']:
            print(x)
    print('test error by cell',[error(Y[n:,k,0],full[n:,k]) for k in range(3)])
    print('alternative rank',fits[43])


if __name__=='__main__':
    names,_,_,K=load(Path(sys.argv[1]))
    assert len(names)==178 and (abs(K).max(0)>0).sum()==978
    local(K,names)
    network(K,names)
