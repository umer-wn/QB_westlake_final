from pathlib import Path
import numpy as np, scipy.linalg as la,csv
from scipy.sparse import csr_matrix
out=Path(__file__).resolve().parent
def save(file,head,rows):
    with (out/(file+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        w.writerows(rows)
norm=lambda x:np.linalg.norm(x,axis=0)
def iterate(A,X,n=500):
    for _ in range(n):
        X=np.tanh(A@X)
    return X

def stable(A,x):
    if norm(x)<.001 or norm(np.tanh(A@x)-x)>1e-7:return 9.
    return max(abs(la.eigvals((1-x*x)[:,None]*A)))
def cos(x,y):return abs(x@y)/norm(x)/norm(y)
def parts(x,y):
    y=y*np.sign(x@y or 1)
    mask=(abs(x)>.2)&(abs(y)>.2)
    return sum(mask&(x*y>0)),sum(mask&(x*y<0))
N=200
u=np.repeat([1.,-4.],[160,40])/np.sqrt(N)
def matrix(seed):
    X=np.random.default_rng(seed).normal(size=(N,N))
    return (X-X.mean())/X.std()*.75/np.sqrt(N)
if __name__=='__main__':
    rows=[]
    found=False
    for seed in range(100):
        X=matrix(seed)
        for m in [0,.2,.4,.6,.8,1.2]:
            W=X+m*u
            z,V=la.eig(W)
            i=z.real.argmax()
            rows.append([seed,m,z[i].real,abs(z[i].imag),sum(z.real>1),max(abs(z))])
            if not found and z[i].real>1.08 and z[i].imag==0:
                v=V[:,i].real
                if v.sum()<0:v=-v
                x=iterate(W,v)
                if stable(W,x)<1:
                    print('found',seed,m,z[i],stable(W,x),cos(v,x),flush=True)
                    np.savez(out/'example.npz',v=v,W=W,x=x,seed=seed,m=m)
                    found=True
    save('scan','seed mu real abs_imag count_real_gt1 radius',rows)
    for m in [0,.2,.4,.6,.8,1.2]:
        print(m,sum(a[2]>1 for a in rows if a[1]==m))
