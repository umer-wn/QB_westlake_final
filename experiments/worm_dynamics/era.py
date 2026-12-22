"""Block Hankel realization of a sequence of pulse responses."""
import numpy as np
import scipy.linalg as la
from scipy.sparse import csr_matrix, vstack, hstack


def factors(Y, blocks, rank, seed=17, exact=False):
    """Only the first 2*blocks samples are read. H0(i,j) = Y[i+j]."""
    T = [csr_matrix(y) for y in Y[:2*blocks]]
    H = vstack([hstack(T[i:i+blocks]) for i in range(blocks+1)],format='csr')
    p=Y.shape[1]
    H0,H1=H[:-p],H[p:]
    if exact:
        U,s,Vt=la.svd(H0.toarray(),full_matrices=False)
    else:
        rng=np.random.default_rng(seed)
        Q=rng.normal(size=(H0.shape[1],rank+24))
        for _ in range(4):
            Q=la.qr(H0@Q,mode='economic')[0]
            Q=la.qr(H0.T@Q,mode='economic')[0]
        Q=la.qr(H0@Q,mode='economic')[0]
        U,s,Vt=la.svd((H0.T@Q).T,full_matrices=False)
        U=Q@U
    d=np.sqrt(s[:rank])
    L,R=U[:,:rank],Vt[:rank]
    A=(L/d).T@(H1@(R.T/d))
    B=d[:,None]*R[:,:Y.shape[2]]
    C=L[:p]*d
    return A,B,C,s[:rank]


def truncate(f,r):
    A,B,C,s=f
    return A[:r,:r],B[:r],C[:,:r]


def simulate(A,B,C,steps):
    x=B
    seq=[]
    for _ in range(steps):
        seq.append(C@x)
        x=A@x
    return np.array(seq)


def decompose(A,B,C,dt):
    z,V=la.eig(A)
    D=la.solve(V,B)
    E=C@V
    order=np.argsort(-abs(z))
    z,D,E=z[order],D[order],E[:,order]
    tau=-dt/np.log(np.maximum(abs(z),1e-300))
    return z,tau,D,E


def error(y,est):
    return np.linalg.norm(y-est)/np.linalg.norm(y)


def balance(Y,n):
    """Rescale input/output coordinates independently using training data only."""
    T=Y[:n]
    a=np.sqrt((T*T).sum((0,1)))
    a[a==0]=1
    b=np.sqrt(((T/a)**2).sum((0,2)))
    b[b==0]=1
    return Y/a/b[:,None],a,b
