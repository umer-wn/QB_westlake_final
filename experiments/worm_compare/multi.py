from ei import *
rng=np.random.default_rng(53)
for n in [30,20]:
 for seed in range(4000):
    U=np.repeat([1.,-4.],[4*n//5,n//5])/np.sqrt(n)
    X=rng.normal(size=(n,n))
    X=(X-X.mean())/X.std()*.75/np.sqrt(n)
    W=X+.2*U
    z,V=la.eig(W)
    for g in [1.35,1.65,2.2,3.]:
        A=g*W
        if max(z.real)*g<=1:continue
        Y=iterate(A,rng.normal(size=(n,12)),350)
        good=np.flatnonzero((norm(Y)>.1)&(norm(Y-np.tanh(A@Y))<1e-7))
        if len(good)<2:continue
        x=Y[:,good[0]]
        for k in good[1:]:
            y=Y[:,k]
            if cos(x,y)<.995 and min(parts(x,y))>1 and max(stable(A,x),stable(A,y))<1:
                if x@y<0:y=-y
                print(n,seed,g,max(z.real),cos(x,y),parts(x,y),stable(A,x),stable(A,y))
                np.savez(out/'multi.npz',W=W,x=x,y=y,g=g)
                quit()
