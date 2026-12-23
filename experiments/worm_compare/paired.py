from ei import *
rng=np.random.default_rng(836)
rows=[]
for seed in range(100):
    W=matrix(seed)+.4*u
    for key,A in [('EI',W),('row',rng.permuted(W,axis=1)),('total',W*.75/np.sqrt(N)/W.std())]:
        z,V=la.eig(A)
        i=z.real.argmax()
        rho=9.
        sim=0.
        if z[i].real>1 and z[i].imag==0:
            x=iterate(A,V[:,i].real,800)
            rho=stable(A,x)
            if rho<1:sim=cos(x,V[:,i].real)
        rows.append([seed,key,z[i].real,z[i].imag,int(rho<1),sim])
save('paired','seed model real imag stable cosine',rows)
for key in ['EI','row','total']:
    sub=[r for r in rows if r[1]==key]
    print(key,sum(r[2]>1 for r in sub),sum(r[2]>1 and r[3]==0 for r in sub),sum(r[4] for r in sub))
