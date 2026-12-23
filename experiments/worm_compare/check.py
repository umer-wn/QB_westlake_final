from ei import *
data=np.load(out.parent/'worm_feedback/net.npz')
F=data['origin_all']/.68
names=data['names']
v=np.genfromtxt(out.parent/'worm_loop/vectors.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
rng=np.random.default_rng(185)
rows=[]
for state,base,g in [('origin',np.zeros(178),.68),('A',v['endpoint1'],1.),('B',v['endpoint2'],1.)]:
 J=data[state+'_all']
 h=1e-5
 M=(np.tanh(g*F@(base[:,None]+h*np.eye(178)))-np.tanh(g*F@(base[:,None]-h*np.eye(178))))/(2*h)
 print(state,np.max(abs(M-J)))
 z,R=la.eig(J)
 for key in ['slow','fast']:
    delta=J-data[state+'_'+key]
    for i in np.where(norm(delta@R)>1e-6)[0]:
        x=R[:,i].real
        idx=np.argsort(-abs(x))[:5]
        x*=np.sign(x[idx[0]])
        print(state,key,round(z[i].real,4),names[idx])
        rows.append([state,key,z[i].real,*names[idx],*x])
save('directions','state speed root top1 top2 top3 top4 top5 '+' '.join(names),rows)
X=rng.normal(size=(178,60))
X/=norm(X)
results=[]
for kind in ['original','column','row']:
 for trial in range(1 if kind=='original' else 50):
    A=F.copy()
    if kind!='original':
        for w in (A.T if kind=='column' else A):
            w[w!=0]=rng.permutation(w[w!=0])
    Y=iterate(csr_matrix(A),X,500)
    centers=[]
    for y in Y.T:
        if norm(y)<1e-4 or any(min(norm(x-y),norm(x+y))<1e-4 for x in centers):continue
        if stable(A,y)<1:centers.append(y)
    results.append([kind,trial,len(centers)])
 print(kind,np.unique([r[2] for r in results if r[0]==kind],return_counts=True))
save('control','shuffle trial pairs',results)
d=np.load('example.npz')
rows=[]
noise=rng.normal(size=(200,100))
noise/=norm(noise)
for g in [.75,.8,.85,1,1.1,1.2,1.3,1.4,1.5]:
    A=g*d['W']
    x=iterate(A,d['v'],1500)
    rho=max(abs(la.eigvals((1-x*x)[:,None]*A)))
    Y=iterate(A,x[:,None]+.1*norm(x)*noise,600)
    rows.append([g,norm(x),rho,cos(x,d['v']) if norm(x)>.01 else '',sum(norm(Y-x[:,None])<1e-6) if norm(x)>.01 else ''])
save('gain','g norm radius cosine returns',rows)
