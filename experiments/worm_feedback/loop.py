"""Feed the motor output of a causal network into a salt navigation loop."""
from scipy.sparse import csr_matrix
from scan import out,save,np
data=np.load(out/'net.npz')
local=np.load(out.parent/'worm_dynamics/aser.npz')
salt=np.loadtxt(out.parent/'worm_modes/salt.csv',delimiter=',',skiprows=1)
base,on=[salt[(salt[:,0]>=i)&(salt[:,0]<i+6),1:].mean(0) for i in [-6,0]]
steps=900
N=1000
rng=np.random.default_rng(938)
heading=rng.uniform(-np.pi,np.pi,N)
turn=rng.random((steps,N))
angle=rng.uniform(-np.pi,np.pi,(steps,N))
wander=rng.normal(0,.08,(steps,N))
# Exact finite-horizon impulse response. No state truncation.
def response(label):
    if label=='ERA':
        A=np.linalg.matrix_power(local['A'],4)
        x=local['B'][:,0]
        m=local['C']
    else:
        A=data[label]
        x=A[:,int(data['source'])]
        m=np.eye(len(A))[data['motor']]
    sequence=[]
    for _ in range(steps):
        sequence.append(m@x)
        x=A@x
    return np.array(sequence)

F=csr_matrix(data['origin_all']/.68)
v=np.genfromtxt(out.parent/'worm_loop/vectors.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
initial={'nonlinear_A':v['endpoint1'],'nonlinear_B':v['endpoint2']}
a=int(data['source'])
ids=data['motor']
def update(x,u):
    x[a]+=u
    return np.tanh(F@x)

def simulate(target,h,replay=None,label=''):
    if label in initial:
        x0=initial[label][:,None]
        x=np.repeat(x0,N,axis=1)
        dc=x0.copy()
        for _ in range(200):
            dc=update(dc,.1)
        scale=(dc[ids]-x0[ids]).mean()
        assert scale>0
    pos=np.zeros(N)
    heading_now=heading.copy()
    recent=np.full(N,50.)
    U=np.empty((steps,N))
    events=np.empty((steps,N),bool)
    track=[]
    for i in range(steps):
        pos+=.2*np.cos(heading_now)
        c=50+.2*pos
        U[i]=np.clip((recent-c)/.08,0,1)
        recent+=(1-np.exp(-.5))*(c-recent)
        if label in initial:
            x=update(x,.1*U[i])
            drive=np.clip((x[ids]-x0[ids]).mean(0)/scale,0,1)
        else:
            drive=np.clip(h[i::-1].copy()@U[:i+1],0,1)
        side=(c>target).astype(int)
        rate=base[side]+drive*(on[side]-base[side])
        events[i]=turn[i]<-np.expm1(-rate) if replay is None else replay[i]
        heading_now+=wander[i]+events[i]*angle[i]
        track.append([i+1,c[0],U[i,0],drive[0],int(events[i,0]),abs(c-target).mean()])
    return abs(c-target),events,track

runs=[]
paths=[]
imp=[]
filters={'direct':np.eye(1,steps)[0],'off':np.zeros(steps)}
for label in ['origin','A','B']:
    scale=response(label+'_all').mean(1).sum()
    for key in ['all','fast','slow']:
        name=label+'_'+key
        k=response(name)
        filters[name]=k.mean(1)/scale
        if key=='slow':
            filters[name+'_matched']=k.mean(1)/k.mean(1).sum()
        imp.extend([[name,i+1,*v] for i,v in enumerate(k)])
k=response('ERA')
filters['ERA']=k.mean(1)/k.mean(1).sum()
imp.extend([['ERA',i+1,*v] for i,v in enumerate(k)])
for target in [45,55]:
    ref=None
    for label in ['origin_all','replay']+[s for s in filters if s!='origin_all']+list(initial):
        h=filters.get(label,filters['origin_all'])
        err,e,path=simulate(target,h,np.roll(events,1,axis=1) if label=='replay' else None,label)
        if ref is None:
            ref=err
            events=e
        if label=='replay':
            assert np.array_equal(e.sum(1),events.sum(1))
        runs.append([target,label,h.sum(),e.sum()/N,err.mean(),np.mean(err<1),np.std(err-ref,ddof=1)/np.sqrt(N)])
        paths.extend([[target,label,*r] for r in path[::5]])
save('navigation','target model gain turns error within1 paired_se',runs)
save('trace','target model sec c1 aser1 motor1 event1 mean_error',paths)
save('transfer','model sec AVAR RMDDL RMDDR',imp)
