"""Closed loop behavioural hypothesis. No target direction is supplied."""
from pathlib import Path
import numpy as np
import csv
out=Path(__file__).resolve().parent
salt=np.loadtxt(out.parent/'worm_modes/salt.csv',delimiter=',',skiprows=1)
pre,on=[salt[(salt[:,0]>=i)&(salt[:,0]<i+6),1:].mean(0) for i in [-6,0]]
print('rates',pre,on)
dt=.5
N=1000
steps=1800
rng=np.random.default_rng(8102)
theta0=rng.uniform(-np.pi,np.pi,N)
turn_draw=rng.random((steps,N))
angles=rng.uniform(-np.pi,np.pi,(steps,N))
drift=rng.normal(0,.08*np.sqrt(dt),(steps,N))

def run(target,kind,events=None):
    x=np.zeros(N)
    y=x.copy()
    m=x+50.
    theta=theta0.copy()
    event=np.zeros((steps,N),bool)
    tracks=[]
    count=np.zeros(2)
    exposure=np.zeros(2)
    for i in range(steps):
        c=50+.2*x
        old=abs(c-target)
        x+=.2*dt*np.cos(theta)
        y+=.2*dt*np.sin(theta)
        c=50+.2*x
        # recent concentration above current -> falling salt
        drive=np.clip((m-c)/.08,0,1)
        m+=(1-np.exp(-dt/2))*(c-m)
        side=(c>target).astype(int)
        if kind=='reverse':
            side=1-side
        if kind=='no_history':
            drive*=0
        rate=pre[side]+drive*(on[side]-pre[side])
        fired=turn_draw[i]<-np.expm1(-dt*rate) if events is None else events[i]
        event[i]=fired
        away=abs(c-target)>old
        for j,mask in enumerate([~away,away]):
            count[j]+=sum_count(fired&mask)
            exposure[j]+=sum_count(mask)*dt
        theta+=drift[i]+angles[i]*fired
        tracks.append([x[0],y[0],c[0],drive[0],fired[0],abs(c-target).mean()])
    tr=np.array(tracks)
    return event,tr,[target,kind,event.sum()/N,*(count/exposure),np.mean(abs(c-target)),np.mean(abs(c-target)<1),
                     np.mean(c),np.std(c)/np.sqrt(N)]

sum_count=np.count_nonzero
results=[]
samples=[]
for target in (45,55):
    e,tr,res=run(target,'feedback')
    for label in ['feedback','replay','no_history','reverse']:
        if label!='feedback':
            evt,tr,res=run(target,label,np.roll(e,1,axis=1) if label=='replay' else None)
            if label=='replay':
                assert np.array_equal(evt.sum(1),e.sum(1))
        results.append(res)
        samples.extend([target,label,(i+1)*dt,*v] for i,v in enumerate(tr))
for file,head,rows in [('behavior','target model turns toward_rate away_rate mean_abs_error within_1mM mean_salt sem_salt',results),
                       ('paths','target model seconds x y salt drive turn ensemble_error',samples)]:
    with (out/(file+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        w.writerows(rows)
print(np.array([r[2:] for r in results]).round(4))
