"""Run after probe.py with the same data directory."""
import csv
from pathlib import Path
import sys
import h5py
import numpy as np
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'worm_trace'))
from analyze import load, TIMES
data=Path(sys.argv[1])
names,F,valid,H=load(data)
targets=['AVAR','RMDDL','RMDDR']
idx=[list(names).index(n) for n in targets]
Y=H[:,idx,list(names).index('ASER')]
# A 30 s constant drive is the sum of 30 adjacent one-second pulses.
step=sum(np.pad(Y,((4*i,0),(0,0)))[:len(Y)] for i in range(30))
# Same second pulse, with vs without prior pulse at t=0.
test=np.pad(Y,((20,0),(0,0)))[:len(Y)]
paired=Y+test
assert np.allclose(paired-Y,test)
assert np.allclose(step[:5],Y[:5])
with (here/'traces.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('cell seconds pulse_0.5 pulse_1 pulse_2 sustained second_only both'.split())
    for i,name in enumerate(targets):
        w.writerows(zip([name]*len(Y),TIMES,.5*Y[:,i],Y[:,i],2*Y[:,i],step[:,i],test[:,i],paired[:,i]))
    print(Y.max(0),TIMES[Y.argmax(0)],Y[20],Y[20]/Y.max(0),step[-1],step.max(0))
with h5py.File(data/'funatlas.h5') as h, (here/'observed.csv').open('w') as f:
    ids=h['neuron_ids'][:].astype(str)
    j=list(ids).index('ASER')
    wt=h['wt']
    w=csv.writer(f,lineterminator='\n')
    w.writerow('target n positive mean q significant usable_significant_kernel'.split())
    raw={}
    for i,name in enumerate(ids):
        if i==j: continue
        a=wt['dFF_all'][i,j]
        a=a[np.isfinite(a)]
        if len(a)==0: continue
        mean,q=wt['dFF'][i,j],wt['q'][i,j]
        assert np.isclose(mean,a.mean())
        usable=name in names and np.any(H[:,list(names).index(name),list(names).index('ASER')])
        raw[name]=a
        w.writerow([name,len(a),int(sum(a>0)),mean,q,q<.05,bool(usable)])
    print(len(raw))
blue,red,green,grey='#386d94','#b96742','#30877a','#88939d'
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#c0cbd4',
                     'axes.titleweight':'bold','axes.titlepad':13,'font.size':11,'text.color':'#203646'})
fig,axes=plt.subplots(2,3,figsize=(15,8.1),layout='constrained')
a,b,c,d,e,f=axes.flat
mass=np.genfromtxt(here/'groups.csv',delimiter=',',skip_header=1,usecols=(3,4,5))
keep=[0,3]
for i,(label,color) in enumerate(zip(['Observed','Row shuffle','Column shuffle'],[blue,grey,'#bbc9cc'])):
    a.bar(np.arange(2)+.25*(i-1),100*mass[keep,i],width=.23,label=label,color=color)
a.set(xticks=[0,1],xticklabels=['1   Pharynx','2   Amphid'],ylabel='Squared loading (%)',title='A    Where is the mode?',ylim=(0,95))
a.legend(frameon=False,fontsize=9)
checks=np.genfromtxt(here/'retention.csv',delimiter=',',skip_header=1,usecols=(2,3,5,6))
for ax,idx,title in [(b,1,'B    Same direction'),(c,0,'C    After 10 seconds')]:
    for i,(label,color) in enumerate(zip(['Mode input','Shuffled input'],[blue,grey])):
        ax.bar(np.arange(2)+.34*(i-.5),100*checks[:2,idx+2*i],width=.33,color=color,label=label)
    ax.set(title=title,ylabel='Share of response energy (%)',xticks=[0,1],xticklabels=['Mode 1','Mode 2'])
    ax.legend(frameon=False,fontsize=9)
    ax.set_ylim(0,ax.get_ylim()[1]*1.25)
d.axhline(0,color=grey,lw=.8)
for i,(name,color) in enumerate(zip(targets,[blue,red,green])):
    x=raw[name]
    d.scatter(i+np.linspace(-.13,.13,len(x)),x,color=color,alpha=.78)
    d.hlines(x.mean(),i-.23,i+.23,color=color,lw=2)
    e.plot(TIMES,Y[:,i],color=color,lw=2,label=name)
    f.plot(TIMES,step[:,i],color=color,lw=2,label=name)
d.set(title='D    ASER stimulation  /  observed',ylabel='Mean ΔF/F over 30 s',xticks=range(3),xticklabels=targets)
e.axvspan(0,1,color=grey,alpha=.18)
for ax,title in [(e,'E    1 s pulse  /  predicted'),(f,'F    30 s step  /  predicted')]:
    ax.set(title=title,xlabel='Time (s)',ylabel='Response (model units)',xlim=(0,30))
    ax.legend(frameon=False,fontsize=9)
fig.savefig(here/'probe.png',dpi=180)
