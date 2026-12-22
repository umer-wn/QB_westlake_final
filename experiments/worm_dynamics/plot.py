"""Make the figure and verify stored state space matrices."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import ndtr
from era import simulate

here=Path(__file__).resolve().parent
def read(name):
    return np.genfromtxt(here/(name+'.csv'),delimiter=',',names=True,dtype=None,encoding='utf8')

M=np.load(here/'aser.npz')
A,B,C=M['A'],M['B'],M['C']
curves=read('curves')
ref=curves['reference'].reshape(3,-1).T
pred=simulate(A,B,C,len(ref))[:,:,0]
assert np.allclose(pred,curves['prediction'].reshape(3,-1).T)
assert np.allclose(np.sort(abs(np.linalg.eigvals(A))),np.sort(read('modes')['modulus']))
assert np.max(abs(np.linalg.eigvals(A)))<1
assert np.allclose(curves['fast']+curves['slow'],curves['prediction'])
t=curves['seconds'][:len(ref)]
with (here/'readout.csv').open('w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow('seconds source channels distance accuracy_sigma010'.split())
    for label,data in [('kernel',ref),('model',pred)]:
        for name,subset in [('AVAR',[0]),('RMD',[1,2]),('all',[0,1,2])]:
            dist=np.linalg.norm(data[:,subset],axis=1)
            w.writerows(zip(t,[label]*len(t),[name]*len(t),dist,ndtr(dist/.02)))

blue,orange,green,grey,ink='#386d94','#ba6346','#328575','#7e8a96','#24384a'
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#c0cbd4',
                     'axes.titleweight':'bold','axes.titlepad':12,'font.size':10.5,'text.color':ink,
                     'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'legend.fontsize':9,
                     'legend.frameon':False})
fig,axes=plt.subplots(2,3,figsize=(15,8),layout='constrained')
a,b,c,d,e,f=axes.flat
g=read('global_fit')
g=g[(g['scaling']=='balanced')&(g['train_end']==20)]
a.plot(g['rank'],g['train_error'],'o-',color=grey,label='Fit  /  1–20 s')
a.plot(g['rank'],g['tail_error'],'o-',color=blue,label='Forecast  /  21–30 s')
a.axhline(g['hold_last'][0],color=orange,ls='--',label='Hold last sample')
a.set(title='A    Whole network',xlabel='State dimension',ylabel='Relative error   /   lower is better',ylim=(0,1.18))
a.legend(loc='lower left')
modes=read('modes')
angle=np.linspace(0,2*np.pi,500)
b.plot(np.cos(angle),np.sin(angle),color=grey,lw=1)
b.axhline(0,color=grey,lw=.6)
for lo,hi,col,label in [(0,1,blue,'0.35 s'),(1,3,green,'1.91 s'),(3,10,orange,'6.46–7.10 s')]:
    sub=modes[(modes['tau']>=lo)&(modes['tau']<hi)]
    b.scatter(sub['real'],sub['imag'],color=col,s=44,label=label)
b.set(title='B    ASER model  /  7 eigenvalues',xlabel='Real',ylabel='Imaginary',xlim=(0,1.07),ylim=(-.39,.39),aspect='equal')
b.legend(loc='upper left')
for k,name in enumerate(M['names']):
    c.plot(t,pred[:,k],color=[blue,green,orange][k],label=name,lw=2)
    c.scatter(t[::5],ref[::5,k],s=11,color=ink,zorder=4)
c.axvspan(20.75,30,color=grey,alpha=.13)
c.set(title='C    Pulse response',xlabel='Time from onset (s)',ylabel='Response (model units)',xlim=(1,30))
c.text(22,.11,'Forecast',fontsize=9)
c.scatter([],[],color=ink,s=10,label='Kernel')
c.legend(loc='upper right')
for k,name in enumerate(M['names']):
    ix=t>=21
    d.plot(t[ix],pred[ix,k],color=[blue,green,orange][k],lw=2,label=name)
    d.scatter(t[ix][::3],ref[ix,k][::3],edgecolors=[blue,green,orange][k],facecolors='white',s=20,zorder=4)
d.axhline(0,color=grey,lw=.6)
d.set(title='D    Forecast  /  circles show kernel',xlabel='Time from onset (s)',ylabel='Response (model units)')
d.legend(loc='upper right')
h=read('history')
for key,col,label in [('full',blue,'All 7 modes'),('remove_slow',orange,'Without slow modes'),('kernel',ink,'Kernel')]:
    rows=h[h['model']==key]
    if key=='kernel':
        e.scatter(rows['delay'][::6],100*rows['sigma010'][::6],s=13,color=col,label=label,zorder=4)
    else:
        e.plot(rows['delay'],100*rows['sigma010'],color=col,label=label,lw=2)
e.set(title='E    Detect a previous pulse',xlabel='Delay (s)',ylabel='Ideal accuracy (%)   /   σ = 0.01',ylim=(47,103),xlim=(1,30))
e.legend()
s=read('sensitivity')
s=s[(s['dt']==.25)&(s['train_end']==20.75)&(s['delay']==10)&(s['rank']>=7)]
f.bar(np.arange(len(s)),100*s['fast_full_ratio'],color=[blue,blue,blue,orange],width=.6)
for i,x in enumerate(100*s['fast_full_ratio']):
    f.text(i,x+3,f'{x:.1f}%',ha='center')
f.axhline(100,ls='--',color=grey,lw=1)
f.set(title='F    Effect depends on model size',xlabel='Stable model dimension',ylabel='Distance left after removal (%)  /  10 s',
      xticks=np.arange(len(s)),xticklabels=s['rank'],ylim=(0,165))
fig.savefig(here/'dynamics.png',dpi=185)
