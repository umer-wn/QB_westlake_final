"""Rebuild teaching figures, not digitized article data, for the HTML progress deck."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

out=Path(__file__).resolve().parent
rng=np.random.default_rng(20261219)
teal,rust,ink='#267674','#ac5338','#173946'
plt.rcParams.update({'font.size':13,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#99adb1'})
def save(name):
    plt.tight_layout(pad=1.5)
    plt.savefig(out/(name+'.png'),dpi=170)
    plt.close()

n=256
vals=[]
for _ in range(16):
    a=rng.normal(size=(n,n))
    vals.extend(np.linalg.eigvalsh((a+a.T)/np.sqrt(2*n)))
fig,ax=plt.subplots(figsize=(7,4))
ax.hist(vals,bins=45,density=True,color='#98c1bd',label='16 samples')
x=np.linspace(-2,2,500)
ax.plot(x,np.sqrt(4-x*x)/(2*np.pi),c=ink,lw=2,label='Limiting density')
ax.set(xlabel='Real eigenvalue',ylabel='Probability density',ylim=(0,.46))
ax.legend(loc='upper center',frameon=False,ncol=2)
save('wigner')

z=np.linalg.eigvals(rng.normal(size=(n,n))/np.sqrt(n))
fig,axes=plt.subplots(1,2,figsize=(8,4.1))
for ax,g in zip(axes,[.8,1.4]):
    points=g*z
    ax.add_patch(Circle((0,0),g,fill=False,ec='#96b1b4'))
    ax.scatter(points.real,points.imag,s=10,c=np.where(points.real>1,rust,teal))
    ax.axvline(1,c=rust,lw=1.5)
    ax.set(xlim=(-1.7,1.7),ylim=(-1.7,1.7),aspect='equal',xlabel='Re λ',title=f'g = {g}')
axes[0].set_ylabel('Im λ')
save('gain')

fig,axes=plt.subplots(1,2,figsize=(8,4))
for j,ax in enumerate(axes):
    ax.add_patch(Circle((0,0),1,fill=True,fc='#deeeea',ec=teal))
    ax.text(0,0,'random\nbulk',ha='center',va='center',color=teal)
    if j:
        ax.scatter([1.38,1.68,1.98],[0]*3,c=rust,s=45)
        ax.text(1.57,.38,'separated\npart',ha='center',color=rust,fontsize=12)
    ax.set(xlim=(-1.3,2.35),ylim=(-1.35,1.35),aspect='equal',xticks=[],yticks=[],
           title=['Chaos phase','Memory phase'][j],xlabel='Re λ')
axes[0].set_ylabel('Im λ')
save('phases')

data=json.loads((out.parents[1]/'experiments/hopfield_load/results.js').read_text().split('=',1)[1].strip().rstrip(';'))
fig,axes=plt.subplots(1,2,figsize=(8,4.3))
p=np.arange(1,17)
for ax,key in zip(axes,['iid','orth']):
    ax.plot(p,p,c='#acb8ba',lw=1.5)
    for measure,c,style in [('k',teal,'-'),('recalled',rust,'--')]:
        a=np.array([[r[measure] for r in b['rows']] for b in data[key]])
        ax.fill_between(p,a.min(0),a.max(0),color=c,alpha=.12)
        ax.plot(p,a.mean(0),style,c=c,lw=2.8)
    ax.set(xlabel='Patterns stored',title='Independent' if key=='iid' else 'Orthogonal',ylim=(-.4,16.6),
           xticks=[1,4,8,12,16],yticks=[0,4,8,12,16])
axes[0].set_ylabel('Count')
save('replicates')

# Published panels are separate from these simulations. To re-extract them from
# https://arxiv.org/pdf/1909.04358 (v3, page 6), use Poppler in this directory:
# pdftoppm -f 6 -l 6 -singlefile -r 336 -x 252 -y 1712 -W 2380 -H 752 -png paper.pdf fig4
# pdftoppm -f 6 -l 6 -singlefile -r 420 -x 315 -y 2140 -W 1235 -H 940 -png paper.pdf fig4a
