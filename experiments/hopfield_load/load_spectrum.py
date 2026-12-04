"""Plot all 16 loads from the first paired bank shown on slide 13."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
banks = json.loads((out/'results.js').read_text().split('=',1)[1].strip().rstrip(';'))
ink, teal, rust = '#254551','#226d79','#ae5838'
plt.rcParams.update({'font.size':13,'text.color':ink,'axes.labelcolor':ink,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a9bbbd'})
fig,axes=plt.subplots(1,2,figsize=(12,5.2),sharey=True)
fig.subplots_adjust(left=.07,right=.98,bottom=.22,top=.84,wspace=.12)
for ax,key,title in zip(axes,['iid','orth'],['Independent patterns','Orthogonal patterns']):
    rows=banks[key][0]['rows']
    ax.set(xlim=(.5,16.5),ylim=(0,2.8),xticks=[1,4,8,12,16],xlabel='Patterns stored   P')
    ax.set_title(title,loc='left',pad=14,color=ink)
    ax.axhline(1,color=rust,lw=1.6,ls='--')
    ax.grid(axis='x',alpha=.16)
    for p,row in enumerate(rows,1):
        v=np.array(row['eig'])
        assert len(v)==p and sum(v>1)==row['k'] and 0<v.min()<=v.max()<2.8
        if key=='iid':
            ax.scatter([p]*p,v,s=22,c=np.where(v>1,teal,rust),zorder=3)
        else:
            assert np.allclose(v,1.5)
            ax.scatter(p,1.5,s=26,c=teal,zorder=3)
            if p in [1,4,8,12,16]:
                ax.text(p,1.64,f'×{p}',ha='center',fontsize=11)
        if key=='iid' and p in [5,8,11,16]:
            print(p,v.min(),v.max(),row['k'],row['recalled'])
    if key=='iid':
        for j in range(16):
            ax.plot(range(j+1,17),[r['eig'][j] for r in rows[j:]],color='#becfd1',lw=1)
    else:
        ax.plot([1,16],[1.5,1.5],color='#becfd1')
        ax.text(1,2.4,'All P eigenvalues coincide at 1.5',fontsize=13)
axes[0].set_ylabel('Eigenvalue of W')
fig.text(.07,.045,'Bank 1   ·   128 − P zero eigenvalues omitted   ·   Lines join equal ranks   ·   Dashed threshold at λ = 1',fontsize=12)
fig.savefig(out/'load-spectrum.png',dpi=175)
