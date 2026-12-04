"""Individual Wigner spectra and paired E/I controls. Run with NumPy + Matplotlib."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parents[1]/'experiments'/'spectrum_animations'))
from mean_scan import spectra

teal, rust='#236e72','#aa522e'
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
fig, axes=plt.subplots(3,2,figsize=(8.4,4.9),sharex=True,layout='constrained')
t=np.linspace(-2,2,401)
for i,(ax,b) in enumerate(axes):
    z=np.random.default_rng(20261220+i).normal(size=(64,64))
    e=np.linalg.eigvalsh((z+z.T)/np.sqrt(128))
    assert max(abs(e))<2.35
    print(i+1,e.min(),e.max())
    ax.scatter(e,np.zeros(64),s=9,color=teal)
    for q in [-2,2]:ax.axvline(q,color=rust,ls=':',lw=1)
    ax.set(yticks=[0],ylabel=f'W{i+1}   Im λ',ylim=(-.5,.5),xlim=(-2.4,2.4))
    ax.text(.06,.82,f'min {min(e):.3f}     max {max(e):.3f}',transform=ax.transAxes)
    b.hist(e,bins=np.linspace(-2.4,2.4,21),density=True,color='#9ac1bc')
    b.plot(t,np.sqrt(4-t*t)/(2*np.pi),color=rust)
    b.set(ylim=(0,.6),yticks=[0,.3,.6])
axes[0,0].set_title('64 eigenvalues per matrix')
axes[0,1].set_title('Density and limiting curve')
for ax in axes[-1]:ax.set_xlabel('Re λ')
fig.savefig(out/'individual.png',dpi=180)
plt.close(fig)

fig,axes=plt.subplots(1,3,figsize=(11,3.6),layout='constrained')
raw,row=spectra(48,.08,.2)
for ax,z,title in zip(axes,[spectra(48,.08,0)[0],raw,row],
                      ['A   Zero column means','B   Balanced E/I means','C   E/I + zero row sums']):
    ax.add_patch(plt.Circle((0,0),1,fill=False,color=teal))
    ax.axvline(1,color=rust,ls='--')
    ax.scatter(z.real,z.imag,s=11,color=teal)
    if z is raw:
        far=z[np.isclose(abs(z),max(abs(z)))]
        assert len(far)==2 and max(z.real)<1
        ax.scatter(far.real,far.imag,s=38,color=rust)
    ax.set(xlim=(-2.5,2.5),ylim=(-2.5,2.5),aspect='equal',xlabel='Re λ',title=title)
axes[0].set_ylabel('Im λ')
fig.savefig(out/'balance.png',dpi=180)
