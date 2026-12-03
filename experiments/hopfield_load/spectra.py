"""Spectral details for bank 1, pattern 1, cue 1. Run beside run.py."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image
from run import banks, solve, G, N, P, np, OUT

teal, rust, gray, ink = '#267674','#b25637','#94a6ad','#173946'
plt.rcParams.update({'font.size':12,'text.color':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':gray})
folder=OUT/'spectra'
folder.mkdir(exist_ok=True)
bank=json.loads((OUT/'results.js').read_text().split('=',1)[1].strip().rstrip(';'))['iid'][0]
X,_,masks=banks(0)
frames=[]
for p,row in enumerate(bank['rows'],1):
    x=X[:p]
    W=G*x.T.dot(x)/N
    lam,V=np.linalg.eigh(W)
    lam,V=lam[::-1][:p],V[:,::-1][:,:p]
    assert np.allclose(lam,row['eig']) and np.all(np.diff(lam)<-1e-7)
    weights=x.dot(V)**2/N
    assert np.allclose(weights.sum(axis=1),1)
    r=solve(x,masks,return_state=True)[0]
    y=np.tanh(W.dot(r))
    assert max(abs(y-r))<1e-6 and max(abs(r-np.array(row['final'][0])/1000))<.001001
    d=1-y*y
    rates=np.linalg.eigvalsh(G*(x*d).dot(x.T)/N)[::-1]-1
    J=d[:,None]*W-np.eye(N)
    full=np.linalg.eigvals(J)
    assert max(abs(full.imag))<1e-8
    assert np.allclose(np.sort(full.real)[::-1],np.r_[rates,[-1]*(N-p)])
    assert rates[0]<0
    wrong=sum(x[0]*r<=0)
    fig=plt.figure(figsize=(13,5.35),dpi=115)
    fig.text(.05,.93,f"Stored   {p:2} / 16         Growing directions   {row['k']:2}         Recalled   {row['recalled']:2}",size=16)
    fig.text(.965,.93,f"Pattern 1, cue 1    ·    {wrong} pixel errors",ha='right',color=rust,size=15)
    for j,(values,th,lims,name,foot) in enumerate([
        (lam,1,(-.1,3),'A    Connectivity  W',f'{N-p} more at 0   ·   largest  {lam[0]:.3f}'),
        (rates,0,(-1.05,.12),'B    Final state  τJ',f'{N-p} more at −1   ·   largest  {rates[0]:.3f}')]):
        left=.06+j*.323
        ax=fig.add_axes([left,.25,.247,.50])
        ax.axhline(th,color=rust,lw=1.6)
        ax.scatter(range(1,p+1),values,c=[teal if j or z>1 else gray for z in values],s=48,zorder=4)
        ax.set(xlim=(0,17),ylim=lims,xticks=[1,4,8,12,16],xlabel='Rank (descending)',ylabel='Eigenvalue')
        ax.grid(axis='y',alpha=.18)
        fig.text(left,.808,name,size=15)
        fig.text(left,.055,foot,size=12)
    ax=fig.add_axes([.694,.25,.231,.50])
    mat=np.full((16,16),np.nan)
    mat[:p,:p]=weights
    cmap=LinearSegmentedColormap.from_list('weight',['#eff5f4','#196263'])
    image=ax.imshow(mat,cmap=cmap,vmin=0,vmax=1,aspect='auto',extent=(.5,16.5,16.5,.5))
    ax.set(xticks=[1,4,8,12,16],yticks=[1,4,8,12,16],xlabel='W rank (as in A)',ylabel='Stored pattern')
    fig.colorbar(image,cax=fig.add_axes([.942,.25,.012,.50]),ticks=[0,.5,1])
    fig.text(.694,.808,'C    Pattern share per mode',size=15)
    fig.text(.694,.055,'Each populated row sums to 1',size=12)
    fig.savefig(folder/f'{p}.png')
    plt.close(fig)
    with Image.open(folder/f'{p}.png') as im:
        frames.append(im.convert('RGB').quantize(colors=192))
frames[0].save(OUT/'spectra.gif',save_all=True,append_images=frames[1:],
               duration=[1750 if k in (5,8,16) else 900 for k in range(1,17)],loop=0)
