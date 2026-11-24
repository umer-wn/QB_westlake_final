"""Pedagogical calculations, not reproductions of DSPIN/Bonsai software.
Run: python experiments/overview/run.py. Dependencies: numpy scipy matplotlib.
"""
from pathlib import Path
import itertools, json
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.spatial.distance import jensenshannon, pdist, squareform
from scipy.linalg import eigvals, expm, svdvals
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
FIG=ROOT/'figures'; FIG.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'svg.fonttype':'path','mathtext.fontset':'cm',
 'axes.spines.top':False,'axes.spines.right':False,'axes.prop_cycle':plt.cycler(color=['#D75567','#5A73CE','#1F9A8E','#8FB043'])})
results={'seed':20261107,'scope':'Pedagogical models; no real data and no original software reproduction.'}
def save(fig,name):
 fig.savefig(FIG/(name+'.svg'),bbox_inches='tight')
 fig.savefig(FIG/(name+'.png'),dpi=150,bbox_inches='tight')
 plt.close(fig)

def spin():
 rng=np.random.default_rng(20261107)
 S=np.array(list(itertools.product([-1.,0.,1.],repeat=4)))
 pairs=[(i,j) for i in range(4) for j in range(i,4)]
 F=np.array([S[:,i]*S[:,j] for i,j in pairs]).T
 J=np.array([[.15,.9,0,0],[.9,.1,-.8,0],[0,-.8,.2,.7],[0,0,.7,.1]])
 q=np.array([J[i,j] for i,j in pairs])
 def prob(q,h):
  e=F@q+S@h; return np.exp(e-logsumexp(e))
 H=rng.uniform(-.9,.9,(9,4)); H[0]=0
 samples=[S[rng.choice(81,600,p=prob(q,h))] for h in H]
 T=np.array([[np.mean(s[:,i]*s[:,j]) for i,j in pairs] for s in samples])
 U=np.array([s.mean(0) for s in samples])
 def objective(theta):
  qq=theta[:10]; hh=theta[10:].reshape(-1,4)
  E=F@qq+hh@S.T; P=np.exp(E-logsumexp(E,axis=1)[:,None])
  value=np.mean(logsumexp(E,axis=1)-T@qq-np.sum(U*hh,axis=1))
  grad=np.r_[np.mean(P@F-T,axis=0),((P@S-U)/len(H)).ravel()]
  return value,grad
 fit=minimize(objective,np.zeros(10+36),jac=True,method='L-BFGS-B',options={'gtol':1e-9,'maxiter':1500,'ftol':1e-13})
 if not fit.success: raise RuntimeError(fit.message)
 Q=fit.x[:10]
 def calibrate(qq,truth,h):
  p=prob(truth,h); inds=rng.choice(81,1000,p=p); mean=S[inds].mean(0)
  def f(x):
   z=F@qq+S@x; pp=np.exp(z-logsumexp(z))
   return logsumexp(z)-mean@x,pp@S-mean
  r=minimize(f,np.zeros(4),jac=True,method='BFGS',options={'gtol':1e-8})
  if np.linalg.norm(r.jac)>1e-6: raise RuntimeError('calibration failed')
  pp=prob(qq,r.x)
  return float(jensenshannon(p,pp,base=2)**2),p,pp
 q2=q.copy(); q2[pairs.index((0,1))]=-.9
 h=np.array([.6,-.4,.2,0.])
 e1,p1,pp1=calibrate(Q,q,h); e2,p2,pp2=calibrate(Q,q2,h)
 def mat(qq):
  a=np.zeros((4,4))
  for val,(i,j) in zip(qq,pairs): a[i,j]=val; a[j,i]=val
  return a
 fig,ax=plt.subplots(1,3,figsize=(12.4,3.4))
 for a,data,title in zip(ax[:2],[J,mat(Q)],['Generating interactions','Learned shared interactions']):
  im=a.imshow(data,vmin=-1,vmax=1,cmap='RdBu_r'); a.set_title(title)
  a.set_xticks(range(4),['A','B','C','D']); a.set_yticks(range(4),['A','B','C','D'])
  for i in range(4):
   for j in range(4): a.text(j,i,f'{data[i,j]:.2f}',ha='center',va='center',color='black',fontsize=9)
 ax[2].bar(['Same network','One edge rewired'],[e1,e2],color=['#5A73CE','#D75567'])
 ax[2].set_ylabel('Jensen-Shannon divergence (bits)'); ax[2].set_title('New condition: fit only the biases')
 for i,v in enumerate([e1,e2]): ax[2].text(i,v+.002,f'{v:.4f}',ha='center')
 ax[2].set_ylim(0,max(e1,e2)*1.25+.005)
 fig.tight_layout(); save(fig,'dspin-shared-network')
 results['spin']={'states':81,'training_conditions':9,'cells_per_training_condition':600,'calibration_cells':1000,
 'coupling_rmse':float(np.sqrt(np.mean((Q-q)**2))),'same_network_js_bits':e1,'rewired_network_js_bits':e2,
 'note':'J frozen at learned value; biases calibrated with new-condition cells. This is not zero-shot prediction.'}

def neural():
 rng=np.random.default_rng(20261108); n=240; f=.5
 raw=rng.normal(size=(n,n))/np.sqrt(n)
 variances=[np.full(n,.8),np.r_[np.full(n//2,1.4),np.full(n//2,.3)]]
 E=[]
 for std in variances:
  std=std*.8/np.sqrt(np.mean(std**2))
  j=raw*std; j=j-j.mean(1,keepdims=True)
  m=np.r_[np.ones(n//2),-np.ones(n//2)]/np.sqrt(n)
  w=j+np.outer(np.ones(n),m)
  E.append((eigvals(w),std))
 fig,ax=plt.subplots(2,2,figsize=(10.5,8))
 for a,(e,s),title in zip(ax[0],E,['Equal population variances','Different variances, same bulk radius']):
  a.scatter(e.real,e.imag,s=5,color='#5A73CE',alpha=.65)
  th=np.linspace(0,2*np.pi,300); a.plot(.8*np.cos(th),.8*np.sin(th),color='#D75567',lw=1)
  a.axvline(1,color='#877F77',ls='--',lw=1); a.set_xlim(-1.15,1.2); a.set_ylim(-1.1,1.1)
  a.set_aspect('equal'); a.set_title(title); a.set_xlabel(r'$\operatorname{Re}\lambda$'); a.set_ylabel(r'$\operatorname{Im}\lambda$')
 t=np.linspace(0,6,401); gains=[]; traj=[]
 for a in [0.,1.,3.]:
  W=a*np.array([[1.,-1.],[1.,-1.]])
  A=W-np.eye(2); initial=np.array([1.,-1.])/np.sqrt(2)
  responses=np.array([expm(A*tt)@initial for tt in t]); norm=np.linalg.norm(responses,axis=1)
  ax[1,0].plot(t,norm,label=f'a = {a:g}')
  gg=np.array([svdvals(expm(A*tt))[0] for tt in t]); gains.append(float(gg.max()))
  if a==3: traj=responses
 ax[1,0].axhline(1,color='#877F77',lw=1,ls='--'); ax[1,0].set_title('Same eigenvalues, different transient responses')
 ax[1,0].set_xlabel(r'$t/\tau$'); ax[1,0].set_ylabel(r'$\|x(t)\|/\|x(0)\|$'); ax[1,0].legend()
 ax[1,1].plot(t,traj[:,0],label='Excitatory population deviation')
 ax[1,1].plot(t,traj[:,1],label='Inhibitory population deviation')
 ax[1,1].set_title('Balanced two-population example, a = 3'); ax[1,1].set_xlabel(r'$t/\tau$')
 ax[1,1].set_ylabel('Activity deviation'); ax[1,1].legend(fontsize=8)
 fig.tight_layout(); save(fig,'neural-spectrum-transient')
 results['neural']={'n':n,'bulk_radius':.8,'two_population_a':[0,1,3],'max_singular_gains_on_grid':gains,
 'a3_fixed_input_peak':float(np.max(np.linalg.norm(traj,axis=1))),'time_grid':[0,6,401],
 'note':'Random matrices use Gaussian population means, not strictly signed entries. The 2x2 example obeys excitatory/inhibitory column signs exactly.'}

def geometry():
 rng=np.random.default_rng(20261109); dims=[2,5,10,30,100,300,1000]
 n=40; repeats=30; errs=[]; corrs=[]
 for d in dims:
  er=[]; co=[]
  for k in range(repeats):
   rad=rng.uniform(.5,1.5,n); x=rng.normal(size=(n,d)); x=x/np.linalg.norm(x,axis=1)[:,None]*rad[:,None]
   path=rad[:,None]**2+rad[None,:]**2; np.fill_diagonal(path,0)
   true=pdist(x)**2; pred=squareform(path)
   er.append(np.linalg.norm(true-pred)/np.linalg.norm(true)); co.append(np.corrcoef(true,pred)[0,1])
  errs.append([float(np.mean(er)),float(np.std(er))]); corrs.append(float(np.mean(co)))
 x=rng.normal(size=(n,2)); rad=np.linalg.norm(x,axis=1); path=rad[:,None]**2+rad[None,:]**2; np.fill_diagonal(path,0)
 base=pdist(x)**2; pred=squareform(path); embedded=[]
 for d in dims:
  q,_=np.linalg.qr(rng.normal(size=(d,2))); y=x@q.T
  embedded.append(float(np.linalg.norm(pdist(y)**2-pred)/np.linalg.norm(pdist(y)**2)))
  assert np.allclose(pdist(y),pdist(x),atol=1e-10)
 fig,ax=plt.subplots(1,2,figsize=(11,4))
 ax[0].errorbar(dims,np.array(errs)[:,0],yerr=np.array(errs)[:,1],marker='o',label='Independent high-dimensional directions')
 ax[0].plot(dims,embedded,'s--',label='Two dimensions embedded in more coordinates')
 ax[0].set_xscale('log'); ax[0].set_xlabel('Number of coordinates'); ax[0].set_ylabel('Relative RMSE of squared distances')
 ax[0].set_title('More independent directions help the star-tree approximation'); ax[0].legend(fontsize=8)
 pts=np.array([[0,0],[1,0],[1,1],[0,1]])
 for a,b in [(0,1),(1,2),(2,3),(3,0)]: ax[1].plot(pts[[a,b],0],pts[[a,b],1],color='#5A73CE')
 for i,pt in enumerate(pts):
  ax[1].scatter(*pt,color='#D75567',s=40)
  ax[1].annotate('ABCD'[i],pt,xytext=(8,6),textcoords='offset points',fontsize=12)
 ax[1].plot(pts[[0,2],0],pts[[0,2],1],ls='--',color='#877F77')
 ax[1].plot(pts[[1,3],0],pts[[1,3],1],ls='--',color='#877F77')
 ax[1].set_aspect('equal'); ax[1].set_xlim(-.2,1.3); ax[1].set_ylim(-.2,1.3); ax[1].axis('off')
 ax[1].set_title('A square violates exact additive tree distances')
 fig.tight_layout(); save(fig,'bonsai-dimension-boundary')
 results['geometry']={'n':n,'repeats':repeats,'dimensions':dims,'squared_distance_relative_rmse_mean_sd':errs,
 'correlation_mean':corrs,'fixed_intrinsic_dimension_errors':embedded,'square_four_point_sums':[2,4,2],
 'note':'Analytic star-tree proxy, not Bonsai. Illustrates one mechanism and a boundary, not a benchmark of the software.'}

if __name__=='__main__':
 spin(); neural(); geometry()
 (ROOT/'results.json').write_text(json.dumps(results,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps(results,ensure_ascii=False,indent=2))
