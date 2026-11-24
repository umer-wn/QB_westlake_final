"""Experiments for Jacobians, spectral radii, noise and E/I memory.

Run from the repository root: python experiments/dynamics_noise_memory/run.py
Dependencies: numpy, scipy, matplotlib. No experimental biological data are used.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
FIG = ROOT / 'figures'
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'svg.fonttype':'path', 'mathtext.fontset':'cm',
                     'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False})
RESULTS = {'seed':20261124, 'scope':'Numerical model experiments, not biological measurements.'}

def save(figure, name):
    figure.savefig(FIG / (name + '.png'), dpi=160, bbox_inches='tight')
    figure.savefig(FIG / (name + '.svg'), bbox_inches='tight')
    plt.close(figure)

def transient():
    time = np.linspace(0, 8, 801)
    initial = np.array([1., -1.]) / np.sqrt(2)
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    records = []
    for strength, color in [(0,'#5A73CE'), (1,'#8FB043'), (3,'#D75567')]:
        weights = strength * np.array([[1.,-1.],[1.,-1.]])
        jacobian = weights - np.eye(2)
        numerical = np.array([expm(jacobian*t)@initial for t in time])
        analytic = np.exp(-time[:,None]) * (initial + time[:,None]*(weights@initial))
        assert np.allclose(numerical, analytic, atol=1e-12)
        magnitude = np.linalg.norm(numerical,axis=1)
        axes[0].plot(time, magnitude, color=color, label=f'a = {strength}')
        axes[1].plot(numerical[:,0], numerical[:,1], color=color, label=f'a = {strength}')
        for index in [15,100,250]:
            axes[1].annotate('',xy=numerical[index+5],xytext=numerical[index],arrowprops={'arrowstyle':'->','color':color,'lw':1})
        peak = int(np.argmax(magnitude))
        records.append({'a':strength, 'peak':float(magnitude[peak]), 'peak_time':float(time[peak]),
                        'jacobian_eigenvalues':[-1,-1],
                        'largest_symmetric_part_eigenvalue':float(np.linalg.eigvalsh((jacobian+jacobian.T)/2).max())})
    axes[0].axhline(1,color='gray',ls='--',lw=1)
    axes[0].set(xlabel=r'$t/\tau$', ylabel='Activity norm', title='Same eigenvalues; different transients')
    axes[0].legend()
    axes[1].scatter(*initial,color='black',s=20,label='Initial state')
    circle=np.linspace(0,2*np.pi,200)
    axes[1].plot(np.cos(circle),np.sin(circle),color='gray',ls=':',lw=1)
    axes[1].set(xlabel='E deviation',ylabel='I deviation',title='State-space trajectories',aspect='equal')
    axes[1].legend(fontsize=8)
    axes[2].plot(time,np.exp(-time),label=r'$J=-I$')
    axes[2].plot(time,np.ones_like(time),label=r'$J=0$')
    axes[2].plot(time,np.exp(time),label=r'$J=+I$')
    axes[2].set(yscale='log',xlabel=r'$t/\tau$',ylabel='Activity norm (log scale)',title='Identity map versus generator')
    axes[2].legend()
    fig.tight_layout(); save(fig,'01-transient-geometry')
    RESULTS['transient']=records

def radius_experiment():
    rng=np.random.default_rng(20261124)
    n=400; repeats=6; fraction=.5; target=.8
    bins=np.linspace(0,1.1,23)
    fig, axes=plt.subplots(1,3,figsize=(13,3.8))
    records=[]
    for alpha,color in [(1.,'#5A73CE'),(.25,'#8FB043'),(.06,'#D75567')]:
        unscaled_radius=np.sqrt(1-fraction+fraction/alpha)
        scale=target/unscaled_radius
        variances=scale**2*np.r_[np.full(n//2,1/alpha),np.ones(n//2)]
        radii=[]; real_parts=[]; example=None
        for repeat in range(repeats):
            random_part=rng.normal(size=(n,n))*np.sqrt(variances/n)
            random_part-=random_part.mean(axis=1,keepdims=True)
            mean_vector=np.r_[np.ones(n//2),-np.ones(n//2)]/np.sqrt(n)
            weights=random_part+mean_vector
            eigenvalues=np.linalg.eigvals(weights)
            # One exact zero mode is imposed by row balance, excluded from density statistics.
            eigenvalues=np.delete(eigenvalues,np.argmin(abs(eigenvalues)))
            radii.extend(abs(eigenvalues)/target)
            real_parts.extend(eigenvalues.real)
            if repeat==0: example=eigenvalues
        radii=np.array(radii)
        density=np.histogram(radii,bins=bins)[0]/len(radii)/(np.pi*np.diff(bins**2))
        axes[0].plot((bins[:-1]+bins[1:])/2,density,'o-',ms=3,color=color,label=f'alpha = {alpha:g}')
        grid=np.linspace(0,1,201)
        ve=(scale**2/alpha)/target**2; vi=scale**2/target**2
        cdf=[]
        for r in grid:
            if r==0: cdf.append(0.)
            elif r>=1: cdf.append(1.)
            else:
                def condition(q):
                    return fraction*ve/(r*r+ve*q)+(1-fraction)*vi/(r*r+vi*q)-1
                q=brentq(condition,0,1)
                cdf.append(1-q)
        axes[1].plot(grid,cdf,color=color,label=f'alpha = {alpha:g}')
        sample_grid=grid[::10]
        empirical=[float(np.mean(radii<=r)) for r in sample_grid]
        axes[1].scatter(sample_grid,empirical,s=10,color=color)
        inner=np.sqrt(min(ve,vi))
        records.append({'alpha':alpha,'n':n,'repeats':repeats,
                        'unscaled_outer_R':float(unscaled_radius),'common_scaled_R':target,
                        'inner_over_outer_approx':float(inner),
                        'fraction_inside_approx_inner':float(np.mean(radii<inner)),
                        'fraction_with_real_part_above_0_6':float(np.mean(np.array(real_parts)>.6)),
                        'empirical_radius_99_percentile_over_R':float(np.quantile(radii,.99)),
                        'cdf_mean_absolute_error':float(np.mean(abs(np.array(empirical)-np.array(cdf)[::10])))})
        if alpha==.06:
            axes[2].scatter(example.real,example.imag,s=7,alpha=.6,color=color)
            theta=np.linspace(0,2*np.pi,300)
            axes[2].plot(target*np.cos(theta),target*np.sin(theta),color='gray',label='Outer R')
            axes[2].plot(scale*np.cos(theta),scale*np.sin(theta),color='#5A73CE',ls='--',label='Approx. central scale')
    axes[0].set(xlabel=r'$|\lambda_W|/R$',ylabel='Eigenvalue density per unit area',title='Area-normalized spectral density')
    axes[0].legend()
    axes[1].set(xlabel=r'$r/R$',ylabel='Fraction of eigenvalues within radius',title='Lines: limiting theory; dots: simulation')
    axes[1].legend()
    axes[2].set(xlabel=r'$\operatorname{Re}\lambda_W$',ylabel=r'$\operatorname{Im}\lambda_W$',title='alpha = 0.06; same outer R',aspect='equal')
    axes[2].legend(fontsize=8)
    fig.tight_layout();save(fig,'02-spectral-radius')
    RESULTS['spectral_radius']=records

def noise():
    rng=np.random.default_rng(20261125)
    strength=3.; diffusion=.02; dt=.02; duration=100
    weights=strength*np.array([[1.,-1.],[1.,-1.]])
    jacobian=weights-np.eye(2)
    sum_direction=np.array([1.,1.])/np.sqrt(2)
    difference_direction=np.array([1.,-1.])/np.sqrt(2)
    inputs={'independent':2*diffusion*np.eye(2),
            'common':4*diffusion*np.outer(sum_direction,sum_direction),
            'opposite':4*diffusion*np.outer(difference_direction,difference_direction)}
    fig,axes=plt.subplots(1,3,figsize=(13,3.8));records=[]
    noise_colors={'independent':'#5A73CE','common':'#8FB043','opposite':'#D75567'}
    for name,covariance_rate in inputs.items():
        stationary=solve_continuous_lyapunov(jacobian,-covariance_rate)
        transition=expm(jacobian*dt)
        step_cov=stationary-transition@stationary@transition.T
        value,vectors=np.linalg.eigh((step_cov+step_cov.T)/2)
        innovation=vectors@np.diag(np.sqrt(np.maximum(value,0)))
        samples=rng.multivariate_normal([0,0],stationary,size=40000)
        measured=np.trace(np.cov(samples.T))
        state=rng.multivariate_normal([0,0],stationary)
        trajectory=[]
        for step in range(int(duration/dt)):
            state=transition@state+innovation@rng.normal(size=2)
            trajectory.append(sum_direction@state)
        axes[0].plot(np.arange(len(trajectory))*dt,trajectory,lw=.8,label=name,color=noise_colors[name])
        records.append({'input':name,'input_covariance_trace':float(np.trace(covariance_rate)),
                        'stationary_activity_variance_trace_exact':float(np.trace(stationary)),
                        'sampled_trace_40000_stationary_draws':float(measured)})
    axes[0].set(xlabel=r'$t/\tau$',ylabel='Sum-mode fluctuation',title='Same input noise power; different propagation')
    axes[0].legend(fontsize=8)
    axes[1].bar([r['input'] for r in records],[r['stationary_activity_variance_trace_exact'] for r in records],color=['#5A73CE','#8FB043','#D75567'])
    axes[1].set(ylabel='Total stationary activity variance',title='Exact Lyapunov covariance')
    time=np.linspace(0,20,300)
    for epsilon in [1.,.1,0.]:
        variance=2*diffusion*time if epsilon==0 else diffusion/epsilon*(-np.expm1(-2*epsilon*time))
        axes[2].plot(time,variance,label=f'leak = {epsilon:g}')
    axes[2].set(xlabel=r'$t/\tau$',ylabel='Variance from zero initial state',title='Slow memory and noise accumulation')
    axes[2].legend()
    fig.tight_layout();save(fig,'03-noise')
    RESULTS['noise']={'a':strength,'diffusion_D':diffusion,'conditions':records,
                      'common_to_opposite_variance_ratio':float(records[2]['stationary_activity_variance_trace_exact']/records[1]['stationary_activity_variance_trace_exact'])}

def memory():
    rng=np.random.default_rng(20261126)
    dt=.005; duration=40; trials=600; parameters={'wEE':2.4,'wEI':1.,'wIE':1.,'tauI':.5}
    fixed=brentq(lambda e:-e+np.tanh(2.4*e-np.tanh(e)),.1,1)
    i_fixed=np.tanh(fixed)
    jacobian=np.array([[-1+2.4*(1-fixed**2),-(1-fixed**2)],
                       [2*(1-i_fixed**2),-2]])
    fig,axes=plt.subplots(1,3,figsize=(13,3.8))
    # Same brief E-targeting input selects a sign, then is removed at t=2.
    saved={};records=[]
    for diffusion in [0.,.002,.08]:
        e=np.zeros(trials);i=np.zeros(trials)
        trajectory=[]; accuracy={}
        for step in range(int(duration/dt)):
            time=step*dt; stimulus=1. if 1<=time<2 else 0.
            de=-e+np.tanh(2.4*e-i+stimulus)
            di=(-i+np.tanh(e))/.5
            # Noise is specified after time-constant scaling: same activity diffusion D in E/I.
            # Start noise after the cue and initial relaxation, isolating retention from encoding.
            active_diffusion=diffusion if time>=5 else 0.
            e=e+de*dt+np.sqrt(2*active_diffusion*dt)*rng.normal(size=trials)
            i=i+di*dt+np.sqrt(2*active_diffusion*dt)*rng.normal(size=trials)
            if step%10==0: trajectory.append([time,*e[:3],float(e.mean())])
            if step+1 in [int(t/dt) for t in [5,10,20,40]]:
                accuracy[str(round((step+1)*dt))]=float(np.mean(e>0))
        trajectory=np.array(trajectory)
        color={0.:'#877F77',.002:'#5A73CE',.08:'#D75567'}[diffusion]
        axes[1].plot(trajectory[:,0],trajectory[:,-1],label=f'D = {diffusion:g}',color=color)
        if diffusion==.08:
            for column in range(1,4): axes[0].plot(trajectory[:,0],trajectory[:,column],lw=.9)
        records.append({'D':diffusion,'trials':trials,'positive_choice_fraction_by_time':accuracy,
                        'final_E_mean':float(e.mean()),'final_E_std':float(e.std())})
        saved[diffusion]=e
    # Symmetry: also verify deterministic negative cue selects the negative fixed point.
    e=i=0.
    for step in range(int(duration/dt)):
        time=step*dt; stimulus=-1. if 1<=time<2 else 0.
        de=-e+np.tanh(2.4*e-i+stimulus);di=(-i+np.tanh(e))/.5
        e+=dt*de;i+=dt*di
    assert abs(e+fixed)<1e-6 and abs(i+i_fixed)<1e-6
    axes[0].axhline(0,color='gray',lw=1);axes[0].axvline(5,color='gray',ls=':',lw=1);axes[0].set(xlabel=r'$t/\tau_E$',ylabel='E deviation',title='Noise starts at t = 5; D = 0.08')
    axes[1].axvspan(1,2,color='gray',alpha=.15);axes[1].set(xlabel=r'$t/\tau_E$',ylabel='Mean E deviation',title='Brief cue; population memory across trials')
    axes[1].legend()
    axes[2].hist(saved[.002],bins=35,density=True,alpha=.6,label='D = 0.002',color='#5A73CE')
    axes[2].hist(saved[.08],bins=35,density=True,alpha=.6,label='D = 0.08',color='#D75567')
    axes[2].set(xlabel='E deviation at t = 40',ylabel='Probability density',title='Noise can erase the selected sign');axes[2].legend()
    fig.tight_layout();save(fig,'04-attractor-memory')
    RESULTS['memory']={'model':'dE=-E+tanh(2.4E-I+u), dI=2(-I+tanh(E))',
                       'positive_fixed_point':[float(fixed),float(i_fixed)],
                       'fixed_point_jacobian_eigenvalues':[float(v) for v in np.linalg.eigvals(jacobian)],
                       'origin_jacobian_eigenvalues':[float(v) for v in np.linalg.eigvals([[1.4,-1],[2,-2]])],
                       'negative_cue_final_state':[float(e),float(i)],'dt':dt,'noise_starts_at':5,'conditions':records}
    # Refinement check of the deterministic positive cue and endpoint.
    def checkpoints(step_size):
        state=np.zeros(2)
        at_cue_end=None
        for step in range(round(duration/step_size)):
            time=step*step_size;u=1. if 1<=time<2 else 0.
            state+=step_size*np.array([-state[0]+np.tanh(2.4*state[0]-state[1]+u),2*(-state[1]+np.tanh(state[0]))])
            if step+1==round(2/step_size): at_cue_end=state.copy()
        return np.r_[at_cue_end,state]
    difference=abs(checkpoints(dt)-checkpoints(dt/2))
    RESULTS['memory']['deterministic_cue_end_refinement_error']=float(np.max(difference[:2]))
    RESULTS['memory']['deterministic_endpoint_refinement_error']=float(np.max(difference[2:]))

if __name__=='__main__':
    transient();radius_experiment();noise();memory()
    (ROOT/'results.json').write_text(json.dumps(RESULTS,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(RESULTS,ensure_ascii=False,indent=2))
