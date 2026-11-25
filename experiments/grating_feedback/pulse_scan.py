"""Round 3: classify pulse endpoints by their attractor after release."""
import json
import numpy as np
from scipy.optimize import minimize_scalar
from run import ROOT, response, segment, equilibria, plt


def advance(y, drive, dt):
    def rate(state):
        return np.asarray(response(state, 1., drive))
    a = rate(y)
    b = rate(y + dt*a/2)
    c = rate(y + dt*b/2)
    d = rate(y + dt*c)
    return y + dt*(a + 2*b + 2*c + d)/6


def scan(dt, amplitudes, durations, initial):
    y = np.repeat(initial[:, None], len(amplitudes), axis=1)
    endpoints = [y.copy()]
    for _ in durations[1:]:
        for _ in range(round(0.1/dt)):
            y = advance(y, -amplitudes, dt)
        endpoints.append(y.copy())
    released = np.stack(endpoints, axis=2)
    for _ in range(round(50/dt)):
        released = advance(released, 0., dt)
    return np.stack(endpoints, axis=2), released


def main():
    amplitudes = np.linspace(0, 1.2, 61)
    durations = np.linspace(0, 12, 121)
    fixed = equilibria(1.)[-1]
    initial = np.array([fixed['e'], fixed['i']])
    end, final = scan(.025, amplitudes, durations, initial)
    _, coarse = scan(.05, amplitudes, durations, initial)
    assert np.all((final[0]<0) == (coarse[0]<0))
    assert np.max(np.abs(np.abs(final)-initial[:,None,None])) < 1e-4
    switched = final[0]<0
    thresholds = []
    for row in switched:
        assert np.all(np.diff(row.astype(int))>=0)
        thresholds.append(float(durations[row][0]) if row.any() else None)
    fold = minimize_scalar(lambda e: -(2.4*e-np.tanh(e)-np.arctanh(e)),
                           bounds=(0,.95), method='bounded')
    # Refine a representative amplitude off the main grid with adaptive integration.
    def after_release(duration):
        _, on = segment(initial, duration, 1., -.65)
        _, off = segment(on[:,-1], 50, 1., 0.)
        return on[0,-1], off[0,-1]
    lo, hi = 0.1, 6.
    assert after_release(lo)[1]>0 and after_release(hi)[1]<0
    while hi-lo>.001:
        mid = (lo+hi)/2
        if after_release(mid)[1]<0:
            hi = mid
        else:
            lo = mid
    example = []
    fig, (ax, trace) = plt.subplots(1,2,figsize=(10,4))
    ax.pcolormesh(durations, amplitudes, switched, cmap='coolwarm_r', shading='nearest',vmin=0,vmax=1)
    ax.axhline(-fold.fun,color='k',ls=':',label='Static fold')
    ax.set(xlabel='Reverse pulse duration',ylabel='Reverse drive amplitude',title='Red: retained    Blue: rewritten')
    ax.legend()
    for duration in [lo-.05,hi+.05]:
        t,on = segment(initial,duration,1.,-.65)
        s,off = segment(on[:,-1],50,1.,0.)
        trace.plot(np.r_[t-duration,s],np.r_[on[0],off[0]],label=f'Duration {duration:.3f}')
        example.append(dict(duration=duration, e_at_offset=on[0,-1], i_at_offset=on[1,-1], e_final=off[0,-1]))
    trace.axvline(0,color='gray',ls=':')
    trace.axhline(0,color='gray',lw=.5)
    trace.set(xlim=(-3,16),xlabel='Time relative to pulse offset',ylabel='E preference',title='Same amplitude (0.65)')
    trace.legend()
    fig.tight_layout()
    fig.savefig(ROOT/'pulse_scan.png',dpi=160)
    record=dict(amplitudes=amplitudes.tolist(), durations=durations.tolist(), first_switched_duration=thresholds,
                static_fold=-fold.fun, bracket_at_065=[lo,hi], examples=example,
                positive_e_at_offset_but_rewritten=int(np.sum((end[0]>0)&switched)))
    (ROOT/'pulse_scan.json').write_text(json.dumps(record,indent=2),encoding='utf8')
    print(-fold.fun,lo,hi,example,record['positive_e_at_offset_but_rewritten'])
    print([(a,thresholds[j]) for j,a in enumerate(amplitudes) if j in [5,10,15,20,30,40,60]])


if __name__ == '__main__':
    main()
