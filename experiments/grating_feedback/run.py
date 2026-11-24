"""Orientation-selective input to the existing signed E/I memory model."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
GAINS = (0., 1., 1.8)


def response(state, gain, drive):
    e, i = state
    return [-e + np.tanh(2.4*e - gain*i + drive), 2*(-i + np.tanh(e))]


def segment(state, duration, gain, drive):
    times = np.linspace(0, duration, int(duration*50)+1)
    sol = solve_ivp(lambda t, y: response(y, gain, drive), (0, duration),
                    state, t_eval=times, rtol=1e-9, atol=1e-11)
    assert sol.success
    return times, sol.y


def orientation_drive(angle):
    # Difference between channels preferring 0 and 90 degrees.
    return 0.65*np.cos(2*np.deg2rad(angle))


def equilibria(gain):
    def residual(e):
        return -e + np.tanh(2.4*e - gain*np.tanh(e))
    grid = np.linspace(0, 1, 1001)
    roots = [0.]
    for left, right in zip(grid[:-1], grid[1:]):
        if residual(left)*residual(right) < 0:
            root = brentq(residual, left, right)
            roots.extend([-root, root])
    rows = []
    for e in sorted(roots):
        i = np.tanh(e)
        jac = [[-1+2.4*(1-e*e), -gain*(1-e*e)], [2*(1-i*i), -2]]
        rows.append(dict(e=e, i=i, max_real=float(max(np.linalg.eigvals(jac).real))))
    return rows


def main():
    fig, axes = plt.subplots(2, 3, figsize=(12, 6), sharey=True)
    results = []
    for col, gain in enumerate(GAINS):
        ax, blank = axes[:, col]
        t, first = segment([0, 0], 8, gain, orientation_drive(0))
        s, second = segment(first[:, -1], 16, gain, orientation_drive(90))
        ax.plot(t, first[0], color='tab:blue')
        ax.plot(8+s, second[0], color='tab:blue', label='E preference')
        ax.plot(np.r_[t, 8+s], np.r_[first[1], second[1]], '--', color='tab:orange', label='I preference')
        ax.axvline(8, color='gray', lw=1)
        ax.set_title(f'Inhibitory gain = {gain:g}')
        ax.set_xlabel('Time (switch at 8)')
        crossed = np.flatnonzero(second[0] < 0)
        row = dict(gain=gain, e_before_switch=first[0,-1], e_after_switch=second[0,-1],
                   first_negative_delay=float(s[crossed[0]]) if crossed.size else None,
                   blank_equilibria=equilibria(gain), release=[])
        for sign in (-1, 1):
            state = sign*first[:,-1]
            r, off = segment(state, 30, gain, 0)
            # Brief displacement of the E coordinate, then free recovery.
            displaced = off[:,-1].copy()
            displaced[0] += 0.15
            q, recovery = segment(displaced, 30, gain, 0)
            blank.plot(np.r_[r, 30+q], np.r_[off[0], recovery[0]], label=f'cue {0 if sign==1 else 90}°')
            row['release'].append(dict(cue=0 if sign==1 else 90,
                                       before_kick=off[0,-1], after_recovery=recovery[0,-1]))
        blank.axvline(30, color='gray', lw=1)
        blank.set_xlabel('Time after offset (kick at 30)')
        for panel in (ax, blank):
            panel.axhline(0, color='gray', lw=.5)
        results.append(row)
    axes[0,0].set_ylabel('Orientation preference')
    axes[1,0].set_ylabel('E preference in blank')
    axes[0,-1].legend(fontsize=8)
    axes[1,-1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(ROOT/'feedback.png', dpi=160)
    (ROOT/'results.json').write_text(json.dumps(results, indent=2), encoding='utf8')


if __name__ == '__main__':
    main()
