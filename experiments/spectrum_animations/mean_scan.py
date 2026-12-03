"""Precompute paired spectra for the offline mean control."""
import json
from pathlib import Path
import numpy as np

n = 64
noise = np.random.default_rng(20261204).standard_normal((n, n))
records = {}
for ne in [1,4,8,16,32,48,56,60,63]:
    f = ne/n
    for alpha in [.08,1,12.5]:
        spread = np.where(np.arange(n)<ne,1,np.sqrt(alpha))
        random = noise*spread / np.sqrt(n*np.mean(spread**2))
        for mean in [0,.025,.05,.10,.20]:
            weights = random + np.where(np.arange(n)<ne,mean,-f*mean/(1-f))
            balanced = weights-weights.mean(axis=1,keepdims=True)
            pair = []
            for w in (weights,balanced):
                eig = np.linalg.eigvals(w)
                pair.append(np.column_stack((eig.real,eig.imag)).round(6).tolist())
            records[f"{ne}/{alpha:g}/{mean:g}"] = pair
Path(__file__).with_name("mean-data.js").write_text(
    "const pairedSpectra="+json.dumps(records,separators=(',',':'))+";\n")

from run import render, progress, spectrum

# Fixed-scale animation for the same experiment, one E column per step.
frames = []
for ne in range(1,n):
    f = ne/n
    mean = .05
    mu_i = -f*mean/(1-f)
    w = noise/np.sqrt(n) + np.where(np.arange(n)<ne,mean,mu_i)
    frames.append((f,mu_i,np.linalg.eigvals(w),np.linalg.eigvals(w-w.mean(axis=1,keepdims=True))))
limit = max(max(abs(v)) for frame in frames for v in frame[2:]) * 1.08

def draw(fig, frame):
    f, mu_i, raw, corrected = frame
    progress(fig, ("f", f"{f:.3f}", f), fixed=f"μE = 0.05    μI = {mu_i:.3f}    α = 1")
    for ax, eig, title in zip(fig.subplots(1,2), (raw,corrected), ("Mean balance", "Row balance")):
        spectrum(ax,eig,1,limit,title)
        ax.set_title(f"max |λ| = {max(abs(eig)):.3f}")

render("06-mean-scan",frames,draw)
