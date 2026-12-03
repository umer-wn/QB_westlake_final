"""Conditional largest Lyapunov exponent at visually driven equilibria."""
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
FRACTIONS = [.5, .75, .875]
VAR_E = np.array([0, .25, 1]) * .14**2 / 12
VAR_I = np.array([0, .25, 1]) * .35**2 / 12
MODELS = ["E/I", "Row shuffle", "Gaussian", "No feedback"]


def measure(w, h):
    if not np.any(w):
        return -1., -np.eye(len(h))
    r = np.zeros(len(h))
    for _ in range(20000):
        drive = h + np.einsum("ij,j->i", w, r)
        change = np.maximum(0, drive) - r
        if np.max(abs(change)) < 1e-12:
            break
        r += .05 * change
    else:
        raise RuntimeError("Equilibrium not reached")
    if min(abs(drive)) < 1e-9:
        raise RuntimeError("Equilibrium on rectifier boundary")
    jac = -np.eye(len(h)) + (drive > 0)[:, None] * w
    return float(np.linalg.eigvals(jac).real.max()), jac


def plot_pca(matrices, h):
    paths = []
    for w in matrices:
        r = np.zeros(32)
        points = [r.copy()]
        for step in range(200):
            r += .05 * (np.maximum(0, h + np.einsum("ij,j->i", w, r)) - r)
            points.append(r.copy())
        paths.extend(points)
    x = np.array(paths)
    x -= x.mean(axis=0)
    u, singular, _ = np.linalg.svd(x, full_matrices=False)
    share = singular**2 / np.sum(singular**2)
    projected = (u[:, :2] * singular[:2]).reshape(4,201,2)
    time = np.arange(201)*.05
    fig, axes = plt.subplots(2,2,figsize=(9,7),sharex=True,sharey=True,layout="constrained")
    for ax, model, points in zip(axes.flat, MODELS, projected):
        ax.plot(*points.T, color="#9faeae", lw=1)
        dots = ax.scatter(*points.T, c=time, cmap="viridis", s=12)
        for idx, marker in [(0,"o"),(200,"s")]:
            ax.scatter(*points[idx], marker=marker, facecolor="none", edgecolor="black", s=80)
        ax.set_title(model)
    fig.supxlabel(f"PC1 ({share[0]:.1%})")
    fig.supylabel(f"PC2 ({share[1]:.1%})")
    fig.colorbar(dots,ax=axes,label="Model time")
    fig.suptitle("Shared PCA  |  circle: t = 0     square: t = 10")
    fig.savefig(ROOT/"trajectories.png",dpi=160)
    plt.close(fig)
    (ROOT/"trajectories.json").write_text(json.dumps(dict(time=time.tolist(),
        variance=share[:2].tolist(), paths=dict(zip(MODELS,projected.tolist())))))


def main():
    records = []
    grid = np.empty((4, 3, 3, 3))
    for fi, f in enumerate(FRACTIONS):
        for ei, ve in enumerate(VAR_E):
            for ii, vi in enumerate(VAR_I):
                data = json.loads(subprocess.check_output(
                    ["node", ROOT/"inputs.cjs", str(f), str(ve), str(vi)]))
                samples = []
                for k, pair in enumerate(data["pairs"]):
                    matrices = [np.asarray(w) for w in pair] + [np.zeros((32,32))]
                    if (fi,ei,ii,k) == (1,2,2,0):
                        plot_pca(matrices, data["h"])
                    row = []
                    for model, w in zip(MODELS, matrices):
                        exponent, jac = measure(np.asarray(w), data["h"])
                        record = dict(f=f,varE=ve,varI=vi,seed=42+k,model=model,exponent=exponent)
                        if (fi,ei,ii,k) == (1,2,2,0):
                            # Largest possible linear amplification at finite time T.
                            for t in (5, 100):
                                propagator = np.eye(32) + jac*t/65536
                                for _ in range(16):
                                    propagator = np.einsum("ij,jk->ik", propagator, propagator)
                                record[f"finite_T{t}"] = np.log(np.linalg.norm(propagator,2))/t
                        records.append(record)
                        row.append(exponent)
                    samples.append(row)
                grid[:,fi,ei,ii] = np.mean(samples,axis=0)
    (ROOT/"results.json").write_text(json.dumps(records,allow_nan=False,separators=(',',':')))
    fig, axes = plt.subplots(4,3,figsize=(9,10),layout="constrained",sharex=True,sharey=True)
    for m, model in enumerate(MODELS):
        for fi, f in enumerate(FRACTIONS):
            ax=axes[m,fi]
            block=grid[m,fi]
            im=ax.imshow(block,origin="lower",vmin=grid.min(),vmax=grid.max(),cmap="viridis")
            for e,i in np.ndindex(block.shape):
                ax.text(i,e,f"{block[e,i]:.3f}",ha="center",va="center",
                        color="white" if im.norm(block[e,i])<.55 else "black")
            if m==0: ax.set_title(f"f = {f:g}")
            if fi==0: ax.set_ylabel(model+"\nVar E")
            if m==3: ax.set_xlabel("Var I")
            ax.set_xticks(range(3),[f"{v:.4f}" for v in VAR_I])
            ax.set_yticks(range(3),[f"{v:.4f}" for v in VAR_E])
    fig.colorbar(im,ax=axes,label="Largest exponent / model time")
    fig.suptitle("Perturbation decay under a fixed grating | 20 networks per cell")
    fig.savefig(ROOT/"exponents.png",dpi=160)
    for m in range(4): print(MODELS[m],grid[m,:,-1,-1])
    print("range",min(r['exponent'] for r in records),max(r['exponent'] for r in records))
    print([r for r in records if 'finite_T5' in r])


if __name__ == "__main__":
    main()
