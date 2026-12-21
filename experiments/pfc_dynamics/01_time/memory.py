"""Paired Hebbian loads, background strengths and cue corruptions."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import hadamard

from time_fit import project20, diagnostics, estimate, GROUPS, rollout

HERE = Path(__file__).resolve().parent
N = 128
LOADS = [1, 4, 8, 12, 16]
NOISE = [0.125, 0.25, 0.375]
BACKGROUNDS = [0., 0.4, 0.8]


def evolve(w, cues, steps):
    state = cues.copy()
    path = [state]
    for _ in range(steps):
        state = .75 * state + .25 * np.tanh(state @ w.T)
        path.append(state)
    return np.stack(path, axis=1)


def train_maps(w, patterns, order):
    # 48 training and 16 test trajectories per pattern at 25% corruption.
    targets = np.repeat(patterns, 64, axis=0)
    labels = np.repeat(np.arange(8), 64)
    cues = targets * np.where(order < 32, -1, 1)
    path = evolve(w, cues, 24)
    test = np.arange(len(path)) % 4 == 0
    x, y, _ = project20(path[~test], path[test])
    stats = {}
    for group in ("fixed", "vary"):
        mats, b = estimate(x, GROUPS[group], .01)
        gains = diagnostics(mats, y, labels[test])
        predicted = rollout(y[:, 0], mats, b)
        centers = np.stack([x[labels[~test] == j, -1].mean(0) for j in range(8)])
        def classify(states):
            dist = np.linalg.norm(states[:, None] - centers, axis=2)
            return np.mean(dist.argmin(1) == labels[test])
        spaces = []
        for length in (4,18):
            product = np.linalg.multi_dot(list(mats[:length][::-1]))
            spaces.append(np.linalg.svd(product)[2][:5])
        overlap = np.linalg.norm(spaces[0] @ spaces[1].T)**2 / 5
        stats[group] = dict(overlap=overlap, curve=gains.tolist(), actual=classify(y[:, -1]),
                            forecast=classify(predicted[:, -1]))
    return stats


def simulate(w, patterns, rank):
    p = len(patterns)
    target = np.tile(np.repeat(patterns, 4, axis=0), (3, 1))
    cues = np.concatenate([patterns[:, None] * np.where(rank[:p] < int(f*N), -1, 1)
                           for f in NOISE]).reshape(-1, N)
    path = evolve(w, cues, 160)
    overlap = np.einsum("bti,bi->bt", path, target)/N
    correct = np.mean(path * target[:, None] > 0, axis=2)
    # Last five samples must meet both conditions. First sustained crossing through endpoint.
    ok = (correct >= .95) & (overlap >= .5)
    success = ok[:, -5:].all(axis=1)
    last_bad = np.where(ok, -1, np.arange(ok.shape[1])).max(axis=1)
    times = (last_bad+1)*.25
    result = []
    for f, indices in zip(NOISE, np.split(np.arange(len(cues)), 3)):
        passed = success[indices]
        speeds = times[indices][passed]
        result.append(dict(flip=f, recall=passed.mean(),
                           reliable=int((passed.reshape(p, 4).sum(1)>=3).sum()),
                           fast=int((speeds<=3).sum()), slow=int((speeds>3).sum()),
                           time_sum=speeds.sum(), agreement=correct[indices,-1].mean()))
    return result


def main():
    rows = []
    null_rng = np.random.default_rng(20261220)
    radii = [max(abs(np.linalg.eigvals(null_rng.normal(size=(N,N))/np.sqrt(N)))) for _ in range(100)]
    edge = np.quantile(radii, .95)
    for seed in range(20261209, 20261219):
        rng = np.random.default_rng(seed)
        independent = rng.choice([-1., 1.], size=(16, N))
        orthogonal = hadamard(N)[rng.permutation(N)[:16]] * rng.choice([-1., 1.], N)
        gaussian = rng.normal(size=(N,N)) / np.sqrt(N)
        rank = rng.random((16,4,N)).argsort().argsort()
        order = rng.random((512,N)).argsort().argsort()
        for family, bank in [("independent", independent), ("orthogonal", orthogonal),
                             ("mixed", orthogonal), ("moderate", orthogonal)]:
            for p in ([8] if family in ("mixed", "moderate") else LOADS):
                patterns = bank[:p]
                weights = np.full(p, 1.5)
                if family in ("mixed", "moderate"):
                    weights[::2], weights[1::2] = (1.2, 1.8) if family == "mixed" else (1.35, 1.65)
                hebb = (patterns.T * weights) @ patterns / N
                for g in BACKGROUNDS:
                    w = hebb + g * gaussian
                    eig = np.linalg.eigvals(w)
                    row = dict(seed=seed, family=family, p=p, g=g,
                               spectrum=np.column_stack([eig.real,eig.imag]).tolist(),
                               edge=g*edge, outside=int((np.abs(eig)>g*edge+1e-9).sum()),
                               k=int((eig.real > 1+1e-9).sum()),
                               recall=simulate(w, patterns, rank))
                    if p == 8:
                        row["blank"] = simulate(g * gaussian, patterns, rank)
                        row["fit"] = train_maps(w, patterns, order)
                    if family in ("mixed", "moderate"):
                        for key, idx in [("weak", slice(0,None,2)), ("strong",slice(1,None,2))]:
                            row[key] = simulate(w, patterns[idx], rank[idx])
                    rows.append(row)
        print(seed, flush=True)
    (HERE/"memory.json").write_text(json.dumps(rows, default=float, allow_nan=False))


if __name__ == "__main__":
    main()
