"""Paired 20-PC forecasts with fixed, two-epoch and time-dependent maps."""
from pathlib import Path
from zipfile import ZipFile
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "01_modes"))
from modes import project20, run

TIMES = run.STARTS[run.DELAY][:-1]
GROUPS = {"fixed": np.zeros(24, int), "two": (TIMES >= 500).astype(int),
          "vary": np.arange(24)}


def estimate(train, groups, penalty):
    matrices, offsets = [], []
    for group in np.unique(groups):
        mask = groups == group
        a, b = run.regress(train[:, :-1][:, mask].reshape(-1, 20),
                           train[:, 1:][:, mask].reshape(-1, 20), penalty)
        matrices.append(a)
        offsets.append(b)
    return np.array(matrices)[groups], np.array(offsets)[groups]


def rollout(first, matrices, offsets):
    states = [first]
    for a, b in zip(matrices, offsets):
        states.append(states[-1] @ a.T + b)
    return np.stack(states, axis=1)


def decompose(a, rng):
    diagonal = np.diag(a.diagonal())
    off = a - diagonal
    u, s, v = np.linalg.svd(off)
    signal = (u[:, :2] * s[:2]) @ v[:2]
    residual = off - signal
    g = np.linalg.norm(residual) / np.sqrt(len(a))
    draws = rng.normal(size=(30, 20, 20)) / np.sqrt(20)
    null = draws.copy()
    null[:, np.arange(20), np.arange(20)] = 0
    null_s = np.linalg.svd(null, compute_uv=False)
    fraction = lambda vals: (vals[..., :2]**2).sum(-1) / (vals**2).sum(-1)
    return diagonal, signal, g * draws, dict(g=g, energy=fraction(s),
                                            null_energy=fraction(null_s).mean())


def diagnostics(mats, test, labels):
    means = np.stack([test[labels == j].mean(0) for j in range(8)])
    contrasts = means - means.mean(0)
    product = np.eye(20)
    stats = []
    norm = np.linalg.norm
    for t, a in enumerate(mats):
        product = a @ product
        stats.append([max(abs(np.linalg.eigvals(a))), norm(a, 2), norm(product, 2),
                      norm(contrasts[:, 0] @ product.T) / norm(contrasts[:, 0])])
    return np.array(stats)


def analyze(x, y, inner, valid, labels, rng):
    target = y[:, run.LATE].mean(1)
    train_target = x[:, run.LATE].mean(1)
    scores = {}
    def score(key, state):
        votes = run.readout(train_target, state) @ np.eye(8)[labels[0]]
        scores[key] = votes.argmax(1)
    score("observed", target)
    curves = []
    metrics = {}
    for model, groups in GROUPS.items():
        def loss(p):
            forecast = rollout(valid[:, 0], *estimate(inner, groups, p))
            return np.mean((forecast[:, 1:] - valid[:, 1:])**2)
        p = min(run.PENALTIES, key=loss)
        mats, offsets = estimate(x, groups, p)
        path = rollout(y[:, 0], mats, offsets)
        score(model, path[:, run.LATE].mean(1))
        curves.append(diagnostics(mats, y, labels[1]))
        metrics[model + "_penalty"] = p
        baseline = np.mean((y[:, 1:] - x.mean(0)[1:])**2)
        metrics[model + "_free"] = np.mean((path[:, 1:] - y[:, 1:])**2) / baseline
        if model == "fixed":
            d, low, random, stats = decompose(mats[0], rng)
            metrics.update(stats)
            # Refit each intercept using only training means.
            current = y[:, :-1].reshape(-1, 20) - x[:, :-1].mean((0, 1))
            future = y[:, 1:].reshape(-1, 20) - x[:, 1:].mean((0, 1))
            def error(matrix):
                return np.mean((current @ matrix.T - future)**2) / np.mean(future**2)
            metrics.update(diag=error(d), low=error(d+low), full=error(mats[0]),
                           synthetic=np.mean([error(d+low+r) for r in random]),
                           noise=np.mean([error(d+r) for r in random]))
        if model == "two":
            two = mats[[0, 8]]
    return scores, metrics, curves, mats, offsets, two


def main():
    sessions = json.loads((run.HERE / "results.json").read_text())["sessions"]
    rng_noise = np.random.default_rng(20261219)
    rows, data = [], []
    with ZipFile(run.ARCHIVE) as archive:
        for rec in sessions:
            name = rec["session"]
            rates, labels, info = run.read_session(archive, next(n for n in archive.namelist()
                                                                if Path(n).stem == name))
            assert rec["sha256"] == info["sha256"]
            rng = np.random.default_rng([run.SEED, int(name)])
            split = run.stratify(labels, rng)
            run.decode_periods(rates, labels, split, rng, run.SHUFFLES)
            predictions = {}
            for k in range(5):
                mask = split == k
                train = rates[~mask][:, run.DELAY]
                order = rng.permutation(len(train))
                rng.permuted(np.broadcast_to(np.arange(train.shape[1]), train.shape[:2]), axis=1)
                valid, inner = np.split(order, [len(order)//5])
                xi, yi, _ = project20(train[inner], train[valid])
                x, y, _ = project20(train, rates[mask][:, run.DELAY])
                scores, stats, curves, mats, offsets, two = analyze(
                    x, y, xi, yi, (labels[~mask], labels[mask]), rng_noise)
                for key, value in scores.items():
                    predictions.setdefault(key, np.zeros_like(labels))[mask] = value
                rows.append(dict(session=name, fold=k+1, train=len(x), **stats))
                data.append((curves, mats, offsets, two))
            for row in rows[-5:]:
                row.update({key+"_accuracy": run.balanced(labels, value)
                            for key, value in predictions.items()})
            print(name, flush=True)
    curves, mats, offsets, two = map(np.array, zip(*data))
    np.savez_compressed(HERE/"maps.npz", A=mats, b=offsets, two=two, curves=curves, times=TIMES)
    (HERE/"scores.json").write_text(json.dumps(rows, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
