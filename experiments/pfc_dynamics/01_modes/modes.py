"""Use the 01_delay train/test splits to compare observed and predicted cue contrasts."""
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
from scipy.linalg import eigh
from scipy.stats import kurtosis

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / '01_delay'))
import run


def project20(train, test):
    flat = train.reshape(-1, train.shape[-1])
    mean = flat.mean(axis=0)
    centered = flat - mean
    gram = centered.T @ centered
    n = len(gram)
    values, vectors = eigh(gram, subset_by_index=(n - 20, n - 1))
    basis = vectors[:, ::-1].copy()
    return (train - mean) @ basis, (test - mean) @ basis, values.sum() / gram.trace()


def penalty20(train, order):
    valid, inner = np.split(order, [len(order) // 5])
    x, y, _ = project20(train[inner], train[valid])
    def loss(penalty):
        pred = run.forecast(y[:, 0], *run.fit(x, penalty))
        return np.mean((pred[:, 1:] - y[:, 1:]) ** 2)
    return min(run.PENALTIES, key=loss)


def measure(a, test, labels):
    d = len(a)
    off = a[~np.eye(d, dtype=bool)]
    norm = np.linalg.norm
    stats = run.spectrum(a, test[:, 0], labels)
    stats.update(diag_mean=a.trace()/d, diag_energy=norm(a.diagonal())**2/norm(a)**2,
                 off_sd=off.std(), off_mean=off.mean(), excess=kurtosis(off),
                 mixed=int(((a.min(axis=0)<0) & (a.max(axis=0)>0)).sum()))
    # First window and 900 ms later. Group by true location only after fitting.
    means = np.stack([test[labels == k].mean(axis=0) for k in range(8)])
    contrasts = (means - means.mean(axis=0)).transpose(1, 0, 2)
    spaces = []
    for steps in (4, 18):
        power = np.linalg.matrix_power(a, steps)
        _, singular, right = np.linalg.svd(power)
        space = right[:d//4].T
        spaces.append(space)
        stats[f'best_{steps}'] = singular[0]
        stats[f'cue_{steps}'] = norm(contrasts[0] @ power.T) / norm(contrasts[0])
        for t in (0, 18):
            stats[f'align_{steps}_{t}'] = norm(contrasts[t] @ space)**2 / norm(contrasts[t])**2
    stats["overlap"] = norm(spaces[0].T @ spaces[1])**2 / (d // 4)
    return stats


def main():
    sessions = json.loads((run.HERE/'results.json').read_text())['sessions']
    results = []
    with ZipFile(run.ARCHIVE) as archive:
        for record in sessions:
            session = record['session']
            name = next(n for n in archive.namelist() if Path(n).stem == session)
            rates, labels, info = run.read_session(archive, name)
            assert info['sha256'] == record['sha256']
            rng = np.random.default_rng([run.SEED, int(session)])
            folds = run.stratify(labels, rng)
            run.decode_periods(rates, labels, folds, rng, run.SHUFFLES)
            for fold, reference in enumerate(record['random_folds']['folds']):
                mask = folds == fold
                train, test = rates[~mask][:, run.DELAY], rates[mask][:, run.DELAY]
                order = rng.permutation(len(train))
                rng.permuted(np.broadcast_to(np.arange(train.shape[1]), train.shape[:2]), axis=1)
                for d, project in [(10, run.project), (20, project20)]:
                    penalty = reference['penalty'] if d == 10 else penalty20(train, order)
                    x, y, variance = project(train, test)
                    a, b = run.fit(x, penalty)
                    stats = measure(a, y, labels[mask])
                    if d == 10:
                        np.testing.assert_allclose(stats['gain'], reference['gain'], atol=1e-7)
                        np.testing.assert_allclose(stats['task_gain'], reference['task_gain'], atol=1e-7)
                    results.append(dict(session=session, fold=fold+1, d=d, A=a.tolist(),
                                        b=b.tolist(), variance=variance, penalty=penalty, **stats))
            print(session, flush=True)
    (HERE/'fits.json').write_text(json.dumps(results, default=float, allow_nan=False))


if __name__ == '__main__':
    main()
