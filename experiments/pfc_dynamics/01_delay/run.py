"""Decode eight cue locations and test free-running linear dynamics per session."""

import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat
from scipy.linalg import eigh, solve

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[2] / "vendor/pfc/dryad-475316.zip"
SEED = 20261213
STARTS = np.arange(-500, 1450, 50)
DELAY = (STARTS >= 100) & (STARTS < 1350)
LATE = (STARTS[DELAY] >= 1000) & (STARTS[DELAY] < 1300)
PERIODS = {"baseline": (-300, 0), "early": (100, 300), "late": (1000, 1300),
           "late_200ms": (1000, 1200)}
POSITIONS = np.arange(8)
PENALTIES = (0.0001, 0.01, 0.1, 1.0)
SHUFFLES = 100


def read_session(archive, name):
    raw = archive.read(name)
    data = loadmat(BytesIO(raw), simplify_cells=True)
    spikes = data["spks"]
    status = data["stopCondition"]
    labels = data["cueAngIdx"].astype(int) - 1
    n_trials, n_times, n_units = spikes.shape
    if n_trials != len(labels) or n_times != 1950 or spikes.max() > 1:
        raise ValueError(f"{name}: unexpected spike raster")
    np.testing.assert_array_equal(data["tc"], np.arange(-499.5, 1450))
    np.testing.assert_array_equal(data["isCorr"], status == "correct")
    np.testing.assert_allclose(data["cueAng"], (labels - 3) * np.pi / 4, atol=1e-7)
    include = np.isin(status, ("correct", "incorrect"))
    y = labels[include]
    counts = np.bincount(y)
    if len(counts) != 8 or counts.min() < 5:
        raise ValueError(f"{name}: incomplete directions for five-fold evaluation")
    # MATLAB arrays are column-major. Average disjoint 50 ms bins before indexing trials.
    binned = spikes.reshape(n_trials, 50, len(STARTS), n_units, order="F")
    rates = binned.sum(axis=1, dtype=np.uint16).astype(float) * 20
    np.testing.assert_array_equal(rates[:, 10], 20 * spikes[:, 500:550].sum(axis=1))
    info = dict(session=Path(name).stem, sha256=sha256(raw).hexdigest(), units=n_units,
                trials=n_trials, included=len(y), by_position=counts.tolist(),
                outcomes=dict(Counter(status.tolist())))
    return np.ascontiguousarray(rates[include]), y, info


def stratify(y, rng):
    folds = np.empty(len(y), dtype=int)
    for label in POSITIONS:
        indices = rng.permutation(np.flatnonzero(y == label))
        folds[indices] = np.arange(len(indices)) % 5
    return folds


def balanced(y, predicted):
    return np.mean([np.mean(predicted[y == label] == label, axis=0) for label in POSITIONS], axis=0)


def readout(train, test, *, centered=False):
    """Ridge map from training one-hot labels to test scores."""
    center = train.mean(axis=0)
    x = train - center
    gram = x.T @ x
    penalty = np.trace(gram) / len(gram)
    if penalty <= 0:
        raise ValueError("No variation in readout inputs")
    # In the centered diagnostic, test is already relative to its training prediction.
    data = test if centered else test - center
    weights = solve(gram + penalty * np.eye(len(gram)), data.T, assume_a="pos")
    return weights.T @ x.T + (0 if centered else 1 / len(x))


def decode_periods(rates, y, folds, rng, repeats):
    # Permute within held-out groups, preserving all class counts and fold membership.
    targets = np.tile(y[:, None], (1, repeats + 1))
    if repeats:
        for fold in range(5):
            idx = folds == fold
            targets[idx, 1:] = rng.permuted(targets[idx, 1:], axis=0)
    indicators = np.eye(8)[targets].reshape(len(y), -1)
    results = {}
    for name, (first, last) in PERIODS.items():
        x = rates[:, (STARTS >= first) & (STARTS < last)].mean(axis=1)
        predicted = np.empty_like(targets)
        for fold in range(5):
            test = folds == fold
            scores = readout(x[~test], x[test]) @ indicators[~test]
            predicted[test] = scores.reshape(test.sum(), -1, 8).argmax(axis=2)
        hits = predicted == targets
        per_trial_weight = 1 / np.bincount(y)[targets] / 8
        acc = (hits * per_trial_weight).sum(axis=0)
        results[name] = dict(accuracy=acc[0])
        if repeats:
            results[name].update(shuffled_mean=acc[1:].mean(),
                                 shuffled_q95=np.quantile(acc[1:], 0.95))
    return results


def project(train, test):
    """Center and choose ten orthonormal directions using training trials only."""
    flat = train.reshape(-1, train.shape[-1])
    center = flat.mean(axis=0)
    centered = flat - center
    gram = centered.T @ centered
    n = len(gram)
    values, basis = eigh(gram, subset_by_index=(n - 10, n - 1))
    basis = np.ascontiguousarray(basis[:, ::-1])
    return (train - center) @ basis, (test - center) @ basis, values.sum() / gram.trace()


def regress(current, future, penalty, diagonal=False):
    x = current - current.mean(axis=0)
    y = future - future.mean(axis=0)
    gram = x.T @ x
    reg = penalty * np.trace(gram) / len(gram)
    if diagonal:
        a = np.diag((x * y).sum(axis=0) / (gram.diagonal() + reg))
    else:
        a = solve(gram + reg * np.eye(len(gram)), x.T @ y, assume_a="pos").T
    return a, future.mean(axis=0) - a @ current.mean(axis=0)


def fit(states, penalty, diagonal=False):
    current = states[:, :-1].reshape(-1, states.shape[-1])
    future = states[:, 1:].reshape(current.shape)
    return regress(current, future, penalty, diagonal)


def forecast(start, a, b):
    # Only the first observed state is passed to the predictor.
    path = [start]
    for _ in range(DELAY.sum() - 1):
        path.append(path[-1] @ a.T + b)
    return np.stack(path, axis=1)


def choose_penalty(train, rng):
    # Keep entire trials apart, including for the inner PCA and validation split.
    order = rng.permutation(len(train))
    valid, inner = np.split(order, [len(order) // 5])
    x, y, _ = project(train[inner], train[valid])
    best = {}
    for diagonal in (False, True):
        losses = []
        for penalty in PENALTIES:
            prediction = forecast(y[:, 0], *fit(x, penalty, diagonal))
            losses.append(np.mean((prediction[:, 1:] - y[:, 1:]) ** 2))
        best[diagonal] = PENALTIES[np.argmin(losses)]
    return best


def swap_cost(predicted, observed, labels):
    """Expected increase in SSE if predictions are reassigned within each label."""
    cost = 0.0
    for label in np.unique(labels):
        group = labels == label
        p = predicted[group]
        z = observed[group]
        # Mean over all permutations including identity, with squared norms canceling.
        cost += 2 * np.sum((p - p.mean(axis=0)) * (z - z.mean(axis=0)))
    return cost


def fit_fold(train, test, rng):
    penalties = choose_penalty(train, rng)
    x, y, retained = project(train, test)
    first = y[:, 0]
    a, b = fit(x, penalties[False])
    mean_path = x.mean(axis=0)
    times = np.broadcast_to(np.arange(x.shape[1]), x.shape[:2])
    shuffled = x[np.arange(len(x))[:, None], rng.permuted(times, axis=1)]
    predictions = {
        "time_mean": np.broadcast_to(mean_path, y.shape),
        "hold": np.broadcast_to(first[:, None], y.shape),
        "diagonal": forecast(first, *fit(x, penalties[True], diagonal=True)),
        "transition": forecast(first, a, b),
        "shuffled_time": forecast(first, *fit(shuffled, penalties[False])),
        "residual": mean_path + forecast(first - mean_path[0], *fit(x - mean_path, penalties[False])),
    }
    errors = {name: ((pred - y) ** 2).sum(axis=(0, 2)) for name, pred in predictions.items()}
    late_pred = predictions["transition"][:, LATE]
    # Suppress both the intercept and the shared training trajectory. The same
    # linear readout then tests direction even when the predicted norm collapses.
    delta = first - x[:, 0].mean(axis=0)
    centered = forecast(delta, a, np.zeros_like(b))[:, LATE].mean(axis=1)
    direct, _ = regress(x[:, 0], x[:, LATE].mean(axis=1), 0.1)
    late = x[:, LATE].mean(axis=1)
    features = {
        "observed": y[:, LATE].mean(axis=1),
        "transition": late_pred.mean(axis=1),
        "direct": late.mean(axis=0) + delta @ direct.T,
        "residual": predictions["residual"][:, LATE].mean(axis=1),
        "centered_observed": y[:, LATE].mean(axis=1) - late.mean(axis=0),
        "centered_transition": centered,
        "centered_direct": delta @ direct.T,
    }
    stats = dict(variance_retained=retained, penalty=penalties[False],
                 diagonal_penalty=penalties[True])
    return x, y, predictions["transition"], features, errors, stats, a


def spectrum(a, initial, labels):
    """Diagnostic on the fitted matrix and the held-out starting contrasts."""
    eig = np.linalg.eigvals(a)
    means = np.stack([initial[labels == label].mean(axis=0) for label in np.unique(labels)])
    contrasts = (means - means.mean(axis=0)).T
    norm = np.linalg.norm(contrasts)
    powers = [np.linalg.matrix_power(a, k) for k in range(1, 11)]
    gains = [np.linalg.norm(m, 2) for m in powers]
    task = [np.linalg.norm(m @ contrasts) / norm for m in powers]
    return dict(eigenvalues=np.column_stack([eig.real, eig.imag]).tolist(),
                rho=np.abs(eig).max(), gain=gains, task_gain=task)


def task_projection(train, train_labels, test_labels, observed, predicted):
    """Score held-out trajectories on position axes learned from late training activity."""
    late = train[:, LATE].mean(axis=1)
    means = np.stack([late[train_labels == label].mean(axis=0) for label in POSITIONS])
    axes = means - means.mean(axis=0)
    axes /= np.linalg.norm(axes, axis=1, keepdims=True)
    # Subtract the mean over candidate directions to cancel non-specific activity.
    contrast = (axes - axes.mean(axis=0))[test_labels]
    baseline = train.mean(axis=0)
    return np.stack([np.einsum("ntd,nd->nt", states - baseline, contrast)
                     for states in (observed, predicted)], axis=1)


def evaluate(rates, y, assignment, rng):
    errors = Counter()
    folds = []
    reads = {}
    within_cost = across_cost = 0.0
    projection = np.empty((len(y), 2, int(DELAY.sum())))
    for fold in range(5):
        test = assignment == fold
        x, z, prediction, features, losses, stats, a = fit_fold(
            rates[~test][:, DELAY], rates[test][:, DELAY], rng)
        stats.update(spectrum(a, z[:, 0], y[test]))
        within_cost += swap_cost(prediction[:, LATE], z[:, LATE], y[test])
        across_cost += swap_cost(prediction[:, LATE], z[:, LATE], np.zeros(test.sum()))
        projection[test] = task_projection(x, y[~test], y[test], z, prediction)
        errors.update(losses)
        folds.append(stats)
        late_train = x[:, LATE].mean(axis=1)
        for name, late in features.items():
            mapping = readout(late_train, late, centered=name.startswith("centered_"))
            score = mapping @ np.eye(8)[y[~test]]
            reads.setdefault(name, np.empty_like(y))[test] = score.argmax(axis=1)
        score = readout(x[:, 0], z[:, 0]) @ np.eye(8)[y[~test]]
        reads.setdefault("initial", np.empty_like(y))[test] = score.argmax(axis=1)
    reference = errors["time_mean"]
    skill = {name: 1 - loss[LATE].sum() / reference[LATE].sum() for name, loss in errors.items()}
    curves = {name: (1 - loss[1:] / reference[1:]).tolist() for name, loss in errors.items()}
    observed, predicted = np.mean([projection[y == label].mean(axis=0) for label in POSITIONS], axis=0)
    return dict(folds=folds, late_skill=skill, skill_by_step=curves,
                projection_hz=dict(observed=observed.tolist(), transition=predicted.tolist()),
                swap_within_cost=within_cost / reference[LATE].sum(),
                swap_all_cost=across_cost / reference[LATE].sum(),
                readout={name: balanced(y, labels) for name, labels in reads.items()})


def analyze(archive, name):
    rates, y, info = read_session(archive, name)
    rng = np.random.default_rng([SEED, int(info["session"])])
    folds = stratify(y, rng)
    info["decode"] = decode_periods(rates, y, folds, rng, SHUFFLES)
    info["random_folds"] = evaluate(rates, y, folds, rng)
    blocks = np.arange(len(y)) * 5 // len(y)
    info["blocked_decode"] = decode_periods(rates, y, blocks, rng, 0)
    info["continuous_blocks"] = evaluate(rates, y, blocks, rng)
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, nargs="?", default=ARCHIVE)
    args = parser.parse_args()
    sessions = []
    with ZipFile(args.archive) as archive:
        files = sorted(n for n in archive.namelist() if n.endswith(".mat"))
        if len(files) != 25 or len(set(files)) != 25:
            raise ValueError("Expected the 25 MAT files of Dryad version 475316")
        for name in files:
            result = analyze(archive, name)
            sessions.append(result)
            print(name, result["included"], round(result["decode"]["late"]["accuracy"], 3),
                  round(result["random_folds"]["late_skill"]["transition"], 5), flush=True)
    output = dict(version=475316, seed=SEED, shuffles=SHUFFLES, sessions=sessions)
    target = HERE / "results.json"
    with NamedTemporaryFile(mode="w", dir=HERE, delete=False) as temp:
        json.dump(output, temp, allow_nan=False, indent=2)
        temp.write("\n")
    Path(temp.name).replace(target)
