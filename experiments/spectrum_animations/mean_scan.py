"""Parameter slices of paired E/I spectra, with no interpolation of eigenvalues."""
import json
from pathlib import Path

import numpy as np

from run import render, progress, spectrum

N = 64
NOISE = np.random.default_rng(20261204).standard_normal((N, N))
COUNTS = list(range(N))  # f=0 is the single-population zero-mean reference.
ANCHORS = [.04, .08, .16, .32, .56, 1, 1.8, 3.2, 6.4, 12.5, 25]
# Keep the original settings exactly, with near-uniform spacing in log(alpha).
positions = np.rint(127 * np.log(np.array(ANCHORS)/.04) / np.log(25/.04)).astype(int)
ALPHAS = np.exp(np.interp(np.arange(128), positions, np.log(ANCHORS)))
ALPHAS[positions] = ANCHORS
ALPHAS = ALPHAS.tolist()
MEANS = np.linspace(0, .20, 128).tolist()


def spectra(ne, alpha, mu_e):
    mu_i = -ne * mu_e / (N - ne)
    is_e = np.arange(N) < ne
    means = np.where(is_e, mu_e, mu_i)
    spread = np.where(is_e, 1, np.sqrt(alpha))
    random = NOISE * spread / np.linalg.norm(spread)
    raw = random + means
    balanced = random - random.mean(axis=1, keepdims=True) + means
    assert abs(means.sum()) < 1e-12 and np.max(abs(balanced.sum(axis=1))) < 1e-12
    return np.linalg.eigvals(raw), np.linalg.eigvals(balanced)


def pack(values):
    # Real matrices have conjugate pairs. Save only the upper half-plane.
    upper = values[values.imag >= 0]
    assert len(upper) + np.count_nonzero(upper.imag) == N
    return [[float(z.real), float(z.imag)] for z in upper]


def generate():
    data = dict(n=N, counts=COUNTS, alphas=ALPHAS, means=MEANS,
                noise=NOISE.tolist(), presets={})
    scans = [
        ("me", "05-row-balance", [(48, .08, m) for m in MEANS]),
        ("ne", "06-mean-scan", [(ne, 1, MEANS[32]) for ne in COUNTS]),
        ("va", "07-variance-scan", [(48, a, MEANS[32]) for a in ALPHAS]),
    ]
    for axis, name, parameters in scans:
        pairs = [spectra(*p) for p in parameters]
        if axis == "me":
            reference = pairs[0][1]
            for _, balanced in pairs:
                distances = abs(reference[:, None] - balanced)
                assert distances.min(axis=1).max() < 1e-7
                assert len(set(distances.argmin(axis=1))) == N
            pairs = [(raw, reference) for raw, _ in pairs]
        ne, alpha, mean = parameters[0]
        data["presets"][axis] = dict(
            start=dict(ne=COUNTS.index(ne), va=ALPHAS.index(alpha), me=MEANS.index(mean)),
            frames=[[pack(raw), pack(row)] for raw, row in pairs])
        animate(name, parameters, axis, pairs)
    Path(__file__).with_name("mean-data.js").write_text(
        "const spectrumGrid=" + json.dumps(data, separators=(',', ':')) + ";\n")


def animate(name, parameters, axis, pairs):
    limit = max(np.abs(pairs).max(), 1.2) * 1.12
    peaks = np.abs(pairs).max(axis=2)
    x = [dict(me=m, ne=ne/N, va=a)[axis] for ne, a, m in parameters]
    label = dict(me="μE", ne="f", va="α")[axis]
    labels = ["Mean balance", "Row balance"]
    colors = ["#447882", "#856888"]

    def draw(fig, k):
        ne, alpha, mu_e = parameters[k]
        mu_i = -ne * mu_e / (N - ne)
        progress(fig, (label, f"{x[k]:.4f}", k/(len(x)-1)),
                 fixed=("f = 0   zero-mean reference   α = 1   no E columns" if ne == 0 else
                        f"f = {ne/N:.3f}    α = {alpha:.5g}    μE = {mu_e:.4f}    μI = {mu_i:.4f}"))
        left, middle, trend = fig.subplots(1, 3)
        for j, ax in enumerate((left, middle)):
            values = pairs[k][j]
            spectrum(ax, values, 1, limit, "")
            outer = values[np.isclose(abs(values), peaks[k,j])]
            ax.scatter(outer.real, outer.imag, s=48, facecolors="none", edgecolors=colors[j])
            ax.set_title(f"{labels[j]}   ρ = {peaks[k,j]:.3f}", color=colors[j])
            trend.plot(x, peaks[:,j], color=colors[j], label=labels[j])
            trend.scatter(x[k], peaks[k,j], color=colors[j], zorder=4)
        trend.axhline(1, color="#a18160", ls=":", lw=1)
        trend.axvline(x[k], color="#a4adb3", lw=.8)
        trend.set(xlabel=label, ylabel="ρ = max |λ|")
        if axis == "va":
            trend.set_xscale("log")
            trend.set_xticks([.04, .2, 1, 5, 25], ["0.04", "0.2", "1", "5", "25"])
        if axis == "me":
            trend.legend(loc="upper left", fontsize=8)

    render(name, range(len(parameters)), draw)


if __name__ == "__main__":
    generate()
