"""Parameter slices of paired E/I spectra, with no interpolation of eigenvalues."""
import json
from pathlib import Path

import numpy as np

from run import render, progress, spectrum

N = 64
NOISE = np.random.default_rng(20261204).standard_normal((N, N))
COUNTS = [1, 4, 8, 16, 24, 32, 40, 48, 56, 60, 63]
ALPHAS = [.04, .08, .16, .32, .56, 1, 1.8, 3.2, 6.4, 12.5, 25]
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
    return [[round(z.real, 6), round(z.imag, 6) if z.imag >= 1e-6 else float(z.imag)]
            for z in upper]


def write_grid():
    grid = []
    default_pairs = []
    for ne in COUNTS:
        for alpha in ALPHAS:
            reference = spectra(ne, alpha, 0)[1]
            raw_spectra = []
            for mean in MEANS:
                raw, balanced = spectra(ne, alpha, mean)
                # Row balance makes the spectrum independent of column means.
                distances = abs(reference[:, None] - balanced)
                assert distances.min(axis=1).max() < 1e-7
                assert len(set(distances.argmin(axis=1))) == N
                raw_spectra.append(pack(raw))
                if ne == 48 and alpha == .08:
                    default_pairs.append((raw, reference))
            grid.append(dict(raw=raw_spectra, balanced=pack(reference)))
    data = dict(n=N, counts=COUNTS, alphas=ALPHAS, means=MEANS, grid=grid)
    Path(__file__).with_name("mean-data.js").write_text(
        "const spectrumGrid=" + json.dumps(data, separators=(',', ':')) + ";\n")
    return default_pairs


def animate(name, parameters, scan_mean, pairs=None):
    if pairs is None:
        pairs = [spectra(*p) for p in parameters]
    limit = max(np.abs(pairs).max(), 1.2) * 1.12
    peaks = np.abs(pairs).max(axis=2)
    x = [p[2] if scan_mean else p[0]/N for p in parameters]
    labels = ["Mean balance", "Row balance"]
    colors = ["#447882", "#856888"]

    def draw(fig, k):
        ne, alpha, mu_e = parameters[k]
        mu_i = -ne * mu_e / (N - ne)
        progress(fig, ("μE" if scan_mean else "f", f"{x[k]:.4f}", k/(len(x)-1)),
                 fixed=f"f = {ne/N:.3f}    α = {alpha:g}    μE = {mu_e:.4f}    μI = {mu_i:.4f}")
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
        trend.set(xlabel="μE" if scan_mean else "f", ylabel="ρ = max |λ|")
        trend.legend(loc="upper left", fontsize=8)

    render(name, range(len(parameters)), draw)


if __name__ == "__main__":
    pairs = write_grid()
    animate("05-row-balance", [(48, .08, m) for m in MEANS], True, pairs)
    animate("06-mean-scan", [(ne, 1, .05) for ne in range(1,N)], False)
