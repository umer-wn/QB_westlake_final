"""Generate four GIFs of synthetic random-matrix spectra."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from PIL import Image

OUT = Path(__file__).resolve().parent
RADIUS = 0.8
SEED = 20261201
SIZES = [32, 48, 64, 96, 128, 192, 256]
ALPHAS = np.unique(np.r_[np.geomspace(0.04, 25, 65), 1])
plt.rcParams.update({
    "figure.facecolor": "#0b1220", "axes.facecolor": "#101c2c",
    "axes.edgecolor": "#52667c", "axes.labelcolor": "#a6bbcf",
    "xtick.color": "#a6bbcf", "ytick.color": "#a6bbcf",
    "text.color": "#e5f3ff", "font.size": 9, "legend.frameon": False,
    "savefig.facecolor": "#0b1220",
})


def render(name, parameters, draw):
    frames = []
    for parameter in parameters:
        fig = plt.figure(figsize=(10, 4), dpi=90, layout="constrained")
        draw(fig, parameter)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB"))
        plt.close(fig)
    frames[0].save(
        OUT / f"{name}.gif", save_all=True, append_images=frames[1:],
        duration=[60] * (len(frames) - 1) + [850], loop=0,
    )


def spectrum(ax, values, radius, limit, title, inner=None):
    ax.scatter(values.real, values.imag, s=5, alpha=0.72, color="#52e3ff", linewidths=0)
    ax.add_patch(Circle((0, 0), radius, fill=False, color="#ffcb76", lw=0.8))
    if inner is not None:
        ax.add_patch(Circle((0, 0), inner, fill=False, color="#e49cff", ls="--"))
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal",
           xlabel="Re", ylabel="Im")
    ax.text(0.04, 0.95, title, transform=ax.transAxes, va="top", fontsize=8)
    ax.axhline(0, color="#52667c", lw=0.4, zorder=0)
    ax.axvline(0, color="#52667c", lw=0.4, zorder=0)


def radial(ax, samples):
    ax.plot([0, 1], [0, 1], color="#ffcb76", ls="--", label="Circular law")
    for label, values in samples:
        area = np.sort(np.abs(values) ** 2)
        ranks = np.arange(1, len(area) + 1) / len(area)
        at_one = np.clip(area, 0, 1)
        deviation = max(np.max(ranks - at_one), np.max(at_one - (ranks - 1 / len(area))))
        ax.step(np.r_[0, area, max(1.3, area[-1])], np.r_[0, ranks, 1], where="post",
                label=f"{label} (D={deviation:.3f})")
    ax.set(xlim=(0, 1.3), ylim=(0, 1.03), xlabel="(|λ| / R)²",
           ylabel="Cumulative fraction")
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(alpha=0.2)


def inner_ratio(fraction, alpha):
    return np.sqrt(np.minimum(1 / alpha, 1) / (fraction / alpha + 1 - fraction))


def balanced_spectra(noise, fraction, alpha):
    n = len(noise)
    ne = round(n * fraction)
    f = ne / n
    relative = np.where(np.arange(n) < ne, 1 / np.sqrt(alpha), 1)
    spreads = relative * RADIUS / np.sqrt(n * np.mean(relative**2))
    centered = noise * spreads
    centered -= centered.mean(axis=1, keepdims=True)
    means = np.where(np.arange(n) < ne, 1 - f, -f) / np.sqrt(n)

    def bulk(weights):
        values = np.linalg.eigvals(weights)
        return np.delete(values, np.argmin(np.abs(values)))

    return bulk(centered), bulk(centered + means)


def main():
    rng = np.random.default_rng(SEED)
    n = 128
    noise = rng.standard_normal((n, n))
    base = np.linalg.eigvals(noise / np.sqrt(n))

    def scale(fig, radius):
        left, right = fig.subplots(1, 2)
        fig.suptitle(f"S {n}     σ {radius / np.sqrt(n):.4f}     R {radius:.2f}", x=0.02, ha="left", fontfamily="monospace")
        spectrum(left, radius * base, radius, 1.65, "λ")
        spectrum(right, base, 1, 1.3, "λ / R")

    render("01-scale", np.linspace(0.25, 1.4, 65), scale)

    clouds = {
        size: np.concatenate([
            np.linalg.eigvals(rng.standard_normal((size, size)) / np.sqrt(size))
            for _ in range(8)
        ])
        for size in SIZES
    }
    for cloud in clouds.values():
        rng.shuffle(cloud)

    prior_clouds = {size: [clouds[smaller] for smaller in SIZES if smaller < size]
                    for size in SIZES}

    def finite_size(fig, parameter):
        size, count = parameter
        grid = fig.add_gridspec(1, 2, width_ratios=[1.35, 1])
        left, right = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])
        sigma = RADIUS / np.sqrt(size)
        values = np.concatenate([*prior_clouds[size], clouds[size][:count]])
        spectrum(left, values, 1, 1.28, "λ / R")
        radial(right, [("Samples", values)])
        fig.suptitle(f"S {size:<3}    σ {sigma:.4f}    R {RADIUS:.2f}    n {len(values)}",
                     x=0.02, ha="left", fontfamily="monospace")

    # Keep existing points as each matrix size contributes another batch.
    size_frames = [(size, count) for size in SIZES for count in
                   np.linspace(32, len(clouds[size]), 16, dtype=int)]
    render("02-finite-size", size_frames, finite_size)

    alpha_grid = np.geomspace(ALPHAS[0], ALPHAS[-1], 161)
    fraction_grid = np.linspace(0.05, 0.95, 151)
    ratios = inner_ratio(fraction_grid[None, :], alpha_grid[:, None])

    def ei_map(fig, parameter):
        fraction, alpha = parameter
        left, middle, right = fig.subplots(1, 3)
        ne = round(n * fraction)
        f = ne / n
        ratio = inner_ratio(f, alpha)
        mesh = left.pcolormesh(fraction_grid, alpha_grid, ratios, vmin=0, vmax=1,
                               shading="auto", cmap="viridis")
        left.axhline(1, color="white", ls=":", lw=1)
        left.scatter(f, alpha, fc="white", ec="black", s=45)
        left.set(xlabel="Excitatory fraction f", ylabel="Variance ratio alpha", yscale="log")
        fig.colorbar(mesh, ax=left, label="Inner scale / R")
        _, values = balanced_spectra(noise, f, alpha)
        spectrum(middle, values / RADIUS, 1, 1.3, "λ / R", ratio)
        edges = np.linspace(0, 1.4, 12)
        counts, _ = np.histogram(np.abs(values / RADIUS), bins=edges)
        density = counts / (len(values) * np.pi * np.diff(edges**2))
        right.stairs(density, edges, color="#52e3ff")
        right.hlines(1 / np.pi, 0, 1, color="#ffcb76", ls="--")
        right.axvline(ratio, color="#e49cff", ls="--")
        right.set(xlim=(0, 1.4), ylim=(0, 4.5), xlabel="Normalized radius",
                  ylabel="Area density")
        fig.suptitle(f"f {f:.3f}    α {alpha:.3f}    R {RADIUS:.2f}    Rinner/R {ratio:.3f}",
                     x=0.02, ha="left", fontfamily="monospace")

    fractions = np.linspace(0.12, 0.88, 49)
    path = [(f, 0.08) for f in fractions] + [(0.88, a) for a in np.unique(np.r_[np.geomspace(0.08, 25, 57)[1:], 1])]
    render("03-ei-map", path, ei_map)

    _, equal = balanced_spectra(noise, 0.5, 1)

    def controls(fig, alpha):
        left, middle, right = fig.subplots(1, 3)
        zero_mean, ei = balanced_spectra(noise, 0.5, alpha)
        spectrum(left, equal / RADIUS, 1, 1.3, "Equal variance")
        spectrum(middle, ei / RADIUS, 1, 1.3, "Scanned variance")
        radial(right, [("Equal variance", equal / RADIUS),
                       ("Scanned E/I", ei / RADIUS),
                       ("Matched zero mean", zero_mean / RADIUS)])
        fig.suptitle(f"f 0.500    α {alpha:.3f}    R {RADIUS:.2f}",
                     x=0.02, ha="left", fontfamily="monospace")

    render("04-controls", ALPHAS, controls)


if __name__ == "__main__":
    main()
