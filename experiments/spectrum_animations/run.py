"""Generate spectrum GIFs of synthetic random-matrix spectra."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Rectangle
import numpy as np
from PIL import Image

OUT = Path(__file__).resolve().parent
RADIUS = 0.8
SEED = 20261201
SIZES = [32, 48, 64, 96, 128, 192, 256]
ALPHAS = np.unique(np.r_[np.geomspace(0.04, 25, 65), 1])
plt.rcParams.update({
    "figure.facecolor": "#ffffff", "axes.facecolor": "#ffffff",
    "axes.edgecolor": "#a4adb3", "axes.labelcolor": "#4d5960",
    "xtick.color": "#4d5960", "ytick.color": "#4d5960",
    "text.color": "#344149", "font.size": 9, "legend.frameon": False,
    "savefig.facecolor": "#ffffff",
})


HEATMAP = LinearSegmentedColormap.from_list(
    "muted teal", ["#f2f4f1", "#acc1c1", "#506e77"],
)


def progress(fig, *metrics, fixed=""):
    width = min(0.24, 0.78 / len(metrics))
    for index, (label, value, fraction) in enumerate(metrics):
        ax = fig.add_axes([0.07 + index * (width + 0.04), 0.90, width, 0.085])
        ax.set_axis_off()
        ax.text(0, 0.89, label, va="top", transform=ax.transAxes)
        ax.text(1, 0.89, value, va="top", ha="right", transform=ax.transAxes,
                fontfamily="monospace")
        ax.add_patch(Rectangle((0, 0.04), 1, 0.12, fc="#e7ecec", ec="none"))
        ax.add_patch(Rectangle((0, 0.04), np.clip(fraction, 0, 1), 0.12,
                               fc="#688b91", ec="none"))
    if fixed:
        fig.text(0.97, 0.975, fixed, va="top", ha="right", fontfamily="monospace")


def render(name, parameters, draw):
    frames = []
    for parameter in parameters:
        fig = plt.figure(figsize=(10, 4), dpi=120, layout="constrained")
        fig.get_layout_engine().set(rect=(0, 0, 1, 0.88))
        draw(fig, parameter)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB"))
        plt.close(fig)
    frames[0].save(
        OUT / f"{name}.gif", save_all=True, append_images=frames[1:],
        duration=[60] * (len(frames) - 1) + [850], loop=0,
    )


def spectrum(ax, values, radius, limit, title, inner=None):
    ax.scatter(values.real, values.imag, s=5, alpha=0.72, color="#547d86", linewidths=0)
    ax.add_patch(Circle((0, 0), radius, fill=False, color="#a18160", lw=0.8))
    if inner is not None:
        ax.add_patch(Circle((0, 0), inner, fill=False, color="#89758e", ls="--"))
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal",
           xlabel="Re", ylabel="Im")
    ax.text(0.04, 0.95, title, transform=ax.transAxes, va="top", fontsize=8)
    ax.axhline(0, color="#a4adb3", lw=0.4, zorder=0)
    ax.axvline(0, color="#a4adb3", lw=0.4, zorder=0)


def radial(ax, samples):
    limit = max(1.3, max(np.max(np.abs(v)) for _, v in samples) + .03)
    u = np.linspace(0, limit, 301)
    ax.plot(u, np.minimum(u**2, 1), color="#a18160", ls="--", label="Circular law")
    ax.axvline(1, color="#a4adb3", lw=.7)
    for (label, values), color in zip(samples, ["#547d86", "#647493", "#975f48"]):
        radius = np.sort(np.abs(values))
        ranks = np.arange(1, len(radius) + 1) / len(radius)
        if label == "Matched zero mean":
            indices = np.unique(np.r_[np.arange(0, len(radius), 6), len(radius)-1])
            ax.scatter(radius[indices], ranks[indices], s=20, facecolors="none",
                       edgecolors=color, label=label, zorder=6)
        else:
            ax.step(np.r_[0, radius, limit], np.r_[0, ranks, 1], where="post",
                    color=color, label=label)
    ax.set(xlim=(0, limit), ylim=(0, 1.03), xlabel="Radius   u = |λ| / R",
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

    fresh_rng = np.random.default_rng(SEED + 1)

    def scale(fig, radius, independent=False):
        left, right = fig.subplots(1, 2)
        progress(fig, ("σ", f"{radius / np.sqrt(n):.4f}", (radius - 0.25) / 1.15),
                 fixed=f"S {n}    R {radius:.2f}")
        if independent:
            values = np.linalg.eigvals(fresh_rng.normal(0, radius / np.sqrt(n), (n, n)))
        else:
            values = radius * base
        spectrum(left, values, radius, 1.7, "λ")
        spectrum(right, values / radius, 1, 1.3, "λ / R")

    radii = np.linspace(0.25, 1.4, 65)
    render("01-scale", radii, scale)
    render("01-independent", radii, lambda fig, r: scale(fig, r, independent=True))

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
        u = np.abs(values)
        edges = np.linspace(0, max(1.4, max(abs(v).max() for v in clouds.values())), 24)
        counts, _ = np.histogram(u, edges)
        right.stairs(counts / (len(u) * np.diff(edges)), edges, color="#547d86", label="Sample density")
        right.plot([0, 1, 1, edges[-1]], [0, 2, 0, 0], "--", color="#a18160", label="Uniform disk: 2u")
        right.axvline(1, lw=.7, color="#777777")
        right.set(xlabel="Distance from centre   u = |λ| / R", ylabel="Fraction per unit radius",
                  ylim=(0, 3.5), title=f"Outside bulk circle: {(u > 1).sum()} / {len(u)}")
        right.legend(fontsize=8)
        progress(fig, ("S", str(size), (size - SIZES[0]) / (SIZES[-1] - SIZES[0])),
                 ("n", f"{len(values):,}", len(values) / (8 * sum(SIZES))),
                 fixed=f"σ {sigma:.4f}    R {RADIUS:.2f}")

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
                               shading="auto", cmap=HEATMAP)
        left.axhline(1, color="white", ls=":", lw=1)
        left.scatter(f, alpha, fc="white", ec="black", s=45)
        left.set(xlabel="f", ylabel="α", yscale="log")
        fig.colorbar(mesh, ax=left, label="Rinner / R")
        _, values = balanced_spectra(noise, f, alpha)
        spectrum(middle, values / RADIUS, 1, 1.3, "λ / R", ratio)
        counts, edges = np.histogram(np.abs(values / RADIUS), bins=40, range=(0, 1.4))
        assert counts.sum() == len(values)
        right.bar(edges[:-1], counts, width=np.diff(edges)*.95, align="edge", color="#688b91")
        right.axvline(ratio, color="#89758e", ls="--", label="Rinner / R")
        right.legend(fontsize=8)
        right.set(xlim=(0, 1.4), ylim=(0, max_bin_count+1), xlabel="Radius   u = |λ| / R",
                  ylabel="Points per bin (40 bins)")
        progress(fig, ("f", f"{f:.3f}", f),
                 ("α", f"{alpha:.3f}", np.log(alpha / 0.08) / np.log(25 / 0.08)),
                 ("Rinner / R", f"{ratio:.3f}", ratio))

    fractions = np.linspace(0.12, 0.88, 49)
    path = [(f, 0.08) for f in fractions] + [(0.88, a) for a in np.unique(np.r_[np.geomspace(0.08, 25, 57)[1:], 1])]
    max_bin_count = max(np.histogram(np.abs(balanced_spectra(noise, f, a)[1]) / RADIUS,
                                     bins=40, range=(0, 1.4))[0].max() for f, a in path)
    render("03-ei-map", path, ei_map)

    # Paired equal-variance example, analogous to the two conditions in Fig. 1.
    signs = np.repeat([2., -2.], n // 2)
    raw = (noise + signs) / np.sqrt(n)
    constrained = raw - raw.mean(axis=1, keepdims=True)
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.8), layout="constrained")
    pair = [np.linalg.eigvals(matrix) for matrix in (raw, constrained)]
    limit = max(1.3, max(np.abs(v).max() for v in pair) + .12)
    for ax, values, title in zip(axes, pair, ["Mean balance only", "Each row sums to zero"]):
        spectrum(ax, values, 1, limit, title)
        ax.set_title(f"max |λ| = {np.abs(values).max():.3f}")
    fig.savefig(OUT / "row-balance.png", dpi=150)
    plt.close(fig)

    def balance(fig, strength):
        left, right = fig.subplots(1, 2)
        adjusted = raw - strength * raw.mean(axis=1, keepdims=True)
        values = np.linalg.eigvals(adjusted)
        progress(fig, ("Row mean removed", f"{strength:.0%}", strength), fixed="S 128    R 1")
        for ax, eig, title in [(left, pair[0], "Mean balance only"), (right, values, "Row adjustment")]:
            spectrum(ax, eig, 1, limit, title)
            ax.set_title(f"max |λ| = {np.abs(eig).max():.3f}")
    render("05-row-balance", np.linspace(0, 1, 65), balance)

    _, equal = balanced_spectra(noise, 0.5, 1)

    def controls(fig, alpha):
        left, middle, right = fig.subplots(1, 3)
        zero_mean, ei = balanced_spectra(noise, 0.5, alpha)
        spectrum(left, equal / RADIUS, 1, 1.3, "Equal variance")
        spectrum(middle, ei / RADIUS, 1, 1.3, "Scanned variance")
        radial(right, [("Equal variance", equal / RADIUS),
                       ("Scanned E/I", ei / RADIUS),
                       ("Matched zero mean", zero_mean / RADIUS)])
        progress(fig, ("α", f"{alpha:.3f}", np.log(alpha / ALPHAS[0]) / np.log(ALPHAS[-1] / ALPHAS[0])),
                 fixed=f"f 0.500    R {RADIUS:.2f}")

    render("04-controls", ALPHAS, controls)


if __name__ == "__main__":
    main()
