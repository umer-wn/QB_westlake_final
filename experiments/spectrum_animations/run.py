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
ALPHAS = [0.04, 0.08, 0.16, 0.32, 0.56, 1, 1.8, 3.2, 6.4, 12, 25]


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
        duration=[750] * (len(frames) - 1) + [1500], loop=0,
    )


def spectrum(ax, values, radius, limit, title, inner=None):
    ax.scatter(values.real, values.imag, s=8, alpha=0.65, color="#20758a")
    ax.add_patch(Circle((0, 0), radius, fill=False, color="#b4552b", lw=1.4))
    if inner is not None:
        ax.add_patch(Circle((0, 0), inner, fill=False, color="#773f85", ls="--"))
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit), aspect="equal",
           xlabel="Real part", ylabel="Imaginary part", title=title)


def radial(ax, samples):
    ax.plot([0, 1], [0, 1], color="#b4552b", ls="--", label="Circular law")
    for label, values in samples:
        area = np.sort(np.abs(values) ** 2)
        ranks = np.arange(1, len(area) + 1) / len(area)
        at_one = np.clip(area, 0, 1)
        deviation = max(np.max(ranks - at_one), np.max(at_one - (ranks - 1 / len(area))))
        ax.step(np.r_[0, area, max(1.3, area[-1])], np.r_[0, ranks, 1], where="post",
                label=f"{label} (D={deviation:.3f})")
    ax.set(xlim=(0, 1.3), ylim=(0, 1.03), xlabel="Squared normalized radius",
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
        fig.suptitle(f"Global scaling | S={n}, sigma={radius / np.sqrt(n):.4f}, R={radius:.2f}")
        spectrum(left, radius * base, radius, 1.65, "Original spectrum")
        spectrum(right, base, 1, 1.3, "Normalized by theoretical R")

    render("01-scale", np.linspace(0.25, 1.4, 12), scale)

    def finite_size(fig, size):
        left, middle, right = fig.subplots(1, 3)
        sqrt_s = np.linspace(5, 17, 100)
        for radius in [0.4, RADIUS, 1.2]:
            left.plot(sqrt_s, radius / sqrt_s, label=f"R={radius:g}")
        sigma = RADIUS / np.sqrt(size)
        left.scatter(np.sqrt(size), sigma, color="#181f2a", zorder=3)
        left.set(xlabel="sqrt(S)", ylabel="Weight standard deviation",
                 xlim=(5, 17), ylim=(0, 0.25))
        left.legend(fontsize=8)
        values = [np.linalg.eigvals(rng.standard_normal((size, size)) / np.sqrt(size))
                  for _ in range(8)]
        spectrum(middle, values[0], 1, 1.35, "First normalized sample")
        radial(right, [("8 matrices pooled", np.concatenate(values))])
        fig.suptitle(f"Fixed theoretical radius | S={size}, sigma={sigma:.4f}")

    render("02-finite-size", SIZES, finite_size)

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
        spectrum(middle, values / RADIUS, 1, 1.3, "Normalized E/I spectrum", ratio)
        edges = np.linspace(0, 1.4, 12)
        counts, _ = np.histogram(np.abs(values / RADIUS), bins=edges)
        density = counts / (len(values) * np.pi * np.diff(edges**2))
        right.stairs(density, edges, color="#20758a")
        right.hlines(1 / np.pi, 0, 1, color="#b4552b", ls="--")
        right.axvline(ratio, color="#773f85", ls="--")
        right.set(xlim=(0, 1.4), ylim=(0, 4.5), xlabel="Normalized radius",
                  ylabel="Points per unit area (normalized)")
        fig.suptitle(f"Fixed R={RADIUS} | f={f:.2f}, alpha={alpha}, inner scale / R={ratio:.2f}")

    fractions = [0.12, 0.24, 0.38, 0.50, 0.62, 0.76, 0.88]
    path = [(f, 0.08) for f in fractions] + [(0.88, a) for a in ALPHAS[2:]]
    render("03-ei-map", path, ei_map)

    _, equal = balanced_spectra(noise, 0.5, 1)

    def controls(fig, alpha):
        left, middle, right = fig.subplots(1, 3)
        zero_mean, ei = balanced_spectra(noise, 0.5, alpha)
        spectrum(left, equal / RADIUS, 1, 1.3, "Equal-variance E/I")
        spectrum(middle, ei / RADIUS, 1, 1.3, "E/I with scanned variance ratio")
        radial(right, [("Equal-variance E/I", equal / RADIUS),
                       ("Scanned E/I", ei / RADIUS),
                       ("Matched zero mean", zero_mean / RADIUS)])
        fig.suptitle(f"Matched control | f=0.50, R={RADIUS}, alpha={alpha:g}")

    render("04-controls", ALPHAS, controls)


if __name__ == "__main__":
    main()
