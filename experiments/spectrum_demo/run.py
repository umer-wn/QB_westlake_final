"""Run from the repository root: python experiments/spectrum_demo/run.py."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    rng = np.random.default_rng(8)
    n = 200
    radius = 0.8
    noise = rng.normal(size=(n, n)) / np.sqrt(n)
    # Columns describe outgoing connections. Group means sum to zero.
    means = np.repeat([1.0, -1.0], n // 2) / np.sqrt(n)
    spreads = [np.ones(n), np.repeat([1.4, 0.3], n // 2)]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    angle = np.linspace(0, 2 * np.pi, 300)

    for ax, spread, title in zip(axes[:2], spreads, ["Equal variances", "Unequal variances"]):
        spread = radius * spread / np.sqrt(np.mean(spread**2))
        random_part = noise * spread
        random_part -= random_part.mean(axis=1, keepdims=True)
        weights = random_part + means
        eigenvalues = np.linalg.eigvals(weights)
        ax.scatter(eigenvalues.real, eigenvalues.imag, s=9, alpha=0.65)
        ax.plot(radius * np.cos(angle), radius * np.sin(angle), color="tab:orange")
        ax.axvline(1, color="0.35", linestyle="--")
        ax.set(xlim=(-1.1, 1.15), ylim=(-1.05, 1.05), aspect="equal",
               xlabel="Real part", ylabel="Imaginary part", title=title)
        print(f"{title}: largest real part = {eigenvalues.real.max():.3f}")

    # W² = 0, so exp((W - I)t) = exp(-t)(I + tW).
    time = np.linspace(0, 6, 601)
    initial = np.array([1.0, -1.0]) / np.sqrt(2)
    for strength in [0, 1, 3]:
        weights = strength * np.array([[1.0, -1.0], [1.0, -1.0]])
        activity = np.exp(-time[:, None]) * (
            initial + time[:, None] * (weights @ initial)
        )
        magnitude = np.linalg.norm(activity, axis=1)
        peak = np.argmax(magnitude)
        axes[2].plot(time, magnitude, label=f"a = {strength}")
        print(f"a = {strength}: peak = {magnitude[peak]:.3f} at t = {time[peak]:.2f}")

    axes[2].axhline(1, color="0.35", linestyle="--")
    axes[2].set(xlabel="Time (in decay time units)", ylabel="Perturbation magnitude",
                title="Same spectrum, different responses")
    axes[2].legend()
    output = Path(__file__).with_name("spectrum-demo.png")
    fig.savefig(output, dpi=160)
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
