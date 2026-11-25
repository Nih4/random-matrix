from math import comb

import matplotlib.pyplot as plt
import numpy as np

rng = np.random.default_rng(42)

def catalan(m):
    return comb(2 * m, m) // (m + 1)


def sample_entries(shape):
     return rng.choice([-1.0, 1.0], size=shape)

def wigner_matrix(n):
    G = sample_entries((n), dist)
    M = np.triu(G) + np.triu(G, 1).T
    return M / np.sqrt(n)


def semicircle_density(x):
    return np.where(np.abs(x) <= 2, np.sqrt(np.clip(4 - x**2, 0, None)) / (2 * np.pi), 0.0)

def exp_semicircle(sizes=(50, 200, 1000), dist="pm1"):
    fig, axes = plt.subplots(1, len(sizes), figsize=(5 * len(sizes), 3.8), sharey=True)
    xs = np.linspace(-2.5, 2.5, 500)
    for ax, n in zip(axes, sizes):
        eig = np.linalg.eigvalsh(wigner_matrix(n, dist))
        ax.hist(eig, bins=40, density=True, alpha=0.6, label="eigenvalues")
        ax.plot(xs, semicircle_density(xs), "r", lw=2, label="semicircle")
        ax.set_title(f"n = {n}")
        ax.set_xlabel("eigenvalue")
    axes[0].set_ylabel("density")
    axes[0].legend()
    fig.suptitle(f"Semicircle law (entries: {dist})")
    fig.tight_layout()
    fig.savefig("semicircle_growth.png", dpi=150)
    plt.close(fig)

if __name__ == "__main__":
    exp_semicircle()
    print("\nDone!")
