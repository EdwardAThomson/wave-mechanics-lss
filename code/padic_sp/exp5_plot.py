"""Plot the (a, b) stability maps written by exp5_stability_map.py."""
import os
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from plotstyle import plt, SERIES, INK2

CLS = ["localised", "uniform", "collapse", "undecided"]
COLORS = [SERIES[0], SERIES[2], SERIES[1], "#bdbdbd"]
cmap = ListedColormap(COLORS)


def load(tag):
    rows = [l.split() for l in open(f"output/exp5_map_{tag}.txt") if not l.startswith("#")]
    a = np.array([float(r[0]) for r in rows]); b = np.array([float(r[1]) for r in rows])
    c = np.array([CLS.index(r[2]) for r in rows])
    A, B = np.unique(a), np.unique(b)
    Z = np.full((len(B), len(A)), np.nan)
    for ai, bi, ci in zip(a, b, c):
        Z[np.searchsorted(B, bi), np.searchsorted(A, ai)] = ci
    return A, B, Z


def panel(ax, tag, title):
    A, B, Z = load(tag)
    da, db = A[1] - A[0], B[1] - B[0]
    ax.imshow(Z, origin="lower", cmap=cmap, vmin=-0.5, vmax=3.5, aspect="auto",
              extent=[A[0] - da / 2, A[-1] + da / 2, B[0] - db / 2, B[-1] + db / 2],
              interpolation="nearest")
    bb = np.linspace(0, 1, 50)
    ax.plot(1 - bb, bb, "--", color="#1f1f1f", lw=1.2)
    ax.set_xlim(A[0] - da / 2, A[-1] + da / 2); ax.set_ylim(B[0] - db / 2, B[-1] + db / 2)
    ax.set_title(title); ax.set_xlabel("a (kinetic exponent)"); ax.set_ylabel("b (Poisson exponent)")
    ax.grid(False)


legend = [Patch(color=c, label=l) for c, l in zip(COLORS, CLS)] + \
         [plt.Line2D([], [], ls="--", color="#1f1f1f", label="hypothesis a = 1 - b")]

fig, ax = plt.subplots(figsize=(6, 4.6))
panel(ax, "p2_G10_dft", "Stability by n-scaling of E_n, p = 2, G = M... = 10, 1")
ax.set_title("Stability by n-scaling of E_n (p = 2, G = 10, M = 1)")
ax.legend(handles=legend, loc="upper right", frameon=True)
fig.tight_layout(); fig.savefig("output/exp5_stability_map.png")

variants = [("p2_G1_dft", "p = 2, G = 1"), ("p2_G100_dft", "p = 2, G = 100"),
            ("p2_G10_dirichlet", "p = 2, G = 10, Dirichlet"),
            ("p3_G10_dft", "p = 3, G = 10"), ("p5_G10_dft", "p = 5, G = 10")]
variants = [v for v in variants if os.path.exists(f"output/exp5_map_{v[0]}.txt")]
if variants:
    fig, axes = plt.subplots(1, len(variants), figsize=(3.3 * len(variants), 3.3), squeeze=False)
    for ax, (tag, title) in zip(axes[0], variants):
        panel(ax, tag, title)
    axes[0][0].legend(handles=legend, loc="upper right", frameon=True, fontsize=6)
    fig.tight_layout(); fig.savefig("output/exp5_variants.png")
