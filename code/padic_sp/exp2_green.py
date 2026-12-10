"""Step 2: Poisson Green's function from the DFT multiplier |xi|^-b.

Prediction (Riesz kernel on Q_p): K(x) = |x|_p^(b-1) / Gamma_p(b) + const for x != 0,
with Gamma_p(b) = (1 - p^(b-1)) / (1 - p^-b); for b = 1, (1-p)/(p ln p) ln|x|_p + const.
Kernel convention: (D^-b f)(x) = sum_y h K(x - y) f(y), so K = N * ifft(multiplier).
"""
import numpy as np
from padic_sp import Grid, gamma_p
from plotstyle import plt, SERIES

def riesz(p, b, r):
    if b == 1:
        return (1 - p) / (p * np.log(p)) * np.log(r)
    return r ** (b - 1) / gamma_p(p, b)

bs = [0.3, 0.7, 1.0, 1.5]
fig, axes = plt.subplots(1, 3, figsize=(10, 3.2), sharey=False)
for ax, (p, n) in zip(axes, [(2, 12), (3, 8), (5, 5)]):
    g = Grid(p, n)
    for i, b in enumerate(bs):
        mult = np.where(g.xi > 0, 1.0 / np.where(g.xi > 0, g.xi, 1.0) ** b, 0.0)
        K = np.real(np.fft.ifft(mult)) * g.N
        x = g.x[1:]
        r = g.dist(x)
        res = K[1:] - riesz(p, b, r)
        print(f"p={p} n={n} b={b}: K - Riesz spread over x!=0 = {np.ptp(res):.1e}, "
              f"constant = {res.mean():+.5f}")
        # one point per shell, shifted by the constant so curves start at 0 at |x| = 1
        rs = float(p) ** -np.arange(0, n)
        Ks = np.array([K[1:][r == rr][0] for rr in rs])
        ax.plot(rs, Ks - Ks[0], "o", color=SERIES[i], ms=4)
        ax.plot(rs, riesz(p, b, rs) - riesz(p, b, 1.0), "-", color=SERIES[i], lw=1,
                label=f"b = {b}")
    ax.set_xscale("log")
    ax.set_title(f"p = {p}, n = {n}")
    ax.set_xlabel("|x|_p")
axes[0].set_ylabel("K(x) - K(|x|=1)")
axes[0].legend(title="dots: DFT, lines: Riesz")
fig.suptitle("Poisson Green's function vs p-adic Riesz kernel (shifted to 0 at |x|_p = 1)", fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig("output/exp2_green.png")
