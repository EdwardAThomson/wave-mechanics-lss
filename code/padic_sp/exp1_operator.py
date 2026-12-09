"""Step 1: D^alpha built two ways (DFT multiplier, direct real-space sum).

Reports the offset between them on random vectors and checks Kozyrev wavelets.
"""
import numpy as np
from padic_sp import Grid, lambda0

rng = np.random.default_rng(1)
print("DFT multiplier vs direct real-space sum (Haar weight p^-n per point)")
print(f"{'p':>2} {'n':>2} {'alpha':>5} {'lambda0':>8} {'|D_dft f - D_dir f - l0(f - <f>)|':>34} "
      f"{'uniform-shift misfit / |offset|':>32}")
for p, n in [(2, 7), (3, 4), (5, 3)]:
    g = Grid(p, n)
    for alpha in [0.3, 1.0, 2.0, 3.5]:
        Ddir = g.direct_matrix(alpha)
        m = g.multiplier(alpha, "dft")
        worst, worst_uniform = 0.0, 0.0
        for _ in range(5):
            f = rng.standard_normal(g.N) + 1j * rng.standard_normal(g.N)
            diff = g.apply(m, f) - Ddir @ f
            l0 = lambda0(p, alpha)
            pred = l0 * (f - f.mean())
            scale = np.abs(Ddir @ f).max()
            worst = max(worst, np.abs(diff - pred).max() / scale)
            C = np.vdot(f, diff) / np.vdot(f, f)          # best uniform constant
            worst_uniform = max(worst_uniform, np.abs(diff - C * f).max() / np.abs(diff).max())
        print(f"{p:>2} {n:>2} {alpha:>5} {l0:>8.4f} {worst:>34.1e} {worst_uniform:>32.1e}")

print("\nKozyrev wavelets (dft convention): eigenvalue should be p^(alpha (gamma+1))")
for p, n in [(2, 8), (3, 5), (5, 3)]:
    g = Grid(p, n)
    alpha = 1.3
    for gamma in [0, 1, n - 1]:
        for centre in [0, 7 % g.N]:
            w = g.kozyrev(gamma, j=1, centre=centre)
            Dw = g.apply(g.multiplier(alpha), w)
            lam = np.vdot(w, Dw) / np.vdot(w, w)
            res = np.abs(Dw - lam * w).max() / np.abs(Dw).max()
            print(f"p={p} n={n} gamma={gamma} centre={centre}: residual {res:.1e}, "
                  f"eig {lam.real:.6g}, predicted {p ** (alpha * (gamma + 1)):.6g}")
