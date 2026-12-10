"""Collapse run: real-time radial evolution on both sides of the boundary a = 1 - b.

Initial state: uniform on the ball of radius 2^-4 plus 1e-6 relative noise in every
wavelet coefficient (dynamics cannot create structure finer than the initial state,
so power at all scales has to be seeded). Radial Strang split-step in the wavelet
basis (checked against the full grid to 3e-13), so n can reach 36 (cells of 2^-36).

  collapse side: a = 0.3, b = 0.3 (a < 1 - b), G = 10, M = 1, n = 20, 28, 36
  stable side:   a = 2.0, b = 0.5 (a > 1 - b), G = 10, M = 1, n = 28
"""
import numpy as np
from padic_sp import WaveletRadialSP
from plotstyle import plt, SERIES, INK2

L0, G, M = 4, 10.0, 1.0
runs = [((0.3, 0.3), 20, 1e-4), ((0.3, 0.3), 28, 1e-4), ((0.3, 0.3), 36, 1e-4),
        ((2.0, 0.5), 28, 2e-6)]
T = {0.3: 10.0, 2.0: 0.2}
res = {}
lines = []
for (a, b), n, dt in runs:
    w = WaveletRadialSP(2, n, a, b, G)
    c0 = w.start(L0, M, 1e-6, np.random.default_rng(0))
    nsteps = int(round(T[a] / dt))
    cT, rows = w.evolve(c0, dt, nsteps, record_every=max(1, nsteps // 200))
    t = rows[:, 0]
    rho = rows[:, 3:]
    ball = lambda k: np.sum(w.w[k:] * rho[:, k:], axis=1)
    late = rho[len(rho) // 2:].mean(axis=0)          # time-averaged second half
    res[(a, b, n)] = (t, ball(12), late, w)
    dE = np.max(np.abs(rows[:, 2] / rows[0, 2] - 1))
    m12 = ball(12)
    lines.append(f"a={a} b={b} n={n} dt={dt:g} T={T[a]}: max |dE/E0| = {dE:.1e}; "
                 f"mass inside 2^-12: initial {m12[0]:.2e}, late mean {m12[len(m12)//2:].mean():.2e}; "
                 f"inside 2^-{n} (centre cell): late mean {ball(n)[len(m12)//2:].mean():.2e}")
    if a == 0.3:
        r = 2.0 ** -np.arange(n + 1.0)
        sel = slice(8, n - 1)
        slope = np.polyfit(np.log(r[sel]), np.log(late[sel]), 1)[0]
        lines.append(f"    late-time density cusp: d ln rho / d ln r over 2^-8..2^-{n-2} = {slope:.3f}")
txt = "\n".join(lines)
print(txt)
open("output/exp6_collapse_run.txt", "w").write(txt + "\n")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
for i, n in enumerate([20, 28, 36]):
    t, m12, late, w = res[(0.3, 0.3, n)]
    r = 2.0 ** -np.arange(n + 1.0)
    ax1.loglog(r, late, "-", color=SERIES[i], lw=1.3, label=f"a=0.3, b=0.3, n={n}")
t, m12, late, w = res[(2.0, 0.5, 28)]
ax1.loglog(2.0 ** -np.arange(29.0), late, "-", color=SERIES[3], lw=1.3, label="a=2, b=0.5, n=28")
ax1.axvline(2.0 ** -L0, color=INK2, lw=0.6, ls=":")
ax1.set_xlabel("p-adic radius (p = 2)")
ax1.set_ylabel("time-averaged shell density, late half")
ax1.set_title("Density profile after evolution from a uniform 2^-4 ball")
ax1.legend()
for i, n in enumerate([20, 28, 36]):
    t, m12, late, w = res[(0.3, 0.3, n)]
    ax2.semilogy(t, m12, color=SERIES[i], lw=1.2, label=f"a=0.3, b=0.3, n={n}")
ax2.set_xlabel("t")
ax2.set_ylabel("mass inside radius 2^-12")
ax2.set_title("Mass reaching small scales, collapse side")
ax2.legend()
fig.tight_layout()
fig.savefig("output/exp6_collapse_run.png")
