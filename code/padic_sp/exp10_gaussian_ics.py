"""Nonlinear p-adic SP from Gaussian initial conditions (full grid, no symmetry imposed).

p = 2, n = 13, a = b = 1 (scale-independent linear growth above the Jeans scale,
the p-adic analogue of fuzzy dark matter), rho0 = 1, G = 3e4 (Jeans level ~ 7.95).
Initial density 1 + delta with delta Gaussian, shell variances dS_j = A 2^(j/2).
We follow, for each ball level m, the largest ball overdensity over all balls,
and compare its saturation with the single-ball result C / sqrt(Lambda_m).
"""
import numpy as np
from padic_sp import Grid, SP
from excursion import gaussian_field, ball_means
from plotstyle import plt, SERIES, INK2

p, n, a, b, G = 2, 13, 1.0, 1.0, 3.0e4
g = Grid(p, n)
s = SP(g, a, b, G)
gam = np.sqrt(2 * G)
jJ = np.log(2 * G) / ((a + b) * np.log(p))
Lam = 2 * G * float(p) ** (-np.arange(n + 1) * (a + b))
lines = [f"p={p} n={n} a={a} b={b} G={G:g}; growth rate gamma={gam:.1f}; Jeans level {jJ:.2f}"]
hist = {}
for A in [1e-6, 1e-4]:
    rng = np.random.default_rng(7)
    d = gaussian_field(g, A * 2.0 ** (0.5 * np.arange(1, n + 1)), rng)
    psi = np.sqrt(1 + d) + 0j
    dt = 0.0005 / gam
    T_units = 60
    rows = []
    E0 = s.energy(psi)
    for k in range(T_units + 1):
        rho = np.abs(psi) ** 2
        W = ball_means(g, rho) - 1
        rows.append(np.concatenate([[k], W.max(axis=1), [rho.max()]]))
        if k < T_units:
            psi, out = s.evolve(psi, dt, int(1 / gam / dt), record_every=10 ** 9)
    rows = np.array(rows)
    hist[A] = rows
    lines.append(f"A={A:g}: |E - E0| at end = {abs(s.energy(psi) - E0):.1e} (E0 = {E0:.3g}); "
                 f"max density at end {rows[-1, -1]:.2f}, max over run {rows[:, -1].max():.2f}")
    late = rows[len(rows) // 2:, 1:-1].max(axis=0)
    for m in range(1, n + 1):
        lines.append(f"    level {m:2d}: Lambda={Lam[m]:9.3g}  max ball overdensity (late half) "
                     f"{late[m]:7.3f}   2/sqrt(Lambda)={2 / np.sqrt(Lam[m]) if Lam[m] > 1 else float('nan'):7.3f}")
txt = "\n".join(lines)
print(txt)
open("output/exp10_gaussian_ics.txt", "w").write(txt + "\n")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
rows = hist[1e-6]
for i, m in enumerate([2, 4, 6, 8, 10]):
    ax1.semilogy(rows[:, 0], rows[:, 1 + m], color=SERIES[i], lw=1.3, label=f"level {m}")
ax1.set_xlabel("gamma t"); ax1.set_ylabel("largest ball overdensity at that level")
ax1.set_title("Gaussian ICs (A = 1e-6): growth then saturation")
ax1.legend()
for i, A in enumerate([1e-6, 1e-4]):
    late = hist[A][len(hist[A]) // 2:, 1:-1].max(axis=0)
    ax2.semilogy(np.arange(1, n + 1), late[1:], "o-", color=SERIES[i], ms=4, lw=1.2,
                 label=f"late-time max, A = {A:g}")
mm = np.arange(1, n + 1)
ok = Lam[1:] > 1
ax2.semilogy(mm[ok], 2 / np.sqrt(Lam[1:][ok]), "--", color=INK2, lw=1, label="2 / sqrt(Lambda_m)")
ax2.axvline(jJ, color=INK2, lw=0.6, ls=":")
ax2.text(jJ + 0.1, 2e-3, "Jeans", color=INK2, fontsize=8)
ax2.set_xlabel("ball level m (radius 2^-m)"); ax2.set_ylabel("ball overdensity")
ax2.set_title("Saturated overdensity by scale")
ax2.legend()
fig.tight_layout()
fig.savefig("output/exp10_gaussian_ics.png")
