"""Step 3b: ground-state core radius vs G, using the radial solver.

The full-grid runs (exp3) show the ground state is exactly constant on a ball (its
core) with a power-law tail. Core radii can only be powers of p, so as G varies the
core must change in discrete steps. Radial self-consistent-field (SCF) solver,
started from a uniform core at every level; the lowest-energy converged state is
reported as the ground state, and the other distinct converged states are counted
(SCF fixed points, so stationary states; their stability is not checked here).
p = 2, a = 2, b = 0.5, M = 1; n = 12 and n = 18 compared.

Limit: the radial matrices span eigenvalues up to p^(a n), so double precision
limits this solver to p^(a n) below about 1e11 (n <= 18 here).
"""
import numpy as np
from padic_sp import RadialSP
from plotstyle import plt, SERIES, INK2

a, b, M, p = 2.0, 0.5, 1.0, 2

def core_level(f, n):
    flat = 1
    while flat <= n and abs(f[n - flat] / f[n] - 1) < 1e-8:
        flat += 1
    return n - flat + 1          # core = ball of radius p^-level

Gs = np.logspace(0.5, 5, 46)
res = {}
for n in [12, 18]:
    rows = []
    for G in Gs:
        s = RadialSP(p, n, a, b, G)
        states = {}
        for L in range(n + 1):
            f, E, it = s.scf(M, f0=s.core_start(L, M))
            r, _ = s.residual(f)
            if r < 1e-6:
                lev = core_level(f, n)
                if lev not in states or E < states[lev][0]:
                    states[lev] = (E, r)
        if not states:
            print(f"n={n} G={G:.3g}: no SCF start converged; skipped")
            continue
        lev = min(states, key=lambda k: states[k][0])
        E, r = states[lev]
        rows.append((G, lev, E, r, len(states)))
    res[n] = np.array(rows)

lines = [f"p={p} a={a} b={b} M={M}. Columns: G | n=12: core level, E, EL residual | "
         "n=18: core level, E | relative E difference | distinct SCF states (n=18)"]
for r12 in res[12]:
    m = res[18][:, 0] == r12[0]
    if not m.any():
        continue
    r18 = res[18][m][0]
    lines.append(f"G={r12[0]:11.3f} | {int(r12[1]):2d} {r12[2]:.12g} {r12[3]:.0e} | "
                 f"{int(r18[1]):2d} {r18[2]:.12g} | {abs(r18[2] / r12[2] - 1):.1e} | {int(r18[4])}")
txt = "\n".join(lines)
print(txt)
open("output/exp3b_core_scan.txt", "w").write(txt + "\n")

r = res[18]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.5))
ax1.semilogx(r[:, 0], r[:, 1], "o", color=SERIES[0], ms=3.5, label="core level (n = 18)")
fit = np.mean(r[:, 1] - np.log2(r[:, 0]) / (a + b - 1))
ax1.semilogx(Gs, np.log2(Gs) / (a + b - 1) + fit, "--", color=INK2, lw=1,
             label="slope of L* ~ G^(-1/(a+b-1))")
ax1.set_xlabel("G"); ax1.set_ylabel("core level m (core radius 2^-m)")
ax1.set_title("Ground-state core radius vs G")
ax1.legend()
ax2.semilogx(r[:, 0], r[:, 2] / r[:, 0] ** (a / (a + b - 1)), "-", color=SERIES[0], lw=1.4)
ax2.set_xlabel("G"); ax2.set_ylabel("E / G^(a/(a+b-1))")
ax2.set_title("Energy with continuum scaling removed")
fig.tight_layout()
fig.savefig("output/exp3b_core_scan.png")
