"""Linear growth on a uniform background: check the p-adic Jeans dispersion relation.

Linearising psi = sqrt(rho0) e^(-i mu t) (1 + A + iB) about a uniform state, a mode
with D^a eigenvalue lam = p^(j a) and Poisson-inverse eigenvalue nu = p^(-j b) obeys
    A'' = -lam (lam - 2 G rho0 nu) A,   delta = 2 A,
so it grows at gamma^2 = 2 G rho0 lam nu - lam^2 when that is positive (Jeans
unstable) and oscillates otherwise. For a = b, lam nu = 1 and large scales grow at
the scale-independent rate sqrt(2 G rho0), the analogue of CDM / fuzzy dark matter.
Here p = 2 (Kozyrev wavelets are real), a = b = 1, rho0 = 1.
"""
import numpy as np
from padic_sp import Grid, SP
from plotstyle import plt, SERIES, INK2

p, n, a, b = 2, 12, 1.0, 1.0
G = 3.0e4                           # Jeans level: p^(2 j a) = 2 G  ->  j_J ~ 7.95
g = Grid(p, n)
s = SP(g, a, b, G)
eps = 1e-6
lines = [f"p={p} n={n} a={a} b={b} G={G:g} rho0=1; Jeans level j_J where p^(j(a+b)) = 2 G rho0: "
         f"{np.log(2 * G) / ((a + b) * np.log(p)):.2f}"]
res = []
for j in range(1, n + 1):
    gamma_lev = n - j            # Kozyrev support radius p^-gamma_lev has |xi| = p^(gamma_lev + 1)
    w = np.real(g.kozyrev(gamma_lev - 0 if gamma_lev < n else n - 1))
    jj = gamma_lev + 1
    lam, nu = float(p) ** (jj * a), float(p) ** (-jj * b)
    g2 = 2 * G * lam * nu - lam ** 2
    rate = np.sqrt(abs(g2))
    T = 3.0 / rate
    dt = T / 3000
    psi = (1 + eps * w).astype(complex)
    amps, ts = [], []
    for k in range(31):
        rho = np.abs(psi) ** 2
        amps.append(np.dot(rho - rho.mean(), w) / np.dot(w, w) / 2 / eps)
        ts.append(k * 100 * dt)
        psi, _ = s.evolve(psi, dt, 100, record_every=10 ** 9)
    ts, amps = np.array(ts), np.array(amps)
    pred = np.cosh(rate * ts) if g2 > 0 else np.cos(rate * ts)
    err = np.max(np.abs(amps - pred)) / np.max(np.abs(pred))
    kind = "grows" if g2 > 0 else "oscillates"
    lines.append(f"shell |xi|=2^{jj:2d}: predicted {kind} at rate {rate:10.4g}; "
                 f"max |measured - predicted| / max = {err:.1e}")
    res.append((jj, g2))
txt = "\n".join(lines)
print(txt)
open("output/exp8_linear_growth.txt", "w").write(txt + "\n")
