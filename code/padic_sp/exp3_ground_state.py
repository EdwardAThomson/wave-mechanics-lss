"""Step 3: ground states by imaginary time, from random non-radial starts.

Checks: (i) convergence in n, (ii) radial symmetry about the density peak emerges
without being imposed, (iii) independence from the random start.
Parameters: a = 2, b = 0.5 (stable side of a > 1 - b), G = 1000, M = 1.
"""
import numpy as np
from padic_sp import Grid, SP, shell_profile
from plotstyle import plt, SERIES, INK2

a, b, G, M = 2.0, 0.5, 1000.0, 1.0
runs = {2: [8, 10, 12], 3: [5, 6, 7], 5: [4, 5]}
lines = [f"a={a} b={b} G={G} M={M}", ""]
profiles, history = {}, None

def radial_spread(g, psi, c):
    """Largest relative variation of |psi|^2 and of the phase within any shell about c."""
    rho = np.abs(psi) ** 2
    ph = psi / psi[c]                     # remove the global phase
    _, mean, lo, hi = shell_profile(g, rho, c)
    s_rho = np.max((hi - lo) / mean)
    s_phase = np.max(np.abs(ph.imag)) / np.max(np.abs(ph))
    return s_rho, s_phase

for p, ns in runs.items():
    for n in ns:
        g = Grid(p, n)
        s = SP(g, a, b, G)
        rng = np.random.default_rng(10 * p + n)
        psi0 = rng.standard_normal(g.N) + 1j * rng.standard_normal(g.N)   # not radial
        psi, hist, ladder = s.ground_state(psi0, M, dtau0=1e-4, resid_tol=1e-4)
        c = int(np.argmax(np.abs(psi) ** 2))
        ek, ep = s.energies(psi)
        res, mu = s.residual(psi)
        srho, sph = radial_spread(g, psi, c)
        lines.append(f"p={p} n={n:2d} N={g.N:5d}: E={ek + ep:.6f}  K={ek:.4f}  W={ep:.4f}  "
                     f"mu={mu:.4f}  EL resid={res:.1e}  dtau_final={ladder[-1][0]:.1e}  "
                     f"shell spread rho={srho:.1e} phase={sph:.1e}")
        profiles[(p, n)] = (g, psi, c)
        if (p, n) == (2, 10):
            history = hist
    lines.append("")

# independence from the random start
g = Grid(2, 10); s = SP(g, a, b, G)
for seed in [101, 202, 303]:
    psi0 = np.random.default_rng(seed).standard_normal(g.N) * np.exp(
        2j * np.pi * np.random.default_rng(seed + 1).random(g.N))
    psi, _, ladder = s.ground_state(psi0, M, dtau0=1e-4)
    c = int(np.argmax(np.abs(psi) ** 2))
    lines.append(f"p=2 n=10 seed={seed}: E={s.energy(psi):.6f} centre x={c} "
                 f"shell spread rho={radial_spread(g, psi, c)[0]:.1e}")

# core flatness and tail slope for the finest run of each p
lines.append("")
for p, ns in runs.items():
    g, psi, c = profiles[(p, ns[-1])]
    r, mean, lo, hi = shell_profile(g, np.abs(psi) ** 2, c)
    flat = np.sum(np.abs(mean / mean[0] - 1) < 1e-10)
    tail = slice(flat + 1, len(r) - 1)
    ratios = mean[flat:-1] / mean[flat + 1:]   # successive shell density ratios
    lines.append(f"p={p} n={ns[-1]}: density exactly flat on the innermost {flat} cells/shells "
                 f"(core radius p^-{g.n - flat + 1}); tail: local slope per shell "
                 f"{np.array2string(-np.log(ratios) / np.log(p), precision=2)} "
                 f"(prediction -2(1+a) = {-2 * (1 + a):.1f})")

txt = "\n".join(lines)
print(txt)
open("output/exp3_ground_state.txt", "w").write(txt + "\n")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
for i, (p, ns) in enumerate(runs.items()):
    g, psi, c = profiles[(p, ns[-1])]
    r, mean, lo, hi = shell_profile(g, np.abs(psi) ** 2, c)
    ax1.loglog(r, mean, "o-", color=SERIES[i], ms=4, lw=1.2, label=f"p = {p}, n = {ns[-1]}")
rr = np.array([3e-2, 1.0])
ax1.loglog(rr, 2e-6 * (rr / rr[-1]) ** (-2 * (1 + a)), "--", color=INK2, lw=1)
ax1.text(0.25, 5e-2, "slope -2(1+a)", color=INK2, fontsize=8)
ax1.set_xlabel("p-adic radius |x - centre|_p  (centre cell plotted at p^-n)")
ax1.set_ylabel("shell-mean density |psi|^2")
ax1.set_title("Ground-state profile: flat core, power-law tail")
ax1.legend()

h = history
Ef = h[-1, 1]
rel = np.abs(h[1:, 1] - Ef) / abs(Ef)
keep = rel > 1e-11
ax2.semilogy(h[1:, 0][keep], rel[keep], color=SERIES[0], lw=1.4)
for d in np.unique(h[:, 2])[::-1][1:]:
    t0 = h[h[:, 2] == d][0, 0]
    ax2.axvline(t0, color=INK2, lw=0.6, ls=":")
ax2.set_xlabel("imaginary time tau")
ax2.set_ylabel("|E - E_final| / |E_final|")
ax2.set_title("Energy vs imaginary time, p = 2, n = 10")
ax2.text(0.98, 0.95, "dotted: dtau cut 4x; plateaus are dtau bias", transform=ax2.transAxes, ha="right", va="top", fontsize=8, color=INK2)
fig.tight_layout()
fig.savefig("output/exp3_ground_state.png")
