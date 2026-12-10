"""Excursion set on the p-adic grid: linear theory, no dynamics.

1. Ball (top-hat) averaging equals the sharp-k Fourier projection.
2. The ball-average walk at a point has independent increments (Markovian).
3. The excursion-set assignment partitions space into disjoint balls.
4. The halo volume fraction per level matches the exact first-passage
   probabilities of the discrete walk, and is compared with the continuous
   Press-Schechter / excursion-set result erfc(delta_c / sqrt(2 S)).

Same variance function S(r) = S0 r^-s for every p, so different p sample the same
continuous S(r) at different discrete radii (steps of ln p in ln r).
"""
import numpy as np
from padic_sp import Grid
from excursion import gaussian_field, ball_means, halo_partition, first_passage, ps_continuous
from plotstyle import plt, SERIES, INK2

S0, s_exp, delta_c = 0.02, 0.5, 1.0
cases = [(2, 14), (3, 9), (5, 6)]          # p^n = 16384, 19683, 15625
R = 200                                    # realisations per p
lines = [f"S(r) = {S0} r^-{s_exp}, delta_c = {delta_c}, {R} realisations per p", ""]
plotdata = {}
for p, n in cases:
    g = Grid(p, n)
    m = np.arange(n + 1)
    S = S0 * float(p) ** (s_exp * m)
    S[0] = 0.0
    dS = np.diff(S)
    rng = np.random.default_rng(p)

    # 1. top-hat = sharp-k
    d = gaussian_field(g, dS, rng)
    W = ball_means(g, d)
    errs = []
    for mm in range(n + 1):
        keep = (g.xi <= float(p) ** mm)
        proj = np.real(np.fft.ifft(np.where(keep, np.fft.fft(d), 0)))
        errs.append(np.abs(proj - W[mm]).max())
    lines.append(f"p={p} n={n}: max |ball average - sharp-k projection| = {max(errs):.1e}")

    # 2-4 over realisations
    incs, fracs, partition_ok = [], np.zeros(n + 2), True
    for r in range(R):
        d = gaussian_field(g, dS, rng)
        W = ball_means(g, d)
        incs.append(np.diff(W[:, 0]))                       # walk at x = 0
        first = halo_partition(W, delta_c)
        for mm in range(1, n + 1):                          # disjointness check
            q = p ** mm
            sel = first == mm
            if sel.any():
                res = np.unique(g.x[sel] % q)
                for rr in res[: 20]:
                    if not np.all(first[g.x % q == rr] == mm):
                        partition_ok = False
        fracs += np.bincount(first + 1, minlength=n + 2) / g.N
    incs = np.array(incs)
    C = np.corrcoef(incs.T)
    off = np.max(np.abs(C - np.eye(n)))
    var_ratio = incs.var(axis=0) / dS
    lines.append(f"     increments at x=0: max |off-diagonal correlation| = {off:.3f} "
                 f"(sampling noise ~ {3 / np.sqrt(R):.2f}); variance / dS in "
                 f"[{var_ratio.min():.2f}, {var_ratio.max():.2f}]")
    lines.append(f"     every halo is a whole ball (partition disjoint): {partition_ok}")
    meas = fracs[2:] / R                                    # levels 1..n
    exact = first_passage(dS, delta_c)
    cont = np.diff(np.concatenate([[0.0], ps_continuous(S[1:], delta_c)]))
    lines.append("     level  radius     measured   exact-discrete  continuous-PS")
    for mm in range(1, n + 1):
        lines.append(f"     {mm:5d}  {float(p) ** -mm:.2e}  {meas[mm - 1]:.4f}     {exact[mm - 1]:.4f}"
                     f"          {cont[mm - 1]:.4f}")
    lines.append(f"     total collapsed: measured {meas.sum():.4f}, exact {exact.sum():.4f}, "
                 f"continuous {ps_continuous([S[-1]], delta_c)[0]:.4f}")
    lines.append("")
    plotdata[p] = (S[1:], np.cumsum(meas), np.cumsum(exact))

txt = "\n".join(lines)
print(txt)
open("output/exp7_excursion_linear.txt", "w").write(txt + "\n")

fig, ax = plt.subplots(figsize=(6, 4))
Sc = np.logspace(np.log10(S0 * 0.5), np.log10(S0 * 2 ** (14 * s_exp) * 1.2), 200)
ax.semilogx(Sc, ps_continuous(Sc, delta_c), "-", color=INK2, lw=1.2,
            label="continuous walk: erfc(delta_c / sqrt(2S))")
for i, (p, n) in enumerate(cases):
    S, cm, ce = plotdata[p]
    ax.semilogx(S, ce, "-", color=SERIES[i], lw=1.0)
    ax.semilogx(S, cm, "o", color=SERIES[i], ms=4, label=f"p = {p}: simulated (dots), exact discrete (line)")
ax.set_xlabel("S = variance of the ball average")
ax.set_ylabel("volume fraction in halos of variance <= S")
ax.set_title("p-adic excursion set: collapsed fraction (linear field)")
ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig("output/exp7_excursion_linear.png")
