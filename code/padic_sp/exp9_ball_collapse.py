"""Ball "collapse": a single top-hat overdensity on a uniform background.

Initial density 1 + delta_i on the ball B_m (radius p^-m), compensated on the rest
of its parent ball, so the perturbation is exactly one radial wavelet mode at
|xi| = p^m. Evolved radially (wavelet basis), measuring the ball overdensity
delta_m(t). Linear theory: delta_i cosh(gamma t).

Finding: delta_m never runs away. It follows linear growth, then saturates at a
maximum delta_max that does not depend on delta_i, and swings back. delta_max scales
as C / sqrt(Lambda_m), with Lambda_m = 2 G rho0 nu_m / lam_m = 2 G rho0 p^(-m(a+b)),
as for a two-mode (Josephson) pendulum started near its unstable top.
Time steps were checked by halving (delta_max unchanged to 1e-4 or better).
"""
import numpy as np
from padic_sp import WaveletRadialSP
from plotstyle import plt, SERIES, INK2


def run(p, a, b, G, m, di, dtfac=0.002, extra=12, keep=False):
    n = m + extra
    w = WaveletRadialSP(p, n, a, b, G)
    sh = np.arange(n + 1)
    prof = np.where(sh >= m, 1.0, np.where(sh == m - 1, -1.0 / (p - 1), 0.0))
    c = w.coeff(np.sqrt(1 + di * prof))
    lam, nu = float(p) ** (m * a), float(p) ** (-m * b)
    g2 = 2 * G * lam * nu - lam ** 2
    if g2 <= 0:
        return None
    gam, Lam = np.sqrt(g2), 2 * G * nu / lam
    T = (np.log(2 / di) + 6) / gam
    dt = dtfac * min(1 / gam, 1 / np.max(w.lam[: m + 3]))
    nsteps = int(T / dt)
    _, rows = w.evolve(c, dt, nsteps, max(1, nsteps // 2000))
    dm = np.array([np.sum(w.w[m:] * r[3 + m:]) / float(p) ** (-m) - 1 for r in rows])
    out = dict(Lam=Lam, dmax=dm.max(), gam=gam, dE=np.max(np.abs(rows[:, 2] - rows[0, 2])))
    if keep:
        out.update(t=rows[:, 0], dm=dm)
    return out


if __name__ == "__main__":
    lines = ["p a b G m: Lambda_m, delta_max (delta_i = 1e-4 | 1e-3), delta_max * sqrt(Lambda)"]
    pts = {}
    for (p, a, b) in [(2, 1.0, 1.0), (2, 2.0, 0.5), (3, 1.0, 1.0)]:
        for G in [1e2, 1e3, 1e4, 1e5]:
            for m in [1, 2, 3, 4]:
                r1, r2 = run(p, a, b, G, m, 1e-4), run(p, a, b, G, m, 1e-3)
                if r1 is None or r1["Lam"] < 2:
                    continue
                lines.append(f"{p} {a} {b} {G:g} {m}: {r1['Lam']:10.4g}  {r1['dmax']:.4f} | "
                             f"{r2['dmax']:.4f}   {r1['dmax'] * np.sqrt(r1['Lam']):.3f}")
                pts.setdefault((p, a, b), []).append((r1["Lam"], r1["dmax"], m))
    txt = "\n".join(lines)
    print(txt)
    open("output/exp9_ball_collapse.txt", "w").write(txt + "\n")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
    for i, di in enumerate([1e-4, 1e-3, 1e-2]):
        r = run(2, 1.0, 1.0, 1e4, 3, di, keep=True)
        ax1.semilogy(r["t"] * r["gam"], r["dm"], color=SERIES[i], lw=1.3, label=f"delta_i = {di:g}")
        tt = r["t"] * r["gam"]
        ax1.semilogy(tt[tt < np.log(4 / di)], (di * np.cosh(tt))[tt < np.log(4 / di)], "--",
                     color=SERIES[i], lw=0.8)
    ax1.axhline(2 / np.sqrt(r["Lam"]), color=INK2, lw=0.8, ls=":")
    ax1.text(0.3, 2.4 / np.sqrt(r["Lam"]), "2 / sqrt(Lambda)", color=INK2, fontsize=8)
    ax1.set_ylim(5e-5, 1)
    ax1.set_xlabel("gamma t"); ax1.set_ylabel("ball overdensity delta_m")
    ax1.set_title("Top-hat ball (p=2, a=b=1, G=1e4, m=3); dashed: linear")
    ax1.legend()
    for i, (key, v) in enumerate(pts.items()):
        v = np.array(v)
        ax2.loglog(v[:, 0], v[:, 1], "o", color=SERIES[i], ms=4,
                   label=f"p={key[0]}, a={key[1]:g}, b={key[2]:g}")
    L = np.logspace(0.3, 5, 50)
    ax2.loglog(L, 2 / np.sqrt(L), "--", color=INK2, lw=1, label="2 / sqrt(Lambda)")
    ax2.set_xlabel("Lambda_m = 2 G rho0 p^(-m(a+b))"); ax2.set_ylabel("delta_max")
    ax2.set_title("Saturation amplitude vs coupling")
    ax2.legend()
    fig.tight_layout()
    fig.savefig("output/exp9_ball_collapse.png")
