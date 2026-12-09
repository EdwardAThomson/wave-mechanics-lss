"""Step 5b: threshold coupling on the critical line a + b = 1.

On a = 1 - b the energy of a state of size L scales as L^-a (A M - B G M^2), so
collapse should depend on G M, not on L: a sharp threshold G_c (at M = 1), as for
boson stars. We bisect in G: collapse means E_n -> -inf with E_n2 / E_n1 close to
p^((n2 - n1) a); no collapse means E_n stays bounded.

Comparison value: a uniform ball of radius p^-m gives, as m -> inf,
    G_ball = 2 (1 - p^-a) / (1 - p^(-1-a)),
an upper bound on G_c (any trial state that reaches E < 0 at all scales bounds it).
"""
import sys
import numpy as np
from padic_sp import WaveletRadialSP

def collapses(p, a, G, n1, n2):
    b = 1 - a
    Es = []
    for n in (n1, n2):
        s = WaveletRadialSP(p, n, a, b, G)
        best = None
        for L in list(range(0, n + 1, max(1, n // 10))) + [n - 1, n]:
            c, E, r, it = s.flow(s.start(L, 1.0, 1e-3, np.random.default_rng(L)), 1.0)
            best = E if best is None else min(best, E)
        Es.append(best)
    ratio = Es[1] / Es[0] if Es[0] < 0 else 0.0
    return Es[1] < 0 and ratio > 0.5 * p ** ((n2 - n1) * a), Es

rows = []
for p in (2, 3, 5):
    n1 = int(round(60 * np.log(2) / np.log(p)))
    n2 = int(round(100 * np.log(2) / np.log(p)))
    for a in (0.2, 0.4, 0.6, 0.8):
        G_ball = 2 * (1 - p ** -a) / (1 - p ** (-1 - a))
        lo, hi = 0.2 * G_ball, 1.5 * G_ball
        assert not collapses(p, a, lo, n1, n2)[0] and collapses(p, a, hi, n1, n2)[0]
        for _ in range(20):
            mid = 0.5 * (lo + hi)
            if collapses(p, a, mid, n1, n2)[0]:
                hi = mid
            else:
                lo = mid
        Gc = 0.5 * (lo + hi)
        # same with different n to check n-independence
        n1b, n2b = n1 // 2, n2 // 2
        check = (collapses(p, a, Gc * 1.001, n1b, n2b)[0], collapses(p, a, Gc * 0.999, n1b, n2b)[0])
        rows.append((p, a, Gc, G_ball, check))
        print(f"p={p} a={a:.1f} b={1 - a:.1f}: G_c = {Gc:.6f}  ball bound {G_ball:.6f}  "
              f"ratio {Gc / G_ball:.4f}  at half the n: collapse at 1.001 G_c {check[0]}, "
              f"at 0.999 G_c {check[1]}", flush=True)

with open("output/exp5b_critical_line.txt", "w") as fh:
    fh.write("# p a G_c G_ball G_c/G_ball collapse_at_1.001Gc_halfn collapse_at_0.999Gc_halfn\n")
    for p, a, Gc, Gb, ch in rows:
        fh.write(f"{p} {a:.1f} {Gc:.8f} {Gb:.8f} {Gc / Gb:.6f} {ch[0]} {ch[1]}\n")
