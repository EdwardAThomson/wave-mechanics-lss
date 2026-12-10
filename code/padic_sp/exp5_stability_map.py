"""Step 5: (a, b) stability map, classified by how the ground-state energy scales with n.

For each (a, b) the lowest energy E_n over many starts is found with the wavelet
radial solver at three levels n with p^-n about 2^-100, 2^-150, 2^-200. These
scales are absurdly small physically, but the radial solver is exact and stays
well conditioned, and near the line a = 1 - b the soliton size
L* ~ (GM)^(-1/(a+b-1)) really is that small. With n <= 60 the cells just above
the line could not be told apart from collapse.
  stable    : E_n3 equals E_n2 to 1e-6 (converged in n)
  collapse  : E_n -> -inf with local exponent s = log_p(E_n3/E_n2)/(n3-n2) within
              0.02 of 1 - b, the scaling of a state stuck at the grid scale
  undecided : anything else (not converged and not on the collapse scaling)
Stable cells are split into localised (E < 0) and uniform (E = 0 to round-off).
Nothing is tuned to the hypothesis a > 1 - b; it is only drawn on the figure.

Usage: python3 exp5_stability_map.py [p] [G] [conv] [fine|coarse]
The default grid is fine (step 0.1 in a, 0.05 in b) for p = 2, G = 10, dft and
coarse (step 0.2 in a, 0.1 in b) for the variants, which are robustness checks.
"""
import sys
import numpy as np
from multiprocessing import Pool
from padic_sp import WaveletRadialSP

P = int(sys.argv[1]) if len(sys.argv) > 1 else 2
G = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
CONV = sys.argv[3] if len(sys.argv) > 3 else "dft"
M = 1.0
# comparable smallest scale across p: n chosen so p^-n is about 2^-100, 2^-150, 2^-200
NS = [int(round(k * np.log(2) / np.log(P))) for k in (100, 150, 200)]
FINE = (sys.argv[4] == "fine") if len(sys.argv) > 4 else (P == 2 and G == 10.0 and CONV == "dft")
A = np.round(np.arange(0.1, 2.91, 0.1 if FINE else 0.2), 2)
B = np.round(np.arange(0.05, 1.451, 0.05 if FINE else 0.1), 2)


def lowest(a, b, n):
    s = WaveletRadialSP(P, n, a, b, G, conv_a=CONV)
    best = None
    step = max(1, n // 20)
    for L in list(range(0, n + 1, step)) + [n]:
        c, E, r, it = s.flow(s.start(L, M, 1e-3, np.random.default_rng(1000 + L)), M)
        if best is None or E < best[0]:
            best = (E, r, it)
    return best


def cell(ab):
    a, b = ab
    Es, rs = [], []
    for n in NS:
        E, r, _ = lowest(a, b, n)
        Es.append(E); rs.append(r)
    E1, E45, E60 = Es   # E45, E60: second and third levels
    dn = NS[2] - NS[1]
    if abs(E60) < 1e-20 and abs(E45) < 1e-20:
        cls, s = "uniform", 0.0
    else:
        s = np.log(E60 / E45) / (dn * np.log(P)) if E60 < 0 and E45 < 0 else np.nan
        if abs(E60 / E45 - 1) < 1e-6:
            cls = "localised"
        elif abs(s - (1 - b)) < 0.02 and s > 0.02:
            cls = "collapse"
        else:
            cls = "undecided"
    return (a, b, cls, s, E1, E45, E60, max(rs))


if __name__ == "__main__":
    cells = [(a, b) for b in B for a in A]
    with Pool() as pool:
        rows = pool.map(cell, cells, chunksize=4)
    tag = f"p{P}_G{G:g}_{CONV}"
    with open(f"output/exp5_map_{tag}.txt", "w") as fh:
        fh.write(f"# p={P} G={G} M={M} conv={CONV} n={NS}\n")
        fh.write("# a b class exponent E_n1 E_n2 E_n3 max_residual\n")
        for r in rows:
            fh.write(f"{r[0]:.2f} {r[1]:.2f} {r[2]} {r[3]:.4f} {r[4]:.10g} {r[5]:.10g} "
                     f"{r[6]:.10g} {r[7]:.1e}\n")
    cls = [r[2] for r in rows]
    print(tag, {c: cls.count(c) for c in set(cls)})
    # boundary test: for each b < 1, the smallest a that is not collapse
    for b in B:
        sub = [r for r in rows if r[1] == b]
        coll = [r[0] for r in sub if r[2] == "collapse"]
        ok = [r[0] for r in sub if r[2] in ("localised", "uniform")]
        und = [r[0] for r in sub if r[2] == "undecided"]
        print(f"b={b:.2f}: 1-b={1 - b:+.2f}  collapse a<= {max(coll) if coll else '-'}  "
              f"stable a>= {min(ok) if ok else '-'}  undecided {und}")
