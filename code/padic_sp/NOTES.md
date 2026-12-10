# p-adic Schrödinger–Poisson: notes (steps 1 to 6, plus excursion set)

Stage 1 covers the 1D core: the operator, Poisson, ground states and real-time
evolution (steps 1 to 4). Stage 2 covers the (a, b) stability map, the critical
line, a real-time collapse run, and the comparison across p (steps 5 and 6).
Stage 3 tests the excursion-set (halo mass function) picture on the same model.
Literature: see `LITERATURE.md`.

## Stage 2 headline results

1. **The hypothesis a > 1 - b holds.** In the main map (p = 2, G = 10, M = 1,
   841 cells), every cell off the line is classified as the hypothesis predicts,
   except one search failure (below). The boundary does not move with G (1, 10,
   100), with the operator convention (DFT or Dirichlet), or with p (2, 3, 5).
   On the collapse side E_n diverges with exponent exactly 1 - b, as predicted.
2. **The critical line a + b = 1 has a sharp threshold coupling G_c(p, a)**
   (at M = 1), as for boson stars. G_c lies 5 to 21 % below the uniform-ball bound
   2 (1 - p^-a) / (1 - p^(-1-a)), so the optimal collapsing profile is not a
   uniform ball. G_c rises with p and with a.
3. **Collapse in real time is partial.** On the collapse side, evolution from a
   noisy uniform ball conserves energy and does not drop any finite mass to the
   grid scale. Instead it grows a power-law density cusp, rho ~ r^-0.5, reaching
   down to the grid. The cusp profile at a fixed radius is the same for n = 20, 28
   and 36, so it is a continuum feature, not a grid artefact. About 1 % of the mass
   ends up inside radius 2^-12. The stable side shows only a breathing flat core.

## Model

Space is Z_p at resolution p^-n: functions constant on balls of radius p^-n,
indexed by x in Z/p^n, Haar weight h = p^-n per point (total measure 1).

    i dpsi/dt = D^a psi + phi psi
    D^b phi   = -G (|psi|^2 - mean |psi|^2)
    E = <psi, D^a psi> + (1/2) <phi, |psi|^2>      (Haar inner products)

Note there is no 1/2 on the kinetic term, so the energy has none either.

## How to run

    pip install numpy scipy matplotlib
    python3 exp1_operator.py        # step 1, ~10 s
    python3 exp2_green.py           # step 2
    python3 exp3_ground_state.py    # step 3, ~20 s
    python3 exp3b_core_scan.py      # step 3b, ~70 s
    python3 exp4_realtime.py        # step 4, ~10 s
    python3 dimension_check.py      # d-dimensional equivalence
    python3 exp5_stability_map.py 2 10 dft     # step 5 main map, ~6 min on 4 cores
    python3 exp5_stability_map.py 2 1 dft      # variants (coarse grid), ~1 min each:
    python3 exp5_stability_map.py 2 100 dft    #   G = 1, 100
    python3 exp5_stability_map.py 2 10 dirichlet   # other convention
    python3 exp5_stability_map.py 3 10 dft     # step 6: p = 3
    python3 exp5_stability_map.py 5 10 dft     # step 6: p = 5
    python3 exp5_plot.py                       # figures for the maps
    python3 exp5b_critical_line.py  # threshold coupling on a + b = 1, ~5 min
    python3 exp6_collapse_run.py    # real-time collapse run, ~1 min
    python3 exp7_excursion_linear.py    # stage 3: linear excursion set, ~1 min
    python3 exp8_linear_growth.py       # stage 3: linear Jeans growth check
    python3 exp9_ball_collapse.py       # stage 3: single-ball collapse, a few min
    python3 exp10_gaussian_ics.py       # stage 3: Gaussian initial conditions, a few min

Outputs (text and figures) go to `output/`.

## Verified (numerically, to round-off unless stated)

1. **The DFT multiplier is exact.** |xi|_p = p^(n - v_p(k)) on Z/p^n
   diagonalises D^alpha. Both signs of the DFT exponent give the same multiplier.
2. **The direct real-space sum is exact, not an approximation.** With weight
   h = p^-n per point it equals the continuum integral on Z_p, because every
   point in another cell is the same distance from x (ultrametricity).
3. **The offset between them is not a uniform constant.**
   `D_dft = D_direct + lambda0 (I - P0)`, where P0 projects onto constants and
   `lambda0 = (1 - 1/p) / (1 - p^(-1-alpha))`. The best uniform constant leaves a
   misfit of about 3 to 12 % of the offset (`exp1_operator.txt`). lambda0 is the
   jump rate out of the ball. It does not depend on n, so it is a boundary effect,
   not a grid effect. It also appears in Zúñiga-Galindo and Mayes (arXiv:2410.13048).
4. **Kozyrev wavelets are eigenfunctions** with eigenvalue p^(alpha (gamma + 1))
   for support radius p^-gamma, at any centre.
5. **The Green's function equals the Riesz kernel up to a constant.**
   N·ifft(|xi|^-b) = |x|_p^(b-1) / Gamma_p(b) + C exactly at every x != 0, with
   Gamma_p(b) = (1 - p^(b-1)) / (1 - p^-b). At b = 1 the kernel is
   (1-p)/(p ln p) ln|x|_p + C. C does not depend on n. For b < 1 it equals
   -∫_{Z_p} |eta|^-b d eta (checked for p = 2, b = 0.3: C = -1.30063). So the
   DFT potential is the isolated (vacuum) potential of the mass in the ball, less a
   constant times the mass, which is a global phase.
6. **Ground states (a = 2, b = 0.5, G = 1000, M = 1) from random, non-radial,
   complex starts:**
   - The energy does not depend on n. It is the same to 10 digits for n = 8, 10, 12
     (p = 2), 5, 6, 7 (p = 3) and 4, 5 (p = 5).
   - Three different random starts reach the same energy, with different centres.
   - Radial symmetry emerges without being imposed: |psi|^2 is constant on every
     shell about the peak to 1e-10, and the state is real up to a global phase
     to 1e-14.
   - The Euler–Lagrange residual is about 4e-5.
7. **Real-time Strang split-step:**
   - Mass is conserved to 1e-13.
   - The energy error is bounded and oscillatory, with no secular drift, and scales
     as dt^1.99.
   - The ground state stays stationary: |psi| changes by 5e-5 over T = 0.01.
8. **The radial reduction is exact.** It reproduces the full-grid operators on
   radial functions to round-off, and the ground-state energy to 5e-9 relative
   (the imaginary-time dtau bias).
9. **d dimensions reduce to 1D with q = p^d.** (Z/p^n)^d with the max norm has the
   same D^alpha spectrum as Z/q^n with q = p^d and exponent alpha/d. The 1D DFT on
   Z/q^n still diagonalises it, even though q is composite.

## Convention chosen: DFT multiplier (|xi|^alpha, 0 on constants)

- It is the natural operator on Z_p as a compact group, the analogue of a periodic
  box.
- For Poisson it gives the isolated potential up to a constant (item 5). So there
  is no periodic-versus-isolated boundary problem.
- The three candidates differ only in how the constant mode is weighted. The
  Dirichlet version (the Q_p operator with psi = 0 outside the ball) gives
  lambda0 on constants and |xi|^alpha elsewhere. The regional version (the direct
  sum) gives |xi|^alpha - lambda0 and 0. Dirichlet and regional differ from each
  other only by a global phase.
- All three are implemented (`conv_a=`). The choice can only matter when the
  uniform state competes, which is at weak coupling. Step 5 should be run with
  both DFT and Dirichlet there.

## New findings (not in the original hypotheses)

- **Ground states have an exactly flat core.** |psi|^2 is constant on a ball of
  radius p^-m, to round-off, with a power-law tail rho ∝ |x|^(-2(1+a)). The
  measured local slope is -5.5 to -6.2 against a predicted -6. The reason is
  ultrametric: inside a ball of uniform density both D^a psi and phi are constant,
  so there is no force within the core ("p-adic shell theorem").
- **The core radius is quantised.** It can only be a power of p, so as G increases
  the core shrinks in discrete steps, one level per factor p^(a+b-1) in G. The
  measured staircase follows the continuum scaling L* ~ G^(-1/(a+b-1))
  (`exp3b_core_scan.png`).
- **There are many stationary states.** At fixed G the SCF solver, started from
  uniform cores of different sizes, converges to up to 8 distinct stationary states
  with different core sizes. Whether these are metastable (local minima) or saddles
  is **not yet checked**.
- **Refinement never creates smaller structure.** The level-k subspace (functions
  constant at scale p^-k) is exactly invariant under the full nonlinear dynamics.
  A state with no structure below p^-k keeps none for all time, at any n. So in p-adic
  SP, collapse can only amplify small-scale structure already present in the initial
  state. **This matters for step 5:** a real-time "collapse run" must start with
  power at all scales, or it cannot collapse at all.
- **The breathing response is a single undamped tone.** After G -> 1.3 G the
  central density oscillates as an almost pure sinusoid with no visible damping
  over about 28 periods, consistent with the few-frequency spectrum of D^a.

## Stage 2: method

**Wavelet radial solver** (`WaveletRadialSP`). Radial functions about a point are
expanded in the radial wavelet basis e_j (differences of normalised ball
indicators between consecutive scales). Both D^a and the Poisson inverse are
exactly diagonal there, and coefficients hold scale differences directly. This
removes the cancellation that limited the shell-value solver to n <= 18. It
matches the shell-value SCF solver to 13 digits (-4037.6505996092 at G = 1000,
which itself matches the full grid within the imaginary-time bias) and runs at
n = 200.

Ground states come from a normalised gradient flow with the kinetic part implicit
and the potential explicit. Its fixed points satisfy the Euler–Lagrange equation
exactly, with no step-size bias. Because there are many local minima, each
energy is the lowest over starts from uniform cores at roughly 20 levels,
each with 1e-3 noise in every coefficient.

**Classification** (`exp5_stability_map.py`). E_n is computed at three levels with
p^-n near 2^-100, 2^-150 and 2^-200. Scales this small are physically
meaningless, but they are needed. Near the line, the soliton size
L* ~ (GM)^(-1/(a+b-1)) really is that small, and at n <= 60 the cells just above
the line looked like collapse (checked: they converge only past n ~ 100).
- *Stable*: E_n3 = E_n2 to 1e-6.
- *Collapse*: the local exponent log_p(E_n3/E_n2)/(n3 - n2) is within 0.02 of 1 - b.
- *Undecided*: anything else.
The hypothesis is drawn on the figure but plays no part in the classification.

## Stage 2: results in detail

- **Main map** (`exp5_stability_map.png`, p = 2, G = 10). Off the line: 750 cells
  stable as predicted, 81 collapse as predicted, and 1 undecided, (a, b) =
  (0.5, 0.6). That cell is a search failure, not physics: its E_200 came out above
  E_150, which is impossible because the subspaces are nested. With starts at
  every second level, E_200 = E_150 = -49441.40197, so it is stable. The 9 cells
  exactly on the line all collapse at G = 10, which is above G_c there.
- **Variants** (`exp5_variants.png`, coarse grid). The collapse region is the same
  25 cells in every variant: G = 1, G = 100, Dirichlet convention, p = 3 and
  p = 5. Three cells came out undecided:
  - p = 5 at (0.5, 0.55) and (0.3, 0.75): search failures, with E_n not monotone
    in n.
  - p = 2, G = 100 at (0.1, 0.95): a + b - 1 = 0.05, so the soliton is still
    unresolved at 2^-200 (local exponent 0.011, against 0.05 for collapse).
- **Weak coupling, where the convention matters.** At G = 1 (DFT convention) most
  of the stable region has the uniform state as its ground state (no bound state).
  At larger p more of the map is uniform at G = 10. With the Dirichlet convention
  at G = 10 no cell is uniform, because the uniform state costs lambda0 there. So
  whether a localised ground state exists depends on the convention and on G. The
  collapse boundary depends on neither.
- **Critical line** (`exp5b_critical_line.txt`). G_c found by bisection, with
  collapse tested by E_n2 / E_n1 ~ p^((n2-n1) a):

  | p | a = 0.2 | a = 0.4 | a = 0.6 | a = 0.8 |
  |---|---------|---------|---------|---------|
  | 2 | 0.4232 | 0.6767 | 0.8383 | 0.9456 |
  | 3 | 0.5022 | 0.8013 | 0.9904 | 1.1148 |
  | 5 | 0.6090 | 0.9650 | 1.1848 | 1.3251 |

  The ratio to the uniform-ball bound is 0.79 to 0.95. Repeating at half the n,
  1.001 G_c collapses and 0.999 G_c does not, for a = 0.4, 0.6 and 0.8. At
  a = 0.2 the half-n test cannot detect collapse even at 1.001 G_c: the growth
  over 20 levels is too small near threshold. So G_c at a = 0.2 is less certain.
- **Collapse run** (`exp6_collapse_run.png`). Radial real-time Strang in the
  wavelet basis, checked against the full grid to 3e-13. Start: a uniform 2^-4
  ball with 1e-6 noise. On the collapse side (a = b = 0.3, G = 10):
  - Energy is conserved to 1e-8 (6e-7 at n = 36).
  - The core first sloshes, then from t ~ 2 builds a cusp. The late-time density
    slope is -0.41, -0.48 and -0.52 for n = 20, 28 and 36: close, but not converged
    in n.
  - Mass inside 2^-12 rises from 0.4 % to about 1 % and saturates. No finite mass
    falls to the grid.

  On the stable side (a = 2, b = 0.5) the core stays flat and breathes. A plausible
  reason the bulk does not collapse: in a uniform background, perturbations at scale
  p^-k are linearly stable when p^(k(a+b)) > 2 G rho0, so every fine scale is stable
  for a + b > 0. Collapse needs a coherent nonlinear concentration, and p-adic
  space has no continuous dilations, so there is no virial identity to force
  one. This explanation is argued, not proven.

## Stage 3: excursion set and halo formation

Question: is this model a clean testbed for the excursion-set (Press-Schechter /
Bond et al.) halo mass function, since in p-adic space a top-hat ball filter is
exactly a sharp-k filter?

### Headline

1. **The linear excursion set is exact here** (exp7). The ball average of a field
   equals its sharp-k projection to 2e-15; the ball-average random walk has
   independent increments (exactly Markovian); and assigning each point to the
   largest ball whose average crosses delta_c gives a partition into disjoint
   whole balls (ultrametric, so no cloud-in-cloud overlap ambiguity). The measured
   collapsed fractions match the exact discrete first-passage calculation
   (`excursion.first_passage`). The continuous formula erfc(delta_c / sqrt(2 S))
   overestimates the total collapsed fraction by 33 % (p = 2), 42 % (p = 3) and
   54 % (p = 5), because the walk only takes p-adic steps and can jump over the
   barrier between levels.
2. **Linear growth is exact too** (exp8). For a density shell at |xi| = p^j the
   linearised SP gives omega^2 = lambda (lambda - 2 G rho0 nu) with
   lambda = p^(j a), nu = p^(-j b). Measured to 1e-9 (oscillating shells) and 1e-7
   (growing shells). For a = b, all scales above the Jeans scale grow at the same
   rate sqrt(2 G rho0), the analogue of CDM above the FDM Jeans scale.
3. **But the nonlinear dynamics has no collapse threshold** (exp9). A single
   overdense ball grows as cosh(gamma t), then saturates at
   delta_max ~ C / sqrt(Lambda_m), Lambda_m = 2 G rho0 p^(-m(a+b)), and swings back.
   delta_max does not depend on the initial amplitude (1e-4 vs 1e-3 agree to 4
   digits in almost every cell). C is about 2.0 at the largest ball and rises to
   2.3 to 2.9 (p = 2) and 2.7 to 3.6 (p = 3) at smaller balls. This looks like a
   two-mode (Josephson) pendulum: mass can only move between a ball and its
   parent at a bounded rate, a flux limit. It is the p-adic analogue of the
   v_max = nu pi N limit in the Euclidean solver. There is no delta_c at which
   collapse runs away.
4. **From Gaussian initial conditions, nonlinear objects form only near the Jeans
   scale** (exp10, p = 2, n = 13, a = b = 1, full grid, no symmetry imposed).
   Balls above the Jeans scale stay quasi-linear, with late-time overdensities of
   0.01 to 2, within a factor of 2 of 2 / sqrt(Lambda). At and below the Jeans
   scale the structure is a flat soliton core with delta of about 10. The result
   barely changes between initial amplitudes 1e-6 and 1e-4. Energy is conserved
   to 1e-6.

**Verdict (negative):** the linear excursion-set machinery is exact and elegant
in p-adic space, but this SP dynamics does not form halos by threshold crossing,
so the excursion-set mass function does not describe its structure formation.
Hierarchical merging of the kind CDM shows does not happen: large balls saturate
rather than collapse.

### Caveats

- The saturation mechanism is argued from the two-mode picture, not derived; C is
  measured, not predicted.
- For a = 2, b = 0.5 at G = 1e4 and 1e5, a few cells give delta_max differing by
  up to 25 % between the two initial amplitudes. Not resolved; the a = b = 1 and
  p = 3 cells agree to 4 digits.
- exp9 runs are radial (a level-m invariant subspace), so they are close to a
  few-mode system by construction. exp10 is a single realisation at n = 13 with a
  static background: no expansion, so no growing-mode decay of the flux limit
  with time is tested.
- Expansion could change the picture (delta_max ~ 1/sqrt(Lambda) and Lambda
  falls with rho0), but that is a guess, not a test.

## Assumed, not yet verified

- That the ground states found are global minimisers. Many starts reach the same
  lowest state, but this is not a proof, and the search failures above show the
  search can miss it.
- That the extra stationary states (stage 1) are metastable. The wavelet flow, a
  gradient flow, does converge to several distinct states from noisy starts, which
  suggests local minima, but no second-variation test was run.
- That the collapse run is representative. It was run radially only (the full grid,
  n <= 12, showed no bulk collapse either), from one family of initial states, and
  over finite times.

## Did anything contradict the hypotheses?

- **"Restricting to the ball may add a constant shift"**: the shift is not
  constant. It applies to the non-constant modes only (item 3). The formula in the
  task spec is right otherwise.
- **"Ground states constant on shells"**: confirmed, and stronger. They are
  exactly constant on a whole ball (the core), not only on each shell.
- **"Stable ground state when a > 1 - b, collapse to the grid scale otherwise"**:
  - The boundary is confirmed, for p = 2, 3, 5, G = 1 to 100, and both conventions.
  - "Stable ground state" is only true at strong enough coupling. At weak
    coupling the ground state is the uniform state (DFT convention).
  - On the line itself the outcome depends on G versus G_c.
  - "Collapse to the grid scale" holds for the energy minimiser. Real-time
    evolution instead forms a cusp and moves only about 1 % of the mass inward.

## Known limits of this code

- **Imaginary-time bias.** Split-step imaginary time has an O(dtau) bias in its
  fixed point. `ground_state` therefore cuts dtau by 4x until the step-independent
  Euler–Lagrange residual is below tolerance. The wavelet flow has no such bias.
- **Shell-value radial solvers.** `RadialSP` (SCF) is limited by precision to
  p^(a n) below about 1e11. Use `WaveletRadialSP` beyond that.
- **Local minima.** The ground-state search is multi-start, not global. One search
  failure in the main map and two at p = 5 were caught by the monotonicity of E_n.
- **Radial only at large n.** Stage 2 results beyond n ~ 12 assume radial symmetry.
  The full-grid runs support it for ground states, but non-radial dynamics at
  large n were not tested.

## Next

- Second-variation test of the extra stationary states (metastable or saddle).
- Converge the cusp slope in n and time; check whether it relates to a and b.
- Expanding background (comoving SP with a(t)): does the flux limit relax so that
  large balls can collapse late?
- Derive the saturation constant C from a reduced few-mode model.
