# p-adic Schrödinger–Poisson: notes (stage 1, steps 1 to 4)

Stage 1 covers the 1D core: the operator, Poisson, ground states and real-time
evolution. The (a, b) stability scan (step 5) and the p comparison (step 6) are
not done yet. Literature: see `LITERATURE.md`.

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

## Assumed, not yet verified

- That the imaginary-time and SCF ground states are global minimisers. Both methods
  agree, and many random starts reach the same state, but this is not a proof.
- The interpretation of the extra SCF states as metastable (see above).
- That the radial SCF solver's global minimum equals the full-grid one at every G.
  It was checked only at G = 1000.

## Did anything contradict the hypotheses?

- **"Restricting to the ball may add a constant shift"**: the shift is not
  constant. It applies to the non-constant modes only (item 3). The formula in the
  task spec is right otherwise.
- **"Ground states constant on shells"**: confirmed, and stronger. They are
  exactly constant on a whole ball (the core), not only on each shell.
- Nothing else contradicted so far. The stability boundary a > 1 - b is untested
  (step 5).

## Known limits of this code

- **Imaginary-time bias.** Split-step imaginary time has an O(dtau) bias in its
  fixed point. `ground_state` therefore cuts dtau by 4x until the step-independent
  Euler–Lagrange residual is below tolerance.
- **Radial solver precision.** The radial matrices span eigenvalues up to p^(a n),
  so double precision limits the radial SCF solver to p^(a n) below about 1e11
  (n <= 18 for p = 2, a = 2). At n = 20 it fails to converge; at n = 48 it gives
  nonsense. Pushing n further for collapse studies needs a better-conditioned
  formulation, for example working in the wavelet basis where D^a is diagonal, or
  eliminating high modes analytically.

## Next (step 5 onwards)

- Classify each (a, b) by how E_n scales with n: converges (stable) versus
  E_n ~ -p^(n(1-b)) (collapse). Do not use the profile at a single n.
- On the critical line a = 1 - b, look for a threshold mass, as for boson stars.
- Check the stability of the extra SCF states with a second-variation test.
