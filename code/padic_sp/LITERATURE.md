# p-adic Schrödinger–Poisson: literature search

Search done 2026-12-09, before any solver code was written. Method: web and arXiv
searches (not MathSciNet or zbMATH), so coverage of journal-only work, especially
in Russian journals, is incomplete. Items marked *(from memory)* were not re-checked
in this search.

## Bottom line

- **No prior work found on a self-gravitating (Schrödinger–Poisson, Schrödinger–Newton,
  Choquard or Hartree) equation on p-adic or ultrametric space.** Searches for each
  combination returned only real-space Choquard papers.
- **No link found between p-adic analysis and excursion-set / Press–Schechter theory.**
  Recent excursion-set papers still argue about sharp-k versus top-hat filters and
  Markovianity, which is exactly what p-adic space would make exact.
- **The linear theory is well developed**: the hierarchical Laplacian *is* the
  Vladimirov operator, its spectrum and the bound states of `D^α + V` are known, and
  the ball-restriction term `λ0` is in two independent sources.
- **Nonlinear p-adic evolution equations exist** (reaction–diffusion, Navier–Stokes,
  porous medium, "quantum neural networks"), but none with a gravitational or
  Hartree self-interaction.

## 1. Foundations and reviews

- Vladimirov, Volovich, Zelenov, *p-Adic Analysis and Mathematical Physics*, World
  Scientific (1994). *(from memory)* Standard reference for `D^α` and p-adic QM.
- Kochubei, *Pseudo-Differential Equations and Stochastics over Non-Archimedean
  Fields*, Dekker (2001). *(from memory)*
- Dragovich, Khrennikov, Kozyrev, Volovich, Zelenov, "p-Adic mathematical physics:
  the first 30 years", [arXiv:1705.04758](https://arxiv.org/pdf/1705.04758). Review.
- Dragovich et al., "p-Adic Mathematical Physics", [arXiv:0904.4205](https://arxiv.org/pdf/0904.4205). Earlier review.

## 2. The operator on a ball (the "constant shift")

- Kochubei, "Linear and nonlinear heat equations on a p-adic ball",
  [arXiv:1708.03261](https://arxiv.org/pdf/1708.03261). The reference in the task
  spec; correct paper.
- Kochubei, "The Vladimirov–Taibleson operator: inequalities, Dirichlet problem,
  boundary Hölder regularity", [arXiv:2209.07998](https://arxiv.org/pdf/2209.07998).
- Zúñiga-Galindo and Mayes, "p-Adic quantum mechanics, infinite potential wells, and
  continuous-time quantum walks", [arXiv:2410.13048](https://arxiv.org/pdf/2410.13048).
  Linear Schrödinger with `D^α` confined to a ball. Their Remark 1 writes the
  restricted operator as the in-ball integral plus `λ0 ψ`, and their ground-state
  energy `(1-p^-N)/(1-p^(-α-N))` is our `λ0` for N = 1. **This independently confirms
  the offset found in `scratch_operator_checks.py`**: the Dirichlet (zero-extension)
  operator is DFT on non-constant modes and `λ0` on the constant mode.

## 3. Wavelets

- Kozyrev, "Wavelet analysis as a p-adic spectral analysis", Izv. Math. 66 (2002),
  [arXiv:math-ph/0012019](https://arxiv.org/abs/math-ph/0012019). Kozyrev wavelets
  as eigenfunctions of `D^α`. Confirmed numerically in our scratch check.

## 4. Dyson hierarchical model and hierarchical Laplacian

- Dyson, "Existence of a phase-transition in a one-dimensional Ising ferromagnet",
  CMP 12 (1969). *(from memory)* Origin of the hierarchical model.
- Lerner, "Hierarchical Dyson model and p-adic conformal invariance", Theor. Math.
  Phys. 97 (1993), [mathdoc](https://geodesic.mathdoc.fr/item/TMF_1993_97_2_a4).
  Explicit bridge between the Dyson model and fields of a p-adic argument.
- Bendikov, Grigor'yan, Molchanov, "On the spectrum of the hierarchical Schrödinger
  operator", [arXiv:1811.05210](https://arxiv.org/pdf/1811.05210). **Most relevant
  linear paper.** States that with `κ = p^-α` the hierarchical Laplacian coincides with
  the Taibleson–Vladimirov `D^α`; spectrum is pure point with infinite multiplicity and
  compactly supported eigenfunctions; studies negative eigenvalues of `D^α + V`
  (rank-one, ball potentials, CLR-type bounds), with different behaviour for
  recurrent and transient hierarchical walks. For `D^α − σ 1_B` they find no bound
  state at small σ, then one, then many. That is the linear skeleton of our
  ground-state problem.
- "Hierarchical Schrödinger-type operators: the case of potentials with local
  singularities", [arXiv:2006.01821](https://arxiv.org/pdf/2006.01821). Follow-up.
- von Soosten and Warzel, "Singular spectrum and recent results on hierarchical
  operators", [arXiv:1705.04884](https://arxiv.org/pdf/1705.04884). No absolutely
  continuous spectrum for hierarchical Schrödinger operators; hierarchical Anderson
  model survey (Bovier, Molchanov, Kritchevski).
- Pagni, Giachetti, Trombettoni, Defenu, "One-dimensional long-range Ising model: two
  (almost) equivalent approximations", [arXiv:2510.02458](https://arxiv.org/pdf/2510.02458).
  Dyson hierarchical model versus functional-RG LPA; relevant if we want an RG-style
  recursion over scales.

## 5. Linear p-adic quantum mechanics

- Zúñiga-Galindo, "The p-adic Schrödinger equation and the two-slit experiment in
  quantum mechanics", [arXiv:2308.01283](https://arxiv.org/pdf/2308.01283).
- Zúñiga-Galindo, "2-adic quantum mechanics, continuous-time quantum walks, and the
  space discreteness", [arXiv:2502.16416](https://arxiv.org/html/2502.16416v2).
  Discretises on functions constant on balls of radius `2^-l`, the same subspace we
  use. Argues convergence as `l → ∞`; does not note that the subspace is exactly
  invariant. No numerics.
- Zúñiga-Galindo and Chacón-Cortés, "Continuous-time quantum Markov chains and
  discretizations of p-adic Schrödinger equations",
  [arXiv:2508.06712](https://arxiv.org/abs/2508.06712). Has numerics.
- Zúñiga-Galindo, "Non-Archimedean quantum mechanics via quantum groups",
  [arXiv:2210.03071](https://arxiv.org/abs/2210.03071).

## 6. Nonlinear p-adic equations (none gravitational)

- Zúñiga-Galindo, Zambrano-Luna, Indoung, "Pattern formation in quantum hierarchical
  cellular neural networks", [arXiv:2603.27063](https://arxiv.org/abs/2603.27063),
  and "Pseudo-traveling waves and bumps…", [arXiv:2605.18717](https://arxiv.org/html/2605.18717v1).
  p-adic Schrödinger equations with a nonlocal nonlinear coupling on `Z_p`, with
  numerics (p = 2, l = 10). Closest in structure to our problem, but the interaction
  is a neural-network activation, not a Poisson potential.
- Multidimensional nonlinear pseudo-differential evolution equations with p-adic
  variables, [arXiv:1909.06758](https://arxiv.org/pdf/1909.06758); p-adic
  Navier–Stokes, [arXiv:1808.03538](https://arxiv.org/pdf/1808.03538); p-adic porous
  medium, [arXiv:1611.08863](https://arxiv.org/abs/1611.08863); nonlinear dynamics in
  p-adic string theory, [arXiv:math-ph/0306018](https://arxiv.org/abs/math-ph/0306018).
- Pashaev, "p-Adic nonlinear Schrödinger equation and exact gausson solutions",
  [arXiv:2612.11130](https://arxiv.org/pdf/2612.11130) (Dec 2026). **Despite the
  title, not on p-adic space**: a p-deformed dispersive operator on the real line with
  a local logarithmic nonlinearity. Not prior art for us.

## 7. Gravity and cosmology with p-adics

- Dragovich et al., "Towards p-adic matter in the universe",
  [arXiv:1205.4409](https://arxiv.org/pdf/1205.4409), and "A p-adic matter in a
  closed universe", [arXiv:2201.02200](https://arxiv.org/pdf/2201.02200). p-adic
  string-inspired matter in real FRW cosmology; space is not ultrametric.
- Gubser et al., "Edge length dynamics on graphs with applications to p-adic
  AdS/CFT", [arXiv:1612.09580](https://arxiv.org/pdf/1612.09580). Gravity-like
  dynamics on the Bruhat–Tits tree (the bulk), not a Newtonian potential on `Q_p`.
- Nothing found on Newtonian self-gravity or structure formation in ultrametric space.

## 8. Real-space analogues for the (a, b) family

- Moroz and Van Schaftingen, "Groundstates of nonlinear Choquard equations",
  [arXiv:1205.6286](https://arxiv.org/html/1205.6286), and "A guide to the Choquard
  equation", [arXiv:1606.02158](https://arxiv.org/abs/1606.02158).
- Fröhlich and Lenzmann, "Blow-up for nonlinear wave equations describing boson
  stars", [arXiv:math-ph/0511003](https://arxiv.org/abs/math-ph/0511003). Real 3D
  with `a = 1, b = 2` sits exactly on the critical line `a = d − b`, and there the
  answer is a Chandrasekhar-type critical mass with blow-up above it. **This is what
  we should expect to find on the p-adic critical line**, so step 5 should measure a
  threshold mass there, not just a boundary.
- Normalized solutions for a fractional Schrödinger–Poisson system,
  [arXiv:2402.00464](https://arxiv.org/pdf/2402.00464). Real-space `(-Δ)^s`,
  `(-Δ)^t` version of our family.

## 9. Excursion-set background

- Zentner, "The excursion set theory of halo mass functions, halo clustering, and
  halo growth", [arXiv:astro-ph/0611454](https://arxiv.org/pdf/astro-ph/0611454).
  Review; covers the sharp-k versus top-hat filter problem.
- Bond, Cole, Efstathiou, Kaiser, ApJ 379 (1991). *(from memory)* Original excursion set.
- Recent PBH work still debating Markovianity and cloud-in-cloud:
  [arXiv:2509.25871](https://arxiv.org/abs/2509.25871v2),
  [arXiv:2603.04185](https://arxiv.org/html/2603.04185v1). Neither mentions p-adics.

## What this changes in the plan

1. Cite Bendikov–Grigor'yan–Molchanov for the linear operator facts and use their
   `D^α − σ 1_B` bound-state thresholds as a validation test of the linear solver.
2. Treat the critical line as a boson-star-type problem: look for a critical mass
   `M_c(p, a)`, measured by n-convergence.
3. The excursion-set angle appears to be open. It is the most distinctive idea, but
   it is a separate project from the ground-state study.
