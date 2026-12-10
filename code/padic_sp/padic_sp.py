"""p-adic Schrodinger-Poisson on the truncated p-adic integers Z/p^n.

Space is Z_p resolved at scale p^-n: functions constant on balls of radius p^-n,
indexed by x in Z/p^n, each carrying Haar weight h = p^-n (total measure 1).
That subspace is exactly invariant under D^alpha and under pointwise products,
so the level-n system is an exact sub-dynamics of the continuum one on Z_p.

Equations (hbar = m = 1):
    i dpsi/dt = D^a psi + phi psi
    D^b phi   = -G (|psi|^2 - mean |psi|^2)
Energy:
    E = <psi, D^a psi> + (1/2) <phi, |psi|^2>      (inner products in Haar measure)

`p` may be any integer >= 2. A prime power q = p^d with exponents a/d, b/d
reproduces d-dimensional Z_p^d with the max norm (see LITERATURE.md / NOTES.md).
"""
import numpy as np


def valuation(k, p, n):
    """v_p(k) for integer array k, with v_p(0) := n (k taken mod p^n)."""
    k = np.mod(np.asarray(k), p ** n)
    v = np.zeros(k.shape, dtype=int)
    for m in range(1, n + 1):
        v += (k % p ** m == 0)
    return v


def lambda0(p, alpha):
    """Jump rate out of Z_p: c * integral_{|y|>1} |y|^(-1-alpha) dy."""
    return (1 - 1 / p) / (1 - p ** (-1.0 - alpha))


def vladimirov_constant(p, alpha):
    return (p ** alpha - 1) / (1 - p ** (-1.0 - alpha))


def gamma_p(p, b):
    """p-adic Gamma factor: Riesz kernel of D^-b is |x|^(b-1) / gamma_p(b)."""
    return (1 - p ** (b - 1.0)) / (1 - p ** (-b))


class Grid:
    def __init__(self, p, n):
        self.p, self.n = p, n
        self.N = p ** n
        self.h = float(p) ** (-n)
        self.x = np.arange(self.N)
        k = np.arange(self.N)
        self.vk = valuation(k, p, n)
        # |xi|_p = p^(n - v_p(k)) for k != 0; 0 for k = 0
        self.xi = np.where(self.vk < n, float(p) ** (n - self.vk), 0.0)

    # ---- distances -------------------------------------------------------
    def dist(self, x, y=0):
        """|x - y|_p; 0 when x == y at this resolution."""
        v = valuation(np.asarray(x) - y, self.p, self.n)
        return np.where(v < self.n, float(self.p) ** (-v), 0.0)

    def shell(self, x, centre=0):
        """Shell index m with |x - centre|_p = p^-m; m = n for the centre cell."""
        return valuation(np.asarray(x) - centre, self.p, self.n)

    # ---- operators -------------------------------------------------------
    def multiplier(self, alpha, convention="dft"):
        """Fourier multiplier of D^alpha on this grid.

        dft       : |xi|^alpha, 0 on constants (Z_p as a compact group)
        dirichlet : |xi|^alpha, lambda0 on constants (Q_p operator, field zero outside)
        regional  : |xi|^alpha - lambda0, 0 on constants (direct sum over the ball only)
        """
        m = np.where(self.xi > 0, self.xi ** alpha, 0.0)
        l0 = lambda0(self.p, alpha)
        if convention == "dft":
            return m
        if convention == "dirichlet":
            m = m.copy()
            m[0] = l0
            return m
        if convention == "regional":
            return np.where(self.xi > 0, m - l0, 0.0)
        raise ValueError(convention)

    def apply(self, mult, f):
        return np.fft.ifft(mult * np.fft.fft(f))

    def direct_matrix(self, alpha):
        """Real-space D^alpha restricted to the ball (regional), as an N x N matrix.

        (D f)(x) = c * sum_{y != x} h (f(x) - f(y)) / |x - y|^(1 + alpha)
        Exact for functions constant on cells: other cells are equidistant from x.
        """
        d = self.dist(np.subtract.outer(self.x, self.x))
        K = np.zeros_like(d)
        K[d > 0] = vladimirov_constant(self.p, alpha) * self.h * d[d > 0] ** (-1.0 - alpha)
        return np.diag(K.sum(1)) - K

    def kozyrev(self, gamma, j=1, centre=0):
        """Kozyrev-type wavelet supported on the ball of radius p^-gamma about centre.

        psi(x) = exp(2 pi i j * digit_gamma(x - centre) / p) on the ball, 0 outside,
        where digit_gamma is the p-adic digit at position gamma. Mean zero on the ball;
        eigenvalue of D^alpha (dft convention) is p^(alpha (gamma + 1)).
        """
        z = np.mod(self.x - centre, self.N)
        inball = (z % self.p ** gamma == 0)
        digit = (z // self.p ** gamma) % self.p
        return np.where(inball, np.exp(2j * np.pi * j * digit / self.p), 0.0)


class SP:
    """Schrodinger-Poisson system on a Grid."""

    def __init__(self, grid, a, b, G, conv_a="dft", conv_b="dft"):
        self.g, self.a, self.b, self.G = grid, a, b, G
        self.Ma = grid.multiplier(a, conv_a)
        mb = grid.multiplier(b, conv_b)
        # inverse on the mean-zero subspace; the constant mode of phi is a global phase
        self.Mb_inv = np.where(mb > 0, 1.0 / np.where(mb > 0, mb, 1.0), 0.0)
        self.Mb_inv[0] = 0.0

    def mass(self, psi):
        return self.g.h * np.sum(np.abs(psi) ** 2)

    def potential(self, psi):
        rho = np.abs(psi) ** 2
        return np.real(np.fft.ifft(-self.G * self.Mb_inv * np.fft.fft(rho)))

    def energies(self, psi):
        g = self.g
        c = np.fft.fft(psi) / g.N           # Haar-normalised Fourier coefficients
        ekin = np.sum(self.Ma * np.abs(c) ** 2)
        epot = 0.5 * g.h * np.sum(self.potential(psi) * np.abs(psi) ** 2)
        return ekin, epot

    def energy(self, psi):
        return sum(self.energies(psi))

    def normalise(self, psi, M):
        return psi * np.sqrt(M / self.mass(psi))

    # ---- imaginary time --------------------------------------------------
    def residual(self, psi):
        """Relative Euler-Lagrange residual |H psi - mu psi| / |mu psi| and mu.

        Independent of the time step, so it certifies a ground-state candidate.
        """
        Hpsi = self.g.apply(self.Ma, psi) + self.potential(psi) * psi
        mu = np.vdot(psi, Hpsi) / np.vdot(psi, psi)
        return np.linalg.norm(Hpsi - mu * psi) / np.linalg.norm(mu * psi), mu.real

    def imaginary_time(self, psi0, M, dtau, nmax=400000, tol=1e-14, record_every=10,
                       tau0=0.0):
        """Strang split-step in imaginary time with renormalisation to mass M.

        Runs at fixed dtau until the relative energy change per step < tol.
        Returns psi and history rows (tau, E).
        """
        psi = self.normalise(psi0.astype(complex), M)
        half_kin = np.exp(-0.5 * dtau * self.Ma)
        hist = [(tau0, self.energy(psi))]
        E_old = hist[0][1]
        for it in range(1, nmax + 1):
            psi = np.fft.ifft(half_kin * np.fft.fft(psi))
            psi = psi * np.exp(-dtau * self.potential(psi))
            psi = np.fft.ifft(half_kin * np.fft.fft(psi))
            psi = self.normalise(psi, M)
            if it % record_every == 0:
                E = self.energy(psi)
                hist.append((tau0 + it * dtau, E))
                if abs(E - E_old) < tol * max(abs(E), 1e-300) * record_every:
                    break
                E_old = E
        return psi, np.array(hist)

    def ground_state(self, psi0, M, dtau0, resid_tol=1e-4, shrink=4.0, max_levels=12):
        """Imaginary time on a ladder of shrinking dtau until the EL residual < resid_tol.

        The fixed point of split-step imaginary time is biased by O(dtau), so the
        step is reduced until the step-independent residual certifies the state.
        Returns psi, history (tau, E, dtau), and a list of (dtau, E, residual).
        """
        psi, dtau, tau = psi0, dtau0, 0.0
        hist, ladder = [], []
        for _ in range(max_levels):
            psi, h = self.imaginary_time(psi, M, dtau, tau0=tau)
            tau = h[-1, 0]
            hist.append(np.column_stack([h, np.full(len(h), dtau)]))
            r, _ = self.residual(psi)
            ladder.append((dtau, self.energy(psi), r))
            if r < resid_tol:
                break
            dtau /= shrink
        return psi, np.vstack(hist), ladder

    # ---- real time -------------------------------------------------------
    def evolve(self, psi, dt, nsteps, record_every=1):
        """Strang split-step: half kick, full drift, half kick.

        The kick leaves |psi| unchanged, so phi is constant during it and the kick
        is exact; the only error is the O(dt^2) splitting error.
        """
        drift = np.exp(-1j * dt * self.Ma)
        out = [(0.0, self.mass(psi), self.energy(psi))]
        phi = self.potential(psi)
        for s in range(1, nsteps + 1):
            psi = psi * np.exp(-0.5j * dt * phi)
            psi = np.fft.ifft(drift * np.fft.fft(psi))
            phi = self.potential(psi)
            psi = psi * np.exp(-0.5j * dt * phi)
            if s % record_every == 0:
                out.append((s * dt, self.mass(psi), self.energy(psi)))
        return psi, np.array(out)


def shell_profile(grid, f, centre):
    """Mean, min and max of f on each p-adic shell about centre.

    Returns radii (p^-m, with the centre cell plotted at p^-n), mean, min, max,
    ordered from the centre cell outwards.
    """
    m = grid.shell(grid.x, centre)
    ms = np.arange(grid.n, -1, -1)
    mean = np.array([f[m == k].mean() for k in ms])
    lo = np.array([f[m == k].min() for k in ms])
    hi = np.array([f[m == k].max() for k in ms])
    radii = float(grid.p) ** (-ms.astype(float))
    return radii, mean, lo, hi


# ---------------------------------------------------------------------------
# Radial reduction
#
# The kernels of D^a and of the Poisson inverse depend only on |x - y|_p, so
# functions radial about a point form an (n+1)-dimensional invariant subspace.
# Index m = 0..n-1 is the shell |x| = p^-m, m = n is the centre cell. This lets
# n go far beyond FFT sizes (N = p^n is never formed).
# ---------------------------------------------------------------------------

class Radial:
    def __init__(self, p, n):
        self.p, self.n = p, n
        m = np.arange(n + 1)
        self.w = np.where(m < n, float(p) ** (-m) * (1 - 1 / p), float(p) ** (-n))

    def kernel_values(self, mu, mu0=0.0):
        """Convolution kernel K_j at |z| = p^-j (j = n means z = 0) of the multiplier
        with value mu[i-1] on the shell |xi| = p^i (i = 1..n) and mu0 on xi = 0.

        Uses sum_{|xi| = p^i} chi(xi z) = p^i [i <= j] - p^(i-1) [i <= j+1].
        """
        p, n = self.p, self.n
        i = np.arange(1, n + 1)
        K = np.empty(n + 1)
        for j in range(n + 1):
            K[j] = mu0 + np.sum(mu * (float(p) ** i * (i <= j) - float(p) ** (i - 1) * (i <= j + 1)))
        return K

    def conv_matrix(self, K):
        """Matrix of f -> int K(x - y) f(y) dy on radial functions (Haar measure)."""
        p, n, w = self.p, self.n, self.w
        A = np.empty((n + 1, n + 1))
        for m in range(n + 1):
            for k in range(n + 1):
                if k != m:
                    A[m, k] = w[k] * K[min(m, k)]
        for m in range(n):
            j = np.arange(m + 1, n + 1)
            vol = np.where(j < n, float(p) ** (-j.astype(float)) * (1 - 1 / p), float(p) ** (-n))
            A[m, m] = float(p) ** (-m) * (1 - 2 / p) * K[m] + np.sum(vol * K[j])
        A[n, n] = float(p) ** (-n) * K[n]
        return A

    def operator(self, alpha, convention="dft"):
        i = np.arange(1, self.n + 1)
        mu = float(self.p) ** (alpha * i)
        l0 = lambda0(self.p, alpha)
        if convention == "dft":
            return self.conv_matrix(self.kernel_values(mu))
        if convention == "dirichlet":
            return self.conv_matrix(self.kernel_values(mu, l0))
        if convention == "regional":
            return self.conv_matrix(self.kernel_values(mu - l0))
        raise ValueError(convention)

    def inverse(self, b):
        """Poisson inverse D^-b on the mean-zero part (constant mode dropped)."""
        i = np.arange(1, self.n + 1)
        return self.conv_matrix(self.kernel_values(float(self.p) ** (-b * i)))


class RadialSP:
    """Radial Schrodinger-Poisson ground states by direct energy minimisation."""

    def __init__(self, p, n, a, b, G, conv_a="dft"):
        self.r = Radial(p, n)
        self.p, self.n, self.a, self.b, self.G = p, n, a, b, G
        self.Da = self.r.operator(a, conv_a)
        self.Pb = -G * self.r.inverse(b)
        self.w = self.r.w

    def mass(self, f):
        return np.sum(self.w * f ** 2)

    def energies(self, f):
        rho = f ** 2
        ek = np.sum(self.w * f * (self.Da @ f))
        ep = 0.5 * np.sum(self.w * rho * (self.Pb @ rho))
        return ek, ep

    def energy(self, f):
        return sum(self.energies(f))

    def residual(self, f):
        Hf = self.Da @ f + (self.Pb @ f ** 2) * f
        mu = np.sum(self.w * f * Hf) / np.sum(self.w * f * f)
        r = Hf - mu * f
        return np.sqrt(np.sum(self.w * r ** 2) / np.sum(self.w * (mu * f) ** 2)), mu

    def minimise(self, f0, M, gtol=1e-12):
        """Minimise E at fixed mass from f0 (real radial profile). Returns f, E."""
        from scipy.optimize import minimize
        sw = np.sqrt(self.w)

        def unpack(u):
            f = u / sw
            return f * np.sqrt(M / self.mass(f))

        def fun(u):
            f = unpack(u)
            Hf = self.Da @ f + (self.Pb @ f ** 2) * f
            E = self.energy(f)
            # gradient of E(f(u)) on the constraint surface: projected, chain rule
            gf = 2 * self.w * Hf
            mu = np.sum(self.w * f * Hf) / M
            gf = gf - 2 * mu * self.w * f
            scale = np.sqrt(M / self.mass(u / sw))
            return E, gf / sw * scale

        res = minimize(fun, f0 * sw, jac=True, method="L-BFGS-B",
                       options={"gtol": gtol, "ftol": 1e-15, "maxiter": 20000})
        f = unpack(res.x)
        f = f * np.sign(f[np.argmax(np.abs(f))])
        return f, self.energy(f)

    def core_start(self, level, M):
        """Initial guess: uniform on the ball of radius p^-level, small tail outside."""
        m = np.arange(self.n + 1)
        f = np.where(m >= level, 1.0, float(self.p) ** (-(1 + self.a) * (level - m)))
        return f * np.sqrt(M / self.mass(f))


def _radial_scf(self, M, f0=None, mix=0.3, tol=1e-12, maxit=5000):
    """Self-consistent field: f = lowest eigenvector of D^a + phi[f^2], with mixing.

    The operator is symmetric in the Haar-weighted inner product, so we diagonalise
    W^1/2 H W^-1/2. Converges to the global minimiser's basin (Aufbau), not to
    metastable states. Returns f, E, number of iterations.
    """
    sw = np.sqrt(self.w)
    rho = (f0 if f0 is not None else self.core_start(self.n // 2, M)) ** 2
    rho = rho * M / np.sum(self.w * rho)
    for it in range(1, maxit + 1):
        H = self.Da + np.diag(self.Pb @ rho)
        S = (sw[:, None] * H) / sw[None, :]
        S = 0.5 * (S + S.T)
        _, vec = np.linalg.eigh(S)
        f = vec[:, 0] / sw
        f = np.abs(f) * np.sqrt(M / self.mass(f))
        rho_new = f ** 2
        err = np.sqrt(np.sum(self.w * (rho_new - rho) ** 2)) / np.sqrt(np.sum(self.w * rho ** 2))
        rho = (1 - mix) * rho + mix * rho_new
        if err < tol:
            break
    f = np.sqrt(rho)
    return f, self.energy(f), it


RadialSP.scf = _radial_scf


# ---------------------------------------------------------------------------
# Radial solver in the radial wavelet basis (well conditioned at large n)
#
# Orthonormal radial basis about 0: e_0 = 1, and for j = 1..n
#     g_j = 1_{B_j}/|B_j| - 1_{B_{j-1}}/|B_{j-1}|,   e_j = g_j / |g_j|,
# where B_j is the ball of radius p^-j. The Fourier transform of g_j is the
# indicator of the shell |xi| = p^j, so D^a e_j = p^(j a) e_j and the Poisson
# inverse is diagonal too. Coefficients store differences between scales
# directly, so a flat core costs no cancellation, unlike shell values.
# ---------------------------------------------------------------------------

def _norm(x):
    """2-norm without overflow for vectors with entries near the float limit."""
    s = np.max(np.abs(x))
    return 0.0 if s == 0 else s * np.sqrt(np.sum((x / s) ** 2))


class WaveletRadialSP:
    def __init__(self, p, n, a, b, G, conv_a="dft"):
        self.p, self.n, self.a, self.b, self.G = p, n, a, b, G
        pf = float(p)
        j = np.arange(n + 1)
        m = np.arange(n + 1)
        self.w = np.where(m < n, pf ** (-m.astype(float)) * (1 - 1 / pf), pf ** (-n))
        lam = pf ** (a * j.astype(float))
        lam[0] = {"dft": 0.0, "dirichlet": lambda0(p, a)}[conv_a]
        self.lam = lam
        inv = pf ** (-b * j.astype(float))
        inv[0] = 0.0
        self.inv = inv
        # synthesis matrix: f_shell = T @ c
        T = np.zeros((n + 1, n + 1))
        T[:, 0] = 1.0
        for jj in range(1, n + 1):
            norm = np.sqrt(pf ** jj * (1 - 1 / pf))
            T[jj:, jj] = (pf ** jj - pf ** (jj - 1)) / norm
            T[jj - 1, jj] = -pf ** (jj - 1) / norm
        self.T = T
        self.TtW = T.T * self.w[None, :]          # analysis: c = TtW @ f_shell

    # transforms
    def shell(self, c):
        return self.T @ c

    def coeff(self, f):
        return self.TtW @ f

    def potential(self, c):
        """Return phi in shell values and in coefficients."""
        f = self.shell(c)
        rho_c = self.coeff(f * f)
        phi_c = -self.G * self.inv * rho_c
        return self.shell(phi_c), phi_c, rho_c

    def energies(self, c):
        phi_s, phi_c, rho_c = self.potential(c)
        return np.sum(self.lam * c * c), 0.5 * np.sum(phi_c * rho_c)

    def energy(self, c):
        return sum(self.energies(c))

    def residual(self, c):
        """|H c - mu c| relative to |Lambda c| + |V c| + |mu c| (safe when mu ~ 0)."""
        phi_s, _, _ = self.potential(c)
        Kc = self.lam * c
        Vc = self.coeff(phi_s * self.shell(c))
        Hc = Kc + Vc
        mu = np.dot(c, Hc) / np.dot(c, c)
        scale = _norm(Kc) + _norm(Vc) + _norm(mu * c)
        return _norm(Hc - mu * c) / max(scale, 1e-300), mu

    def start(self, level, M, noise=0.0, rng=None):
        """Uniform on the ball of radius p^-level, plus optional relative noise
        in every coefficient (so finer scales are not excluded)."""
        f = np.where(np.arange(self.n + 1) >= level, 1.0, 0.0)
        c = self.coeff(f)
        if noise:
            rng = rng or np.random.default_rng()
            c = c + noise * np.linalg.norm(c) * rng.standard_normal(self.n + 1) / np.sqrt(self.n + 1)
        return c * np.sqrt(M / np.dot(c, c))

    def flow(self, c0, M, tol=1e-10, maxit=20000, cfl=0.5):
        """Normalised gradient flow, kinetic part implicit, potential explicit:
            c <- (1 + dtau Lambda)^-1 (c - dtau ((phi psi)_c - mu c)), renormalise,
        with mu the current Rayleigh quotient. Its fixed points satisfy the Euler-Lagrange equation exactly (no dtau bias).
        dtau adapts to cfl / max|phi|. Returns c, E, residual, iterations."""
        c = c0 * np.sqrt(M / np.dot(c0, c0))
        for it in range(1, maxit + 1):
            phi_s, _, _ = self.potential(c)
            Vc = self.coeff(phi_s * self.shell(c))
            mu = (np.dot(c, self.lam * c) + np.dot(c, Vc)) / M
            # mu is explicit too, so bound dtau by it (a start deep in the
            # kinetic spectrum has huge mu until the flow brings it down)
            dtau = cfl / max(np.max(np.abs(phi_s)), abs(mu), 1e-300)
            c = (c - dtau * (Vc - mu * c)) / (1 + dtau * self.lam)
            c *= np.sqrt(M / np.dot(c, c))
            if it % 50 == 0:
                r, _ = self.residual(c)
                if r < tol:
                    break
        r, _ = self.residual(c)
        return c, self.energy(c), r, it


def _wavelet_evolve(self, c, dt, nsteps, record_every=1):
    """Real-time Strang split-step for radial states in the wavelet basis.

    Drift is diagonal (exp(-i Lambda dt)); the kick is diagonal in shell values.
    Returns the final coefficients and rows (t, mass, energy, shell |psi|^2 ...).
    """
    c = c.astype(complex)
    drift = np.exp(-1j * dt * self.lam)

    def phi_of(c):
        f = self.T @ c
        rho_c = self.TtW @ np.abs(f) ** 2
        return self.T @ (-self.G * self.inv * rho_c), f

    def energy(c):
        f = self.T @ c
        rho_c = self.TtW @ np.abs(f) ** 2
        return np.sum(self.lam * np.abs(c) ** 2) + 0.5 * np.sum(-self.G * self.inv * rho_c * rho_c)

    rows = []
    phi, f = phi_of(c)
    for s in range(nsteps + 1):
        if s % record_every == 0:
            rows.append(np.concatenate([[s * dt, np.sum(np.abs(c) ** 2), energy(c)],
                                        np.abs(f) ** 2]))
        if s == nsteps:
            break
        f = f * np.exp(-0.5j * dt * phi)
        c = drift * (self.TtW @ f)
        phi, f = phi_of(c)
        f = f * np.exp(-0.5j * dt * phi)
        c = self.TtW @ f
    return c, np.array(rows)


WaveletRadialSP.evolve = _wavelet_evolve
