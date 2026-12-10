"""Excursion-set tools on the p-adic grid Z/p^n.

Key facts used (and checked in exp7_excursion_linear.py):
* The ball of radius p^-m about x is the residue class {y : y = x mod p^m}, and
  averaging over it is exactly the Fourier projection onto |xi| <= p^m. So the
  real-space top-hat filter IS the sharp-k filter.
* Different Fourier shells are independent for a Gaussian field, so the ball
  averages delta_0, delta_1, ..., delta_n at a point form an exactly Markovian
  random walk with independent Gaussian steps of variance dS_m.
* Two balls are either nested or disjoint (ultrametricity), so assigning each
  point to the largest ball whose average exceeds delta_c partitions space into
  disjoint balls: the cloud-in-cloud bookkeeping is exact.
"""
import numpy as np
from math import erfc, sqrt
from scipy.special import erfc as verfc


def gaussian_field(grid, dS, rng):
    """Real Gaussian field with variance dS[j-1] in Fourier shell |xi| = p^j (j = 1..n),
    zero mean (no k = 0 mode)."""
    p, n, N = grid.p, grid.n, grid.N
    j = n - grid.vk                                   # shell index, |xi| = p^j
    count = {jj: float(p) ** jj * (1 - 1 / p) for jj in range(1, n + 1)}
    amp = np.zeros(N)
    for jj in range(1, n + 1):
        amp[j == jj] = np.sqrt(N * dS[jj - 1] / count[jj])
    amp[0] = 0.0
    w = rng.standard_normal(N)
    return np.real(np.fft.ifft(amp * np.fft.fft(w)))


def ball_means(grid, f):
    """Array (n+1, N): row m is the average of f over the ball of radius p^-m about each x."""
    p, n, N = grid.p, grid.n, grid.N
    out = np.empty((n + 1, N))
    x = grid.x
    for m in range(n + 1):
        q = p ** m
        means = f.reshape(N // q, q).mean(axis=0)     # mean over each residue class mod p^m
        out[m] = means[x % q]
    return out


def halo_partition(walks, delta_c):
    """For each point, the first level m (largest ball) where the walk reaches delta_c;
    -1 if it never does. walks has shape (n+1, N)."""
    hit = walks >= delta_c
    first = np.where(hit.any(axis=0), hit.argmax(axis=0), -1)
    return first


def first_passage(dS, delta_c, ngrid=20001, width=12.0):
    """Exact first-crossing probabilities f_m (m = 1..n) of the discrete walk
    X_0 = 0, X_m = X_{m-1} + N(0, dS_m), barrier delta_c, by propagating the
    surviving density on a grid. Returns f (length n)."""
    S = np.cumsum(dS)
    lo = -width * np.sqrt(S[-1]) - 1.0
    x = np.linspace(lo, delta_c, ngrid)
    dx = x[1] - x[0]
    # surviving density after step 0: delta function at 0
    g = None
    f = []
    for m, s2 in enumerate(dS, start=1):
        if g is None:
            dens = np.exp(-x ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2)
            above = 0.5 * erfc(delta_c / sqrt(2 * s2))
        else:
            kx = np.arange(-(ngrid - 1), ngrid) * dx
            ker = np.exp(-kx ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2) * dx
            dens = np.convolve(g, ker, mode="full")[ngrid - 1: 2 * ngrid - 1]
            # mass that jumps above the barrier from each surviving x
            above = np.sum(g * dx * 0.5 * verfc((delta_c - x) / sqrt(2 * s2)))
        f.append(above)
        g = dens
    return np.array(f)


def ps_continuous(S, delta_c):
    """Cumulative collapsed fraction for a continuous Brownian walk (sharp-k excursion set)."""
    return np.array([erfc(delta_c / sqrt(2 * s)) for s in S])
