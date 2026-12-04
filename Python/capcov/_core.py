"""Shared covariance-regression machinery for the CAP family.

These mirror the R helpers used across the CAP methods (cov.ls linear shrinkage,
per-subject covariances, projected scores, weighted accumulation, the
generalized smallest-eigenvector solve, and the deviation-from-diagonality).
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.linalg import eigh

__all__ = [
    "as_matrix_list", "cov_ls", "sigma_cube", "scores", "accum",
    "gamma_solve", "diag_level", "r_runif", "r_rnorm", "r_sample",
    "r_unit_columns", "r_choose_columns",
]


# ------------------------------------------------- R's random numbers -----------
# The R methods draw their default initial values with R's random numbers: beta
# as ``set.seed(100); c(0, rnorm(q - 1, 1, 1))``, the directions as
# ``set.seed(seed); matrix(rnorm(...), nrow = p)`` and a ``sample()`` of its
# columns.  To use the same starts, these reproduce R's default generators
# (Mersenne-Twister with R's set.seed() scrambling, "Inversion" normals and
# "Rejection" sampling).  They use their own generator state, so numpy's random
# numbers are not changed.
def _r_mt_words(seed, nwords):
    """32-bit Mersenne-Twister outputs after R's ``set.seed(seed)``."""
    x = int(seed) & 0xFFFFFFFF
    for _ in range(50):                       # R's initial scrambling
        x = (69069 * x + 1) & 0xFFFFFFFF
    key = np.empty(625, dtype=np.uint32)      # i_seed[0] (mti), then mt[0..623]
    for j in range(625):
        x = (69069 * x + 1) & 0xFFFFFFFF
        key[j] = x
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key[1:], 624, 0, 0.0))   # mti = 624 (FixupSeeds)
    return rs.randint(0, 2 ** 32, size=nwords, dtype=np.uint64)


def r_runif(n, seed):
    """R's ``set.seed(seed); runif(n)`` (identical values)."""
    u = _r_mt_words(seed, int(n)).astype(float) * 2.3283064365386963e-10
    i2_32m1 = 2.328306437080797e-10           # R's fixup(): never 0 or 1
    u = np.where(u <= 0.0, 0.5 * i2_32m1, u)
    return np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i2_32m1, u)


def r_rnorm(n, seed, mean=0.0, sd=1.0):
    """R's ``set.seed(seed); rnorm(n, mean, sd)``.

    Agrees with R to about 1e-16 (scipy's ``ndtri`` and R's ``qnorm`` differ in
    the last bit).
    """
    from scipy.special import ndtri
    n = int(n)
    if n <= 0:
        return np.zeros(0)
    u = r_runif(2 * n, seed).reshape(n, 2)
    big = 134217728.0                          # R's BIG = 2^27 (Inversion)
    v = (np.floor(big * u[:, 0]) + u[:, 1]) / big
    return mean + sd * ndtri(v)


class _RUnifStream:
    """R's ``unif_rand()`` after ``set.seed(seed)``, one value at a time."""

    def __init__(self, seed):
        self.seed = seed
        self.buf = r_runif(256, seed)
        self.i = 0

    def __call__(self):
        if self.i >= len(self.buf):            # same stream, longer prefix
            self.buf = r_runif(2 * len(self.buf), self.seed)
        u = self.buf[self.i]
        self.i += 1
        return u


def _r_unif_index(dn, unif):
    """R's ``R_unif_index(dn)`` ("Rejection" sampling, R >= 3.6): an integer in
    ``0 .. dn-1`` from 16-bit pieces of ``unif_rand()``."""
    if dn <= 0:
        return 0
    bits = int(np.ceil(np.log2(dn)))
    while True:
        v = 0
        for _ in range(0, bits + 1, 16):       # for (n = 0; n <= bits; n += 16)
            v = 65536 * v + int(np.floor(unif() * 65536))
        dv = v & ((1 << bits) - 1)
        if dv < dn:
            return dv


def r_sample(n, size, seed, replace=False):
    """R's ``set.seed(seed); sample.int(n, size, replace)`` as 0-based indices.

    The default ``sample.kind = "Rejection"`` of R >= 3.6; ``sample(1:n, size)``
    gives the same indices (plus one).  Identical to R.
    """
    n, size = int(n), int(size)
    unif = _RUnifStream(seed)
    if replace or size < 2:
        return np.array([_r_unif_index(n, unif) for _ in range(size)], dtype=int)
    if size > n:
        raise ValueError("cannot take a sample larger than the population")
    x = list(range(n))
    out = np.empty(size, dtype=int)
    for i in range(size):                      # partial Fisher-Yates, as R
        j = _r_unif_index(n, unif)
        out[i] = x[j]
        n -= 1
        x[j] = x[n]
    return out


def r_unit_columns(p, ncol, seed):
    """R's random initial directions: ``set.seed(seed);
    G <- matrix(rnorm(ncol * p), nrow = p)``, each column scaled to length one.

    The same numbers as in R (to about 1e-16, as :func:`r_rnorm`)."""
    G = r_rnorm(int(ncol) * int(p), seed).reshape(int(ncol), int(p)).T   # by column, as R
    return G / np.sqrt((G ** 2).sum(axis=0, keepdims=True))


def r_choose_columns(G, ninitial, seed):
    """R's ``set.seed(seed); G[, sort(sample(1:ncol(G), ninitial))]``."""
    G = np.asarray(G, dtype=float)
    return G[:, np.sort(r_sample(G.shape[1], ninitial, seed))]


# ------------------------------------------------ R's bootstrap summaries -------
def _cook_trim(x):
    """R's removal of outlying bootstrap draws (HDCAP, LCAP, CoC, clustering): when a
    draw is missing (NaN), the draws whose Cook's distance in ``lm(x ~ 1)`` exceeds
    ``4 / (m - 4)`` (m = number of draws left) are set to NaN, repeatedly until none
    is.  Without a missing draw nothing is removed.  Returns a copy."""
    x = np.array(x, dtype=float)
    if not np.isnan(x).any():
        return x
    with np.errstate(divide="ignore", invalid="ignore"):
        while True:
            ok = np.flatnonzero(~np.isnan(x))
            m = len(ok)
            e = x[ok] - x[ok].mean()
            s2 = np.sum(e ** 2) / (m - 1)
            cook = e ** 2 / s2 * m / (m - 1) ** 2      # hat = 1/m, one parameter
            out = ok[cook > 4.0 / (m - 4)]
            if len(out) == 0:
                return x
            x[out] = np.nan


def _bc_ci(theta, sims, conf_level=0.95, theta_hat=None, theta_jack=None):
    """R's ``BC.CI(theta, sims, conf.level, theta.hat, theta.jack)`` (HDCAP V10,
    LCAP V8; CAPmethods >= 0.2.1): Efron's BCa bootstrap interval, as
    ``boot::boot.ci(type = "bca")`` with R's ``quantile()`` for the limits (draws
    without NaN).

    ``theta_hat``: the estimate from all subjects; the bias correction is
    ``z0 = Phi^{-1}(share of the draws below it)`` (``None``: the mean of the
    draws).  ``theta_jack``: the jackknife estimates, one per left-out subject
    (NaN = not converged, left out); the acceleration is
    ``sum(U^3) / (6 sum(U^2)^(3/2))``, ``U = (m - 1)(mean(theta_jack) - theta_jack)``
    (``None``: no acceleration).  When every draw is on one side of ``theta_hat``
    the limits are NaN, with a warning, as R.  (CAPmethods 0.2.0 took the
    acceleration from the draws, with 1/6 for 6, and z0 at the mean of the draws.)
    """
    from scipy.stats import norm
    theta = np.asarray(theta, dtype=float)
    low = (1 - conf_level) / 2
    high = 1 - low
    th = theta.mean() if theta_hat is None else float(theta_hat)
    z = norm.ppf(np.sum(theta < th) / sims)
    if not np.isfinite(z):
        warnings.warn("BC.CI: all bootstrap estimates are on one side of the estimate; "
                      "no BCa interval")
        return np.nan, np.nan
    a = 0.0
    if theta_jack is not None:
        tj = np.asarray(theta_jack, dtype=float)
        tj = tj[~np.isnan(tj)]
        if len(tj) > 1:
            U = (len(tj) - 1) * (tj.mean() - tj)
            if np.sum(U ** 2) > 0:
                a = np.sum(U ** 3) / (6 * np.sum(U ** 2) ** 1.5)
    lo = norm.cdf(z + (z + norm.ppf(low)) / (1 - a * (z + norm.ppf(low))))
    hi = norm.cdf(z + (z + norm.ppf(high)) / (1 - a * (z + norm.ppf(high))))
    return np.quantile(theta, lo), np.quantile(theta, hi)


def as_matrix_list(Y):
    """Coerce a list/sequence of array-likes to a list of 2-D float arrays."""
    return [np.asarray(Yi, dtype=float).reshape(np.asarray(Yi).shape[0], -1) for Yi in Y]


def cov_ls(X):
    """Ledoit--Wolf style linear shrinkage of one ``n x p`` data matrix.

    Matches the R ``cov.ls``: shrink the (MLE) sample covariance toward a scaled
    identity, ``b2*m/d2 * I + a2/d2 * S``.
    """
    X = np.asarray(X, dtype=float)
    n, p = X.shape
    Xc = X - X.mean(axis=0, keepdims=True)
    S = (Xc.T @ Xc) / n                      # cov * (n-1)/n
    m = np.trace(S) / p                      # norm.F.std(S, I)
    A = S - m * np.eye(p)
    d2 = np.sum(A * A) / p                    # norm.F.std(S - m I)^2
    normS2 = np.sum(S * S)
    xx = np.einsum("ij,ij->i", Xc, Xc)       # x_i' x_i
    xSx = np.einsum("ij,jk,ik->i", Xc, S, Xc)  # x_i' S x_i
    b2_bar = np.mean((xx * xx - 2.0 * xSx + normS2) / p) / n
    b2 = min(b2_bar, d2)
    a2 = d2 - b2
    return b2 * m * np.eye(p) / d2 + a2 * S / d2


def sigma_cube(Y, cov_shrinkage=False, second_moment=False):
    """Per-subject covariance array of shape ``(p, p, n)`` plus sample sizes.

    - ``cov_shrinkage`` : use ``cov_ls`` linear shrinkage instead of the sample
      covariance (the HDCAP option).
    - ``second_moment`` : use ``Y_i' Y_i / T_i`` (no centering) instead of the
      centered covariance (used by CAP-clustering).
    """
    Y = as_matrix_list(Y)
    n = len(Y)
    p = Y[0].shape[1]
    cube = np.empty((p, p, n))
    Tvec = np.empty(n)
    for i, Yi in enumerate(Y):
        Ti = Yi.shape[0]
        Tvec[i] = Ti
        if cov_shrinkage:
            cube[:, :, i] = cov_ls(Yi)
        elif second_moment:
            cube[:, :, i] = (Yi.T @ Yi) / Ti
        else:
            Yc = Yi - Yi.mean(axis=0, keepdims=True)
            cube[:, :, i] = (Yc.T @ Yc) / Ti
    return cube, Tvec


def scores(Sigma, v):
    """Projected variances ``v' Sigma_i v`` for all ``i`` (``Sigma`` is p x p x n)."""
    v = np.asarray(v, dtype=float).ravel()
    return np.einsum("i,ijk,j->k", v, Sigma, v)


def accum(Sigma, w):
    """Weighted accumulation ``sum_i w_i Sigma_i`` (``Sigma`` is p x p x n)."""
    w = np.asarray(w, dtype=float).ravel()
    return Sigma @ w


def gamma_solve(A, H):
    """Smallest generalized eigenvector: minimize ``g' A g`` s.t. ``g' H g = 1``.

    Mirrors the R ``gamma.solve`` / ``eigen.solve``. ``scipy.linalg.eigh(A, H)``
    returns ascending generalized eigenpairs with ``V' H V = I``; the first
    column is the minimizer.
    """
    A = np.asarray(A, dtype=float)
    H = np.asarray(H, dtype=float)
    A = 0.5 * (A + A.T)
    H = 0.5 * (H + H.T)
    vals, vecs = eigh(A, H)
    return vecs[:, 0]


def diag_level(Y, Phi):
    """Deviation-from-diagonality (DfD) for the first ``k`` directions.

    Returns ``(avg_level, sub_level)`` matching the R ``diag.level``:
    ``avg.level[k]`` is the size-weighted geometric mean across subjects of
    ``det(diag(M)) / det(M)`` where ``M = Phi[:, :k]' cov(Y_i) Phi[:, :k]``.
    """
    Y = as_matrix_list(Y)
    Phi = np.asarray(Phi, dtype=float)
    if Phi.ndim == 1:
        Phi = Phi[:, None]
    n = len(Y)
    ps = Phi.shape[1]
    Tvec = np.array([Yi.shape[0] for Yi in Y], dtype=float)
    dl = np.ones((n, ps))
    for i, Yi in enumerate(Y):
        Yc = Yi - Yi.mean(axis=0, keepdims=True)
        cov_i = (Yc.T @ Yc) / (Yi.shape[0] - 1)   # R cov() uses (T-1)
        for j in range(1, ps):
            P = Phi[:, : j + 1]
            M = P.T @ cov_i @ P
            dl[i, j] = np.prod(np.diag(M)) / np.linalg.det(M)
    avg = np.array([
        np.prod(dl[:, j] ** (Tvec / Tvec.sum())) for j in range(ps)
    ])
    return avg, dl
