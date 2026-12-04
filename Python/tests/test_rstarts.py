"""The default random initial values and the bootstrap resamples are R's.

R draws them with ``set.seed(seed)``: ``matrix(rnorm(ncol * p), nrow = p)`` with
unit-length columns, then ``set.seed(seed); sort(sample(1:ncol, ninitial))``
(HDCAP, LCAP, CAP-mediation); CAP-clustering samples eigenvectors the same way
and starts its EM from ``set.seed(100)`` normals.  The reference values below
are from R 4.6.1 (``sample.kind = "Rejection"``, the default since R 3.6.0).
"""
import numpy as np

import capcov
from capcov import _core, hdcap, lcap, mediation, clustering
from test_hdcap import _simulate as _sim_cap

# R: set.seed(s); sample.int(n, size, replace) - 1
R_SAMPLE = [
    (70001, 5, 1, False, [24387, 59520, 43306, 69585, 11570]),
    (17, 5, 12345, True, [13, 15, 10, 1, 10]),
    (7, 7, 100, False, [1, 5, 2, 0, 6, 4, 3]),
]
# R: set.seed(500); sort(sample(1:26, 10)) - 1   (HDCAP / LCAP, p = 20)
R_IDX_P20 = [3, 6, 8, 9, 11, 14, 17, 20, 22, 24]
# R: set.seed(500); G <- matrix(rnorm(26 * 20), nrow = 20), unit columns: G[1:3, 1], G[20, 26]
R_G_P20 = [0.20572349453906108, 0.41747734041269802, 0.18826988499340228]
R_G_P20_LAST = -0.088913241167104778
# R: set.seed(100); sort(sample(1:16, 10)) - 1 and sort(sample(1:18, 12)) - 1  (mediation)
R_IDX_MED_P10 = [2, 3, 5, 6, 8, 9, 11, 13, 14, 15]
R_IDX_MED_P4_N12 = [2, 3, 5, 6, 8, 9, 10, 11, 12, 15, 16, 17]
# R: set.seed(100); sort(sample(1:50, 10)) - 1   (clustering, p = 50)
R_IDX_PCL_P50 = [3, 5, 9, 13, 21, 22, 24, 37, 43, 47]


def test_r_sample_is_rs():
    for n, size, seed, replace, ref in R_SAMPLE:
        assert np.array_equal(_core.r_sample(n, size, seed, replace=replace), ref)
    assert np.array_equal(np.sort(_core.r_sample(26, 10, 500)), R_IDX_P20)


def test_r_unit_columns_is_rs():
    G = _core.r_unit_columns(20, 26, 500)
    assert G.shape == (20, 26)
    assert np.allclose(np.sqrt((G ** 2).sum(axis=0)), 1.0)
    assert np.max(np.abs(G[:3, 0] - R_G_P20)) < 1e-15
    assert abs(G[19, 25] - R_G_P20_LAST) < 1e-15


def test_default_gamma_starts_hdcap_lcap():
    G = _core.r_unit_columns(20, 26, 500)
    assert np.array_equal(hdcap._default_gamma0_mat(20, 500), G)
    assert np.array_equal(_core.r_choose_columns(G, 10, 500), G[:, R_IDX_P20])
    assert np.array_equal(lcap._gamma0_mat(20, 10, 500), G[:, R_IDX_P20])


def test_default_theta_starts_mediation():
    # (max(p, ninitial) + 6) columns, as R
    assert np.array_equal(mediation._theta0_mat(10, 10, 100),
                          _core.r_unit_columns(10, 16, 100)[:, R_IDX_MED_P10])
    assert np.array_equal(mediation._theta0_mat(4, 12, 100),
                          _core.r_unit_columns(4, 18, 100)[:, R_IDX_MED_P4_N12])


def test_clustering_start_indices():
    assert np.array_equal(np.sort(_core.r_sample(50, 10, 100)), R_IDX_PCL_P50)


def test_cap_reg_default_is_rs_starts_and_leaves_numpy_rng_alone():
    Y, X, _, _ = _sim_cap(n=40, p=5, Ti=60)
    np.random.seed(7)
    before = np.random.random(3)
    np.random.seed(7)
    f = capcov.cap_reg(Y, X, nD=1)
    assert np.array_equal(np.random.random(3), before)          # numpy's stream untouched
    G0 = _core.r_choose_columns(_core.r_unit_columns(5, 11, 500), 10, 500)
    g = capcov.cap_reg(Y, X, nD=1, gamma0_mat=G0)
    assert np.allclose(f["gamma"], g["gamma"], atol=1e-12)
    assert np.allclose(f["beta"], g["beta"], atol=1e-12)


# R: set.seed(101); sample.int(40, 40, replace = TRUE) - 1   (bootstrap draw b = 1, n = 40)
R_BOOT1_N40 = [8, 30, 16, 30, 34, 2, 31, 8, 31, 34, 34, 33, 30, 30, 13, 11, 32, 30, 5, 25,
               25, 20, 19, 13, 7, 7, 19, 5, 23, 38, 9, 9, 24, 25, 8, 31, 36, 16, 30, 34]


def test_bootstrap_resamples_are_rs():
    # draw b (1, ..., sims) resamples set.seed(100 + b); sample(1:n, n, replace = TRUE)
    assert np.array_equal(_core.r_sample(40, 40, 101, replace=True), R_BOOT1_N40)
    Y, X, g, _ = _sim_cap(n=40, p=5, Ti=60)
    bt = hdcap.cap_beta_boot(Y, X, g, cov_shrinkage=False, sims=2)
    idx = np.array(R_BOOT1_N40)
    first = hdcap.cap_beta([Y[i] for i in idx], X[idx], g, cov_shrinkage=False)
    assert np.allclose(bt["boot"][0], first["beta"], atol=1e-12)
