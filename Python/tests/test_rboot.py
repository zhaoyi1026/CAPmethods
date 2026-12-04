"""The bootstrap summaries are R's (R 4.6.1, CAPmethods 0.2.0 reference values).

* draws whose fit did not converge are missing; when a draw is missing, outlying
  draws are removed by Cook's distance in ``lm(x ~ 1)`` (threshold ``4/(m-4)``),
  repeatedly;
* estimates and SEs are the mean and SD of the draws;
* HDCAP: percentile CI (default) or R's ``BC.CI``; LCAP: also sigma2 / Omega;
  CAP-clustering: each resample refit at the given memberships
  (``capPCL_coef_class``), alpha inference with cluster 1 the reference.
"""
import numpy as np
from scipy.stats import gamma as gamma_dist

from capcov import _core, hdcap, lcap, clustering
from test_hdcap import _simulate as _sim_cap
from test_lcap import _simulate as _sim_lcap
from test_clustering import _simulate as _sim_pcl


def test_cook_trim_is_rs():
    x = np.array([0.1, -0.3, 0.2, 0.05, -0.1, 0.15, -0.2, 0, 5, np.nan, 0.12, -0.05, 2.5])
    got = _core._cook_trim(x)
    assert np.array_equal(np.flatnonzero(np.isnan(got) & ~np.isnan(x)), [8, 12])   # R: 9, 13
    y = np.array([0.1, -0.3, 5.0])                       # no missing draw: nothing removed
    assert np.array_equal(_core._cook_trim(y), y)


def test_bc_ci_is_rs():
    # R: BC.CI(qgamma(seq(0.01, 0.99, length.out = 40), 2), sims = 40).  R's formula
    # (acceleration 36 times the usual one) gives lower > upper here; kept as R.
    th = gamma_dist.ppf(np.linspace(0.01, 0.99, 40), 2)
    lo, hi = _core._bc_ci(th, 40)
    assert abs(lo - 5.3527377045141504) < 1e-12 and abs(hi - 3.0172295366056856) < 1e-12


def test_hdcap_boot_summary():
    Y, X, g, _ = _sim_cap(n=40, p=5, Ti=60)
    r = hdcap.cap_beta_boot(Y, X, g, cov_shrinkage=False, sims=30)
    assert np.allclose(r["estimate"], np.nanmean(r["boot"], axis=0))
    assert np.allclose(r["lower"], np.nanquantile(r["boot"], 0.025, axis=0))
    rb = hdcap.cap_beta_boot(Y, X, g, cov_shrinkage=False, sims=30, boot_ci_type="bca")
    assert np.allclose(rb["lower"], [_core._bc_ci(rb["boot"][:, j], 30)[0] for j in range(X.shape[1])])


def test_lcap_boot_summary():
    d = _sim_lcap()
    r = lcap.cap_beta_boot(d["Y"], d["X"], d["gamma"], cov_shrinkage=False, sims=20)
    assert np.allclose(r["estimate"], np.nanmean(r["boot"], axis=1))      # R: mean of the draws
    assert np.isclose(r["beta0_sigma2"]["estimate"], np.nanmean(r["boot_sigma2"]))
    assert r["beta1_Omega"]["estimate"].shape == (d["X"][0].shape[1] - 1,)
    with np.testing.assert_raises(ValueError):
        lcap.cap_beta_boot(d["Y"], d["X"], d["gamma"], sims=2, boot_ci_type="other")


def test_pcl_coef_class_is_rs():
    # R: capPCL_coef_class(Y, X, W, gamma, eta) on these data, eta = true 0/1 memberships
    d = _sim_pcl(n=40, Ti=60)
    eta = np.column_stack([1 - d["cl"], d["cl"]]).astype(float)
    f = clustering.cap_pcl_coef_class(d["Y"], d["X"], d["W"], d["gamma"], eta)
    r_beta = [0.026050194675041945, 1.9184055304288574, 1.4847923202379716, -1.5247341211540271]
    r_alpha = [0, 0, -0.057666036580184488, 5.2822692353288021]
    assert f["convergence"]
    assert np.max(np.abs(f["beta"].ravel(order="F") - r_beta)) < 1e-10
    assert np.max(np.abs(f["alpha"].ravel(order="F") - r_alpha)) < 1e-6   # Firth vs brmultinom tolerance


def test_pcl_boot_summary():
    d = _sim_pcl(n=40, Ti=60)
    eta = np.column_stack([1 - d["cl"], d["cl"]]).astype(float)
    r = clustering.cap_pcl_coef_boot(d["Y"], d["X"], d["W"], d["gamma"], sims=10, eta=eta)
    assert r["boot"].shape == (2, 2, 10) and r["alpha_boot"].shape == (2, 2, 10)
    assert np.allclose(r["estimate"], np.nanmean(r["boot"], axis=2))
    assert np.all(r["alpha"]["statistic"][:, 0] == 0) and np.all(r["alpha"]["pvalue"][:, 0] == 1)
