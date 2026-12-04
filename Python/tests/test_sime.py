"""Tests for the sparse single-index mediation (SIME) port."""
import importlib
import math
import warnings

import numpy as np
import pytest

from medmethods import examples, sime, sime_control, sime_index_folds, format_sime

# the package exports the function ``sime``, which shadows the submodule name
S = importlib.import_module("medmethods.sime")


# --------------------------------------------------------------------------
# numerical building blocks
# --------------------------------------------------------------------------

def test_scad_prox_is_the_global_minimiser():
    z = np.linspace(-6, 6, 241)
    grid = np.linspace(-8, 8, 160001)
    for step in (0.3, 1.0, 2.9, 4.0):
        got = S._scad_prox(z, step, mu=0.8)
        obj = 0.5 * (grid[None, :] - z[:, None]) ** 2 + step * S._scad_penalty(grid, 0.8)[None, :]
        best = grid[np.argmin(obj, axis=1)]
        assert np.max(np.abs(got - best)) < 2e-4


def test_brent_fmin_and_bfgs_find_minima():
    x = S._brent_fmin(lambda t: (t - 0.3) ** 2 + 1, -2.0, 5.0, S._DBL_EPS ** 0.25)
    assert abs(x - 0.3) < 1e-4
    rosen = lambda v: 100 * (v[1] - v[0] ** 2) ** 2 + (1 - v[0]) ** 2
    grad = lambda v: np.array([-400 * v[0] * (v[1] - v[0] ** 2) - 2 * (1 - v[0]), 200 * (v[1] - v[0] ** 2)])
    par, val = S._vmmin(rosen, grad, np.array([-1.2, 1.0]), maxit=500, reltol=1e-15)
    assert np.allclose(par, [1.0, 1.0], atol=1e-5) and val < 1e-10


def test_linpack_qr_reproduces_least_squares():
    rng = np.random.RandomState(1)
    A = rng.normal(size=(30, 4))
    y = rng.normal(size=30)
    qr = S._LinpackQR(A)
    assert qr.rank == 4
    assert np.allclose(qr.coef(y), np.linalg.lstsq(A, y, rcond=None)[0])
    assert np.allclose(qr.qy(qr.qty(y)), y)
    assert np.allclose(A.T @ qr.resid(y), 0, atol=1e-10)
    # a duplicated column is pivoted out and reported as aliased
    qr2 = S._LinpackQR(np.column_stack([A, A[:, 1]]))
    assert qr2.rank == 4 and np.isnan(qr2.coef(y)[4])


def test_lasso_solution_satisfies_kkt():
    rng = np.random.RandomState(2)
    Xm = rng.normal(size=(80, 25))
    G = Xm.T @ Xm / 80
    c = Xm.T @ rng.normal(size=80) / 80
    pen = np.full(25, 0.05)
    pen[:2] = 0.0                                   # two unpenalised coordinates
    b = S._lasso_qp(G, c, pen, np.zeros(25))
    g = c - G @ b
    nz = b != 0
    assert np.all(nz[:2])
    assert np.max(np.abs(g[nz] - pen[nz] * np.sign(b[nz]))) < 1e-10
    assert np.all(np.abs(g[~nz]) <= pen[~nz] + 1e-10)


def test_spline_link_is_natural_and_linear_outside():
    spec = S._link_spline_spec(9, 2.5)
    ends = spec["knots"][[0, -1]]
    assert np.max(np.abs(S._link_basis(ends, spec, 2))) < 1e-8      # g'' = 0 at both ends
    assert np.allclose(spec["R"], np.diag(np.r_[0.0, np.ones(7)]))
    u = np.array([-4.0, -3.0, 3.0, 4.0])                             # beyond the +-2.5 boundary
    B = S._link_basis(u, spec)
    assert np.allclose(B[1] - B[0], spec["edge_slope"][0])           # linear, edge slope
    assert np.allclose(B[3] - B[2], spec["edge_slope"][1])
    assert np.allclose(S._link_basis([-3.5, 3.5], spec, 1), spec["edge_slope"])


# --------------------------------------------------------------------------
# the example generator
# --------------------------------------------------------------------------

@pytest.mark.parametrize("rho,link", [(0.0, "sin"), (0.4, "sin"), (0.8, "sin"), (0.4, "linear")])
def test_example_truth_matches_monte_carlo(rho, link):
    d = examples.sime_example(n=10, rho=rho, link=link)
    tr = d["truth"]
    rng = np.random.RandomState(9)
    N = 1_000_000
    v0 = 0.3 * math.sqrt(5) * rng.normal(size=N) + rng.normal(scale=math.sqrt(tr["index_variance"]), size=N)
    v1 = v0 + 0.5 * math.sqrt(5)
    mc = np.mean(tr["f0"](v1) - tr["f0"](v0))
    assert abs(mc - tr["NIE"]) < 3e-3
    if link == "sin":
        assert abs(tr["NIE"] - {0.0: 0.435525, 0.4: 0.278615, 0.8: 0.117429}[rho]) < 1e-6


# --------------------------------------------------------------------------
# the estimator
# --------------------------------------------------------------------------

@pytest.fixture(scope="module")
def small():
    return examples.sime_example(n=400, p=20, rho=0.4, seed=3)


@pytest.fixture(scope="module")
def stage1(small):
    d = small
    return sime_index_folds(d["Y"], d["X"], d["M"], d["Z"], seed=11)


def test_recovers_truth_on_the_example():
    d = examples.sime_example(n=1000, p=100, seed=100)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = sime(d["Y"], d["X"], d["M"], d["Z"], seed=1)
    tr = d["truth"]
    assert f["inference"] == "broad"
    for k in ("NDE", "NIE", "TE"):
        assert f["ci_" + k][0] < tr[k] < f["ci_" + k][1], (k, f[k], f["ci_" + k], tr[k])
    every = np.nonzero(f["selection_frequency"] == 1)[0]
    assert set(tr["support"]) <= set(every)
    cos = abs(f["theta"] @ tr["theta"]) / np.linalg.norm(f["theta"])
    assert cos > 0.95
    assert "Sparse Single-Index Mediation Estimator (SIME)" in format_sime(f)


def test_default_inference_and_its_fallback(small, stage1):
    d = small
    args = (d["Y"], d["X"], d["M"], d["Z"])
    assert sime(*args, index_fits=stage1, seed=5)["inference"] == "broad"
    full = sime(*args, index_fits=stage1, ratio_type="full")
    assert full["inference"] == "active"
    assert sime(*args, index_fits=stage1, covariance="LW-shrinkage")["inference"] == "active"
    assert sime(*args, index_fits=stage1, augment=False)["inference"] == "active"
    with pytest.raises(ValueError, match="principal estimator"):
        sime(*args, index_fits=stage1, ratio_type="full", inference="broad")
    explicit = sime(*args, index_fits=stage1, ratio_type="full", inference="active")
    assert full["NIE"] == explicit["NIE"]


def test_broad_default_equals_explicit_broad(small, stage1):
    d = small
    a = sime(d["Y"], d["X"], d["M"], d["Z"], index_fits=stage1, seed=8)
    b = sime(d["Y"], d["X"], d["M"], d["Z"], index_fits=stage1, inference="broad", seed=8)
    assert (a["NDE"], a["NIE"], a["se_NIE"]) == (b["NDE"], b["NIE"], b["se_NIE"])


def test_index_correction_cancels_in_total_effect(small, stage1):
    d = small
    act = sime(d["Y"], d["X"], d["M"], d["Z"], index_fits=stage1, inference="active")
    plain = sime(d["Y"], d["X"], d["M"], d["Z"], index_fits=stage1, augment=False)
    assert abs(act["TE"] - plain["TE"]) < 1e-12
    assert abs(act["NDE"] + act["NIE"] - act["TE"]) < 1e-12
    assert np.allclose(act["IF_NDE"] + act["IF_NIE"], act["IF_TE"])


def test_fixed_index_is_unaugmented(small):
    d = small
    f = sime(d["Y"], d["X"], d["M"], d["Z"], fixed_theta=d["truth"]["theta"], seed=2)
    assert f["inference"] == "active" and not f["augment"]
    assert np.all(f["augmentation"] == 0) and f["NDE"] == f["NDE_unaug"]


def test_seed_and_fold_replay_reproduce_a_fit(small):
    d = small
    a = sime(d["Y"], d["X"], d["M"], d["Z"], inference="active", seed=21)
    b = sime(d["Y"], d["X"], d["M"], d["Z"], inference="active", seed=21)
    assert a["NIE"] == b["NIE"]

    class Fixed:
        def __init__(self):
            self.calls = 0

        def fold_labels(self, k, n):
            self.calls += 1
            return np.resize(np.arange(k), n)

    src = Fixed()
    c = sime(d["Y"], d["X"], d["M"], d["Z"], inference="active", seed=src)
    assert src.calls == 1 + 5 + 1                      # outer folds, 5 screenings, descriptive fit
    assert np.array_equal(c["folds"], np.resize(np.arange(5), d["Y"].size))


def test_input_checks(small):
    d = small
    with pytest.raises(ValueError, match="binary X"):
        sime(d["Y"], d["X"] + 1, d["M"], d["Z"])
    with pytest.raises(ValueError, match="needs a covariance matrix"):
        sime(d["Y"], d["X"], d["M"], d["Z"], ratio_type="full", covariance="projected")
    with pytest.raises(ValueError):
        sime_control(scad_scale="other")
