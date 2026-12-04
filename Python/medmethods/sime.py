"""Sparse single-index mediation with high-dimensional mediators (SIME).

The outcome depends on the ``p`` candidate mediators only through one sparse
index ``theta'M`` with an unknown smooth link ``f``:

    Y(x, m) = gamma0 + gamma x + f(theta'm) + Z'delta + eta
    M(x)    = alpha0 + alpha x + Z'beta + epsilon,

and the targets are the joint natural effects through the whole mediator
vector, ``NDE = E{Y(1, M(0)) - Y(0, M(0))}`` and
``NIE = E{Y(1, M(1)) - Y(1, M(0))}``.

Estimation is cross-fitted in four stages. (1) In every training complement:
working-lasso screening, then a SCAD-penalised profile refit of the index on
the unit sphere, with a natural-cubic-spline link. (2) Training-fold
nuisances: logistic propensity, mediator means, the projected residual
variance of the index, the profile-score projection. (3) Held-out
multiply robust index-ratio scores with a correction for estimating the
index, and AIPW arm means. (4) Wald intervals from the covariance of the
complete per-subject scores.

``inference="broad"`` (the default) refits each fold's link by the
one-standard-error rule and replaces the active-space correction by a
lasso-regularised correction over the tangent directions of all mediators.
``inference="active"`` keeps the active-space correction.

Ported from the R implementation behind ``MedMethods::sime()``. Mediator
indices (``oracle_set``, ``active_set``, ``selected_folds``, ...) and fold
labels are **0-based** here.
"""
from __future__ import annotations

import math
import warnings

import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import LinAlgError, cholesky, solve_triangular
from scipy.linalg.lapack import dtrtrs
from scipy.special import ndtr, ndtri

__all__ = ["sime", "sime_control", "sime_broad_control", "sime_index_folds",
           "format_sime"]

_DBL_EPS = float(np.finfo(float).eps)
_INV_SQRT_2PI = 1.0 / math.sqrt(2.0 * math.pi)
_Z975 = float(ndtri(0.975))


# ===========================================================================
# Utilities: R's numerics where the result depends on them
# ===========================================================================

def _r_seq(a, b, n):
    """R's ``seq(a, b, length.out = n)``."""
    n = int(n)
    a = float(a)
    b = float(b)
    if n == 1:
        return np.array([a])
    if n == 2:
        return np.array([a, b])
    if a == b:
        return np.full(n, a)
    n1 = n - 1
    out = np.empty(n)
    out[0] = a
    out[1:n1] = a + np.arange(1, n1) * ((b - a) / n1)
    out[-1] = b
    return out


def _as_rng(seed):
    """A source of random fold assignments.

    ``seed`` may be an int (or None) for a fresh ``RandomState``, a
    ``RandomState``, or any object with a ``fold_labels(nfolds, n)`` method
    that returns the assignment itself (used to reproduce given folds).
    """
    if isinstance(seed, np.random.RandomState) or hasattr(seed, "fold_labels"):
        return seed
    return np.random.RandomState(seed)


def _fold_labels(rng, nfolds, n):
    """Balanced random fold labels ``0..nfolds-1`` (R: ``sample(rep(1:k, length.out = n))``)."""
    hook = getattr(rng, "fold_labels", None)
    if hook is not None:
        lab = np.asarray(hook(int(nfolds), int(n)), dtype=int)
        if lab.shape != (n,) or lab.min() < 0 or lab.max() >= nfolds:
            raise ValueError("fold_labels() returned an invalid assignment.")
        return lab
    return rng.permutation(np.resize(np.arange(nfolds), n))


def _brent_fmin(f, ax, bx, tol):
    """R's ``optimize()`` (Brent's fmin), step for step."""
    c = (3.0 - math.sqrt(5.0)) * 0.5
    eps = math.sqrt(_DBL_EPS)
    a, b = ax, bx
    v = a + c * (b - a)
    w = x = v
    d = e = 0.0
    fx = f(x)
    fv = fw = fx
    tol3 = tol / 3.0
    while True:
        xm = (a + b) * 0.5
        tol1 = eps * abs(x) + tol3
        t2 = tol1 * 2.0
        if abs(x - xm) <= t2 - (b - a) * 0.5:
            break
        p = q = r = 0.0
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2.0
            if q > 0.0:
                p = -p
            else:
                q = -q
            r = e
            e = d
        if abs(p) >= abs(q * 0.5 * r) or p <= q * (a - x) or p >= q * (b - x):
            e = (b - x) if x < xm else (a - x)
            d = c * e
        else:
            d = p / q
            u = x + d
            if u - a < t2 or b - u < t2:
                d = tol1
                if x >= xm:
                    d = -d
        if abs(d) >= tol1:
            u = x + d
        elif d > 0.0:
            u = x + tol1
        else:
            u = x - tol1
        fu = f(u)
        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v, w, x = w, x, u
            fv, fw, fx = fw, fx, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
    return x


def _vmmin(fn, gr, b, maxit=100, reltol=1.490116119384765625e-08, abstol=-math.inf):
    """R's ``optim(method = "BFGS")`` (the C routine ``vmmin``), step for step."""
    stepredn, acctol, reltest = 0.2, 0.0001, 10.0
    b = np.array(b, dtype=float)
    n = b.size
    if maxit <= 0:
        return b, fn(b)
    f = fn(b)
    if not math.isfinite(f):
        raise ValueError("initial value in 'vmmin' is not finite")
    fmin = f
    gradcount = 1
    g = np.asarray(gr(b), dtype=float)
    it = 1
    ilast = gradcount
    B = np.eye(n)
    count = 0
    while True:
        if ilast == gradcount:
            B = np.eye(n)
        X = b.copy()
        c = g.copy()
        t = -(B @ g)
        gradproj = float(t @ g)
        if gradproj < 0.0:
            steplength = 1.0
            accpoint = False
            while True:
                b = X + steplength * t
                count = int(np.sum(reltest + X == reltest + b))
                if count < n:
                    f = fn(b)
                    accpoint = math.isfinite(f) and (f <= fmin + gradproj * steplength * acctol)
                    if not accpoint:
                        steplength *= stepredn
                if count == n or accpoint:
                    break
            enough = (f > abstol) and abs(f - fmin) > reltol * (abs(fmin) + reltol)
            if not enough:
                count = n
                fmin = f
            if count < n:
                fmin = f
                g = np.asarray(gr(b), dtype=float)
                gradcount += 1
                it += 1
                t = steplength * t
                c = g - c
                D1 = float(t @ c)
                if D1 > 0:
                    Xv = B @ c
                    D2 = 1.0 + float(Xv @ c) / D1
                    B = B + (D2 * np.outer(t, t) - np.outer(Xv, t) - np.outer(t, Xv)) / D1
                else:
                    ilast = gradcount
            else:
                if ilast < gradcount:
                    count = 0
                    ilast = gradcount
        else:
            count = 0
            if ilast == gradcount:
                count = n
            else:
                ilast = gradcount
        if it >= maxit:
            break
        if gradcount - ilast > 2 * n:
            ilast = gradcount
        if not (count != n or ilast != gradcount):
            break
    return b, fmin


class _LinpackQR:
    """Householder QR as R's default ``qr()`` / ``lm.fit()`` (LINPACK dqrdc2).

    Reproduces R's reflections and its limited column pivoting, so ``qty()``
    returns the same residual contrasts as ``qr.qty()``.
    """

    def __init__(self, x, tol=1e-7):
        x = np.array(x, dtype=float)
        if x.ndim == 1:
            x = x[:, None]
        n, p = x.shape
        qraux = np.sqrt(np.sum(x * x, axis=0))
        work1 = qraux.copy()
        work2 = qraux.copy()
        work2[work2 == 0.0] = 1.0
        jpvt = np.arange(p)
        lup = min(n, p)
        k = p + 1                                   # 1-based, as in LINPACK
        for l in range(lup):                        # 0-based column l (LINPACK l + 1)
            while l + 1 < k and qraux[l] < work2[l] * tol:
                x[:, l:] = np.roll(x[:, l:], -1, axis=1)
                for arr in (jpvt, qraux, work1, work2):
                    arr[l:] = np.roll(arr[l:], -1)
                k -= 1
            if l == n - 1:
                break
            nrmxl = math.sqrt(float(x[l:, l] @ x[l:, l]))
            if nrmxl == 0.0:
                continue
            if x[l, l] != 0.0:
                nrmxl = math.copysign(nrmxl, x[l, l])
            x[l:, l] /= nrmxl
            x[l, l] += 1.0
            for j in range(l + 1, p):
                tt_ = -float(x[l:, l] @ x[l:, j]) / x[l, l]
                x[l:, j] += tt_ * x[l:, l]
                if qraux[j] != 0.0:
                    tt = 1.0 - (abs(x[l, j]) / qraux[j]) ** 2
                    tt = max(tt, 0.0)
                    if abs(tt) < 1e-6:
                        qraux[j] = math.sqrt(float(x[l + 1:, j] @ x[l + 1:, j]))
                        work1[j] = qraux[j]
                    else:
                        qraux[j] = qraux[j] * math.sqrt(tt)
            qraux[l] = x[l, l]
            x[l, l] = -nrmxl
        self.qr = x
        self.qraux = qraux
        self.rank = min(k - 1, n)
        self.pivot = jpvt
        self.n, self.p = n, p

    def _apply(self, y, order):
        y = np.array(y, dtype=float)
        vec = y.ndim == 1
        if vec:
            y = y[:, None]
        x = self.qr
        ju = min(self.rank, self.n - 1)
        for j in order(ju):
            if self.qraux[j] == 0.0:
                continue
            u = x[j:, j].copy()
            u[0] = self.qraux[j]
            t = -(u @ y[j:]) / u[0]
            y[j:] += np.outer(u, t)
        return y[:, 0] if vec else y

    def qty(self, y):
        return self._apply(y, lambda ju: range(ju))

    def qy(self, y):
        return self._apply(y, lambda ju: range(ju - 1, -1, -1))

    def coef(self, y):
        """Coefficients in the original column order; NaN for aliased columns."""
        qty = self.qty(y)
        k = self.rank
        R = np.triu(self.qr[:k, :k])
        vec = qty.ndim == 1
        q2 = qty[:k] if vec else qty[:k, :]
        sol = solve_triangular(R, q2)
        out = np.full((self.p,) if vec else (self.p, qty.shape[1]), np.nan)
        out[self.pivot[:k]] = sol
        return out

    def resid(self, y):
        qty = self.qty(y)
        qty[:self.rank] = 0.0
        return self.qy(qty)


def _lm_fit_coef(x, y):
    """Coefficients of R's ``lm.fit()``, with 0 in place of R's NA for aliased columns."""
    co = _LinpackQR(x).coef(y)
    co[~np.isfinite(co)] = 0.0
    return co


def _normalize_theta(theta):
    """Unit L2 norm with the first nonzero entry positive."""
    theta = np.array(theta, dtype=float)
    nrm = math.sqrt(float(np.sum(theta ** 2)))
    if nrm < 1e-10:
        return theta
    theta = theta / nrm
    idx = np.nonzero(np.abs(theta) > 1e-10)[0]
    if idx.size and theta[idx[0]] < 0:
        theta = -theta
    return theta


# ===========================================================================
# Settings
# ===========================================================================

def sime_control(standardize=True, n_knots=None, knot_boundary=2.5, kappa=None,
                 gcv_gamma=1.0, outer_rounds=2, screen_max_iter=20, screen_tol=1e-4,
                 screen_nfolds=5, screen_max=None, scad_scale="curvature", mu=None,
                 mu_factor=1.0, mu_scale="score", scad_a=3.7, starts=("wla", "linear"),
                 opt_max_iter=500, opt_tol=1e-7, grid_min=1001, grid_rate=100.0,
                 grid_tail=6.0, gradient_points=2000):
    """Tuning and numerical settings of the index estimation (== R ``sime_control()``).

    ``standardize``: standardise the mediators by their training means and
    SDs (the scale of the unit-norm constraint and the SCAD penalty).
    ``n_knots`` / ``knot_boundary``: natural cubic spline link, knots on
    ``[-knot_boundary, knot_boundary]`` of the standardised index (``n_knots``
    None = ``min(max(ceil(3 N^(1/5)), 6), 30)``). ``kappa``: roughness
    parameter (None = GCV). ``outer_rounds``: rounds of (select kappa,
    optimise direction). ``screen_*``: working-lasso screening.
    ``scad_scale``: "curvature" or "variance". ``mu`` / ``mu_factor`` /
    ``mu_scale``: SCAD tuning, default ``mu_factor * tau * sqrt(log(s+1)/N)``.
    ``scad_a``: SCAD shape. ``starts``: "wla" and/or "linear".
    ``opt_max_iter`` / ``opt_tol``: proximal-gradient limits. ``grid_*``:
    prediction grid. ``gradient_points``: covariate values used for the
    expected link slope.
    """
    def one_number(x):
        return isinstance(x, (int, float, np.integer, np.floating)) and math.isfinite(float(x))

    if mu_scale not in ("score", "none"):
        raise ValueError("mu_scale must be 'score' or 'none'.")
    if scad_scale not in ("curvature", "variance"):
        raise ValueError("scad_scale must be 'curvature' or 'variance'.")
    if isinstance(starts, str):
        starts = (starts,)
    starts = tuple(starts)
    if not starts or any(s not in ("wla", "linear") for s in starts):
        raise ValueError("starts must contain 'wla' and/or 'linear'.")
    if not isinstance(standardize, (bool, np.bool_)):
        raise ValueError("standardize must be True or False.")
    if n_knots is not None and (not one_number(n_knots) or n_knots < 3):
        raise ValueError("n_knots must be at least 3.")
    if kappa is not None and (not one_number(kappa) or kappa < 0):
        raise ValueError("kappa must be a single nonnegative number.")
    if mu is not None and (not one_number(mu) or mu < 0):
        raise ValueError("mu must be a single nonnegative number.")
    if not one_number(scad_a) or scad_a <= 2:
        raise ValueError("scad_a must exceed 2.")
    if (not one_number(knot_boundary) or knot_boundary <= 0
            or not one_number(gcv_gamma) or gcv_gamma <= 0
            or not one_number(mu_factor) or mu_factor < 0
            or not one_number(outer_rounds) or outer_rounds < 1
            or not one_number(grid_min) or grid_min < 3
            or not one_number(grid_rate) or grid_rate < 0
            or not one_number(grid_tail) or grid_tail <= 0
            or not one_number(gradient_points) or gradient_points < 1):
        raise ValueError("Invalid numerical setting in sime_control().")
    return {"standardize": bool(standardize), "n_knots": n_knots,
            "knot_boundary": float(knot_boundary), "kappa": kappa,
            "gcv_gamma": float(gcv_gamma), "outer_rounds": int(outer_rounds),
            "screen_max_iter": int(screen_max_iter), "screen_tol": float(screen_tol),
            "screen_nfolds": int(screen_nfolds), "screen_max": screen_max,
            "scad_scale": scad_scale, "mu": mu, "mu_factor": float(mu_factor),
            "mu_scale": mu_scale, "scad_a": float(scad_a), "starts": starts,
            "opt_max_iter": int(opt_max_iter), "opt_tol": float(opt_tol),
            "grid_min": int(grid_min), "grid_rate": float(grid_rate),
            "grid_tail": float(grid_tail), "gradient_points": int(gradient_points)}


def sime_broad_control(relink="1se", kappa_folds=5, kappa_se=1.0, broad="all",
                       broad_max=None, penalty="lasso", lambda_=None, relax=True,
                       penalize_active=False, max_selected=None, nlambda=15,
                       lambda_ratio=0.5, lambda_folds=5):
    """Settings of ``inference="broad"`` (== R ``sime_broad_control()``).

    ``relink``: "1se" refits every fold's link at its direction by the
    one-standard-error rule before the correction; "none" keeps the Stage 1
    links. ``kappa_folds`` / ``kappa_se``: inner folds and number of SEs of
    that rule. ``broad``: coordinate set of the correction -- "all",
    "screened", "score", or 0-based mediator indices; ``broad_max`` caps it.
    ``penalty``: "lasso" or "ridge" on the added coordinates. ``lambda_``:
    fixed penalty level (None = inner cross-validation; R's ``lambda``).
    ``relax``: refit selected lasso coordinates without penalty.
    ``penalize_active``: also penalise the active tangent directions.
    ``max_selected``: cap on added coordinates (None = ``2 floor(sqrt(N))``).
    ``nlambda`` / ``lambda_ratio`` / ``lambda_folds``: the cross-validation grid.
    """
    if relink not in ("1se", "none"):
        raise ValueError("relink must be '1se' or 'none'.")
    if isinstance(broad, str):
        if broad not in ("all", "screened", "score"):
            raise ValueError("broad must be 'all', 'screened', 'score' or mediator indices.")
    else:
        broad = np.asarray(broad, dtype=int)
    if penalty not in ("lasso", "ridge"):
        raise ValueError("penalty must be 'lasso' or 'ridge'.")
    if not isinstance(relax, (bool, np.bool_)) or not isinstance(penalize_active, (bool, np.bool_)):
        raise ValueError("relax and penalize_active must be True or False.")
    if lambda_ is not None and (not np.isfinite(lambda_) or lambda_ < 0):
        raise ValueError("lambda must be a single nonnegative number.")
    if ((broad_max is not None and broad_max < 0)
            or (max_selected is not None and max_selected < 0)
            or kappa_folds < 2 or kappa_se < 0 or nlambda < 1
            or lambda_ratio <= 0 or lambda_ratio > 1 or lambda_folds < 2):
        raise ValueError("Invalid numerical setting in sime_broad_control().")
    return {"relink": relink, "kappa_folds": int(kappa_folds), "kappa_se": float(kappa_se),
            "broad": broad, "broad_max": broad_max, "penalty": penalty, "lambda": lambda_,
            "relax": bool(relax), "penalize_active": bool(penalize_active),
            "max_selected": max_selected, "nlambda": int(nlambda),
            "lambda_ratio": float(lambda_ratio), "lambda_folds": int(lambda_folds)}


# ===========================================================================
# 1. SCAD penalty
# ===========================================================================

def _scad_penalty(t, mu, a=3.7):
    t = np.abs(np.asarray(t, dtype=float))
    return np.where(t <= mu, mu * t,
                    np.where(t <= a * mu, (2 * a * mu * t - t ** 2 - mu ** 2) / (2 * (a - 1)),
                             (a + 1) * mu ** 2 / 2))


def _scad_derivative(t, mu, a=3.7):
    t = np.abs(np.asarray(t, dtype=float))
    return np.where(t <= mu, mu, np.maximum(a * mu - t, 0.0) / (a - 1))


def _scad_prox(z, step, mu, a=3.7):
    """argmin_x (x - z)^2 / 2 + step * p_mu(|x|), the global minimiser for every step."""
    z = np.asarray(z, dtype=float)
    if mu <= 0:
        return z.copy()
    az = np.abs(z)
    x1 = np.minimum(np.maximum(az - step * mu, 0.0), mu)
    if step < a - 1:
        x2 = np.minimum(np.maximum(((a - 1) * az - step * a * mu) / (a - 1 - step), mu), a * mu)
    else:
        x2 = x1
    x3 = np.maximum(az, a * mu)
    cand = np.column_stack([x1, x2, x3])
    val = 0.5 * (cand - az[:, None]) ** 2 + step * _scad_penalty(cand, mu, a)
    j = np.argmin(val, axis=1)
    return np.sign(z) * cand[np.arange(z.size), j]


# ===========================================================================
# 2. Smooth link: natural cubic spline on the standardised index
# ===========================================================================

def _bspline_design(knots_full, x, deriv):
    """B-spline basis of order 4 (R's ``splines::splineDesign``)."""
    nb = len(knots_full) - 4
    spl = BSpline(knots_full, np.eye(nb), 3, extrapolate=False)
    return np.atleast_2d(spl(np.asarray(x, dtype=float), nu=int(deriv)))


def _link_spline_spec(n_knots=10, boundary=2.5):
    """Natural cubic spline on symmetric knots, rotated so that R = diag(0, 1, ..., 1)."""
    n_knots = int(n_knots)
    if n_knots < 3 or boundary <= 0:
        raise ValueError("The link needs at least 3 knots.")
    knots = _r_seq(-boundary, boundary, n_knots)
    K = n_knots
    aknots = np.concatenate([np.repeat(knots[0], 4), knots[1:K - 1], np.repeat(knots[K - 1], 4)])
    ends = knots[[0, K - 1]]
    const = _bspline_design(aknots, ends, 2)[:, 1:]
    Q, _ = np.linalg.qr(const.T, mode="complete")
    spec = {"knots": knots, "Aknots": aknots, "Qnull": Q[:, 2:], "n_basis": K - 1}
    h = np.diff(knots)
    B2k = _link_basis(knots, spec, 2)
    B2m = _link_basis((knots[1:] + knots[:-1]) / 2, spec, 2)
    w = np.sqrt(h / 6)[:, None]
    wm = np.sqrt(4 * h / 6)[:, None]
    R = ((B2k[:-1] * w).T @ (B2k[:-1] * w) + (B2k[1:] * w).T @ (B2k[1:] * w)
         + (B2m * wm).T @ (B2m * wm))
    vals, vecs = np.linalg.eigh((R + R.T) / 2)
    rescale = np.concatenate([[1.0], 1.0 / np.sqrt(vals[1:])])
    spec["Qnull"] = spec["Qnull"] @ (vecs * rescale)
    spec["R"] = np.diag(np.concatenate([[0.0], np.ones(K - 2)]))
    spec["edge_value"] = _bspline_design(aknots, ends, 0)[:, 1:] @ spec["Qnull"]
    spec["edge_slope"] = _bspline_design(aknots, ends, 1)[:, 1:] @ spec["Qnull"]
    return spec


def _link_basis(u, spec, deriv=0):
    """The link basis (or its first/second derivative) in u, linear beyond the boundary."""
    u = np.asarray(u, dtype=float).ravel()
    knots = spec["knots"]
    k1, kK = knots[0], knots[-1]
    out = np.zeros((u.size, spec["n_basis"]))
    inside = (u >= k1) & (u <= kK)
    if inside.any():
        out[inside] = _bspline_design(spec["Aknots"], u[inside], deriv)[:, 1:] @ spec["Qnull"]
    if deriv < 2 and not inside.all():
        lo = u < k1
        hi = u > kK
        if deriv == 0:
            if lo.any():
                out[lo] = spec["edge_value"][0] + np.outer(u[lo] - k1, spec["edge_slope"][0])
            if hi.any():
                out[hi] = spec["edge_value"][1] + np.outer(u[hi] - kK, spec["edge_slope"][1])
        else:
            if lo.any():
                out[lo] = spec["edge_slope"][0]
            if hi.any():
                out[hi] = spec["edge_slope"][1]
    return out


def _link_predict(link, v, deriv=0):
    """Fitted link f(v) (centred), or its derivative, in original index units."""
    u = (np.asarray(v, dtype=float) - link["center"]) / link["scale"]
    B = _link_basis(u, link["spec"], deriv)
    if deriv == 0:
        return (B - link["bbar"]) @ link["a"]
    return (B @ link["a"]) / link["scale"] ** deriv


# ===========================================================================
# 3. Smooth profile criterion
# ===========================================================================

def _chol_solve(U, b):
    return solve_triangular(U, solve_triangular(U, b, trans="T"))


def _profile_core(Y, L, u, spec, kappa):
    N = Y.size
    nl = L.shape[1]
    B = _link_basis(u, spec)
    bbar = B.mean(axis=0)
    D = np.hstack([L, B - bbar])
    A = D.T @ D
    A[nl:, nl:] += N * kappa * spec["R"]
    try:
        U = cholesky(A, lower=False)
    except LinAlgError:
        raise ValueError("The profile design is singular at this direction. Use a positive "
                         "smoothing parameter kappa or fewer link knots.")
    cf = _chol_solve(U, D.T @ Y)
    resid = Y - D @ cf
    a = cf[nl:]
    return {"coef": cf, "a": a, "bbar": bbar, "resid": resid,
            "value": float(np.mean(resid ** 2) + kappa * (a @ (spec["R"] @ a))),
            "D": D, "chol": U}


def _select_kappa(Y, L, u, spec, gcv_gamma=1.0):
    """Roughness parameter by generalised cross-validation."""
    N = Y.size
    nl = L.shape[1]
    nb = spec["n_basis"]
    B = _link_basis(u, spec)
    D = np.hstack([L, B - B.mean(axis=0)])
    G = D.T @ D
    Dy = D.T @ Y
    yy = float(np.sum(Y ** 2))
    omega = float(np.sum(np.diag(G)[nl:]) / np.sum(np.diag(spec["R"])))
    P1 = np.zeros((nl + nb, nl + nb))
    P1[nl:, nl:] = omega * spec["R"]
    try:
        C = cholesky(G + P1, lower=False)
    except LinAlgError:
        raise ValueError("The profile design is singular: the index is collinear with (1, X, Z).")
    X1 = solve_triangular(C, P1, trans="T")
    Mx = solve_triangular(C, X1.T, trans="T")
    lam_raw, vec = np.linalg.eigh((Mx + Mx.T) / 2)
    Lam = np.clip(lam_raw, 0.0, 1.0)
    z2 = (vec.T @ solve_triangular(C, Dy, trans="T")) ** 2

    def parts(loglam):
        dj = 1.0 / (1.0 + (math.exp(loglam) - 1.0) * Lam)
        return (float(np.sum(dj * (1 - Lam))),
                float(yy - 2 * np.sum(z2 * dj) + np.sum(z2 * dj ** 2 * (1 - Lam))))

    def gcv(loglam):
        edf, rss = parts(loglam)
        den = N - gcv_gamma * edf
        return math.inf if den <= 0 else N * rss / den ** 2

    grid = math.log(10) * (-8.0 + 0.25 * np.arange(57))
    val = np.array([gcv(g) for g in grid])
    j = int(np.argmin(val))
    loglam = float(grid[j])
    if 0 < j < grid.size - 1:
        xmin = _brent_fmin(gcv, float(grid[j - 1]), float(grid[j + 1]), _DBL_EPS ** 0.25)
        if gcv(xmin) < val[j]:
            loglam = xmin
    return {"kappa": math.exp(loglam) * omega / N, "edf": parts(loglam)[0],
            "lambda": math.exp(loglam)}


def _profile_fit(Y, L, V, spec, kappa=None, gcv_gamma=1.0):
    """Y = gamma0 + gamma X + Z'delta + f(V) + error at given index values."""
    V = np.asarray(V, dtype=float)
    center = float(V.mean())
    scale = math.sqrt(float(np.mean((V - center) ** 2)))
    if not math.isfinite(scale) or scale <= 0:
        raise ValueError("The index has zero variance.")
    u = (V - center) / scale
    if kappa is None:
        kappa = _select_kappa(Y, L, u, spec, gcv_gamma)["kappa"]
    fit = _profile_core(Y, L, u, spec, kappa)
    nl = L.shape[1]
    G = fit["D"].T @ fit["D"]
    edf = float(np.trace(_chol_solve(fit["chol"], G)))
    return {"coef": fit["coef"], "coef_linear": fit["coef"][:nl], "a": fit["a"],
            "bbar": fit["bbar"], "center": center, "scale": scale, "kappa": kappa,
            "edf": edf, "residuals": fit["resid"],
            "link": fit["D"][:, nl:] @ fit["a"],
            "link_deriv": (_link_basis(u, spec, 1) @ fit["a"]) / scale,
            "loss": fit["value"], "D": fit["D"], "chol": fit["chol"]}


def _profile_criterion(theta, pd, spec, kappa, gradient=True, details=False):
    """Q_n(theta) and its gradient on a candidate support."""
    theta = np.asarray(theta, dtype=float)
    V = pd["Mc"] @ theta
    sdv = math.sqrt(float(np.mean(V ** 2)))
    if not math.isfinite(sdv) or sdv <= 0:
        raise ValueError("The index has zero variance.")
    u = V / sdv
    fit = _profile_core(pd["Y"], pd["L"], u, spec, kappa)
    out = {"value": fit["value"]}
    if gradient or details:
        gp = _link_basis(u, spec, 1) @ fit["a"]
        w = fit["resid"] * gp
        SMt = pd["SM"] @ theta
        out["gradient"] = -(2.0 / (pd["N"] * sdv)) * (pd["Mc"].T @ w - np.sum(w * u) * SMt / sdv)
        if details:
            out.update(resid=fit["resid"], link_deriv_u=gp, u=u, sdv=sdv, SMtheta=SMt)
    return out


# ===========================================================================
# 4. Stage 1: training-fold sparse index estimation
# ===========================================================================

class _ActiveChol:
    """Cholesky factor of G[A, A] for an active set A that mostly grows.

    Additions are rank-one updates (O(k^2)); removals refactor.
    """

    def __init__(self, G):
        self.G = G
        self.order = []
        self.L = np.zeros(G.shape)

    def refactor(self, order):
        self.order = [int(j) for j in order]
        k = len(self.order)
        if k:
            self.L[:k, :k] = np.linalg.cholesky(self.G[np.ix_(self.order, self.order)])

    def keep(self, mask):
        """Drop the active variables where ``mask`` is False."""
        mask = np.asarray(mask, dtype=bool)
        if mask.all():
            return
        r = int(np.argmin(mask))                 # first position removed
        tail = [j for j, m in zip(self.order[r:], mask[r:]) if m]
        if len(tail) > 8:
            self.refactor([j for j, m in zip(self.order, mask) if m])
            return
        self.order = self.order[:r]              # the leading block stays valid
        for j in tail:
            self.add(j)

    def add(self, j):
        k = len(self.order)
        g = self.G[j, j]
        if k:
            w, info = dtrtrs(self.L[:k, :k], self.G[self.order, j], lower=1)
            if info != 0:
                raise LinAlgError("singular active set")
            d2 = g - float(w @ w)
            self.L[k, :k] = w
        else:
            d2 = g
        if not d2 > 1e-12 * max(g, 1e-300):
            raise LinAlgError("singular active set")
        self.L[k, k] = math.sqrt(d2)
        self.order.append(int(j))

    def solve(self, rhs):
        k = len(self.order)
        Lk = np.asfortranarray(self.L[:k, :k])
        z, info = dtrtrs(Lk, rhs, lower=1)
        if info == 0:
            z, info = dtrtrs(Lk, z, lower=1, trans=1)
        if info != 0:
            raise LinAlgError("singular active set")
        return z


def _lasso_qp(G, c, pen, b0, st=None):
    """Exact minimiser of b'Gb/2 - c'b + sum_j pen_j |b_j| (pen_j = 0: unpenalised).

    Active-set method (Lawson-Hanson style) from a feasible warm start: solve
    the equality-constrained problem on the active set with fixed signs, step
    back to the first sign change, add the largest KKT violator. ``st`` carries
    the Cholesky factor of the active block from one call to the next.
    """
    p = c.size
    free = pen <= 0
    b = np.array(b0, dtype=float)
    act = free | (b != 0)
    s = np.sign(b)
    if st is None:
        st = _ActiveChol(G)
    if set(st.order) != set(np.nonzero(act)[0].tolist()):
        st.refactor(np.nonzero(act)[0])
    scale = max(float(np.max(np.abs(c))) if p else 0.0, float(np.max(pen)) if p else 0.0, 1e-300)
    tol = 1e-12 * scale
    last_added = -1
    for _ in range(50 * p + 100):
        while True:
            idx = np.array(st.order, dtype=int)
            if idx.size == 0:
                b[:] = 0.0
                break
            rhs = c[idx] - np.where(free[idx], 0.0, pen[idx] * s[idx])
            z = st.solve(rhs)
            pmask = ~free[idx]
            bad = pmask & (z * s[idx] <= 0)
            if not bad.any():
                b[:] = 0.0
                b[idx] = z
                break
            cur = b[idx]
            ratio = cur[bad] / (cur[bad] - z[bad])
            alpha = float(np.min(ratio))
            newb = cur + alpha * (z - cur)
            hit = np.zeros(idx.size, dtype=bool)
            hit[np.nonzero(bad)[0][ratio <= alpha]] = True
            newb[hit] = 0.0
            b[:] = 0.0
            b[idx] = newb
            act[idx[hit]] = False
            s[idx[hit]] = 0.0
            st.keep(~hit)
            if alpha <= 0 and hit[idx == last_added].any():
                return b                      # a violator that cannot enter: at working precision
        last_added = -1
        grad = c - G @ b
        excess = np.where(act | free, -np.inf, np.abs(grad) - pen)
        j = int(np.argmax(excess))
        if not excess[j] > tol:
            return b
        act[j] = True
        s[j] = np.sign(grad[j])
        st.add(j)
        last_added = j
    return b


def _lasso_prox(G, c, pen, b0, maxit=20000):
    """Fallback when an active Gram block is singular: accelerated proximal gradient."""
    Lc = float(np.max(np.linalg.eigvalsh((G + G.T) / 2)))
    Lc = max(Lc, 1e-300)
    b = np.array(b0, dtype=float)
    yv = b.copy()
    tk = 1.0
    for _ in range(maxit):
        g = G @ yv - c
        bn = yv - g / Lc
        bn = np.sign(bn) * np.maximum(np.abs(bn) - pen / Lc, 0.0)
        tn = (1 + math.sqrt(1 + 4 * tk * tk)) / 2
        yv = bn + ((tk - 1) / tn) * (bn - b)
        if np.max(np.abs(bn - b)) < 1e-13 * max(1.0, float(np.max(np.abs(bn)))):
            return bn
        b, tk = bn, tn
    return b


def _glmnet_path(x, y, pf, intercept, lambdas=None, nlambda=100):
    """Gaussian lasso path as ``glmnet(standardize = FALSE)`` defines it.

    Same objective ``RSS / (2n) + lambda sum_j vp_j |b_j|`` with the penalty
    factors rescaled to sum to the number of variables, the same lambda
    sequence (``lambda.min.ratio`` 1e-4, or 1e-2 when n < p) and the same early
    stop of a computed path (at least 5 values; deviance-ratio change below
    1e-5 or ratio above 0.999). Each solution is exact rather than iterated
    to glmnet's tolerance.
    """
    n, nv = x.shape
    vp = np.asarray(pf, dtype=float)
    vp = vp * nv / vp.sum()
    free = vp <= 0
    xm = x.mean(axis=0) if intercept else np.zeros(nv)
    ym = float(y.mean()) if intercept else 0.0
    xc = x - xm
    yc = y - ym
    G = xc.T @ xc / n
    c = xc.T @ yc / n
    tss = float(np.sum(yc ** 2))
    user = lambdas is not None
    if not user:
        if free.any():
            bf = np.linalg.lstsq(xc[:, free], yc, rcond=None)[0]
            r = yc - xc[:, free] @ bf
        else:
            r = yc
        g = np.abs(xc.T @ r) / n
        ys = math.sqrt(tss / n)
        lam_max = float(np.max(g[~free] / vp[~free])) / ys
        flmin = 1e-2 if n < nv else 1e-4
        alf = flmin ** (1.0 / (nlambda - 1))
        lam = np.empty(nlambda)
        alm = alf * lam_max
        lam[1] = alm * ys
        for m in range(2, nlambda):
            alm = alm * alf
            lam[m] = alm * ys
        lam[0] = math.exp(2 * math.log(lam[1]) - math.log(lam[2]))
    else:
        lam = np.asarray(lambdas, dtype=float)
    beta = np.zeros((nv, lam.size))
    b = np.zeros(nv)
    st = _ActiveChol(G)
    rsq_prev = 0.0
    nout = lam.size
    for m in range(lam.size):
        if m == 0 and not user:
            b = np.zeros(nv)
            if free.any():
                b[free] = np.linalg.lstsq(xc[:, free], yc, rcond=None)[0]
        else:
            try:
                b = _lasso_qp(G, c, lam[m] * vp, b, st)
            except LinAlgError:
                b = _lasso_prox(G, c, lam[m] * vp, b)
                st = _ActiveChol(G)
        beta[:, m] = b
        if not user:
            rsq = 1.0 - float(np.sum((yc - xc @ b) ** 2)) / tss
            if m + 1 >= min(5, lam.size) and (rsq - rsq_prev < 1e-5 * rsq or rsq > 0.999):
                nout = m + 1
                break
            rsq_prev = rsq
    lam = lam[:nout]
    beta = beta[:, :nout]
    return lam, beta, ym - xm @ beta


def _lambda_interp(lam, s):
    """glmnet's ``lambda.interp``: left/right path columns and weights for each s."""
    k = lam.size
    if k == 1:
        z = np.zeros(s.size, dtype=int)
        return z, z, np.ones(s.size)
    sfrac = (lam[0] - s) / (lam[0] - lam[-1])
    ln = (lam[0] - lam) / (lam[0] - lam[-1])
    sfrac = np.clip(sfrac, ln.min(), ln.max())
    coord = np.interp(sfrac, ln, np.arange(1, k + 1, dtype=float))
    left = np.floor(coord).astype(int) - 1
    right = np.ceil(coord).astype(int) - 1
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = (sfrac - ln[right]) / (ln[left] - ln[right])
    frac[left == right] = 1.0
    frac[np.abs(ln[left] - ln[right]) < _DBL_EPS] = 1.0
    return left, right, frac


def _cv_glmnet_min(x, y, foldid, pf, intercept):
    """Coefficients (no intercept) at ``lambda.min`` of ``cv.glmnet(..., foldid = foldid)``.

    As glmnet does it: every fold is fitted on its OWN lambda sequence, and its
    coefficients are linearly interpolated onto the full-data sequence before
    the held-out fold is predicted.
    """
    lam, beta, _ = _glmnet_path(x, y, pf, intercept)
    sse = np.zeros(lam.size)
    wsum = 0.0
    for f in range(int(foldid.max()) + 1):
        te = foldid == f
        if not te.any():
            continue
        lf, bf, af = _glmnet_path(x[~te], y[~te], pf, intercept)
        left, right, frac = _lambda_interp(lf, lam)
        bs = bf[:, left] * frac + bf[:, right] * (1 - frac)
        a_s = af[left] * frac + af[right] * (1 - frac)
        pred = a_s + x[te] @ bs
        mse = np.mean((y[te][:, None] - pred) ** 2, axis=0)
        sse += te.sum() * mse
        wsum += te.sum()
    cvm = sse / wsum
    idx = np.nonzero(cvm <= np.min(cvm))[0]
    best = idx[np.argmax(lam[idx])]
    return beta[:, best]


def _wla_screen(Y, X, M, Z, spec, control, rng, verbose=False):
    """Step 1a: working-lasso screening and initialisation."""
    N, p = M.shape
    q = Z.shape[1]
    L = np.column_stack([np.ones(N), X, Z])
    foldid = _fold_labels(rng, control["screen_nfolds"], N)
    pf = np.concatenate([[0.0], np.ones(p), np.zeros(q)])
    bM = _cv_glmnet_min(np.column_stack([X, M, Z]), Y, foldid, pf, intercept=True)[1:1 + p]
    linear_active = np.nonzero(bM != 0)[0]
    if linear_active.size == 0:
        qL = _LinpackQR(L)
        rM = qL.resid(M)
        ss = np.sqrt(np.sum(rM ** 2, axis=0))
        bM = (rM.T @ qL.resid(Y)) / np.where(ss > 0, ss, 1.0)
        top = np.argsort(-np.abs(bM), kind="stable")[:min(p, int(math.ceil(math.sqrt(N))))]
        keep = np.zeros(p, dtype=bool)
        keep[top] = True
        bM[~keep] = 0.0
    if not np.any(bM != 0):
        raise ValueError("Screening found no mediator associated with the outcome.")
    theta = _normalize_theta(bM)
    converged = False
    iterations = 0
    for it in range(1, control["screen_max_iter"] + 1):
        V = M @ theta
        pf_t = _profile_fit(Y, L, V, spec, kappa=control["kappa"], gcv_gamma=control["gcv_gamma"])
        if np.max(np.abs(pf_t["link_deriv"])) < 1e-8:
            break
        r_p = Y - L @ pf_t["coef_linear"]
        y_w = r_p - pf_t["link"] + pf_t["link_deriv"] * V
        W = M * pf_t["link_deriv"][:, None]
        th = _cv_glmnet_min(W, y_w, foldid, np.ones(p), intercept=False)
        iterations = it
        if not np.any(th != 0):
            break
        theta_new = _normalize_theta(th)
        change = math.sqrt(float(np.sum((theta_new - theta) ** 2)))
        theta = theta_new
        if change < control["screen_tol"]:
            converged = True
            break
    return {"theta": theta, "screened": np.nonzero(theta != 0)[0],
            "linear_active": linear_active, "iterations": iterations, "converged": converged}


def _scad_profile_refit(pd, spec, kappa, mu, start, a=3.7, max_iter=500, tol=1e-7):
    """Step 1b: SCAD-penalised constrained profile refit on a candidate support."""
    start = np.asarray(start, dtype=float)
    s = start.size

    def crit(th):
        return _profile_criterion(th, pd, spec, kappa)

    def pen(th):
        return float(np.sum(_scad_penalty(th, mu, a)))

    if s == 1:
        one = np.array([1.0])
        cur = crit(one)
        return {"theta": one, "objective": cur["value"] + pen(one), "loss": cur["value"],
                "kkt_active": 0.0, "kkt_inactive": 0.0, "iterations": 0, "converged": True}

    def kkt(th, g):
        nz = th != 0
        pd1 = _scad_derivative(th, mu, a) * np.sign(th)
        nu = float(np.sum(th[nz] * (g[nz] + pd1[nz])))
        active = float(np.max(np.abs(g[nz] + pd1[nz] - nu * th[nz])))
        inactive = 0.0 if nz.all() else float(np.max(np.maximum(np.abs(g[~nz]) - mu, 0.0)))
        return active, inactive

    st = {"theta": start / math.sqrt(float(np.sum(start ** 2))), "iterations": 0}
    st["cur"] = crit(st["theta"])
    st["F"] = st["cur"]["value"] + pen(st["theta"])

    def proximal_gradient():
        step = 1.0
        prev = None
        for _ in range(max_iter):
            theta = st["theta"]
            j0 = int(np.argmax(np.abs(theta)))
            if theta[j0] < 0:
                st["theta"] = theta = -theta
                st["cur"] = dict(st["cur"], gradient=-st["cur"]["gradient"])
                prev = None
            anc = theta[j0]
            u = np.delete(theta, j0)
            grad = st["cur"]["gradient"]
            gs = np.delete(grad, j0) - (u / anc) * (grad[j0] + float(_scad_derivative(anc, mu, a)))
            if prev is not None and prev["j0"] == j0:
                du = u - prev["u"]
                den = float(np.sum(du * (gs - prev["gs"])))
                if den > 0:
                    step = min(max(float(np.sum(du ** 2)) / den, 1e-8), 1e4)
            accepted = False
            while True:
                u_new = _scad_prox(u - step * gs, step, mu, a)
                ss = float(np.sum(u_new ** 2))
                if ss < 1 - 1e-12:
                    th_new = np.empty(s)
                    th_new[np.arange(s) != j0] = u_new
                    th_new[j0] = math.sqrt(1 - ss)
                    new = crit(th_new)
                    F_new = new["value"] + pen(th_new)
                    if F_new <= st["F"] - 1e-4 * float(np.sum((u_new - u) ** 2)) / (2 * step):
                        accepted = True
                        break
                step = step / 2
                if step < 1e-14:
                    break
            st["iterations"] += 1
            if not accepted:
                return
            mapping = math.sqrt(float(np.sum((u_new - u) ** 2))) / step
            prev = {"j0": j0, "u": u, "gs": gs}
            st["theta"], st["cur"], st["F"] = th_new, new, F_new
            if mapping < tol:
                return
            step = min(2 * step, 1e4)

    def polish():
        theta = st["theta"]
        A = np.nonzero(theta != 0)[0]
        if A.size < 2:
            return
        j0 = int(A[np.argmax(np.abs(theta[A]))])
        th0 = -theta if theta[j0] < 0 else theta
        free = A[A != j0]
        sg = np.sign(th0[free])
        cache = {}

        def at(v):
            key = v.tobytes()
            if key in cache:
                return cache[key]
            ss = float(np.sum(v ** 2))
            out = None
            if np.all(np.isfinite(v)) and ss < 1 - 1e-12:
                th = np.zeros(s)
                th[free] = v
                th[j0] = math.sqrt(1 - ss)
                cv = crit(th)
                out = {"theta": th, "cv": cv, "F": cv["value"] + pen(th),
                       "gradient": (cv["gradient"][free]
                                    - (v / th[j0]) * (cv["gradient"][j0]
                                                      + float(_scad_derivative(th[j0], mu, a)))
                                    + _scad_derivative(v, mu, a) * np.sign(v))}
            cache.clear()
            cache[key] = out
            return out

        def fn(v):
            e = at(np.asarray(v, dtype=float))
            return 1e10 if e is None else e["F"]

        def gr(v):
            e = at(np.asarray(v, dtype=float))
            return np.zeros(len(v)) if e is None else e["gradient"]

        try:
            par, _ = _vmmin(fn, gr, th0[free].copy(), maxit=200, reltol=1e-15)
        except (ValueError, LinAlgError, FloatingPointError):
            return
        e = at(np.asarray(par, dtype=float))
        if (e is not None and e["F"] <= st["F"] + 1e-13 and np.all(np.sign(par) == sg)
                and np.min(np.abs(par)) > 1e-10):
            st["theta"], st["cur"], st["F"] = e["theta"], e["cv"], e["F"]

    k = (math.inf, math.inf)
    for _ in range(10):
        proximal_gradient()
        polish()
        k = kkt(st["theta"], st["cur"]["gradient"])
        if max(k) <= 10 * tol:
            break
    return {"theta": st["theta"], "objective": st["F"], "loss": st["cur"]["value"],
            "kkt_active": k[0], "kkt_inactive": k[1], "iterations": st["iterations"],
            "converged": max(k) <= 100 * tol}


def _householder_complement(v):
    """Columns 2..s of R's ``qr.Q(qr(matrix(v, ncol = 1)), complete = TRUE)``."""
    v = np.asarray(v, dtype=float)
    nrm = math.sqrt(float(v @ v))
    if v[0] != 0:
        nrm = math.copysign(nrm, v[0])
    u = v / nrm
    u[0] += 1.0
    Q = np.eye(v.size) - np.outer(u, u) / u[0]
    return Q[:, 1:]


def _profile_score_nuisance(fit, theta_A, M_A):
    """Training-fold profile-score projection, tangent Hessian and Omega."""
    s = theta_A.size
    if s < 2:
        return None
    N = M_A.shape[0]
    U = _householder_complement(theta_A)
    m_center = M_A.mean(axis=0)
    Mc = M_A - m_center
    Vc = Mc @ theta_A
    slope_V = (Mc.T @ Vc) / float(np.sum(Vc ** 2))
    Tm = ((Mc - np.outer(Vc, slope_V)) @ U) * fit["link_deriv"][:, None]
    Gamma = _chol_solve(fit["chol"], fit["D"].T @ Tm)
    Dhat = Tm - fit["D"] @ Gamma
    return {"U": U, "m_center": m_center, "slope_V": slope_V, "Gamma": Gamma,
            "H": 2 * (Dhat.T @ Dhat) / N,
            "Omega": 4 * ((Dhat * fit["residuals"][:, None]).T @ (Dhat * fit["residuals"][:, None])) / N}


def _estimate_index(Y, X, M, Z, oracle_set, fixed_theta, control, rng, verbose=False):
    """Full Stage 1 on one (training) sample."""
    N, p = M.shape
    q = Z.shape[1]
    if (p < 1 or N < 10 or X.size != N or Z.shape[0] != N or not np.all(np.isfinite(Y))
            or not np.all(np.isfinite(X)) or not np.all(np.isfinite(M))
            or not np.all(np.isfinite(Z))):
        raise ValueError("Index-estimation inputs must be finite with matching rows.")
    L = np.column_stack([np.ones(N), X, Z])
    if _LinpackQR(L).rank < L.shape[1]:
        raise ValueError("The outcome design (1, X, Z) is rank deficient in this training sample.")
    y_scale = float(np.std(Y, ddof=1))
    if not math.isfinite(y_scale) or y_scale <= 0:
        raise ValueError("The outcome has zero variance.")
    n_knots = control["n_knots"]
    if n_knots is None:
        n_knots = min(max(int(math.ceil(3 * N ** (1 / 5))), 6), 30)
    spec = _link_spline_spec(n_knots, control["knot_boundary"])

    screened = None
    lasso_active = None
    diag = {"n_screened": np.nan, "mu": np.nan, "tau": np.nan, "y_factor": 1.0,
            "objective": np.nan, "kkt_active": np.nan, "kkt_inactive": np.nan,
            "n_penalized": np.nan, "opt_converged": None, "opt_iterations": np.nan,
            "start_objectives": np.nan, "start_distance": np.nan,
            "screen_iterations": np.nan, "screen_converged": None,
            "certificate_ratio": np.nan}

    if fixed_theta is not None:
        fixed_theta = np.asarray(fixed_theta, dtype=float).ravel()
        if fixed_theta.size != p or not np.all(np.isfinite(fixed_theta)) or not np.any(fixed_theta != 0):
            raise ValueError("fixed_theta must be a finite nonzero vector of length ncol(M).")
        theta = _normalize_theta(fixed_theta)
        kappa = control["kappa"]
    else:
        Ys = (Y - Y.mean()) / y_scale
        m_center = M.mean(axis=0)
        Ms = M - m_center
        m_scale = np.ones(p)
        if control["standardize"]:
            m_scale = np.sqrt(np.sum(Ms ** 2, axis=0) / (N - 1))
            m_scale[~np.isfinite(m_scale) | (m_scale <= 0)] = 1.0
            Ms = Ms / m_scale
        start_wla = None
        if oracle_set is not None:
            screened = np.unique(np.asarray(oracle_set, dtype=int))
            if screened.size == 0 or screened.min() < 0 or screened.max() >= p:
                raise ValueError("oracle_set must index columns of M (0-based).")
            lasso_active = screened
        else:
            screen = _wla_screen(Ys, X, Ms, Z, spec, control, rng, verbose)
            screened = screen["screened"]
            lasso_active = screened
            screen_max = control["screen_max"]
            if screen_max is None:
                screen_max = math.floor(N / math.log(N))
            screen_max = max(1, min(int(screen_max), p))
            if screened.size > screen_max:
                keep = np.argsort(-np.abs(screen["theta"][screened]), kind="stable")[:screen_max]
                screened = np.sort(screened[keep])
            start_wla = screen["theta"][screened]
            diag["screen_iterations"] = screen["iterations"]
            diag["screen_converged"] = screen["converged"]
        s = screened.size
        diag["n_screened"] = s

        Mc = Ms[:, screened]
        pd = {"Y": Ys, "L": L, "Mc": Mc, "SM": Mc.T @ Mc / N, "N": N}
        if np.any(np.diag(pd["SM"]) <= 0):
            raise ValueError("A candidate mediator is constant in this training sample.")

        if s == 1:
            theta_s = np.array([1.0])
            kappa = control["kappa"]
            if kappa is None:
                kappa = _select_kappa(Ys, L, Mc[:, 0] / math.sqrt(pd["SM"][0, 0]), spec,
                                      control["gcv_gamma"])["kappa"]
            diag.update(mu=0.0, n_penalized=0, kkt_active=0.0, kkt_inactive=0.0,
                        opt_converged=True, opt_iterations=0)
        else:
            starts = []
            if "wla" in control["starts"] and start_wla is not None:
                starts.append(("wla", start_wla))
            if "linear" in control["starts"] or not starts:
                b = _lm_fit_coef(np.column_stack([L, Mc]), Ys)[L.shape[1]:]
                if np.any(b != 0):
                    starts.append(("linear", b))
            if not starts:
                starts.append(("equal", np.ones(s)))
            starts = [(nm, b / math.sqrt(float(np.sum(b ** 2)))) for nm, b in starts]

            ref = starts[0][1]

            def index_u(th):
                V = Mc @ th
                return V / math.sqrt(float(np.mean(V ** 2)))

            kappa = control["kappa"]
            if kappa is None:
                kappa = _select_kappa(Ys, L, index_u(ref), spec, control["gcv_gamma"])["kappa"]
            det = _profile_criterion(ref, pd, spec, kappa, details=True)
            dm = (Mc - np.outer(det["u"], det["SMtheta"] / det["sdv"])) * \
                (det["link_deriv_u"] / det["sdv"])[:, None]
            curvature = 2 * float(np.mean(np.mean(dm ** 2, axis=0)))
            if control["scad_scale"] == "curvature" and math.isfinite(curvature) and curvature > 1e-10:
                pd["Y"] = pd["Y"] / math.sqrt(curvature)
                diag["y_factor"] = math.sqrt(curvature)
            mu = control["mu"]
            if mu is None:
                tau = 1.0
                if control["mu_scale"] == "score":
                    det = _profile_criterion(ref, pd, spec, kappa, details=True)
                    sc = (Mc - np.outer(det["u"], det["SMtheta"] / det["sdv"])) * \
                        (-2 * det["resid"] * det["link_deriv_u"] / det["sdv"])[:, None]
                    tau = math.sqrt(float(np.mean(np.mean(sc ** 2, axis=0) - np.mean(sc, axis=0) ** 2)))
                mu = control["mu_factor"] * tau * math.sqrt(math.log(s + 1) / N)
                diag["tau"] = tau
            diag["mu"] = mu

            def refit(start, kap):
                return _scad_profile_refit(pd, spec, kap, mu, start, a=control["scad_a"],
                                           max_iter=control["opt_max_iter"], tol=control["opt_tol"])

            sols = [refit(b, kappa) for _, b in starts]
            objs = np.array([z["objective"] for z in sols])
            best = sols[int(np.argmin(objs))]
            diag["start_objectives"] = objs
            diag["start_distance"] = max(
                min(math.sqrt(float(np.sum((z["theta"] - best["theta"]) ** 2))),
                    math.sqrt(float(np.sum((z["theta"] + best["theta"]) ** 2)))) for z in sols)

            if control["kappa"] is None and control["outer_rounds"] > 1:
                for _ in range(control["outer_rounds"] - 1):
                    kappa_new = _select_kappa(pd["Y"], L, index_u(best["theta"]), spec,
                                              control["gcv_gamma"])["kappa"]
                    if abs(math.log(kappa_new / kappa)) < 0.05:
                        break
                    kappa = kappa_new
                    best = refit(best["theta"], kappa)
            theta_s = best["theta"]
            diag.update(objective=best["objective"], kkt_active=best["kkt_active"],
                        kkt_inactive=best["kkt_inactive"], opt_converged=best["converged"],
                        opt_iterations=best["iterations"],
                        n_penalized=int(np.sum((theta_s != 0) & (np.abs(theta_s) <= control["scad_a"] * mu))))
            if s < p and mu > 0:
                det = _profile_criterion(theta_s, pd, spec, kappa, details=True)
                w = det["resid"] * det["link_deriv_u"]
                out_idx = np.setdiff1d(np.arange(p), screened)
                Mo = Ms[:, out_idx]
                cov_out = (Mo.T @ (det["u"] * det["sdv"])) / N
                g_out = -(2 / (N * det["sdv"])) * (Mo.T @ w - np.sum(w * det["u"]) * cov_out / det["sdv"])
                diag["certificate_ratio"] = float(np.max(np.abs(g_out))) / mu

        theta = np.zeros(p)
        theta[screened] = theta_s / m_scale[screened]
        theta = _normalize_theta(theta)

    active = np.nonzero(theta != 0)[0]
    M_A = M[:, active]
    V = M_A @ theta[active]
    fit = _profile_fit(Y, L, V, spec, kappa=kappa, gcv_gamma=control["gcv_gamma"])
    link = {"spec": spec, "a": fit["a"], "bbar": fit["bbar"], "center": fit["center"],
            "scale": fit["scale"], "kappa": fit["kappa"], "edf": fit["edf"] - L.shape[1]}
    ps = _profile_score_nuisance(fit, theta[active], M_A)
    theta_se = np.zeros(p)
    h_eigen = (np.nan, np.nan)
    if ps is not None:
        ev = np.linalg.eigvalsh(ps["H"])
        h_eigen = (float(ev.min()), float(ev.max()))
        try:
            Hinv = np.linalg.inv(ps["H"])
            theta_se[active] = np.sqrt(np.maximum(np.diag(ps["U"] @ Hinv @ ps["Omega"] @ Hinv @ ps["U"].T), 0) / N)
        except LinAlgError:
            theta_se[active] = np.nan
    diag.update(n_active=int(active.size), kappa=fit["kappa"], link_edf=fit["edf"] - L.shape[1],
                H_min_eigen=h_eigen[0], H_max_eigen=h_eigen[1])
    return {"_class": "sime_index", "theta": theta, "active_set": active,
            "screened_set": active if screened is None else screened,
            "lasso_active": active if lasso_active is None else lasso_active,
            "coef": fit["coef"], "gamma0": float(fit["coef"][0]), "gamma": float(fit["coef"][1]),
            "delta": fit["coef"][2:2 + q], "link": link, "residuals": fit["residuals"],
            "loss": fit["loss"], "index_range": (float(V.min()), float(V.max())),
            "profile_score": ps, "theta_se": theta_se, "n": N,
            "fixed": fixed_theta is not None, "oracle": oracle_set is not None,
            "diagnostics": diag}


def _profile_score_eval(idx, Y, X, M, Z):
    """Held-out profile tangent score s_T(O) = -2 eta D(O)."""
    ps = idx["profile_score"]
    link = idx["link"]
    A = idx["active_set"]
    M_A = M[:, A]
    V = M_A @ idx["theta"][A]
    u = (V - link["center"]) / link["scale"]
    D = np.column_stack([np.ones(V.size), X, Z, _link_basis(u, link["spec"]) - link["bbar"]])
    eta = Y - D @ idx["coef"]
    fp = (_link_basis(u, link["spec"], 1) @ link["a"]) / link["scale"]
    M_res = (M_A - ps["m_center"]) - np.outer(V - link["center"], ps["slope_V"])
    Dhat = (M_res @ ps["U"]) * fp[:, None] - D @ ps["Gamma"]
    return -2 * eta[:, None] * Dhat


def _signature(Y, X, M, Z):
    return np.array([Y.size, M.shape[1], Z.shape[1], Y.sum(), X.sum(), M.sum(), Z.sum()],
                    dtype=float)


def _sime_index_folds(Y, X, M, Z, K, folds, oracle_set, fixed_theta, descriptive_fit,
                      control, rng, verbose):
    n = Y.size
    if folds is None:
        if not isinstance(K, (int, np.integer)) or K < 2 or K > n:
            raise ValueError("K must be between 2 and n.")
        folds = _fold_labels(rng, K, n)
    else:
        folds = np.asarray(folds, dtype=int).ravel()
        K = int(folds.max()) + 1
        if folds.size != n or K < 2 or not np.array_equal(np.unique(folds), np.arange(K)):
            raise ValueError("folds must label every observation with a fold in 0..K-1, all nonempty.")
    fits = []
    for k in range(K):
        if verbose:
            print("=== Stage 1: training complement of fold %d/%d ===" % (k + 1, K))
        tr = folds != k
        try:
            fits.append(_estimate_index(Y[tr], X[tr], M[tr], Z[tr], oracle_set, fixed_theta,
                                        control, rng, verbose))
        except ValueError as err:
            raise ValueError("Stage 1, fold %d: %s" % (k, err))
    descriptive = None
    if descriptive_fit:
        descriptive = _estimate_index(Y, X, M, Z, oracle_set, fixed_theta, control, rng, verbose)
    return {"_class": "sime_index_folds", "folds": folds, "fits": fits,
            "descriptive": descriptive, "oracle_set": oracle_set, "fixed_theta": fixed_theta,
            "control": control, "signature": _signature(Y, X, M, Z)}


def _as_data(Y, X, M, Z):
    Y = np.asarray(Y, dtype=float).ravel()
    X = np.asarray(X, dtype=float).ravel()
    M = np.asarray(M, dtype=float)
    if M.ndim == 1:
        M = M[:, None]
    if Z is None:
        Z = np.empty((Y.size, 0))
    Z = np.asarray(Z, dtype=float)
    if Z.ndim == 1:
        Z = Z[:, None]
    return Y, X, M, Z


def sime_index_folds(Y, X, M, Z, K=5, folds=None, oracle_set=None, fixed_theta=None,
                     descriptive_fit=True, control=None, verbose=False, seed=100):
    """Stage 1 inside every training complement of a K-fold partition.

    The result can be passed to :func:`sime` through ``index_fits`` to pair
    several variants on the same folds and indices without refitting Stage 1.
    ``folds``: optional 0-based fold labels. ``seed``: int, ``RandomState``,
    or an object with ``fold_labels(k, n)``.
    """
    Y, X, M, Z = _as_data(Y, X, M, Z)
    if control is None:
        control = sime_control()
    return _sime_index_folds(Y, X, M, Z, K, folds, oracle_set, fixed_theta, descriptive_fit,
                             control, _as_rng(seed), verbose)


# ===========================================================================
# 5. Prediction link and exact Gaussian integration
# ===========================================================================

def _make_link_grid(link, lower, upper, n_grid):
    t = _r_seq(lower, upper, n_grid)
    f2 = float(np.max(np.abs(_link_basis(link["spec"]["knots"], link["spec"], 2) @ link["a"]))) / \
        link["scale"] ** 2
    return {"t": t, "y": _link_predict(link, t), "interp_bound": (t[1] - t[0]) ** 2 * f2 / 8}


def _link_deployed(grid, v):
    return np.interp(np.asarray(v, dtype=float), grid["t"], grid["y"])


def _gaussian_link_integral(grid, mean, sd, slope=False):
    """E f(V), or E f'(V), for V ~ N(mean, sd^2) and the piecewise-linear link."""
    if not math.isfinite(sd) or sd <= 0:
        raise ValueError("The index standard deviation must be positive.")
    t = grid["t"]
    y = grid["y"]
    J = t.size
    sl = np.diff(y) / np.diff(t)
    ic = y[:-1] - sl * t[:-1]
    mean = np.asarray(mean, dtype=float)
    out = np.empty(mean.size)
    block = max(1, int(5e5 // J))
    for first in range(0, mean.size, block):
        mid = mean[first:first + block]
        z = (t[None, :] - mid[:, None]) / sd
        tail = ndtr(-np.abs(z))
        right = z > 0
        a_ = tail[:, :-1]
        b_ = tail[:, 1:]
        P = np.where(right[:, :-1], a_ - b_, np.where(right[:, 1:], 1 - a_ - b_, b_ - a_))
        if slope:
            out[first:first + block] = P @ sl
        else:
            dz = np.exp(-0.5 * z * z) * _INV_SQRT_2PI
            dphi = dz[:, :-1] - dz[:, 1:]
            out[first:first + block] = (
                y[0] * np.where(right[:, 0], 1 - tail[:, 0], tail[:, 0]) + P @ ic
                + mid * (P @ sl) + sd * (dphi @ sl)
                + y[-1] * np.where(right[:, -1], tail[:, -1], 1 - tail[:, -1]))
    return out


# ===========================================================================
# 6. Stage 2: nuisance estimation
# ===========================================================================

def _logit_linkinv(eta):
    tmp = np.where(eta < -30, _DBL_EPS, np.where(eta > 30, 1 / _DBL_EPS, np.exp(np.clip(eta, -30, 30))))
    return tmp / (1 + tmp)


def _logit_mu_eta(eta):
    ope = 1 + np.exp(np.clip(eta, -30, 30))
    return np.where((eta > 30) | (eta < -30), _DBL_EPS, np.exp(np.clip(eta, -30, 30)) / (ope * ope))


def _binomial_dev(y, mu):
    with np.errstate(divide="ignore", invalid="ignore"):
        a = np.where(y > 0, y * np.log(y / mu), 0.0)
        b = np.where(1 - y > 0, (1 - y) * np.log((1 - y) / (1 - mu)), 0.0)
    return 2 * (a + b)


def _glm_logistic(X, Z):
    """R's ``glm(X ~ Z, family = binomial())``: IRLS from the same start, same stop."""
    n = X.size
    D = np.column_stack([np.ones(n), Z])
    mustart = (X + 0.5) / 2.0
    eta = np.log(mustart / (1 - mustart))
    mu = _logit_linkinv(eta)
    devold = float(np.sum(_binomial_dev(X, mu)))
    coef = None
    for _ in range(25):
        mu_eta = _logit_mu_eta(eta)
        varmu = mu * (1 - mu)
        good = mu_eta != 0
        z = eta[good] + (X[good] - mu[good]) / mu_eta[good]
        w = np.sqrt(mu_eta[good] ** 2 / varmu[good])
        coef = _LinpackQR(D[good] * w[:, None], tol=1e-11).coef(z * w)
        coef[~np.isfinite(coef)] = 0.0
        eta = D @ coef
        mu = _logit_linkinv(eta)
        dev = float(np.sum(_binomial_dev(X, mu)))
        if abs(dev - devold) / (abs(dev) + 0.1) < 1e-8:
            break
        devold = dev
    return coef


def _estimate_index_mediator_model(theta_A, M_A, X, Z):
    """Index mean m_x(z) = a0 + ax x + z'b and the projected residual variance."""
    q = Z.shape[1]
    N = M_A.shape[0]
    design = np.column_stack([np.ones(N), X, Z])
    qd = _LinpackQR(design)
    if qd.rank < design.shape[1]:
        raise ValueError("The mediator regression design is rank deficient in this training sample.")
    residual_df = N - qd.rank
    if residual_df < 1:
        raise ValueError("No residual degrees of freedom for the index variance.")
    V = M_A @ theta_A
    co = qd.coef(V)
    e = qd.resid(V)
    sigma2_V = float(np.sum(e ** 2)) / residual_df
    if not math.isfinite(sigma2_V) or sigma2_V <= 0:
        raise ValueError("The projected residual variance must be positive.")
    return {"a0": float(co[0]), "ax": float(co[1]), "b": co[2:2 + q], "sigma2_V": sigma2_V,
            "alpha": qd.coef(M_A)[1, :],
            "Sigma_theta": (qd.resid(M_A).T @ e) / residual_df, "residual_df": residual_df}


_COV_OPTIONS = ("LW-shrinkage", "shrinkage", "diagonal", "sample", "identity")


def _mediator_covariance_settings(covariance, cov_lambda):
    if covariance not in _COV_OPTIONS:
        raise ValueError("covariance must be one of %s." % ", ".join(_COV_OPTIONS))
    if not np.isfinite(cov_lambda) or cov_lambda < 0 or cov_lambda > 1:
        raise ValueError("cov_lambda must be a single finite number between 0 and 1.")
    used = {"identity": np.nan, "diagonal": 1.0, "sample": 0.0, "shrinkage": float(cov_lambda),
            "LW-shrinkage": np.nan}[covariance]
    return {"covariance": covariance, "cov_lambda": used}


def _ledoit_wolf_covariance(E):
    """Ledoit-Wolf (2004) covariance for independent, mean-zero residual contrasts."""
    N, p = E.shape
    if N < 2 or p < 1 or not np.all(np.isfinite(E)):
        raise ValueError("LW-shrinkage requires at least two finite residual contrasts.")
    residual_scale = float(np.max(np.abs(E)))
    if residual_scale == 0:
        raise ValueError("LW-shrinkage requires positive residual variance.")
    E = E / residual_scale
    S = E.T @ E / N
    target = float(np.mean(np.diag(S)))
    d2 = float(np.sum((S - target * np.eye(p)) ** 2)) / p
    b2 = max(0.0, (float(np.sum(np.sum(E ** 2, axis=1) ** 2)) / N - float(np.sum(S ** 2))) / (N * p))
    weight = 1.0 if d2 == 0 else min(b2 / d2, 1.0)
    Sigma = (1 - weight) * S
    Sigma[np.diag_indices(p)] += weight * target
    Sigma = Sigma * residual_scale ** 2
    if not np.all(np.isfinite(Sigma)):
        raise ValueError("LW-shrinkage covariance is not finite.")
    return {"Sigma": Sigma, "cov_lambda": weight, "target_variance": target * residual_scale ** 2}


def _estimate_mediator_model(M, X, Z, covariance="LW-shrinkage", cov_lambda=0.1,
                             allow_singular=False):
    """Per-mediator OLS on (1, X, Z) with a common residual covariance."""
    settings = _mediator_covariance_settings(covariance, cov_lambda)
    n, p = M.shape
    q = Z.shape[1]
    design = np.column_stack([np.ones(n), X, Z])
    qr = _LinpackQR(design)
    if qr.rank < design.shape[1]:
        raise ValueError("The mediator regression design is rank deficient in this training sample.")
    co = qr.coef(M)
    residuals = M - design @ co
    alpha0, alpha, beta = co[0], co[1], co[2:2 + q]
    sigma2 = np.mean(residuals ** 2, axis=0)
    if not np.all(np.isfinite(sigma2)) or np.any(sigma2 <= 0):
        raise ValueError("Each mediator must have a positive finite residual variance.")
    residual_df = n - qr.rank
    cov_target_variance = np.nan
    eps_tol = _DBL_EPS * p
    if settings["covariance"] == "LW-shrinkage":
        if residual_df < 2:
            raise ValueError("LW-shrinkage requires at least two residual degrees of freedom.")
        contrasts = qr.qty(M)[qr.rank:n]
        lw = _ledoit_wolf_covariance(contrasts)
        Sigma = lw["Sigma"]
        settings["cov_lambda"] = lw["cov_lambda"]
        cov_target_variance = lw["target_variance"]
        eig = np.linalg.eigvalsh(Sigma)
        if eig.min() <= eps_tol * eig.max():
            raise ValueError("LW-shrinkage covariance is not numerically positive definite. Check "
                             "the residual data or use a positive fixed shrinkage weight.")
        chol_Sigma = cholesky(Sigma, lower=False)
    elif settings["covariance"] == "identity":
        Sigma = np.eye(p)
        chol_Sigma = np.eye(p)
        eig = np.ones(p)
    elif settings["cov_lambda"] == 1:
        Sigma = np.diag(sigma2)
        eig = sigma2.copy()
        chol_Sigma = np.diag(np.sqrt(sigma2))
    else:
        if settings["cov_lambda"] == 0 and p > n - qr.rank and not allow_singular:
            raise ValueError("The sample residual covariance is singular: too few residual degrees "
                             "of freedom. Use covariance='shrinkage' with cov_lambda > 0, or "
                             "covariance='diagonal'.")
        S = residuals.T @ residuals / n
        Sigma = (1 - settings["cov_lambda"]) * S
        Sigma[np.diag_indices(p)] = sigma2
        eig = np.linalg.eigvalsh(Sigma)
        eig_tol = eps_tol * eig.max()
        singular = eig.min() <= eig_tol
        if (not np.all(np.isfinite(eig)) or eig.min() < -eig_tol
                or (singular and not (allow_singular and settings["cov_lambda"] == 0))):
            raise ValueError("The residual covariance is not numerically positive definite. "
                             "Increase cov_lambda with covariance='shrinkage', or use "
                             "covariance='diagonal'.")
        chol_Sigma = None if singular else cholesky(Sigma, lower=False)
    cond = np.inf if eig.min() <= eps_tol * eig.max() else float(eig.max() / eig.min())
    return {"alpha0": alpha0, "alpha": alpha, "beta": beta, "sigma2": sigma2, "Sigma": Sigma,
            "chol_Sigma": chol_Sigma, "covariance": settings["covariance"],
            "cov_lambda": settings["cov_lambda"], "residual_df": residual_df,
            "cov_target_variance": cov_target_variance,
            "covariance_diagnostics": {"min_eigen": float(eig.min()), "max_eigen": float(eig.max()),
                                       "condition_number": cond}}


def _mediator_model_is_diagonal(med):
    return (med.get("Sigma") is None
            or (med["cov_lambda"] == 1 and med["covariance"] != "LW-shrinkage")
            or med["covariance"] == "diagonal")


def _mediator_index_variance(theta, med):
    if _mediator_model_is_diagonal(med):
        v = float(np.sum(theta ** 2 * med["sigma2"]))
    else:
        v = float(theta @ (med["Sigma"] @ theta))
    return max(v, 1e-20)


def _mediator_covariance_action(theta, med):
    if _mediator_model_is_diagonal(med):
        return theta * med["sigma2"]
    return med["Sigma"] @ theta


def _compute_density_ratio(M, Z, med, log=False):
    """Full mediator density ratio f(m | X=0, Z) / f(m | X=1, Z), Gaussian working law."""
    mu0 = med["alpha0"][None, :] + Z @ med["beta"]
    mu1 = mu0 + med["alpha"][None, :]
    if _mediator_model_is_diagonal(med):
        log_r = np.sum((-(M - mu0) ** 2 + (M - mu1) ** 2) / (2 * med["sigma2"][None, :]), axis=1)
    else:
        U = med["chol_Sigma"]
        if U is None:
            U = cholesky(med["Sigma"], lower=False)
        precision_alpha = solve_triangular(U, solve_triangular(U, med["alpha"], trans="T"))
        log_r = -((M - (mu0 + mu1) / 2) @ precision_alpha)
    return log_r if log else np.exp(log_r)


def _mediation_gradient(cbar, alpha, alpha_index, sigma2_V, Sigma_theta, U):
    G = -cbar * (alpha - (alpha_index / sigma2_V) * Sigma_theta)
    return U.T @ G


# ===========================================================================
# 7. Index term over broader tangent directions (inference = "broad")
# ===========================================================================

def _select_kappa_1se(Y, L, u, spec, gcv_gamma, nfolds, se_factor, rng, ngrid=12):
    N = Y.size
    gcv = _select_kappa(Y, L, u, spec, gcv_gamma)
    if gcv["lambda"] >= 1e6:
        return gcv["kappa"]
    grid = gcv["kappa"] * np.exp(_r_seq(0.0, math.log(1e6 / gcv["lambda"]), ngrid))
    inner = _fold_labels(rng, nfolds, N)
    B = _link_basis(u, spec)
    mse = np.full((nfolds, ngrid), np.nan)
    for v in range(nfolds):
        va = inner == v
        tr = ~va
        for j in range(ngrid):
            fit = _profile_core(Y[tr], L[tr], u[tr], spec, grid[j])
            D_va = np.hstack([L[va], B[va] - fit["bbar"]])
            mse[v, j] = np.mean((Y[va] - D_va @ fit["coef"]) ** 2)
    cv_mean = mse.mean(axis=0)
    cv_se = np.std(mse, axis=0, ddof=1) / math.sqrt(nfolds)
    best = int(np.argmin(cv_mean))
    ok = np.nonzero(cv_mean <= cv_mean[best] + se_factor * cv_se[best])[0]
    return float(grid[ok.max()])


def _relink_index(idx, Y, X, M, Z, gcv_gamma, nfolds, se_factor, rng):
    """Refit the link and the profile-score quantities at the fixed direction (1-SE rule)."""
    N = Y.size
    q = Z.shape[1]
    old = idx["link"]["spec"]
    spec = _link_spline_spec(old["knots"].size, float(np.max(old["knots"])))
    L = np.column_stack([np.ones(N), X, Z])
    A = idx["active_set"]
    M_A = M[:, A]
    V = M_A @ idx["theta"][A]
    u = (V - V.mean()) / math.sqrt(float(np.mean((V - V.mean()) ** 2)))
    kappa = _select_kappa_1se(Y, L, u, spec, gcv_gamma, nfolds, se_factor, rng)
    fit = _profile_fit(Y, L, V, spec, kappa=kappa)
    ps = _profile_score_nuisance(fit, idx["theta"][A], M_A)
    new = dict(idx)
    new.update(coef=fit["coef"], gamma0=float(fit["coef"][0]), gamma=float(fit["coef"][1]),
               delta=fit["coef"][2:2 + q],
               link={"spec": spec, "a": fit["a"], "bbar": fit["bbar"], "center": fit["center"],
                     "scale": fit["scale"], "kappa": fit["kappa"], "edf": fit["edf"] - L.shape[1]},
               residuals=fit["residuals"], loss=fit["loss"], profile_score=ps)
    theta_se = np.array(idx["theta_se"], dtype=float)
    h_eigen = (np.nan, np.nan)
    if ps is not None:
        ev = np.linalg.eigvalsh(ps["H"])
        h_eigen = (float(ev.min()), float(ev.max()))
        try:
            Hinv = np.linalg.inv(ps["H"])
            theta_se[A] = np.sqrt(np.maximum(np.diag(ps["U"] @ Hinv @ ps["Omega"] @ Hinv @ ps["U"].T), 0) / N)
        except LinAlgError:
            theta_se[A] = np.nan
    new["theta_se"] = theta_se
    new["diagnostics"] = dict(idx["diagnostics"], kappa=fit["kappa"],
                              link_edf=fit["edf"] - L.shape[1],
                              H_min_eigen=h_eigen[0], H_max_eigen=h_eigen[1])
    return new


def _profile_design(idx, Y, X, M, Z):
    link = idx["link"]
    A = idx["active_set"]
    V = M[:, A] @ idx["theta"][A]
    u = (V - link["center"]) / link["scale"]
    D = np.column_stack([np.ones(V.size), X, Z, _link_basis(u, link["spec"]) - link["bbar"]])
    return {"V": V, "D": D, "fp": (_link_basis(u, link["spec"], 1) @ link["a"]) / link["scale"],
            "eta": None if Y is None else Y - D @ idx["coef"]}


def _profile_design_chol(D, link):
    nb = link["spec"]["n_basis"]
    A = D.T @ D
    A[-nb:, -nb:] += D.shape[0] * link["kappa"] * link["spec"]["R"]
    return cholesky(A, lower=False)


def _tangent_score_statistics(idx, Y, X, M, Z):
    pd = _profile_design(idx, Y, X, M, Z)
    Mc = M - M.mean(axis=0)
    Vc = pd["V"] - idx["link"]["center"]
    Tm = (Mc - np.outer(Vc, (Mc.T @ Vc) / float(np.sum(Vc ** 2)))) * pd["fp"][:, None]
    U = _profile_design_chol(pd["D"], idx["link"])
    Dhat = Tm - pd["D"] @ _chol_solve(U, pd["D"].T @ Tm)
    w = Dhat * pd["eta"][:, None]
    den = np.sqrt(np.sum(w ** 2, axis=0))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, np.sum(w, axis=0) / den, 0.0)


def _broad_tangent_set(idx, Y, X, M, Z, broad="all", broad_max=None):
    p = M.shape[1]
    A = idx["active_set"]
    if not isinstance(broad, str):
        broad = np.asarray(broad, dtype=int)
        if broad.min() < 0 or broad.max() >= p:
            raise ValueError("broad must index columns of M (0-based).")
        st = list(A) + [j for j in broad if j not in set(A)]
    else:
        if broad == "score" and broad_max is None:
            broad_max = 2 * math.floor(math.sqrt(Y.size))
        if broad == "screened":
            st = list(A) + [j for j in idx["screened_set"] if j not in set(A)]
        else:
            st = list(range(p))
    st = list(dict.fromkeys(int(j) for j in st))
    if broad_max is not None and len(st) > max(broad_max, A.size):
        stat = _tangent_score_statistics(idx, Y, X, M, Z)
        extra = np.array([j for j in st if j not in set(A)], dtype=int)
        keep = max(int(broad_max) - A.size, 0)
        order = extra[np.argsort(-np.abs(stat[extra]), kind="stable")]
        st = list(A) + list(order[:keep])
    return np.sort(np.array(st, dtype=int))


def _tangent_columns(M_res, bps):
    s = bps["W"].shape[0] - (bps["W"].shape[1] - bps["n_active_dir"])
    return np.hstack([M_res[:, :s] @ bps["W"][:s, :bps["n_active_dir"]], M_res[:, s:]])


def _broad_profile_score(idx, st, Y, X, M, Z):
    A = idx["active_set"]
    if not np.all(np.isin(A, st)):
        raise ValueError("set must contain the active set.")
    new = np.sort(np.setdiff1d(st, A))
    st = np.concatenate([A, new]).astype(int)
    s, m = A.size, new.size
    U = idx["profile_score"]["U"] if s >= 2 else np.zeros((s, 0))
    W = np.zeros((s + m, U.shape[1] + m))
    W[:s, :U.shape[1]] = U
    W[s:, U.shape[1]:] = np.eye(m)
    pd = _profile_design(idx, Y, X, M, Z)
    M_B = M[:, st]
    m_center = M_B.mean(axis=0)
    Mc = M_B - m_center
    Vc = pd["V"] - idx["link"]["center"]
    slope_V = (Mc.T @ Vc) / float(np.sum(Vc ** 2))
    out = {"set": st, "n_active_dir": U.shape[1], "W": W, "m_center": m_center, "slope_V": slope_V}
    Tm = _tangent_columns(Mc - np.outer(Vc, slope_V), out) * pd["fp"][:, None]
    R = _profile_design_chol(pd["D"], idx["link"])
    Gamma = _chol_solve(R, pd["D"].T @ Tm)
    Dhat = Tm - pd["D"] @ Gamma
    out.update(Gamma=Gamma, Dhat=Dhat, H=2 * (Dhat.T @ Dhat) / Dhat.shape[0])
    return out


def _broad_profile_score_eval(bps, idx, Y, X, M, Z):
    pd = _profile_design(idx, Y, X, M, Z)
    M_res = (M[:, bps["set"]] - bps["m_center"]) - np.outer(pd["V"] - idx["link"]["center"],
                                                             bps["slope_V"])
    return -2 * pd["eta"][:, None] * (_tangent_columns(M_res, bps) * pd["fp"][:, None]
                                      - pd["D"] @ bps["Gamma"])


def _broad_mediation_gradient(idx, bps, X, M, Z, control, rows=None, cbar=None):
    A = idx["active_set"]
    theta_B = np.concatenate([idx["theta"][A], np.zeros(bps["set"].size - A.size)])
    if cbar is None:
        im = _estimate_index_mediator_model(idx["theta"][A], M[:, A], X, Z)
        V = M[:, A] @ idx["theta"][A]
        sd_V = math.sqrt(im["sigma2_V"])
        m0 = im["a0"] + Z @ im["b"]
        N = X.size
        n_grid = max(control["grid_min"], int(math.ceil(control["grid_rate"] * N ** (1 / 3))))
        grid = _make_link_grid(idx["link"],
                               lower=min(V.min(), float(np.min(m0 + min(im["ax"], 0) - control["grid_tail"] * sd_V))),
                               upper=max(V.max(), float(np.max(m0 + max(im["ax"], 0) + control["grid_tail"] * sd_V))),
                               n_grid=n_grid)
        pick = _pick_rows(N, control["gradient_points"])
        cbar = float(np.mean(_gaussian_link_integral(grid, m0[pick], sd_V, slope=True)))
    if rows is None:
        rows = np.arange(X.size)
    im = _estimate_index_mediator_model(theta_B, M[np.ix_(rows, bps["set"])], X[rows], Z[rows])
    G = -cbar * (im["alpha"] - (im["ax"] / im["sigma2_V"]) * im["Sigma_theta"])
    return bps["W"].T @ G, cbar


def _pick_rows(N, gradient_points):
    """unique(round(seq(1, N, length.out = min(N, gradient_points)))), 0-based."""
    return np.unique(np.round(_r_seq(1, N, min(N, gradient_points)))).astype(int) - 1


def _direction_problem(H, G, penalized):
    d = G.size
    fr = np.nonzero(~penalized)[0]
    pe = np.nonzero(penalized)[0]
    Kf = None
    if fr.size:
        Hf = H[np.ix_(fr, fr)]
        vals, vecs = np.linalg.eigh((Hf + Hf.T) / 2)
        keep = vals > 1e-10 * max(float(vals.max()), 0.0)
        Q = vecs[:, keep]
        rhs = np.column_stack([G[fr], H[np.ix_(fr, pe)]])
        Kf = Q @ ((Q.T @ rhs) / vals[keep][:, None])
    S = H[np.ix_(pe, pe)]
    g = G[pe].copy()
    if fr.size and pe.size:
        S = S - H[np.ix_(pe, fr)] @ Kf[:, 1:]
        g = g - H[np.ix_(pe, fr)] @ Kf[:, 0]
    S = (S + S.T) / 2
    sc = np.sqrt(np.maximum(np.diag(S), 0.0))
    sc[sc <= 1e-12 * max(float(sc.max()) if sc.size else 0.0, 1e-300)] = 1.0
    return {"S": S / np.outer(sc, sc), "g": g / sc, "sc": sc, "Kf": Kf, "fr": fr, "pe": pe,
            "d": d, "lambda_max": float(np.max(np.abs(g / sc))) if pe.size else 0.0}


def _direction_solve(prob, lam, penalty="lasso", relax=False, start=None,
                     max_selected=math.inf, ridge_eps=1e-8, max_iter=500, tol=1e-9):
    S = prob["S"]
    g = prob["g"]
    m = g.size
    if not m:
        return np.zeros(0), False
    if penalty == "ridge":
        if prob.get("eigen") is None:
            prob["eigen"] = np.linalg.eigh(S)
        vals, vecs = prob["eigen"]
        return vecs @ ((vecs.T @ g) / (np.maximum(vals, 0.0) + lam + ridge_eps)), False
    if lam == 0 and m <= max_selected:
        return np.linalg.solve(S + ridge_eps * np.eye(m), g), False
    b = np.zeros(m) if start is None else np.array(start, dtype=float)
    r = g - S @ b
    saturated = False
    for outer in range(1, max_iter + 1):
        viol = np.nonzero((b == 0) & (np.abs(r) > lam))[0]
        if outer > 1 and not viol.size:
            break
        act = np.sort(np.concatenate([np.nonzero(b != 0)[0], viol]))
        if not act.size:
            break
        if act.size > max_selected:
            saturated = True
            break
        Sa = S[np.ix_(act, act)]
        ba = b[act].copy()
        ra = r[act].copy()
        for _ in range(max_iter):
            change = 0.0
            for j in range(act.size):
                zj = ra[j] + Sa[j, j] * ba[j]
                new = math.copysign(max(abs(zj) - lam, 0.0), zj) / (Sa[j, j] + ridge_eps)
                if zj == 0:
                    new = 0.0
                delta = new - ba[j]
                if delta != 0:
                    ra -= delta * Sa[:, j]
                    ba[j] = new
                    change = max(change, abs(delta))
            if change < tol:
                break
        b[act] = ba
        r = g - S[:, act] @ ba
    if relax and np.any(b != 0):
        sel = np.nonzero(b != 0)[0]
        b[sel] = np.linalg.solve(S[np.ix_(sel, sel)] + ridge_eps * np.eye(sel.size), g[sel])
    return b, saturated


def _direction_expand(prob, b):
    a = np.zeros(prob["d"])
    a[prob["pe"]] = b / prob["sc"]
    if prob["fr"].size:
        a[prob["fr"]] = prob["Kf"][:, 0] - (prob["Kf"][:, 1:] @ a[prob["pe"]] if prob["pe"].size else 0.0)
    return a


def _regularized_direction(H, G, lam, penalized, penalty="lasso", relax=False,
                           max_selected=math.inf, ridge_eps=1e-8):
    prob = _direction_problem(H, G, penalized)
    b, saturated = _direction_solve(prob, lam, penalty=penalty, relax=relax,
                                    max_selected=max_selected, ridge_eps=ridge_eps)
    return {"a": _direction_expand(prob, b), "selected": prob["pe"][b != 0], "lambda": lam,
            "lambda_max": prob["lambda_max"], "saturated": saturated}


def _select_direction_lambda(idx, bps, X, M, Z, control, cbar, penalized, rng, penalty="lasso",
                             relax=False, max_selected=math.inf, nlambda=15, lambda_ratio=0.5,
                             nfolds=5):
    N = bps["Dhat"].shape[0]
    inner = _fold_labels(rng, nfolds, N)
    if penalty == "ridge":
        grid = 100 * np.exp(_r_seq(0.0, math.log(1e-4), nlambda))
    else:
        G, _ = _broad_mediation_gradient(idx, bps, X, M, Z, control, cbar=cbar)
        top = _direction_problem(bps["H"], G, penalized)["lambda_max"]
        if not math.isfinite(top) or top <= 0:
            return 0.0
        grid = top * np.exp(_r_seq(0.0, math.log(lambda_ratio), nlambda))
    loss = np.full((nfolds, nlambda), np.nan)
    for v in range(nfolds):
        va = np.nonzero(inner == v)[0]
        tr = np.nonzero(inner != v)[0]
        H_va = 2 * (bps["Dhat"][va].T @ bps["Dhat"][va]) / va.size
        H_tr = (N * bps["H"] - va.size * H_va) / tr.size
        G_tr, _ = _broad_mediation_gradient(idx, bps, X, M, Z, control, rows=tr, cbar=cbar)
        try:
            G_va, _ = _broad_mediation_gradient(idx, bps, X, M, Z, control, rows=va, cbar=cbar)
        except ValueError:
            continue
        prob = _direction_problem(H_tr, G_tr, penalized)
        if penalty == "ridge":
            prob["eigen"] = np.linalg.eigh(prob["S"])
        start = None
        for l in range(nlambda):
            b, saturated = _direction_solve(prob, grid[l], penalty=penalty, start=start,
                                            max_selected=max_selected)
            if saturated:
                break
            start = b
            b = b.copy()
            if relax and penalty == "lasso" and np.any(b != 0):
                sel = np.nonzero(b != 0)[0]
                b[sel] = np.linalg.solve(prob["S"][np.ix_(sel, sel)] + 1e-8 * np.eye(sel.size),
                                         prob["g"][sel])
            a = _direction_expand(prob, b)
            loss[v, l] = float(a @ (H_va @ a)) / 2 - float(G_va @ a)
    cv = loss.mean(axis=0)
    if np.all(np.isnan(cv)):
        return float(grid[0])
    return float(grid[int(np.nanargmin(cv))])


def _broad_correction_fold(idx, Y, X, M, Z, tr, te, cbar, control, settings, rng, fold):
    """Regularised broad-tangent correction of one fold."""
    Y_tr, X_tr, M_tr, Z_tr = Y[tr], X[tr], M[tr], Z[tr]
    st = _broad_tangent_set(idx, Y_tr, X_tr, M_tr, Z_tr, broad=settings["broad"],
                            broad_max=settings["broad_max"])
    bps = _broad_profile_score(idx, st, Y_tr, X_tr, M_tr, Z_tr)
    d = bps["W"].shape[1]
    out = {"correction": np.zeros(te.size), "selected": np.zeros(0, dtype=int),
           "n_broad": st.size, "lambda": np.nan, "n_selected": 0, "saturated": False,
           "G_norm": np.nan, "a_norm": np.nan}
    if d == 0:
        return out
    G, _ = _broad_mediation_gradient(idx, bps, X_tr, M_tr, Z_tr, control, cbar=cbar)
    penalized = np.ones(d, dtype=bool)
    if not settings["penalize_active"]:
        penalized[:bps["n_active_dir"]] = False
    cap = 2 * math.floor(math.sqrt(tr.size)) if settings["max_selected"] is None else settings["max_selected"]
    lam = 0.0
    if penalized.any():
        lam = settings["lambda"] if settings["lambda"] is not None else _select_direction_lambda(
            idx, bps, X_tr, M_tr, Z_tr, control, cbar, penalized, rng,
            penalty=settings["penalty"], relax=settings["relax"], max_selected=cap,
            nlambda=settings["nlambda"], lambda_ratio=settings["lambda_ratio"],
            nfolds=settings["lambda_folds"])
    dr = _regularized_direction(bps["H"], G, lam, penalized, penalty=settings["penalty"],
                                relax=settings["relax"], max_selected=cap)
    if dr["saturated"]:
        warnings.warn("Fold %d: lambda admits more than %d added coordinates; the direction uses "
                      "those found before the limit." % (fold, cap))
    s_B = _broad_profile_score_eval(bps, idx, Y[te], X[te], M[te], Z[te])
    sel = dr["selected"]
    new = sel[sel >= bps["n_active_dir"]] - bps["n_active_dir"]
    out.update(correction=-(s_B @ dr["a"]), selected=bps["set"][idx["active_set"].size + new],
               **{"lambda": lam}, n_selected=int(new.size), saturated=dr["saturated"],
               G_norm=float(np.sqrt(np.sum(G ** 2))), a_norm=float(np.sqrt(np.sum(dr["a"] ** 2))))
    return out


# ===========================================================================
# 8-9. Stage 3 scores and the main function
# ===========================================================================

def _mr_theta0(Y, X, pi_hat, mu1_hat, phi0_hat, r_hat):
    return phi0_hat + (X / pi_hat) * r_hat * (Y - mu1_hat) + \
        ((1 - X) / (1 - pi_hat)) * (mu1_hat - phi0_hat)


def _aipw_delta(Y, X, pi_hat, xi_hat, x_val):
    if x_val == 1:
        return xi_hat + (X / pi_hat) * (Y - xi_hat)
    return xi_hat + ((1 - X) / (1 - pi_hat)) * (Y - xi_hat)


def sime(Y, X, M, Z, K=5, ratio_type="index", covariance=None, cov_lambda=0.1, augment=True,
         oracle_set=None, fixed_theta=None, trim=0.01, folds=None, index_fits=None,
         descriptive_fit=True, control=None, verbose=False, inference=None,
         broad_control=None, seed=100):
    """Sparse single-index mediation estimator (== R ``MedMethods::sime()``).

    Parameters
    ----------
    Y, X, M, Z : outcome ``(n,)``, binary treatment ``(n,)`` coded 0/1,
        candidate mediators ``(n, p)``, baseline covariates ``(n, q)``.
    K : number of cross-fitting folds (ignored when ``folds`` is given).
    ratio_type : "index" (SIME-I, principal) or "full" (SIME-F).
    covariance : "projected" (default for the index ratio), or
        "LW-shrinkage" (default for the full ratio), "shrinkage", "diagonal",
        "sample", "identity".
    cov_lambda : fixed intensity for ``covariance="shrinkage"``.
    augment : add the index-estimation correction to the index-ratio score.
    oracle_set : 0-based candidate support (screening skipped).
    fixed_theta : known index direction (fixed-index benchmark).
    trim : propensity clipping bound.
    folds : 0-based fold labels.
    index_fits : output of :func:`sime_index_folds` on the same data.
    descriptive_fit : also fit Stage 1 on the full sample (descriptive only).
    control : :func:`sime_control` output.
    inference : "broad" (combined strategy) or "active". Left as None it is
        "broad", falling back to "active" where "broad" is not defined (full
        ratio, a covariance option other than "projected", ``augment=False``,
        a fixed index); an explicit "broad" there is an error.
    broad_control : :func:`sime_broad_control` output.
    seed : int, ``RandomState``, or an object with ``fold_labels(k, n)``;
        drives the folds and the inner cross-validations.

    Returns
    -------
    dict with ``NDE``, ``NIE``, ``TE``, ``se_*``, ``ci_*``, the unaugmented
    benchmarks, the fold-specific indices (``theta_folds`` p x K,
    ``active_folds``, ``selection_frequency``), the descriptive full-sample
    index (``theta``, ``active_set``), ``fold_diagnostics`` (dict of arrays),
    the complete per-subject scores and ``index_fits``; with ``"broad"`` also
    ``selected_folds`` and the active-space benchmark (``NDE_active``, ...).
    """
    if ratio_type not in ("index", "full"):
        raise ValueError("ratio_type must be 'index' or 'full'.")
    options = ("projected",) + _COV_OPTIONS
    if covariance is None:
        covariance = "projected" if ratio_type == "index" else "LW-shrinkage"
    if covariance not in options:
        raise ValueError("covariance must be one of %s." % ", ".join(options))
    if ratio_type == "full" and covariance == "projected":
        raise ValueError("The full density ratio needs a covariance matrix; covariance='projected' "
                         "is available only with ratio_type='index'.")
    projected = covariance == "projected"
    if projected:
        _mediator_covariance_settings("sample", cov_lambda)
        settings = {"covariance": "projected", "cov_lambda": np.nan}
    else:
        settings = _mediator_covariance_settings(covariance, cov_lambda)
    if not isinstance(augment, (bool, np.bool_)):
        raise ValueError("augment must be True or False.")
    if control is None:
        control = sime_control()
    if broad_control is None:
        broad_control = sime_broad_control()
    inference_given = inference is not None
    if inference is None:
        inference = "broad"
    if inference not in ("broad", "active"):
        raise ValueError("inference must be 'broad' or 'active'.")
    fixed_from_fits = index_fits is not None and index_fits.get("fixed_theta") is not None
    if (not inference_given and inference == "broad"
            and (ratio_type != "index" or not projected or not augment
                 or fixed_theta is not None or fixed_from_fits)):
        inference = "active"
    broad = inference == "broad"
    if broad:
        if ratio_type != "index" or not projected or not augment:
            raise ValueError("inference = 'broad' is implemented for the principal estimator: "
                             "ratio_type = 'index', covariance = 'projected' and augment = True.")
        if fixed_theta is not None or fixed_from_fits:
            raise ValueError("inference = 'broad' is not defined for a fixed known index.")
        if not isinstance(broad_control, dict) or not set(sime_broad_control()) <= set(broad_control):
            raise ValueError("broad_control must come from sime_broad_control().")

    Y, X, M, Z = _as_data(Y, X, M, Z)
    n, p = M.shape
    q = Z.shape[1]
    if X.size != n or M.shape[0] != n or Z.shape[0] != n or not np.all(np.isin(X, (0, 1))):
        raise ValueError("Y, X, M and Z must have matching rows, with binary X.")
    rng = _as_rng(seed)

    # ---- Stage 1 ----
    if index_fits is None:
        index_fits = _sime_index_folds(Y, X, M, Z, K, folds, oracle_set, fixed_theta,
                                       descriptive_fit, control, rng, verbose)
    else:
        if not isinstance(index_fits, dict) or index_fits.get("_class") != "sime_index_folds":
            raise ValueError("index_fits must come from sime_index_folds().")
        if not np.allclose(_signature(Y, X, M, Z), index_fits["signature"], rtol=1.5e-8, atol=0):
            raise ValueError("index_fits was computed on different data.")
        index_fits = dict(index_fits, fits=list(index_fits["fits"]))
    folds = index_fits["folds"]
    K = int(folds.max()) + 1
    control = index_fits["control"]
    known_index = index_fits.get("fixed_theta") is not None
    augment = augment and ratio_type == "index" and not known_index

    if broad and broad_control["relink"] == "1se":
        for k in range(K):
            tr = folds != k
            index_fits["fits"][k] = _relink_index(
                index_fits["fits"][k], Y[tr], X[tr], M[tr], Z[tr], control["gcv_gamma"],
                broad_control["kappa_folds"], broad_control["kappa_se"], rng)
        index_fits["link_settings"] = {"kappa_rule": "1se", "gcv_gamma": control["gcv_gamma"],
                                       "nfolds": broad_control["kappa_folds"],
                                       "se_factor": broad_control["kappa_se"]}

    # ---- Stages 2-3 ----
    pi_hat = np.zeros(n)
    mu1_hat = np.zeros(n)
    phi0_hat = np.zeros(n)
    log_r_hat = np.zeros(n)
    xi0_hat = np.zeros(n)
    xi1_hat = np.zeros(n)
    aug = np.zeros(n)
    aug_active = np.zeros(n)
    selected_folds = [None] * K
    fold_rows = []
    theta_folds = np.zeros((p, K))

    for k in range(K):
        te = np.nonzero(folds == k)[0]
        tr = np.nonzero(folds != k)[0]
        idx = index_fits["fits"][k]
        theta_k = idx["theta"]
        A = idx["active_set"]
        theta_folds[:, k] = theta_k
        if idx["diagnostics"].get("opt_converged") is False:
            warnings.warn("Fold %d: the profile refit did not reach the stationarity tolerance "
                          "(see fold_diagnostics kkt_active and kkt_inactive)." % k)
        X_tr, Z_tr, Z_te = X[tr], Z[tr], Z[te]
        M_tr_A = M[np.ix_(tr, A)]
        V_tr = M_tr_A @ theta_k[A]
        V_te = M[np.ix_(te, A)] @ theta_k[A]

        coef_ps = _glm_logistic(X_tr, Z_tr)
        pi_raw = np.clip(_logit_linkinv(np.column_stack([np.ones(te.size), Z_te]) @ coef_ps), 0.0, 1.0)
        pi_hat[te] = np.minimum(np.maximum(pi_raw, trim), 1 - trim)

        med_k = None
        if projected:
            im = _estimate_index_mediator_model(theta_k[A], M_tr_A, X_tr, Z_tr)
        else:
            med_k = _estimate_mediator_model(M[tr], X_tr, Z_tr, covariance=settings["covariance"],
                                             cov_lambda=cov_lambda,
                                             allow_singular=ratio_type == "index")
            im = {"a0": float(np.sum(theta_k * med_k["alpha0"])),
                  "ax": float(np.sum(theta_k * med_k["alpha"])),
                  "b": med_k["beta"] @ theta_k,
                  "sigma2_V": _mediator_index_variance(theta_k, med_k),
                  "alpha": med_k["alpha"][A],
                  "Sigma_theta": _mediator_covariance_action(theta_k, med_k)[A],
                  "residual_df": med_k["residual_df"]}
        sd_V = math.sqrt(im["sigma2_V"])
        m0_tr = im["a0"] + Z_tr @ im["b"]
        m0_te = im["a0"] + Z_te @ im["b"]

        n_grid = max(control["grid_min"], int(math.ceil(control["grid_rate"] * tr.size ** (1 / 3))))
        grid = _make_link_grid(
            idx["link"],
            lower=min(V_tr.min(), float(np.min(m0_tr + min(im["ax"], 0) - control["grid_tail"] * sd_V))),
            upper=max(V_tr.max(), float(np.max(m0_tr + max(im["ax"], 0) + control["grid_tail"] * sd_V))),
            n_grid=n_grid)
        lin_te = idx["gamma0"] + Z_te @ idx["delta"]
        mu1_hat[te] = lin_te + idx["gamma"] + _link_deployed(grid, V_te)

        if ratio_type == "full":
            log_r_hat[te] = _compute_density_ratio(M[te], Z_te, med_k, log=True)
        else:
            log_r_hat[te] = -im["ax"] * (V_te - m0_te - im["ax"] / 2) / im["sigma2_V"]

        phi0_hat[te] = lin_te + idx["gamma"] + _gaussian_link_integral(grid, m0_te, sd_V)
        xi0_hat[te] = phi0_hat[te] - idx["gamma"]
        xi1_hat[te] = lin_te + idx["gamma"] + _gaussian_link_integral(grid, m0_te + im["ax"], sd_V)

        G_T = A_T = None
        h_condition = np.nan
        pick = _pick_rows(tr.size, control["gradient_points"])
        if augment and idx["profile_score"] is not None:
            cbar = float(np.mean(_gaussian_link_integral(grid, m0_tr[pick], sd_V, slope=True)))
            G_T = _mediation_gradient(cbar, im["alpha"], im["ax"], im["sigma2_V"],
                                      im["Sigma_theta"], idx["profile_score"]["U"])
            ev, evec = np.linalg.eigh(idx["profile_score"]["H"])
            h_condition = float(ev.max() / ev.min())
            keep = ev > 1e-10 * ev.max()
            if not keep.all():
                warnings.warn("Fold %d: the tangent Hessian is numerically singular; a "
                              "pseudo-inverse is used for the augmentation." % k)
            A_T = evec[:, keep] @ ((evec[:, keep].T @ G_T) / ev[keep])
            s_T = _profile_score_eval(idx, Y[te], X[te], M[te], Z_te)
            aug_active[te] = -(s_T @ A_T)
        aug[te] = aug_active[te]

        bk = None
        if broad:
            cbar = float(np.mean(_gaussian_link_integral(grid, m0_tr[pick], sd_V, slope=True)))
            bk = _broad_correction_fold(idx, Y, X, M, Z, tr, te, cbar, control, broad_control,
                                        rng, k)
            aug[te] = bk["correction"]
            selected_folds[k] = bk["selected"]

        lo_m = np.minimum(m0_te, m0_te + im["ax"])
        hi_m = np.maximum(m0_te, m0_te + im["ax"])
        tail_mass = max(float(np.max(ndtr((grid["t"][0] - lo_m) / sd_V))),
                        float(np.max(ndtr(-(grid["t"][-1] - hi_m) / sd_V))))
        dg = idx["diagnostics"]
        row = {"fold": k, "n_train": tr.size, "n_test": te.size,
               "n_screened": dg["n_screened"], "n_active": dg["n_active"], "mu": dg["mu"],
               "kappa": dg["kappa"], "link_edf": dg["link_edf"], "gamma": idx["gamma"],
               "kkt_active": dg["kkt_active"], "kkt_inactive": dg["kkt_inactive"],
               "n_penalized": dg["n_penalized"], "opt_converged": dg["opt_converged"],
               "start_distance": dg["start_distance"], "certificate_ratio": dg["certificate_ratio"],
               "index_variance": im["sigma2_V"], "residual_df": im["residual_df"],
               "cov_lambda": np.nan if med_k is None else med_k["cov_lambda"],
               "min_eigen": np.nan if med_k is None else med_k["covariance_diagnostics"]["min_eigen"],
               "max_eigen": np.nan if med_k is None else med_k["covariance_diagnostics"]["max_eigen"],
               "condition_number": (np.nan if med_k is None
                                    else med_k["covariance_diagnostics"]["condition_number"]),
               "cov_target_variance": np.nan if med_k is None else med_k["cov_target_variance"],
               "H_min_eigen": dg["H_min_eigen"], "H_condition": h_condition,
               "G_norm": np.nan if G_T is None else float(np.sqrt(np.sum(G_T ** 2))),
               "A_norm": np.nan if A_T is None else float(np.sqrt(np.sum(A_T ** 2))),
               "aug_mean": float(np.mean(aug[te])),
               "aug_sd": float(np.std(aug[te], ddof=1)) if te.size > 1 else np.nan,
               "grid_size": n_grid, "grid_lower": float(grid["t"][0]),
               "grid_upper": float(grid["t"][-1]), "interp_bound": grid["interp_bound"],
               "tail_mass": tail_mass,
               "ps_clipped": int(np.sum((pi_raw < trim) | (pi_raw > 1 - trim))),
               "max_log_r": float(np.max(log_r_hat[te]))}
        if broad:
            row.update(n_broad=bk["n_broad"], lambda_dir=bk["lambda"], n_selected=bk["n_selected"],
                       dir_saturated=bk["saturated"], G_broad_norm=bk["G_norm"],
                       A_broad_norm=bk["a_norm"], aug_active_mean=float(np.mean(aug_active[te])))
        fold_rows.append(row)
    r_hat = np.exp(log_r_hat)
    density_ratio_summary = {
        "max": float(np.max(r_hat)), "q99": float(np.quantile(r_hat, 0.99)),
        "max_log": float(np.max(log_r_hat)), "q99_log": float(np.quantile(log_r_hat, 0.99)),
        "any_nonfinite": float(np.any(~np.isfinite(r_hat)))}

    # ---- Stage 3-4 ----
    if_t0 = _mr_theta0(Y, X, pi_hat, mu1_hat, phi0_hat, r_hat)
    h_aug = if_t0 + aug
    if_d0 = _aipw_delta(Y, X, pi_hat, xi0_hat, 0)
    if_d1 = _aipw_delta(Y, X, pi_hat, xi1_hat, 1)
    IF_NDE = h_aug - if_d0
    IF_NIE = if_d1 - h_aug
    IF_TE = if_d1 - if_d0
    IF_NDE_unaug = if_t0 - if_d0
    IF_NIE_unaug = if_d1 - if_t0

    def se(v):
        return math.sqrt(float(np.var(v, ddof=1)) / n)

    def ci(v):
        m = float(np.mean(v))
        return np.array([m - _Z975 * se(v), m + _Z975 * se(v)])

    gammas = np.array([f["gamma"] for f in index_fits["fits"]])
    selection_frequency = np.mean(theta_folds != 0, axis=1)
    desc = index_fits.get("descriptive")
    fold_diagnostics = {key: np.array([r[key] for r in fold_rows]) for key in fold_rows[0]}
    out = {
        "NDE": float(np.mean(IF_NDE)), "NIE": float(np.mean(IF_NIE)), "TE": float(np.mean(IF_TE)),
        "NDE_param": float(np.mean(gammas)),
        "se_NDE": se(IF_NDE), "se_NIE": se(IF_NIE), "se_TE": se(IF_TE),
        "ci_NDE": ci(IF_NDE), "ci_NIE": ci(IF_NIE), "ci_TE": ci(IF_TE),
        "NDE_unaug": float(np.mean(IF_NDE_unaug)), "NIE_unaug": float(np.mean(IF_NIE_unaug)),
        "se_NDE_unaug": se(IF_NDE_unaug), "se_NIE_unaug": se(IF_NIE_unaug),
        "ci_NDE_unaug": ci(IF_NDE_unaug), "ci_NIE_unaug": ci(IF_NIE_unaug),
        "theta": None if desc is None else desc["theta"],
        "active_set": (np.nonzero(selection_frequency > 0.5)[0] if desc is None
                       else desc["active_set"]),
        "lasso_active": None if desc is None else desc["lasso_active"],
        "gamma": None if desc is None else desc["gamma"],
        "theta_se": None if desc is None else desc["theta_se"],
        "theta_folds": theta_folds, "active_folds": [f["active_set"] for f in index_fits["fits"]],
        "screened_folds": [f["screened_set"] for f in index_fits["fits"]],
        "selection_frequency": selection_frequency, "gamma_folds": gammas,
        "theta0": float(np.mean(h_aug)), "theta0_unaug": float(np.mean(if_t0)),
        "delta0": float(np.mean(if_d0)), "delta1": float(np.mean(if_d1)),
        "augment": augment, "augmentation_mean": float(np.mean(aug)), "inference": inference,
        "density_ratio_summary": density_ratio_summary, "ratio_type": ratio_type,
        "covariance": settings["covariance"], "cov_lambda": settings["cov_lambda"],
        "fold_diagnostics": fold_diagnostics, "folds": folds, "control": control,
        "oracle_set": index_fits.get("oracle_set"), "fixed_theta": index_fits.get("fixed_theta"),
        "index_fits": index_fits,
        "IF_NDE": IF_NDE, "IF_NIE": IF_NIE, "IF_TE": IF_TE,
        "IF_NDE_unaug": IF_NDE_unaug, "IF_NIE_unaug": IF_NIE_unaug, "augmentation": aug,
    }
    if broad:
        IF_NDE_active = if_t0 + aug_active - if_d0
        IF_NIE_active = if_d1 - if_t0 - aug_active
        out.update({
            "broad_control": broad_control,
            "selected_folds": [np.zeros(0, dtype=int) if s is None else s for s in selected_folds],
            "NDE_active": float(np.mean(IF_NDE_active)), "NIE_active": float(np.mean(IF_NIE_active)),
            "se_NDE_active": se(IF_NDE_active), "se_NIE_active": se(IF_NIE_active),
            "ci_NDE_active": ci(IF_NDE_active), "ci_NIE_active": ci(IF_NIE_active),
            "aug_active_mean": float(np.mean(aug_active)),
            "IF_NDE_active": IF_NDE_active, "IF_NIE_active": IF_NIE_active,
            "augmentation_active": aug_active})
    return out


def format_sime(fit):
    """The printed summary of a :func:`sime` fit (== R ``print.sime``)."""
    line = "-" * 62
    out = ["Sparse Single-Index Mediation Estimator (SIME)", line]
    for nm in ("NDE", "NIE", "TE"):
        out.append("%-5s %7.4f  (SE %.4f)  95%% CI [%.4f, %.4f]"
                   % (nm + ":", fit[nm], fit["se_" + nm], fit["ci_" + nm][0], fit["ci_" + nm][1]))
    out.append(line)
    out.append("density ratio type: %s" % fit["ratio_type"])
    if fit["augment"] and fit["inference"] == "broad":
        out.append("index uncertainty: regularised correction over broader tangent directions "
                   "(complete scores)")
        out.append("fold links: %s; mediators added to the correction per fold: %s"
                   % ("refitted, one-standard-error rule" if fit["broad_control"]["relink"] == "1se"
                      else "as supplied",
                      ", ".join(str(len(s)) for s in fit["selected_folds"])))
        out.append("active-space: NDE %7.4f (SE %.4f)   NIE %7.4f (SE %.4f)"
                   % (fit["NDE_active"], fit["se_NDE_active"], fit["NIE_active"], fit["se_NIE_active"]))
        out.append("unaugmented:  NDE %7.4f (SE %.4f)   NIE %7.4f (SE %.4f)"
                   % (fit["NDE_unaug"], fit["se_NDE_unaug"], fit["NIE_unaug"], fit["se_NIE_unaug"]))
    elif fit["augment"]:
        out.append("index uncertainty: profile-score augmentation (complete scores)")
        out.append("unaugmented:  NDE %7.4f (SE %.4f)   NIE %7.4f (SE %.4f)"
                   % (fit["NDE_unaug"], fit["se_NDE_unaug"], fit["NIE_unaug"], fit["se_NIE_unaug"]))
    elif fit["fixed_theta"] is not None:
        out.append("index: fixed known direction (no augmentation)")
    else:
        out.append("index uncertainty: not included (unaugmented scores)")
    d = fit["fold_diagnostics"]
    if fit["covariance"] == "projected":
        out.append("index variance: projected residual variance (folds %.4f to %.4f)"
                   % (np.min(d["index_variance"]), np.max(d["index_variance"])))
    elif fit["covariance"] == "identity":
        out.append("mediator covariance: identity (fixed I_p)")
    elif fit["covariance"] == "LW-shrinkage":
        out.append("mediator covariance: LW-shrinkage (scaled identity; estimated fold weights "
                   "%.4f to %.4f)" % (np.min(d["cov_lambda"]), np.max(d["cov_lambda"])))
    else:
        out.append("mediator covariance: %s (effective cov_lambda = %g)"
                   % (fit["covariance"], fit["cov_lambda"]))
    sizes = ", ".join(str(len(a)) for a in fit["active_folds"])
    every = ", ".join(str(j) for j in np.nonzero(fit["selection_frequency"] == 1)[0])
    out.append("fold-specific active mediators: %s (of %d); selected in every fold (0-based): {%s}"
               % (sizes, fit["theta_folds"].shape[0], every))
    if fit["theta"] is not None:
        out.append("descriptive full-sample index (0-based): {%s}"
                   % ", ".join(str(j) for j in fit["active_set"]))
    out.append("gamma (NDE, parametric; fold mean): %.4f" % fit["NDE_param"])
    return "\n".join(out)
