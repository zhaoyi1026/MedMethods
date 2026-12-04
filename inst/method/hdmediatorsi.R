##############################################################################
# MedMethods method module: hdmediatorsi
# Sparse single-index mediation with high-dimensional mediators (SIME)
#
# Assembled by tools/build_medpkg.R from the original method sources.
# Sourced into a private environment at .onLoad (see R/zzz.R), so internal
# helper names may safely collide with those of other method modules.
# Do not edit by hand -- edit the source files and re-run the build script.
##############################################################################

### ---- from mediationSI.R ----
##############################################################################
# mediationSI.R — Sparse Single-Index Mediation Estimator (SIME)
#
#   Stage 1: sparse index estimation inside every training fold. Working
#            LASSO regressions screen and initialise; a SCAD-penalised smooth
#            profile criterion is then optimised on the oriented unit sphere.
#   Stage 2: training-fold nuisance estimation: propensity, outcome/link,
#            mediator means, projected residual variance, profile-score
#            projection, tangent Hessian and mediation gradient.
#   Stage 3: held-out index-ratio mediation score with the profile-score
#            augmentation, AIPW arm means and NDE/NIE/TE contrasts.
#   Stage 4: inference from the complete augmented subject-level scores.
# The index term of Stage 3 is set by the argument inference of sime():
#   "broad" (default): the combined strategy (Section 7 of this file). The fold
#            links are refitted by the one-standard-error rule, and the
#            active-space augmentation is replaced by a regularised correction
#            over the tangent directions of all mediators.
#   "active": the active-space augmentation, the correction covered by the
#            asymptotic theory. An unspecified inference falls back to it where
#            "broad" is not defined (full ratio, a covariance option other than
#            "projected", augment = FALSE, a fixed index).
# The full-ratio estimator (SIME-F) and the covariance options are provided as
# comparators.
#
# Required packages: glmnet (screening), splines (link basis)
##############################################################################


# ===========================================================================
# UTILITIES
# ===========================================================================

#' Normalize theta to unit L2 norm with sign convention
#' (first non-zero entry positive)
normalize_theta <- function(theta) {
  nrm <- sqrt(sum(theta^2))
  if (nrm < 1e-10) return(theta)
  theta <- theta / nrm
  idx <- which(abs(theta) > 1e-10)
  if (length(idx) > 0 && theta[idx[1]] < 0) theta <- -theta
  theta
}


#' Tuning and numerical settings of the index estimation
#'
#' Every data-dependent choice below is made on the training sample passed to
#' estimate_index() and is held fixed during the directional optimisation.
#'
#' @param standardize Standardise the mediators by their training means and
#'   standard deviations. The standardised scale is then the declared scale of
#'   the unit-norm constraint and the SCAD penalty; the fitted direction is
#'   mapped back to the original mediator units. The outcome is always
#'   standardised inside Stage 1, so the profile criterion is the unexplained
#'   variance fraction.
#' @param n_knots Number of knots of the natural cubic spline link, boundary
#'   knots included (NULL = min(max(ceiling(3 N^(1/5)), 6), 30)).
#' @param knot_boundary Boundary knots are +/- knot_boundary on the
#'   standardised index scale; the link is linear beyond them.
#' @param kappa Roughness-penalty parameter kappa_n of the profile criterion
#'   (NULL = generalised cross-validation at the starting direction).
#' @param gcv_gamma Inflation of the effective degrees of freedom in GCV.
#' @param outer_rounds Rounds of (select kappa, optimise direction); kappa is
#'   fixed within a round. Ignored when kappa is supplied.
#' @param screen_max_iter,screen_tol,screen_nfolds Working-LASSO screening:
#'   maximum updates, direction-change tolerance and inner CV folds.
#' @param screen_max Largest screened support (NULL = floor(N / log N)).
#' @param scad_scale Declared outcome scale of the SCAD criterion.
#'   "curvature" rescales the standardised outcome so that the profile
#'   criterion has unit average curvature in the candidate coordinates at the
#'   starting direction; the SCAD zones (mu, a mu) are then on the scale of
#'   the coefficients, as in a regression with standardised predictors.
#'   "variance" keeps the unit-variance outcome.
#' @param mu SCAD tuning mu_n on the declared scale (NULL = rule below).
#' @param mu_factor,mu_scale Default rule mu_factor * tau * sqrt(log(s+1)/N),
#'   with s the screened support size. mu_scale="score" sets tau to the
#'   root-mean-square standard deviation of the per-observation profile-score
#'   coordinates at the starting direction; "none" sets tau = 1.
#' @param scad_a SCAD shape parameter (3.7).
#' @param starts Starting directions of the profile refit: "wla" (screening
#'   direction) and/or "linear" (least squares on the screened support).
#' @param opt_max_iter,opt_tol Proximal-gradient iteration limit and
#'   tolerance on the proximal-gradient mapping.
#' @param grid_min,grid_rate Prediction grid size max(grid_min,
#'   ceiling(grid_rate * N^(1/3))). With a fixed range the interpolation
#'   error is then O(N^(-2/3)), of smaller order than N^(-1/2).
#' @param grid_tail The grid covers the training index values and the fitted
#'   training arm means +/- grid_tail projected standard deviations.
#' @param gradient_points Largest number of training covariate values used
#'   to average the expected link slope in the mediation gradient; an equally
#'   spaced subset is taken in larger training samples.
sime_control <- function(standardize = TRUE, n_knots = NULL, knot_boundary = 2.5,
                         kappa = NULL, gcv_gamma = 1, outer_rounds = 2,
                         screen_max_iter = 20, screen_tol = 1e-4,
                         screen_nfolds = 5, screen_max = NULL,
                         scad_scale = c("curvature", "variance"),
                         mu = NULL, mu_factor = 1,
                         mu_scale = c("score", "none"), scad_a = 3.7,
                         starts = c("wla", "linear"),
                         opt_max_iter = 500, opt_tol = 1e-7,
                         grid_min = 1001, grid_rate = 100, grid_tail = 6,
                         gradient_points = 2000) {
  mu_scale <- match.arg(mu_scale)
  scad_scale <- match.arg(scad_scale)
  starts <- match.arg(starts, c("wla", "linear"), several.ok = TRUE)
  one_number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
    stop("standardize must be TRUE or FALSE.")
  }
  if (!is.null(n_knots) && (!one_number(n_knots) || n_knots < 3)) {
    stop("n_knots must be at least 3.")
  }
  if (!is.null(kappa) && (!one_number(kappa) || kappa < 0)) {
    stop("kappa must be a single nonnegative number.")
  }
  if (!is.null(mu) && (!one_number(mu) || mu < 0)) {
    stop("mu must be a single nonnegative number.")
  }
  if (!one_number(scad_a) || scad_a <= 2) stop("scad_a must exceed 2.")
  if (!one_number(knot_boundary) || knot_boundary <= 0 ||
      !one_number(gcv_gamma) || gcv_gamma <= 0 ||
      !one_number(mu_factor) || mu_factor < 0 ||
      !one_number(outer_rounds) || outer_rounds < 1 ||
      !one_number(grid_min) || grid_min < 3 ||
      !one_number(grid_rate) || grid_rate < 0 ||
      !one_number(grid_tail) || grid_tail <= 0 ||
      !one_number(gradient_points) || gradient_points < 1) {
    stop("Invalid numerical setting in sime_control().")
  }
  list(standardize = standardize, n_knots = n_knots, knot_boundary = knot_boundary,
       kappa = kappa, gcv_gamma = gcv_gamma, outer_rounds = as.integer(outer_rounds),
       screen_max_iter = as.integer(screen_max_iter), screen_tol = screen_tol,
       screen_nfolds = as.integer(screen_nfolds), screen_max = screen_max,
       scad_scale = scad_scale,
       mu = mu, mu_factor = mu_factor, mu_scale = mu_scale, scad_a = scad_a,
       starts = starts, opt_max_iter = as.integer(opt_max_iter), opt_tol = opt_tol,
       grid_min = as.integer(grid_min), grid_rate = grid_rate, grid_tail = grid_tail,
       gradient_points = as.integer(gradient_points))
}


# ===========================================================================
# 1. SCAD PENALTY
# ===========================================================================

#' SCAD penalty p_mu(|t|) of Fan and Li (2001); no extra multiplicative factor
scad_penalty <- function(t, mu, a = 3.7) {
  t <- abs(t)
  ifelse(t <= mu, mu * t,
         ifelse(t <= a * mu, (2 * a * mu * t - t^2 - mu^2) / (2 * (a - 1)),
                (a + 1) * mu^2 / 2))
}

#' Derivative p'_mu(|t|) for |t| > 0; the value at 0 is the limit mu
scad_derivative <- function(t, mu, a = 3.7) {
  t <- abs(t)
  ifelse(t <= mu, mu, pmax(a * mu - t, 0) / (a - 1))
}

#' Proximal operator argmin_x { (x - z)^2 / 2 + step * p_mu(|x|) }
#'
#' The three pieces of the penalty give three convex quadratics (the middle
#' one only when step < a - 1). Each clipped stationary point is evaluated and
#' the smallest objective is returned, so the result is the global minimiser
#' for every step.
scad_prox <- function(z, step, mu, a = 3.7) {
  if (mu <= 0) return(z)
  az <- abs(z)
  x1 <- pmin(pmax(az - step * mu, 0), mu)
  x2 <- if (step < a - 1) {
    pmin(pmax(((a - 1) * az - step * a * mu) / (a - 1 - step), mu), a * mu)
  } else x1
  x3 <- pmax(az, a * mu)
  cand <- cbind(x1, x2, x3)
  val <- 0.5 * (cand - az)^2 + step * scad_penalty(cand, mu, a)
  sign(z) * cand[cbind(seq_along(z), max.col(-val, ties.method = "first"))]
}


# ===========================================================================
# 2. SMOOTH LINK: NATURAL CUBIC SPLINE ON THE STANDARDISED INDEX
# ===========================================================================

#' Natural cubic spline specification for the link
#'
#' The link is f(v) = g(u), u = (v - centre) / scale, with g a natural cubic
#' spline on fixed, symmetric, equally spaced knots. The basis omits the
#' constant (the intercept is fitted separately) and is linear beyond the
#' boundary knots. R is the roughness matrix int g''(u)^2 du in the basis
#' coefficients; Simpson's rule is exact because g'' is piecewise linear.
#'
#' The basis is rotated to the eigenvectors of the roughness matrix and
#' rescaled, so the first function is the linear one and R = diag(0, 1, ..., 1).
#' The penalised normal equations then stay accurate for a very large
#' smoothing parameter (a link that is linear to working precision).
#'
#' @param n_knots Number of knots, boundary knots included (>= 3)
#' @param boundary Boundary knots are -boundary and +boundary
#' @return List: knots, Aknots, Qnull, n_basis, edge_value, edge_slope, R
link_spline_spec <- function(n_knots = 10, boundary = 2.5) {
  n_knots <- as.integer(n_knots)
  if (n_knots < 3L || boundary <= 0) stop("The link needs at least 3 knots.")
  knots <- seq(-boundary, boundary, length.out = n_knots)
  K <- n_knots
  Aknots <- c(rep(knots[1], 4), knots[-c(1, K)], rep(knots[K], 4))
  ends <- knots[c(1, K)]
  # Natural boundary constraints g''(-boundary) = g''(boundary) = 0.
  const <- splines::splineDesign(Aknots, ends, ord = 4,
                                 derivs = c(2L, 2L))[, -1, drop = FALSE]
  Qnull <- qr.Q(qr(t(const)), complete = TRUE)[, -(1:2), drop = FALSE]
  spec <- list(knots = knots, Aknots = Aknots, Qnull = Qnull, n_basis = K - 1L)
  h <- diff(knots)
  B2k <- link_spline_basis(knots, spec, deriv = 2L)
  B2m <- link_spline_basis((knots[-1] + knots[-K]) / 2, spec, deriv = 2L)
  R <- crossprod(B2k[-K, , drop = FALSE] * sqrt(h / 6)) +
    crossprod(B2k[-1, , drop = FALSE] * sqrt(h / 6)) +
    crossprod(B2m * sqrt(4 * h / 6))
  # Natural parametrisation: eigenvalues ascending, the first is the zero
  # eigenvalue of the linear function.
  eig <- eigen((R + t(R)) / 2, symmetric = TRUE)
  ord <- order(eig$values)
  rescale <- c(1, 1 / sqrt(eig$values[ord][-1]))
  spec$Qnull <- Qnull %*% sweep(eig$vectors[, ord, drop = FALSE], 2, rescale, "*")
  spec$R <- diag(c(0, rep(1, K - 2L)), nrow = K - 1L)
  spec$edge_value <- splines::splineDesign(Aknots, ends, ord = 4,
                                           derivs = c(0L, 0L))[, -1, drop = FALSE] %*% spec$Qnull
  spec$edge_slope <- splines::splineDesign(Aknots, ends, ord = 4,
                                           derivs = c(1L, 1L))[, -1, drop = FALSE] %*% spec$Qnull
  spec
}


#' Evaluate the link basis or its first/second derivative in u
#'
#' @param u Standardised index values
#' @param spec Output of link_spline_spec()
#' @param deriv 0, 1 or 2
#' @return length(u) x n_basis matrix
link_spline_basis <- function(u, spec, deriv = 0L) {
  u <- as.numeric(u)
  K <- length(spec$knots)
  k1 <- spec$knots[1]; kK <- spec$knots[K]
  out <- matrix(0, length(u), spec$n_basis)
  inside <- u >= k1 & u <= kK
  if (any(inside)) {
    out[inside, ] <- splines::splineDesign(spec$Aknots, u[inside], ord = 4,
                                           derivs = rep(as.integer(deriv), sum(inside)))[, -1, drop = FALSE] %*%
      spec$Qnull
  }
  if (deriv < 2L && !all(inside)) {
    lo <- u < k1; hi <- u > kK
    if (deriv == 0L) {
      if (any(lo)) out[lo, ] <- rep(spec$edge_value[1, ], each = sum(lo)) +
          outer(u[lo] - k1, spec$edge_slope[1, ])
      if (any(hi)) out[hi, ] <- rep(spec$edge_value[2, ], each = sum(hi)) +
          outer(u[hi] - kK, spec$edge_slope[2, ])
    } else {
      if (any(lo)) out[lo, ] <- rep(spec$edge_slope[1, ], each = sum(lo))
      if (any(hi)) out[hi, ] <- rep(spec$edge_slope[2, ], each = sum(hi))
    }
  }
  out
}


#' Smooth fitted link f(v), or its derivative in v, in original index units
#'
#' @param link List: spec, a, bbar, center, scale (from profile_fit())
#' @param v Index values theta'M
#' @param deriv 0 (centred link), 1 or 2
link_predict <- function(link, v, deriv = 0L) {
  u <- (as.numeric(v) - link$center) / link$scale
  B <- link_spline_basis(u, link$spec, deriv)
  if (deriv == 0L) {
    as.numeric(sweep(B, 2, link$bbar) %*% link$a)
  } else {
    as.numeric(B %*% link$a) / link$scale^deriv
  }
}


# ===========================================================================
# 3. SMOOTH PROFILE CRITERION
# ===========================================================================

#' Inner problem of the profile criterion at a given standardised index
#'
#' Minimises (1/N) sum {Y - L c - b_c(u)'a}^2 + kappa a'Ra over (c, a), where
#' L = (1, X, Z) and b_c is the link basis centred on the training
#' observations.
#'
#' @return List: coef (c then a), a, bbar, resid, value, D, chol
profile_core <- function(Y, L, u, spec, kappa) {
  N <- length(Y); nl <- ncol(L)
  bi <- nl + seq_len(spec$n_basis)
  B <- link_spline_basis(u, spec)
  bbar <- colMeans(B)
  D <- cbind(L, sweep(B, 2, bbar))
  A <- crossprod(D)
  A[bi, bi] <- A[bi, bi] + N * kappa * spec$R
  U <- tryCatch(chol(A), error = function(e) NULL)
  if (is.null(U)) {
    stop("The profile design is singular at this direction. ",
         "Use a positive smoothing parameter kappa or fewer link knots.")
  }
  cf <- as.numeric(backsolve(U, backsolve(U, crossprod(D, Y), transpose = TRUE)))
  resid <- as.numeric(Y - D %*% cf)
  a <- cf[bi]
  list(coef = cf, a = a, bbar = bbar, resid = resid,
       value = mean(resid^2) + kappa * sum(a * (spec$R %*% a)),
       D = D, chol = U)
}


#' Smoothing parameter by generalised cross-validation
#'
#' GCV(kappa) = N RSS / (N - gcv_gamma * edf)^2 for the penalised fit of
#' profile_core(). One simultaneous diagonalisation gives RSS and edf for
#' every kappa; the reference penalty keeps the factorisation positive
#' definite when some knot intervals contain no observations.
#'
#' @return List: kappa, edf (total, linear part included), lambda (kappa on
#'   the trace-normalised scale used for the search)
select_kappa <- function(Y, L, u, spec, gcv_gamma = 1) {
  N <- length(Y); nl <- ncol(L); nb <- spec$n_basis
  bi <- nl + seq_len(nb)
  B <- link_spline_basis(u, spec)
  D <- cbind(L, sweep(B, 2, colMeans(B)))
  G <- crossprod(D)
  Dy <- crossprod(D, Y)
  yy <- sum(Y^2)
  omega <- sum(diag(G)[bi]) / sum(diag(spec$R))
  P1 <- matrix(0, nl + nb, nl + nb)
  P1[bi, bi] <- omega * spec$R
  C <- tryCatch(chol(G + P1), error = function(e) NULL)
  if (is.null(C)) {
    stop("The profile design is singular: the index is collinear with (1, X, Z).")
  }
  Mx <- backsolve(C, t(backsolve(C, P1, transpose = TRUE)), transpose = TRUE)
  eig <- eigen((Mx + t(Mx)) / 2, symmetric = TRUE)
  Lam <- pmin(pmax(eig$values, 0), 1)
  z2 <- as.numeric(crossprod(eig$vectors, backsolve(C, Dy, transpose = TRUE)))^2
  parts <- function(loglam) {
    dj <- 1 / (1 + (exp(loglam) - 1) * Lam)
    c(edf = sum(dj * (1 - Lam)),
      rss = yy - 2 * sum(z2 * dj) + sum(z2 * dj^2 * (1 - Lam)))
  }
  gcv <- function(loglam) {
    v <- parts(loglam)
    if (N - gcv_gamma * v[["edf"]] <= 0) Inf else N * v[["rss"]] / (N - gcv_gamma * v[["edf"]])^2
  }
  grid <- log(10) * seq(-8, 6, by = 0.25)
  val <- vapply(grid, gcv, numeric(1))
  j <- which.min(val)
  loglam <- grid[j]
  if (j > 1L && j < length(grid)) {
    opt <- optimize(gcv, c(grid[j - 1L], grid[j + 1L]))
    if (opt$objective < val[j]) loglam <- opt$minimum
  }
  list(kappa = exp(loglam) * omega / N, edf = parts(loglam)[["edf"]],
       lambda = exp(loglam))
}


#' Profile fit at given index values
#'
#' Model: Y = gamma0 + gamma X + Z'delta + f(V) + error, with f the centred
#' natural-spline link on the standardised index. Used for screening, for the
#' final fit at the estimated direction, and for a fixed known index.
#'
#' @param Y Response (N)
#' @param L Linear design cbind(1, X, Z)
#' @param V Index values theta'M (N)
#' @param spec Link specification
#' @param kappa Roughness parameter (NULL = GCV)
#' @return List: coef, coef_linear, a, bbar, center, scale, kappa, edf,
#'   residuals, link (centred fitted link), link_deriv (derivative in V),
#'   loss, D, chol
profile_fit <- function(Y, L, V, spec, kappa = NULL, gcv_gamma = 1) {
  V <- as.numeric(V)
  center <- mean(V)
  scale <- sqrt(mean((V - center)^2))
  if (!is.finite(scale) || scale <= 0) stop("The index has zero variance.")
  u <- (V - center) / scale
  if (is.null(kappa)) kappa <- select_kappa(Y, L, u, spec, gcv_gamma)$kappa
  fit <- profile_core(Y, L, u, spec, kappa)
  nl <- ncol(L)
  bi <- nl + seq_len(spec$n_basis)
  G <- crossprod(fit$D)
  edf <- sum(diag(backsolve(fit$chol, backsolve(fit$chol, G, transpose = TRUE))))
  list(coef = fit$coef, coef_linear = fit$coef[seq_len(nl)], a = fit$a,
       bbar = fit$bbar, center = center, scale = scale, kappa = kappa, edf = edf,
       residuals = fit$resid,
       link = as.numeric(fit$D[, bi, drop = FALSE] %*% fit$a),
       link_deriv = as.numeric(link_spline_basis(u, spec, 1L) %*% fit$a) / scale,
       loss = fit$value, D = fit$D, chol = fit$chol)
}


#' Profile criterion Q_n(theta) and its gradient on a candidate support
#'
#' Q_n(theta) = min over (gamma0, gamma, delta, a) of the penalised residual
#' mean square, with the link and the linear coefficients refitted at theta.
#' The index is standardised inside the link, so Q_n depends on theta only
#' through its direction, and the envelope gradient is tangent to the sphere.
#'
#' @param theta Coefficients on the candidate support (any nonzero scale)
#' @param pd List: Y, L, Mc (centred candidate mediators), SM, N
#' @param spec,kappa Link specification and roughness parameter (fixed)
#' @param gradient Return the gradient
#' @param details Also return residuals, g'(u), u and the index sd
#' @return List: value, gradient, and the details if requested
profile_criterion <- function(theta, pd, spec, kappa, gradient = TRUE,
                              details = FALSE) {
  V <- as.numeric(pd$Mc %*% theta)
  sdv <- sqrt(mean(V^2))
  if (!is.finite(sdv) || sdv <= 0) stop("The index has zero variance.")
  u <- V / sdv
  fit <- profile_core(pd$Y, pd$L, u, spec, kappa)
  out <- list(value = fit$value)
  if (gradient || details) {
    gp <- as.numeric(link_spline_basis(u, spec, 1L) %*% fit$a)
    w <- fit$resid * gp
    SMt <- as.numeric(pd$SM %*% theta)
    # du_i/dtheta = Mc_i / sd - u_i SM theta / sd^2; the residuals sum to zero.
    out$gradient <- -(2 / (pd$N * sdv)) *
      (as.numeric(crossprod(pd$Mc, w)) - sum(w * u) * SMt / sdv)
    if (details) {
      out$resid <- fit$resid; out$link_deriv_u <- gp
      out$u <- u; out$sdv <- sdv; out$SMtheta <- SMt
    }
  }
  out
}


# ===========================================================================
# 4. STAGE 1 — TRAINING-FOLD SPARSE INDEX ESTIMATION
# ===========================================================================

#' Step 1a: working-LASSO screening and initialisation
#'
#' A linear LASSO of Y on (X, M, Z) penalising only the mediators gives the
#' first direction (the largest marginal partial correlations if nothing is
#' selected).
#' Working-linear-approximation updates follow:
#'   1. Given theta^(t), fit the smooth profile link and linear coefficients
#'   2. Linearise f around the current index -> working response and design
#'   3. LASSO with inner cross-validation -> theta^(t+1), normalised
#' The penalty acts on the declared mediator scale (no glmnet
#' standardisation, no intercept). One inner split of the training sample is
#' drawn and reused by every cross-validated LASSO, so the tuning is a fixed
#' function of the current direction and the updates can settle. The output
#' is a screening and starting device, not the final index estimate.
#'
#' @param Y,X,M,Z Training data on the declared scale
#' @param spec Link specification
#' @param control Output of sime_control()
#' @param verbose Print progress
#' @return List: theta, screened, linear_active, iterations, converged
wla_screen <- function(Y, X, M, Z, spec, control, verbose = FALSE) {
  p <- ncol(M); q <- ncol(Z)
  L <- cbind(1, X, Z)
  foldid <- sample(rep(seq_len(control$screen_nfolds), length.out = length(Y)))

  # ---- Initialise theta from penalised linear regression ----
  pf  <- c(0, rep(1, p), rep(0, q))          # penalise only M
  cv0 <- glmnet::cv.glmnet(cbind(X, M, Z), Y, penalty.factor = pf,
                           foldid = foldid, standardize = FALSE)
  bM  <- as.numeric(coef(cv0, s = "lambda.min"))[1 + 1 + seq_len(p)]
  linear_active <- which(bM != 0)
  if (!length(linear_active)) {
    # fallback: the ceiling(sqrt(N)) largest marginal partial correlations
    # given (X, Z); a dense start would be dominated by null mediators
    qL <- qr(L)
    rM <- qr.resid(qL, M)
    ss <- sqrt(colSums(rM^2))
    bM <- as.numeric(crossprod(rM, qr.resid(qL, Y))) / ifelse(ss > 0, ss, 1)
    bM[-order(abs(bM), decreasing = TRUE)[seq_len(min(p, ceiling(sqrt(length(Y)))))]] <- 0
  }
  if (!any(bM != 0)) stop("Screening found no mediator associated with the outcome.")
  theta <- normalize_theta(bM)

  converged <- FALSE
  iterations <- 0L
  for (iter in seq_len(control$screen_max_iter)) {
    V  <- as.numeric(M %*% theta)
    pf_t <- profile_fit(Y, L, V, spec, kappa = control$kappa,
                        gcv_gamma = control$gcv_gamma)

    # Skip update if derivatives are all near zero
    if (max(abs(pf_t$link_deriv)) < 1e-8) {
      if (verbose) message("LASSO iter ", iter, ": f' ~ 0, skipping")
      break
    }

    # Working linear approximation
    r_p <- as.numeric(Y - L %*% pf_t$coef_linear)
    y_w <- r_p - pf_t$link + pf_t$link_deriv * V     # working response
    W   <- M * pf_t$link_deriv                        # weighted design

    cv1 <- glmnet::cv.glmnet(W, y_w, intercept = FALSE, standardize = FALSE,
                             foldid = foldid)
    th  <- as.numeric(coef(cv1, s = "lambda.min"))[-1]
    iterations <- iter

    if (!any(th != 0)) {
      if (verbose) message("LASSO iter ", iter, ": all coefficients zero")
      break
    }

    theta_new <- normalize_theta(th)
    change <- sqrt(sum((theta_new - theta)^2))
    theta <- theta_new
    if (change < control$screen_tol) {
      if (verbose) message("LASSO converged at iter ", iter)
      converged <- TRUE
      break
    }
  }

  list(theta = theta, screened = which(theta != 0), linear_active = linear_active,
       iterations = iterations, converged = converged)
}


#' Step 1b: SCAD-penalised constrained profile refit on a candidate support
#'
#' Minimises F(theta) = Q_n(theta) + sum_j p_mu(|theta_j|) over the unit
#' sphere of the candidate support. The link and the linear coefficients are
#' refitted at every evaluation, and the full criterion F decides whether an
#' update is accepted.
#'
#' Each iteration uses a local chart of the sphere: with anchor j0 the largest
#' coordinate, u = theta[-j0] and theta[j0] = sqrt(1 - |u|^2). The anchor
#' penalty is smooth in u, so a proximal-gradient step with the exact SCAD
#' proximal operator applies; its fixed points are the stationary points of
#' the sphere-constrained problem. A quasi-Newton polish on the nonzero
#' coordinates then tightens the solution.
#'
#' @param pd Profile data (see profile_criterion())
#' @param spec,kappa Link specification and roughness parameter (fixed)
#' @param mu SCAD tuning; a its shape parameter
#' @param start Starting coefficients on the candidate support
#' @param max_iter,tol Proximal-gradient iteration limit and tolerance
#' @return List: theta, objective, loss, kkt_active, kkt_inactive,
#'   iterations, converged
scad_profile_refit <- function(pd, spec, kappa, mu, start, a = 3.7,
                               max_iter = 500, tol = 1e-7) {
  s <- length(start)
  crit <- function(th) profile_criterion(th, pd, spec, kappa)
  pen  <- function(th) sum(scad_penalty(th, mu, a))

  if (s == 1L) {
    cur <- crit(1)
    return(list(theta = 1, objective = cur$value + pen(1), loss = cur$value,
                kkt_active = 0, kkt_inactive = 0, iterations = 0L,
                converged = TRUE))
  }

  # Stationarity with multiplier nu for the norm constraint:
  #   theta_j != 0: g_j + p'(|theta_j|) sign(theta_j) - nu theta_j = 0
  #   theta_j == 0: |g_j| <= mu
  kkt <- function(th, g) {
    nz <- th != 0
    pd1 <- scad_derivative(th, mu, a) * sign(th)
    nu <- sum(th[nz] * (g[nz] + pd1[nz]))
    c(active = max(abs(g[nz] + pd1[nz] - nu * th[nz])),
      inactive = if (all(nz)) 0 else max(pmax(abs(g[!nz]) - mu, 0)))
  }

  theta <- start / sqrt(sum(start^2))
  cur <- crit(theta)
  Fcur <- cur$value + pen(theta)
  iterations <- 0L

  proximal_gradient <- function() {
    step <- 1
    prev <- NULL
    for (it in seq_len(max_iter)) {
      j0 <- which.max(abs(theta))
      if (theta[j0] < 0) {
        # Q_n and the penalty are even in theta (symmetric knots).
        theta <<- -theta; cur$gradient <<- -cur$gradient; prev <- NULL
      }
      anc <- theta[j0]; u <- theta[-j0]
      gs <- cur$gradient[-j0] -
        (u / anc) * (cur$gradient[j0] + scad_derivative(anc, mu, a))
      # Barzilai--Borwein step from the previous move in the same chart
      if (!is.null(prev) && prev$j0 == j0) {
        du <- u - prev$u
        den <- sum(du * (gs - prev$gs))
        if (den > 0) step <- min(max(sum(du^2) / den, 1e-8), 1e4)
      }
      accepted <- FALSE
      repeat {
        u_new <- scad_prox(u - step * gs, step, mu, a)
        ss <- sum(u_new^2)
        if (ss < 1 - 1e-12) {
          th_new <- numeric(s)
          th_new[-j0] <- u_new; th_new[j0] <- sqrt(1 - ss)
          new <- crit(th_new)
          F_new <- new$value + pen(th_new)
          if (F_new <= Fcur - 1e-4 * sum((u_new - u)^2) / (2 * step)) {
            accepted <- TRUE
            break
          }
        }
        step <- step / 2
        if (step < 1e-14) break
      }
      iterations <<- iterations + 1L
      if (!accepted) return(invisible(NULL))   # no descent at working precision
      mapping <- sqrt(sum((u_new - u)^2)) / step
      prev <- list(j0 = j0, u = u, gs = gs)
      theta <<- th_new; cur <<- new; Fcur <<- F_new
      if (mapping < tol) return(invisible(NULL))
      step <- min(2 * step, 1e4)
    }
    invisible(NULL)
  }

  polish <- function() {
    A <- which(theta != 0)
    if (length(A) < 2L) return(invisible(NULL))
    j0 <- A[which.max(abs(theta[A]))]
    th0 <- if (theta[j0] < 0) -theta else theta
    free <- setdiff(A, j0)
    sg <- sign(th0[free])
    cache <- new.env()
    at <- function(v) {
      if (!is.null(cache$v) && identical(v, cache$v)) return(cache$out)
      ss <- sum(v^2)
      out <- NULL
      if (all(is.finite(v)) && ss < 1 - 1e-12) {
        th <- numeric(s)
        th[free] <- v; th[j0] <- sqrt(1 - ss)
        cv <- crit(th)
        out <- list(theta = th, cv = cv, F = cv$value + pen(th),
                    gradient = cv$gradient[free] -
                      (v / th[j0]) * (cv$gradient[j0] + scad_derivative(th[j0], mu, a)) +
                      scad_derivative(v, mu, a) * sign(v))
      }
      assign("v", v, envir = cache); assign("out", out, envir = cache)
      out
    }
    fn <- function(v) { e <- at(v); if (is.null(e)) 1e10 else e$F }
    gr <- function(v) { e <- at(v); if (is.null(e)) rep(0, length(v)) else e$gradient }
    opt <- tryCatch(optim(th0[free], fn, gr, method = "BFGS",
                          control = list(maxit = 200, reltol = 1e-15)),
                    error = function(e) NULL)
    if (is.null(opt)) return(invisible(NULL))
    e <- at(opt$par)
    if (!is.null(e) && e$F <= Fcur + 1e-13 && all(sign(opt$par) == sg) &&
        min(abs(opt$par)) > 1e-10) {
      theta <<- e$theta; cur <<- e$cv; Fcur <<- e$F
    }
    invisible(NULL)
  }

  # A polish can move a zero coordinate's gradient past mu, and the quasi-Newton
  # steps can stall at the SCAD kinks; alternate until both conditions hold.
  for (pass in 1:10) {
    proximal_gradient()
    polish()
    k <- kkt(theta, cur$gradient)
    if (max(k) <= 10 * tol) break
  }

  list(theta = theta, objective = Fcur, loss = cur$value,
       kkt_active = k[["active"]], kkt_inactive = k[["inactive"]],
       iterations = iterations, converged = max(k) <= 100 * tol)
}


#' Training-fold profile-score projection and tangent Hessian
#'
#' With U an orthonormal basis of the tangent space at the active direction,
#'   D = f'(V) U'M_A - Pi{f'(V) U'M_A},   s_T = -2 eta D,
#'   H_T = 2 E(DD'),                       Omega_T = 4 E(eta^2 DD').
#' Pi is the fitted projection onto the span of the profile design
#' (1, X, Z, link basis), with the same roughness penalty as the profile fit;
#' it removes both the link and the linear covariate directions.
#'
#' The mediators enter through their residuals from the training regression
#' on the index, M - m_center - (V - centre) slope_V. This is the exact
#' tangent derivative of the fitted mean under the standardised-index link,
#' and it removes the component f'(V) V analytically instead of leaving it to
#' the spline projection. The scores are then equivariant to mediator units.
#'
#' @param fit Output of profile_fit() at the estimated direction
#' @param theta_A Active coefficients (unit norm)
#' @param M_A Training mediators on the active set
#' @return NULL when the active set has one element; otherwise a list with
#'   U, m_center, slope_V, Gamma (projection coefficients), H, Omega
profile_score_nuisance <- function(fit, theta_A, M_A) {
  s <- length(theta_A)
  if (s < 2L) return(NULL)
  N <- nrow(M_A)
  U <- qr.Q(qr(matrix(theta_A, ncol = 1)), complete = TRUE)[, -1, drop = FALSE]
  m_center <- colMeans(M_A)
  Mc <- sweep(M_A, 2, m_center)
  Vc <- as.numeric(Mc %*% theta_A)
  slope_V <- as.numeric(crossprod(Mc, Vc)) / sum(Vc^2)
  Tm <- ((Mc - outer(Vc, slope_V)) %*% U) * fit$link_deriv
  Gamma <- backsolve(fit$chol,
                     backsolve(fit$chol, crossprod(fit$D, Tm), transpose = TRUE))
  Dhat <- Tm - fit$D %*% Gamma
  list(U = U, m_center = m_center, slope_V = slope_V, Gamma = Gamma,
       H = 2 * crossprod(Dhat) / N,
       Omega = 4 * crossprod(Dhat * fit$residuals) / N)
}


#' Full Stage 1 on one (training) sample
#'
#' Screening and initialisation by working LASSO regressions, then the
#' SCAD-penalised constrained profile refit on the screened support. All
#' preprocessing and tuning use only the observations supplied here. The
#' direction is returned in the original mediator units with the orientation
#' of normalize_theta(), together with the outcome regression fitted at that
#' direction and the profile-score quantities needed for the augmentation.
#'
#' @param Y,X,M,Z Training data
#' @param oracle_set If non-NULL, the candidate support; screening is skipped
#'   and the profile refit runs on this set (support oracle).
#' @param fixed_theta If non-NULL, a known index direction; no selection or
#'   directional optimisation is performed (fixed-index benchmark).
#' @param control Output of sime_control()
#' @param verbose Print progress
#' @return Object of class "sime_index": theta, active_set, screened_set,
#'   lasso_active, coef, gamma0, gamma, delta, link, residuals, index_range,
#'   profile_score, theta_se, mu, diagnostics
estimate_index <- function(Y, X, M, Z, oracle_set = NULL, fixed_theta = NULL,
                           control = sime_control(), verbose = FALSE) {
  Y <- as.numeric(Y); X <- as.numeric(X)
  M <- as.matrix(M); Z <- as.matrix(Z)
  N <- length(Y); p <- ncol(M); q <- ncol(Z)
  if (p < 1L || N < 10L || length(X) != N || nrow(M) != N || nrow(Z) != N ||
      any(!is.finite(Y)) || any(!is.finite(X)) || any(!is.finite(M)) ||
      any(!is.finite(Z))) {
    stop("Index-estimation inputs must be finite with matching rows.")
  }
  L <- cbind(1, X, Z)
  if (qr(L)$rank < ncol(L)) {
    stop("The outcome design (1, X, Z) is rank deficient in this training sample.")
  }
  y_scale <- sd(Y)
  if (!is.finite(y_scale) || y_scale <= 0) stop("The outcome has zero variance.")

  n_knots <- control$n_knots
  if (is.null(n_knots)) n_knots <- min(max(ceiling(3 * N^(1 / 5)), 6), 30)
  spec <- link_spline_spec(n_knots, control$knot_boundary)

  screen <- NULL; lasso_active <- NULL; screened <- NULL
  diag <- list(n_screened = NA_integer_, mu = NA_real_, tau = NA_real_, y_factor = 1,
               objective = NA_real_, kkt_active = NA_real_, kkt_inactive = NA_real_,
               n_penalized = NA_integer_, opt_converged = NA, opt_iterations = NA_integer_,
               start_objectives = NA_real_, start_distance = NA_real_,
               screen_iterations = NA_integer_, screen_converged = NA,
               certificate_ratio = NA_real_)

  if (!is.null(fixed_theta)) {
    # ---- Known index: no selection, no directional optimisation ----
    if (length(fixed_theta) != p || any(!is.finite(fixed_theta)) ||
        !any(fixed_theta != 0)) {
      stop("fixed_theta must be a finite nonzero vector of length ncol(M).")
    }
    theta <- normalize_theta(fixed_theta)
    kappa <- control$kappa
  } else {
    # ---- Declared scale: training-standardised outcome and mediators ----
    Ys <- (Y - mean(Y)) / y_scale
    m_center <- colMeans(M)
    Ms <- sweep(M, 2, m_center)
    m_scale <- rep(1, p)
    if (control$standardize) {
      m_scale <- sqrt(colSums(Ms^2) / (N - 1))
      m_scale[!is.finite(m_scale) | m_scale <= 0] <- 1     # constant columns
      Ms <- sweep(Ms, 2, m_scale, "/")
    }

    # ---- Step 1a: screening and starting direction ----
    start_wla <- NULL
    if (!is.null(oracle_set)) {
      screened <- sort(unique(as.integer(oracle_set)))
      if (!length(screened) || anyNA(screened) || min(screened) < 1L ||
          max(screened) > p) stop("oracle_set must index columns of M.")
      lasso_active <- screened
    } else {
      screen <- wla_screen(Ys, X, Ms, Z, spec, control, verbose)
      screened <- screen$screened
      lasso_active <- screened
      screen_max <- control$screen_max
      if (is.null(screen_max)) screen_max <- floor(N / log(N))
      screen_max <- max(1L, min(as.integer(screen_max), p))
      if (length(screened) > screen_max) {
        keep <- order(abs(screen$theta[screened]), decreasing = TRUE)[seq_len(screen_max)]
        screened <- sort(screened[keep])
      }
      start_wla <- screen$theta[screened]
      diag$screen_iterations <- screen$iterations
      diag$screen_converged <- screen$converged
    }
    s <- length(screened)
    diag$n_screened <- s
    if (verbose) {
      message("Screened support: {", paste(screened, collapse = ", "), "}")
    }

    Mc <- Ms[, screened, drop = FALSE]
    pd <- list(Y = Ys, L = L, Mc = Mc, SM = crossprod(Mc) / N, N = N)
    if (any(diag(pd$SM) <= 0)) stop("A candidate mediator is constant in this training sample.")

    if (s == 1L) {
      theta_s <- 1
      kappa <- control$kappa
      if (is.null(kappa)) {
        kappa <- select_kappa(Ys, L, as.numeric(Mc) / sqrt(pd$SM[1, 1]), spec,
                              control$gcv_gamma)$kappa
      }
      diag$mu <- 0; diag$n_penalized <- 0L
      diag$kkt_active <- 0; diag$kkt_inactive <- 0
      diag$opt_converged <- TRUE; diag$opt_iterations <- 0L
    } else {
      # ---- Starting directions ----
      starts <- list()
      if ("wla" %in% control$starts && !is.null(start_wla)) starts$wla <- start_wla
      if ("linear" %in% control$starts || !length(starts)) {
        b <- lm.fit(cbind(L, Mc), Ys)$coefficients[ncol(L) + seq_len(s)]
        b[is.na(b)] <- 0
        if (any(b != 0)) starts$linear <- b
      }
      if (!length(starts)) starts$equal <- rep(1, s)
      starts <- lapply(starts, function(b) b / sqrt(sum(b^2)))

      # ---- Link smoothing and SCAD tuning at the first starting direction ----
      ref <- starts[[1]]
      index_u <- function(th) {
        V <- as.numeric(Mc %*% th)
        V / sqrt(mean(V^2))
      }
      kappa <- control$kappa
      if (is.null(kappa)) {
        kappa <- select_kappa(Ys, L, index_u(ref), spec, control$gcv_gamma)$kappa
      }
      # Declared outcome scale. With a unit-variance outcome the criterion's
      # curvature in theta_j is 2 mean{(dm/dtheta_j)^2}, well below one for a
      # weak link, and SCAD then acts as a hard threshold. Dividing the
      # outcome by the root of the average curvature gives unit curvature.
      det <- profile_criterion(ref, pd, spec, kappa, details = TRUE)
      dm <- (Mc - outer(det$u, det$SMtheta / det$sdv)) * (det$link_deriv_u / det$sdv)
      curvature <- 2 * mean(colMeans(dm^2))
      if (control$scad_scale == "curvature" && is.finite(curvature) && curvature > 1e-10) {
        pd$Y <- pd$Y / sqrt(curvature)
        diag$y_factor <- sqrt(curvature)
      }
      mu <- control$mu
      if (is.null(mu)) {
        tau <- 1
        if (control$mu_scale == "score") {
          # per-observation profile-score coordinates -2 r dm/dtheta_j
          det <- profile_criterion(ref, pd, spec, kappa, details = TRUE)
          sc <- (Mc - outer(det$u, det$SMtheta / det$sdv)) *
            (-2 * det$resid * det$link_deriv_u / det$sdv)
          tau <- sqrt(mean(colMeans(sc^2) - colMeans(sc)^2))
        }
        mu <- control$mu_factor * tau * sqrt(log(s + 1) / N)
        diag$tau <- tau
      }
      diag$mu <- mu

      # ---- Step 1b: constrained SCAD profile refit, all starts ----
      refit <- function(start, kap) {
        scad_profile_refit(pd, spec, kap, mu, start, a = control$scad_a,
                           max_iter = control$opt_max_iter, tol = control$opt_tol)
      }
      sols <- lapply(starts, refit, kap = kappa)
      objs <- vapply(sols, function(z) z$objective, numeric(1))
      best <- sols[[which.min(objs)]]
      diag$start_objectives <- objs
      # largest sign-aligned distance between the solutions of the starts
      diag$start_distance <- max(vapply(sols, function(z) {
        min(sqrt(sum((z$theta - best$theta)^2)), sqrt(sum((z$theta + best$theta)^2)))
      }, numeric(1)))

      # ---- Further rounds: reselect kappa at the solution, re-optimise ----
      if (is.null(control$kappa) && control$outer_rounds > 1L) {
        for (round in seq_len(control$outer_rounds - 1L)) {
          kappa_new <- select_kappa(pd$Y, L, index_u(best$theta), spec,
                                    control$gcv_gamma)$kappa
          if (abs(log(kappa_new / kappa)) < 0.05) break
          kappa <- kappa_new
          best <- refit(best$theta, kappa)
        }
      }
      theta_s <- best$theta
      diag$objective <- best$objective
      diag$kkt_active <- best$kkt_active
      diag$kkt_inactive <- best$kkt_inactive
      diag$opt_converged <- best$converged
      diag$opt_iterations <- best$iterations
      diag$n_penalized <- sum(theta_s != 0 & abs(theta_s) <= control$scad_a * mu)

      # Inactive-gradient diagnostic over the mediators removed by screening:
      # max |dQ_n/dtheta_j| relative to mu at the solution.
      if (s < p && mu > 0) {
        det <- profile_criterion(theta_s, pd, spec, kappa, details = TRUE)
        w <- det$resid * det$link_deriv_u
        out <- setdiff(seq_len(p), screened)
        cov_out <- as.numeric(crossprod(Ms[, out, drop = FALSE], det$u * det$sdv)) / N
        g_out <- -(2 / (N * det$sdv)) *
          (as.numeric(crossprod(Ms[, out, drop = FALSE], w)) -
             sum(w * det$u) * cov_out / det$sdv)
        diag$certificate_ratio <- max(abs(g_out)) / mu
      }
    }

    # ---- Map the declared scale back to the original mediator units ----
    theta <- numeric(p)
    theta[screened] <- theta_s / m_scale[screened]
    theta <- normalize_theta(theta)
  }

  # ---- Outcome regression at the estimated direction, original units ----
  active <- which(theta != 0)
  M_A <- M[, active, drop = FALSE]
  V <- as.numeric(M_A %*% theta[active])
  fit <- profile_fit(Y, L, V, spec, kappa = kappa, gcv_gamma = control$gcv_gamma)
  link <- list(spec = spec, a = fit$a, bbar = fit$bbar, center = fit$center,
               scale = fit$scale, kappa = fit$kappa, edf = fit$edf - ncol(L))
  ps <- profile_score_nuisance(fit, theta[active], M_A)

  # Conditional sandwich standard errors of the active index coefficients
  theta_se <- rep(0, p)
  h_eigen <- c(NA_real_, NA_real_)
  if (!is.null(ps)) {
    h_eigen <- range(eigen(ps$H, symmetric = TRUE, only.values = TRUE)$values)
    Hinv <- tryCatch(solve(ps$H), error = function(e) NULL)
    if (!is.null(Hinv)) {
      theta_se[active] <- sqrt(pmax(diag(ps$U %*% Hinv %*% ps$Omega %*% Hinv %*% t(ps$U)), 0) / N)
    } else theta_se[active] <- NA_real_
  }

  out <- list(theta = theta, active_set = active,
              screened_set = if (is.null(screened)) active else screened,
              lasso_active = if (is.null(lasso_active)) active else lasso_active,
              coef = fit$coef, gamma0 = fit$coef[1], gamma = fit$coef[2],
              delta = fit$coef[2 + seq_len(q)], link = link,
              residuals = fit$residuals, loss = fit$loss, index_range = range(V),
              profile_score = ps, theta_se = theta_se, n = N,
              fixed = !is.null(fixed_theta), oracle = !is.null(oracle_set),
              diagnostics = c(diag, list(n_active = length(active), kappa = fit$kappa,
                                         link_edf = fit$edf - ncol(L),
                                         H_min_eigen = h_eigen[1],
                                         H_max_eigen = h_eigen[2])))
  if (verbose) {
    message("theta[active] = (", paste(round(theta[active], 3), collapse = ", "), ")")
    message("gamma = ", round(out$gamma, 4))
  }
  class(out) <- "sime_index"
  out
}


#' Held-out profile tangent score s_T(O) = -2 eta D(O)
#'
#' eta is the residual of the training-fold profile fit and D subtracts the
#' training-fold nuisance projection, both evaluated at new observations.
#'
#' @param idx Object of class "sime_index" with at least two active mediators
#' @param Y,X,M,Z Evaluation data
#' @return n_eval x (s - 1) matrix of tangent scores
profile_score_eval <- function(idx, Y, X, M, Z) {
  ps <- idx$profile_score
  link <- idx$link
  A <- idx$active_set
  M_A <- as.matrix(M)[, A, drop = FALSE]
  V <- as.numeric(M_A %*% idx$theta[A])
  u <- (V - link$center) / link$scale
  D <- cbind(1, X, as.matrix(Z), sweep(link_spline_basis(u, link$spec), 2, link$bbar))
  eta <- as.numeric(Y - D %*% idx$coef)
  fp <- as.numeric(link_spline_basis(u, link$spec, 1L) %*% link$a) / link$scale
  M_res <- sweep(M_A, 2, ps$m_center) - outer(V - link$center, ps$slope_V)
  Dhat <- (M_res %*% ps$U) * fp - D %*% ps$Gamma
  -2 * eta * Dhat
}


#' Stage 1 inside every training complement of a K-fold partition
#'
#' The folds are drawn first, so the fold-specific fits do not depend on
#' whether the descriptive full-sample fit is requested. The result can be
#' passed to sime() through index_fits to pair several ratio/covariance
#' variants on the same folds and indices without refitting Stage 1.
#'
#' @param Y,X,M,Z Data
#' @param K Number of folds (ignored when folds is supplied)
#' @param folds Optional fold labels 1..K (length n)
#' @param oracle_set,fixed_theta,control,verbose See estimate_index()
#' @param descriptive_fit Also fit Stage 1 on the full sample. This fit is
#'   descriptive and never enters the effect estimator.
#' @return Object of class "sime_index_folds": folds, fits, descriptive
sime_index_folds <- function(Y, X, M, Z, K = 5, folds = NULL, oracle_set = NULL,
                             fixed_theta = NULL, descriptive_fit = TRUE,
                             control = sime_control(), verbose = FALSE) {
  Y <- as.numeric(Y); X <- as.numeric(X)
  M <- as.matrix(M); Z <- as.matrix(Z)
  n <- length(Y)
  if (is.null(folds)) {
    if (!is.numeric(K) || length(K) != 1L || K < 2 || K > n) stop("K must be between 2 and n.")
    folds <- sample(rep(seq_len(K), length.out = n))
  } else {
    folds <- as.integer(folds)
    K <- max(folds)
    if (length(folds) != n || anyNA(folds) || K < 2L ||
        !identical(sort(unique(folds)), seq_len(K))) {
      stop("folds must label every observation with a fold in 1..K, all folds nonempty.")
    }
  }
  fits <- vector("list", K)
  for (k in seq_len(K)) {
    if (verbose) message("=== Stage 1: training complement of fold ", k, "/", K, " ===")
    tr <- which(folds != k)
    fits[[k]] <- tryCatch(
      estimate_index(Y[tr], X[tr], M[tr, , drop = FALSE], Z[tr, , drop = FALSE],
                     oracle_set = oracle_set, fixed_theta = fixed_theta,
                     control = control, verbose = verbose),
      error = function(e) stop("Stage 1, fold ", k, ": ", conditionMessage(e), call. = FALSE))
  }
  descriptive <- NULL
  if (descriptive_fit) {
    if (verbose) message("=== Stage 1: descriptive full-sample fit ===")
    descriptive <- estimate_index(Y, X, M, Z, oracle_set = oracle_set,
                                  fixed_theta = fixed_theta, control = control,
                                  verbose = verbose)
  }
  out <- list(folds = folds, fits = fits, descriptive = descriptive,
              oracle_set = oracle_set, fixed_theta = fixed_theta, control = control,
              signature = c(n = n, p = ncol(M), q = ncol(Z), Y = sum(Y), X = sum(X),
                            M = sum(M), Z = sum(Z)))
  class(out) <- "sime_index_folds"
  out
}


# ===========================================================================
# 5. PREDICTION LINK AND EXACT GAUSSIAN INTEGRATION
# ===========================================================================

#' Deployed prediction link: linear interpolant of the smooth link on a grid
#'
#' The grid is chosen from training information only. interp_bound is the
#' interior interpolation error bound max(step)^2 sup|f''| / 8; f'' is
#' piecewise linear in the standardised index, so its supremum is attained at
#' a knot.
#'
#' @param link Fitted link (see link_predict())
#' @param lower,upper Grid range in index units
#' @param n_grid Number of grid points
#' @return List: t, y, interp_bound
make_link_grid <- function(link, lower, upper, n_grid) {
  t <- seq(lower, upper, length.out = n_grid)
  f2 <- max(abs(link_spline_basis(link$spec$knots, link$spec, 2L) %*% link$a)) /
    link$scale^2
  list(t = t, y = link_predict(link, t), interp_bound = (t[2] - t[1])^2 * f2 / 8)
}

#' Evaluate the deployed link: linear interpolation with constant tails
link_deployed <- function(grid, v) {
  approx(grid$t, grid$y, xout = v, rule = 2)$y
}


#' Exact Gaussian integral of the deployed link
#'
#' For V ~ N(mean, sd^2) and the piecewise-linear link with constant tails,
#'   E f(V) = y_1 Phi(z_1) + sum_j [(c_j + s_j m) P_j
#'            + s_j sd {phi(z_j) - phi(z_{j+1})}] + y_J {1 - Phi(z_J)},
#' with z_j = (t_j - m) / sd and P_j = Phi(z_{j+1}) - Phi(z_j). slope = TRUE
#' returns E f'(V) = sum_j s_j P_j, the derivative of E f(V) in the mean.
#'
#' @param grid Output of make_link_grid()
#' @param mean Vector of means
#' @param sd Common standard deviation (> 0)
#' @param slope Return the expected slope instead of the expected value
#' @return Vector of length(mean)
gaussian_link_integral <- function(grid, mean, sd, slope = FALSE) {
  if (!is.finite(sd) || sd <= 0) stop("The index standard deviation must be positive.")
  t <- grid$t; y <- grid$y
  J <- length(t)
  sl <- diff(y) / diff(t)
  ic <- y[-J] - sl * t[-J]
  out <- numeric(length(mean))
  block <- max(1L, floor(5e5 / J))
  for (first in seq(1L, length(mean), by = block)) {
    id <- first:min(length(mean), first + block - 1L)
    z <- outer(-mean[id], t, "+") / sd
    # tail = Phi(-|z|): the lower tail left of the mean, the upper tail right
    # of it. Differences of these small tails stay accurate far from the mean.
    tail <- pnorm(-abs(z))
    right <- z > 0
    a <- tail[, -J, drop = FALSE]; b <- tail[, -1, drop = FALSE]
    P <- ifelse(right[, -J, drop = FALSE], a - b,
                ifelse(right[, -1, drop = FALSE], 1 - a - b, b - a))
    if (slope) {
      out[id] <- as.numeric(P %*% sl)
    } else {
      dphi <- dnorm(z[, -J, drop = FALSE]) - dnorm(z[, -1, drop = FALSE])
      out[id] <- y[1] * ifelse(right[, 1], 1 - tail[, 1], tail[, 1]) +
        as.numeric(P %*% ic) + mean[id] * as.numeric(P %*% sl) +
        sd * as.numeric(dphi %*% sl) +
        y[J] * ifelse(right[, J], tail[, J], 1 - tail[, J])
    }
  }
  out
}


# ===========================================================================
# 6. STAGE 2 — NUISANCE ESTIMATION
# ===========================================================================

#' Propensity score: P(X=1 | Z) via logistic regression
estimate_propensity <- function(X, Z, trim = 0.01) {
  Z <- as.matrix(Z); q <- ncol(Z)
  z_names <- paste0("Z", seq_len(q))
  df <- data.frame(X = X)
  for (j in seq_len(q)) df[[z_names[j]]] <- Z[, j]
  fit    <- glm(X ~ ., data = df, family = binomial())
  pi_hat <- pmin(pmax(fitted(fit), trim), 1 - trim)
  list(pi_hat = pi_hat, model = fit, trim = trim, z_names = z_names)
}

#' Predict propensity at new Z
predict_propensity <- function(ps_fit, Z_new) {
  Z_new  <- as.matrix(Z_new)
  df_new <- as.data.frame(Z_new)
  names(df_new) <- ps_fit$z_names
  pi_new <- predict(ps_fit$model, newdata = df_new, type = "response")
  pmin(pmax(as.numeric(pi_new), ps_fit$trim), 1 - ps_fit$trim)
}


#' Index mediator model with the projected residual variance
#'
#' Regresses the index V = theta'M and the active mediators on (1, X, Z).
#' With e_i the index residuals and d the design rank,
#'   sigma2_V = sum(e_i^2) / (N - d),
#' which carries the mediator correlation through the projected residuals and
#' needs no covariance matrix. Sigma_theta is the active covariance action
#' (Sigma_eps theta)_A from products of the active mediator residuals and the
#' index residual with the same divisor, so theta_A' Sigma_theta = sigma2_V.
#'
#' @param theta_A Active index coefficients
#' @param M_A Training mediators on the active set
#' @param X,Z Training exposure and covariates
#' @return List: a0, ax, b (index mean m_x(z) = a0 + ax x + z'b), sigma2_V,
#'   alpha (active exposure coefficients), Sigma_theta, residual_df
estimate_index_mediator_model <- function(theta_A, M_A, X, Z) {
  M_A <- as.matrix(M_A)
  Z <- as.matrix(Z); q <- ncol(Z)
  N <- nrow(M_A)
  design <- cbind(1, X, Z)
  qd <- qr(design)
  if (qd$rank < ncol(design)) {
    stop("The mediator regression design is rank deficient in this training sample.")
  }
  residual_df <- N - qd$rank
  if (residual_df < 1L) stop("No residual degrees of freedom for the index variance.")
  V <- as.numeric(M_A %*% theta_A)
  co <- qr.coef(qd, V)
  e <- qr.resid(qd, V)
  sigma2_V <- sum(e^2) / residual_df
  if (!is.finite(sigma2_V) || sigma2_V <= 0) {
    stop("The projected residual variance must be positive.")
  }
  list(a0 = co[[1]], ax = co[[2]], b = as.numeric(co[2 + seq_len(q)]),
       sigma2_V = sigma2_V,
       alpha = as.numeric(qr.coef(qd, M_A)[2, ]),
       Sigma_theta = as.numeric(crossprod(qr.resid(qd, M_A), e)) / residual_df,
       residual_df = residual_df)
}


# ---------------------------------------------------------------------------
# Covariance comparison options. They define SIME-F and the
# covariance-based SIME-I comparisons; the principal index estimator uses
# estimate_index_mediator_model() instead.
# ---------------------------------------------------------------------------

#' Validate mediator covariance settings
#' cov_lambda is distinct from the SCAD tuning mu.
mediator_covariance_settings <- function(covariance, cov_lambda) {
  covariance <- match.arg(covariance, c("LW-shrinkage", "shrinkage", "diagonal",
                                      "sample", "identity"))
  if (!is.numeric(cov_lambda) || is.complex(cov_lambda) ||
      length(cov_lambda) != 1L || !is.finite(cov_lambda) ||
      cov_lambda < 0 || cov_lambda > 1) {
    stop("cov_lambda must be a single finite number between 0 and 1.")
  }
  used_lambda <- switch(covariance, identity = NA_real_, diagonal = 1, sample = 0,
                         shrinkage = cov_lambda, "LW-shrinkage" = NA_real_)
  list(covariance = covariance, cov_lambda = as.numeric(used_lambda))
}


#' Ledoit--Wolf (2004) covariance for independent, mean-zero residual contrasts
#'
#' Uses the scaled-identity target tr(S)/p * I and the estimated weight in
#' Section 3.3, equation (14), of Ledoit and Wolf (2004). Do not recenter the
#' contrasts: their conditional mean is known to be zero under the Gaussian
#' linear mediator model. Rows are observations; at least two are required.
ledoit_wolf_covariance <- function(residual_contrasts) {
  E <- as.matrix(residual_contrasts)
  N <- nrow(E); p <- ncol(E)
  if (!is.numeric(E) || is.complex(E) || N < 2L || p < 1L ||
      any(!is.finite(E))) {
    stop("LW-shrinkage requires at least two finite residual contrasts.")
  }
  residual_scale <- max(abs(E))
  if (residual_scale == 0) stop("LW-shrinkage requires positive residual variance.")
  # Scaling prevents overflow in fourth moments without changing the weight.
  E <- E / residual_scale
  S <- crossprod(E) / N
  target <- mean(diag(S))
  d2 <- sum((S - diag(target, nrow = p, ncol = p))^2) / p
  # sum_i ||e_i e_i' - S||_F^2 = sum_i ||e_i||_2^4 - N ||S||_F^2.
  # Avoid constructing N separate p-by-p outer-product matrices.
  b2 <- max(0, (sum(rowSums(E^2)^2) / N - sum(S^2)) / (N * p))
  weight <- if (d2 == 0) 1 else min(b2 / d2, 1)
  Sigma <- (1 - weight) * S
  diag(Sigma) <- diag(Sigma) + weight * target
  Sigma <- Sigma * residual_scale^2
  if (any(!is.finite(Sigma))) stop("LW-shrinkage covariance is not finite.")
  list(Sigma = Sigma, cov_lambda = weight,
       target_variance = target * residual_scale^2)
}


#' Mediator model: M_j = alpha0_j + alpha_j X + Z' beta_j + eps_j
#'
#' Fits per-mediator OLS and a common residual covariance for X=0 and X=1.
#' The residual sample covariance is S = crossprod(residuals) / n. No
#' treatment-specific covariance is fitted.
#' LW-shrinkage instead uses orthogonal residual contrasts, divides by the
#' residual degrees of freedom, and shrinks toward tr(S)/p * I.
#' @param covariance "LW-shrinkage" (default, data-adaptive Ledoit--Wolf),
#'   "shrinkage" (fixed diagonal-target shrinkage), "diagonal", "sample",
#'   or "identity".
#' @param cov_lambda Shrinkage intensity in [0,1], default 0.1:
#'   Sigma = (1-cov_lambda)*S + cov_lambda*diag(diag(S)).
#'   Fixed by the caller, not automatically tuned. Ignored for "diagonal"
#'   (effective lambda=1), "sample" (effective lambda=0), and "identity"
#'   (fixed I_p, effective lambda=NA). For "LW-shrinkage", the input is ignored
#'   and the returned weight is estimated from residual contrasts.
#'   sigma2 holds the unregularized residual variances in all modes.
#' @param allow_singular Allow a positive semidefinite sample covariance for
#'   index-only calculations. The full density ratio still requires an inverse.
#' @return List: alpha0, alpha, beta, sigma2, Sigma, chol_Sigma,
#'   covariance, cov_lambda, residual_df, cov_target_variance (LW only; otherwise
#'   NA), and covariance_diagnostics.
estimate_mediator_model <- function(M, X, Z,
                                     covariance = c("LW-shrinkage", "shrinkage", "diagonal",
                                                    "sample", "identity"),
                                     cov_lambda = 0.1, allow_singular = FALSE) {
  settings <- mediator_covariance_settings(covariance, cov_lambda)
  if (!is.logical(allow_singular) || length(allow_singular) != 1L || is.na(allow_singular)) {
    stop("allow_singular must be TRUE or FALSE.")
  }
  M <- as.matrix(M); Z <- as.matrix(Z)
  n <- nrow(M); p <- ncol(M); q <- ncol(Z)
  if (p < 1L || n < 2L || length(X) != n || nrow(Z) != n ||
      any(!is.finite(c(M, X, Z)))) {
    stop("Mediator-model inputs must be finite with matching rows and at least one mediator.")
  }
  alpha0 <- numeric(p); alpha <- numeric(p)
  beta   <- matrix(0, q, p); sigma2 <- numeric(p)
  residuals <- matrix(0, n, p)

  design <- cbind(1, X, Z)
  for (j in seq_len(p)) {
    fit_j     <- lm.fit(design, M[, j])
    co        <- fit_j$coefficients
    if (any(!is.finite(co))) {
      stop("The mediator regression design is rank deficient in this training sample.")
    }
    alpha0[j] <- co[1]
    alpha[j]  <- co[2]
    beta[, j] <- co[seq_len(q) + 2L]
    sigma2[j] <- mean(fit_j$residuals^2)
    residuals[, j] <- fit_j$residuals
  }
  if (any(!is.finite(sigma2)) || any(sigma2 <= 0)) {
    stop("Each mediator must have a positive finite residual variance.")
  }

  residual_df <- n - fit_j$rank
  cov_target_variance <- NA_real_
  if (settings$covariance == "LW-shrinkage") {
    if (residual_df < 2L) {
      stop("LW-shrinkage requires at least two residual degrees of freedom.")
    }
    # The last n-rank rows of Q'M are independent, mean-zero Gaussian vectors
    # conditional on the design. qr.qty applies Q' without forming an n-by-n Q.
    contrasts <- qr.qty(fit_j$qr, M)[seq.int(fit_j$rank + 1L, n), , drop = FALSE]
    lw <- ledoit_wolf_covariance(contrasts)
    Sigma <- lw$Sigma
    settings$cov_lambda <- lw$cov_lambda
    cov_target_variance <- lw$target_variance
    eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig) <= .Machine$double.eps * p * max(eig)) {
      stop("LW-shrinkage covariance is not numerically positive definite. ",
           "Check the residual data or use a positive fixed shrinkage weight.")
    }
    chol_Sigma <- chol(Sigma)
  } else if (settings$covariance == "identity") {
    Sigma <- chol_Sigma <- diag(p)
    eig <- rep(1, p)
  } else if (settings$cov_lambda == 1) {
    Sigma <- diag(sigma2, nrow = p, ncol = p)
    eig <- sigma2
    chol_Sigma <- diag(sqrt(sigma2), nrow = p, ncol = p)
  } else {
    if (settings$cov_lambda == 0 && p > n - fit_j$rank && !allow_singular) {
      stop("The sample residual covariance is singular: too few residual degrees of freedom. ",
           "Use covariance='shrinkage' with cov_lambda > 0, or covariance='diagonal'.")
    }
    S <- crossprod(residuals) / n
    Sigma <- (1 - settings$cov_lambda) * S
    # Keep the residual variances on the diagonal exactly, including at lambda=1.
    diag(Sigma) <- sigma2
    eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
    eig_tol <- .Machine$double.eps * p * max(eig)
    singular <- min(eig) <= eig_tol
    if (any(!is.finite(eig)) || min(eig) < -eig_tol ||
        (singular && !(allow_singular && settings$cov_lambda == 0))) {
      stop("The residual covariance is not numerically positive definite. ",
           "Increase cov_lambda with covariance='shrinkage', or use covariance='diagonal'.")
    }
    chol_Sigma <- if (singular) NULL else chol(Sigma)
  }
  if (!is.null(colnames(M))) dimnames(Sigma) <- list(colnames(M), colnames(M))

  list(alpha0 = alpha0, alpha = alpha, beta = beta, sigma2 = sigma2,
       Sigma = Sigma, chol_Sigma = chol_Sigma,
       covariance = settings$covariance, cov_lambda = settings$cov_lambda,
       residual_df = residual_df, cov_target_variance = cov_target_variance,
       covariance_diagnostics = c(min_eigen = min(eig), max_eigen = max(eig),
                                  condition_number = if (min(eig) <= .Machine$double.eps * p * max(eig)) Inf else max(eig) / min(eig)))
}


#' Whether a mediator model uses the diagonal covariance calculations
mediator_model_is_diagonal <- function(med_model) {
  is.null(med_model$Sigma) ||
    (identical(med_model$cov_lambda, 1) &&
       !identical(med_model$covariance, "LW-shrinkage")) ||
    identical(med_model$covariance, "diagonal")
}


#' Conditional variance of V = theta'M under the mediator covariance model
#' A small floor keeps the variance positive for a zero index. A model that
#' contains only sigma2 is treated as a diagonal covariance model.
mediator_index_variance <- function(theta, med_model) {
  if (mediator_model_is_diagonal(med_model)) {
    v_var <- sum(theta^2 * med_model$sigma2)
  } else {
    v_var <- as.numeric(crossprod(theta, med_model$Sigma %*% theta))
  }
  max(v_var, 1e-20)
}


#' Covariance action Sigma_eps theta under the mediator covariance model
mediator_covariance_action <- function(theta, med_model) {
  if (mediator_model_is_diagonal(med_model)) {
    theta * med_model$sigma2
  } else {
    as.numeric(med_model$Sigma %*% theta)
  }
}


#' Density ratio r(m, z) = f(m|X=0,Z) / f(m|X=1,Z)
#' under Gaussian mediators with a common residual covariance Sigma_eps
compute_density_ratio <- function(M, Z, med_model, log = FALSE) {
  M <- as.matrix(M); Z <- as.matrix(Z)
  n <- nrow(M); p <- ncol(M)

  # mu_x(z) = alpha0 + alpha*x + Z'beta
  mu0 <- outer(rep(1, n), med_model$alpha0) + Z %*% med_model$beta
  mu1 <- mu0 + outer(rep(1, n), med_model$alpha)

  if (mediator_model_is_diagonal(med_model)) {
    # Diagonal covariance (and shrinkage with lambda=1): elementwise arithmetic.
    log_r <- rowSums(
      (-(M - mu0)^2 + (M - mu1)^2) /
        (2 * matrix(med_model$sigma2, n, p, byrow = TRUE))
    )
  } else {
    # Common covariance: log r = -(m-(mu0+mu1)/2)' Sigma^{-1} alpha.
    # Solve via Cholesky rather than forming an inverse or subtracting
    # two potentially large Mahalanobis distances.
    U <- med_model$chol_Sigma
    if (is.null(U)) U <- chol(med_model$Sigma)
    precision_alpha <- backsolve(U, forwardsolve(t(U), med_model$alpha))
    log_r <- -as.numeric((M - (mu0 + mu1) / 2) %*% precision_alpha)
  }

  if (log) log_r else exp(log_r)
}


#' Index density ratio r_v(v, z) = f(V|X=0,Z) / f(V|X=1,Z)
#' under Gaussian mediators with variance theta'Sigma_eps theta and V = theta'M
compute_index_density_ratio <- function(theta, M, Z, med_model, log = FALSE) {
  M <- as.matrix(M); Z <- as.matrix(Z)
  n <- nrow(M)

  v <- as.numeric(M %*% theta)

  mu0 <- outer(rep(1, n), med_model$alpha0) + Z %*% med_model$beta
  mu1 <- mu0 + outer(rep(1, n), med_model$alpha)
  v_mu0 <- as.numeric(mu0 %*% theta)
  v_mu1 <- as.numeric(mu1 %*% theta)
  v_var <- mediator_index_variance(theta, med_model)

  log_r <- (-(v - v_mu0)^2 + (v - v_mu1)^2) / (2 * v_var)

  if (log) log_r else exp(log_r)
}


#' Gaussian tangent gradient of the index-ratio mediation score mean
#'
#' On the active coordinates,
#'   G = -cbar { alpha - (theta'alpha / theta'Sigma theta) Sigma theta },
#' with cbar = E_Z[ E{ f'(V) | X=0, Z } ]. G is orthogonal to theta when
#' theta'Sigma_theta equals sigma2_V; G_T = U'G gives the tangent coordinates.
#'
#' @param cbar Average expected link slope under the control index law
#' @param alpha Active exposure coefficients of the mediator means
#' @param alpha_index theta'alpha
#' @param sigma2_V Projected variance theta'Sigma theta
#' @param Sigma_theta Active covariance action (Sigma theta)_A
#' @param U Tangent basis from profile_score_nuisance()
#' @return Tangent gradient G_T (length s - 1)
mediation_gradient <- function(cbar, alpha, alpha_index, sigma2_V, Sigma_theta, U) {
  G <- -cbar * (alpha - (alpha_index / sigma2_V) * Sigma_theta)
  as.numeric(crossprod(U, G))
}


# ===========================================================================
# 7. INDEX TERM OVER BROADER TANGENT DIRECTIONS — inference = "broad"
# ===========================================================================
#
# The combined strategy ("link refitting and broader correction"), used by
# sime(inference = "broad"). Its two steps:
#   Link refit: the link, the nuisance projection and the
#             profile-score quantities of a fold are refitted at the fixed
#             fold direction, with the roughness parameter chosen by the
#             one-standard-error rule: select_kappa_1se(), relink_index(),
#             sime_index_folds_relink().
#   Broader correction: the active-space augmentation
#             -G_T'H_T^{-1}s_T is replaced by -a_B's_B. The profile score
#             s_B, its Gram curvature H_B and the mediation gradient G_B are
#             computed on the tangent directions of a broader coordinate set,
#             and a_B is a regularised direction approximating
#             H_B a_B = G_B: broad_tangent_set(), broad_profile_score(),
#             broad_mediation_gradient(), regularized_direction(),
#             select_direction_lambda().
# Every data-dependent choice is made on the training complement of the
# evaluation fold.

# ---------------------------------------------------------------------------
# 7.1 Link refit at a fixed direction
# ---------------------------------------------------------------------------

#' Roughness parameter by the one-standard-error rule
#'
#' Cross-validates the profile fit over a grid that starts at the GCV choice
#' and increases to an almost linear link, and returns the largest roughness
#' parameter whose cross-validated mean squared error is within se_factor
#' standard errors of the smallest one. A wiggly link that predicts no better
#' than a smoother one is replaced by the smoother one, which stabilises the
#' link derivative entering D, H_T, G_T and s_T.
#'
#' @param Y,L,u Response, linear design and standardised index (training)
#' @param spec Link specification
#' @param gcv_gamma Inflation of the effective degrees of freedom in GCV
#' @param nfolds Inner folds
#' @param se_factor Number of standard errors
#' @param ngrid Grid size
#' @return List: kappa, kappa_gcv, kappa_grid, cv_mean, cv_se
select_kappa_1se <- function(Y, L, u, spec, gcv_gamma = 1, nfolds = 5, se_factor = 1,
                             ngrid = 12) {
  N <- length(Y)
  gcv <- select_kappa(Y, L, u, spec, gcv_gamma)
  if (gcv$lambda >= 1e6) {
    return(list(kappa = gcv$kappa, kappa_gcv = gcv$kappa, kappa_grid = gcv$kappa,
                cv_mean = NA_real_, cv_se = NA_real_))
  }
  grid <- gcv$kappa * exp(seq(0, log(1e6 / gcv$lambda), length.out = ngrid))
  inner <- sample(rep(seq_len(nfolds), length.out = N))
  B <- link_spline_basis(u, spec)
  mse <- matrix(NA_real_, nfolds, ngrid)
  for (v in seq_len(nfolds)) {
    va <- which(inner == v); tr <- which(inner != v)
    for (j in seq_len(ngrid)) {
      fit <- profile_core(Y[tr], L[tr, , drop = FALSE], u[tr], spec, grid[j])
      D_va <- cbind(L[va, , drop = FALSE], sweep(B[va, , drop = FALSE], 2, fit$bbar))
      mse[v, j] <- mean((Y[va] - as.numeric(D_va %*% fit$coef))^2)
    }
  }
  cv_mean <- colMeans(mse)
  cv_se <- apply(mse, 2, sd) / sqrt(nfolds)
  best <- which.min(cv_mean)
  ok <- which(cv_mean <= cv_mean[best] + se_factor * cv_se[best])
  list(kappa = grid[max(ok)], kappa_gcv = gcv$kappa, kappa_grid = grid,
       cv_mean = cv_mean, cv_se = cv_se)
}


#' Refit the link and the profile-score quantities at a fixed direction
#'
#' Keeps the direction and the support of a Stage 1 fit and refits, on the
#' same training data, the outcome regression with another spline complexity
#' or smoothing level. The link derivative, the nuisance projection, H_T and
#' Omega_T are recomputed together from the new fit; G_T and the held-out
#' scores follow when the result is passed to sime(). A change of the link
#' cannot recover a direction that the support leaves out.
#'
#' @param idx Object of class "sime_index"
#' @param Y,X,M,Z The training data of idx
#' @param n_knots Number of link knots (NULL = keep)
#' @param knot_boundary Boundary knots (NULL = keep)
#' @param kappa Roughness parameter (NULL = chosen by kappa_rule)
#' @param kappa_rule "gcv" (generalised cross-validation, as in Stage 1) or
#'   "1se" (one-standard-error rule, select_kappa_1se())
#' @param kappa_factor Multiplier of the selected roughness parameter
#'   (> 1 smooths more); ignored when kappa is given
#' @param gcv_gamma Inflation of the effective degrees of freedom in GCV
#' @param nfolds,se_factor Settings of the one-standard-error rule
#' @return Object of class "sime_index" with the same theta and active_set
relink_index <- function(idx, Y, X, M, Z, n_knots = NULL, knot_boundary = NULL,
                         kappa = NULL, kappa_rule = c("gcv", "1se"), kappa_factor = 1,
                         gcv_gamma = 1, nfolds = 5, se_factor = 1) {
  kappa_rule <- match.arg(kappa_rule)
  if (!inherits(idx, "sime_index")) stop("idx must come from estimate_index().")
  Y <- as.numeric(Y); X <- as.numeric(X)
  M <- as.matrix(M); Z <- as.matrix(Z)
  N <- length(Y); q <- ncol(Z)
  if (N != idx$n) stop("relink_index() needs the training data of idx.")
  if (!is.numeric(kappa_factor) || length(kappa_factor) != 1L || kappa_factor <= 0) {
    stop("kappa_factor must be a single positive number.")
  }
  old <- idx$link$spec
  if (is.null(n_knots)) n_knots <- length(old$knots)
  if (is.null(knot_boundary)) knot_boundary <- max(old$knots)
  spec <- link_spline_spec(n_knots, knot_boundary)
  L <- cbind(1, X, Z)
  A <- idx$active_set
  M_A <- M[, A, drop = FALSE]
  V <- as.numeric(M_A %*% idx$theta[A])
  if (is.null(kappa)) {
    u <- (V - mean(V)) / sqrt(mean((V - mean(V))^2))
    kappa <- kappa_factor * if (kappa_rule == "gcv") {
      select_kappa(Y, L, u, spec, gcv_gamma)$kappa
    } else {
      select_kappa_1se(Y, L, u, spec, gcv_gamma, nfolds = nfolds, se_factor = se_factor)$kappa
    }
  }
  fit <- profile_fit(Y, L, V, spec, kappa = kappa)
  ps <- profile_score_nuisance(fit, idx$theta[A], M_A)
  idx$coef <- fit$coef
  idx$gamma0 <- fit$coef[1]; idx$gamma <- fit$coef[2]
  idx$delta <- fit$coef[2 + seq_len(q)]
  idx$link <- list(spec = spec, a = fit$a, bbar = fit$bbar, center = fit$center,
                   scale = fit$scale, kappa = fit$kappa, edf = fit$edf - ncol(L))
  idx$residuals <- fit$residuals
  idx$loss <- fit$loss
  idx$profile_score <- ps
  h_eigen <- c(NA_real_, NA_real_)
  if (!is.null(ps)) {
    h_eigen <- range(eigen(ps$H, symmetric = TRUE, only.values = TRUE)$values)
    Hinv <- tryCatch(solve(ps$H), error = function(e) NULL)
    idx$theta_se[A] <- if (is.null(Hinv)) NA_real_ else
      sqrt(pmax(diag(ps$U %*% Hinv %*% ps$Omega %*% Hinv %*% t(ps$U)), 0) / N)
  }
  idx$diagnostics$kappa <- fit$kappa
  idx$diagnostics$link_edf <- fit$edf - ncol(L)
  idx$diagnostics$H_min_eigen <- h_eigen[1]
  idx$diagnostics$H_max_eigen <- h_eigen[2]
  idx
}


#' Refit the link in every fold of a Stage 1 object
#'
#' @param index_fits Output of sime_index_folds() computed on these data
#' @param Y,X,M,Z The data of index_fits
#' @param ... Link settings of relink_index()
#' @return Object of class "sime_index_folds" with the same folds and
#'   directions
sime_index_folds_relink <- function(index_fits, Y, X, M, Z, ...) {
  if (!inherits(index_fits, "sime_index_folds")) {
    stop("index_fits must come from sime_index_folds().")
  }
  Y <- as.numeric(Y); X <- as.numeric(X)
  M <- as.matrix(M); Z <- as.matrix(Z)
  signature <- c(n = length(Y), p = ncol(M), q = ncol(Z), Y = sum(Y), X = sum(X),
                 M = sum(M), Z = sum(Z))
  if (!isTRUE(all.equal(signature, index_fits$signature))) {
    stop("index_fits was computed on different data.")
  }
  for (k in seq_along(index_fits$fits)) {
    tr <- which(index_fits$folds != k)
    index_fits$fits[[k]] <- relink_index(index_fits$fits[[k]], Y[tr], X[tr],
                                         M[tr, , drop = FALSE], Z[tr, , drop = FALSE], ...)
  }
  if (!is.null(index_fits$descriptive)) {
    index_fits$descriptive <- relink_index(index_fits$descriptive, Y, X, M, Z, ...)
  }
  index_fits$link_settings <- list(...)
  index_fits
}


# ---------------------------------------------------------------------------
# 7.2 Training-fold profile score in mediator coordinates
# ---------------------------------------------------------------------------

#' Profile design, residuals and link slope of a fitted index at given data
#'
#' @param idx Object of class "sime_index"
#' @param Y,X,M,Z Data (Y may be NULL)
#' @return List: V, D = (1, X, Z, centred link basis), fp = f'(V), eta
profile_design <- function(idx, Y, X, M, Z) {
  link <- idx$link
  A <- idx$active_set
  V <- as.numeric(as.matrix(M)[, A, drop = FALSE] %*% idx$theta[A])
  u <- (V - link$center) / link$scale
  D <- cbind(1, X, as.matrix(Z), sweep(link_spline_basis(u, link$spec), 2, link$bbar))
  list(V = V, D = D,
       fp = as.numeric(link_spline_basis(u, link$spec, 1L) %*% link$a) / link$scale,
       eta = if (is.null(Y)) NULL else as.numeric(Y - D %*% idx$coef))
}

#' Cholesky factor of the penalised normal matrix of the profile design
#'
#' The same roughness penalty as in profile_core(), so projections onto the
#' profile design agree with those of profile_score_nuisance().
profile_design_chol <- function(D, link) {
  nb <- link$spec$n_basis
  bi <- ncol(D) - nb + seq_len(nb)
  A <- crossprod(D)
  A[bi, bi] <- A[bi, bi] + nrow(D) * link$kappa * link$spec$R
  chol(A)
}


#' Score statistics of all mediators at a fitted direction (training data)
#'
#' For mediator j the profile score of the coordinate direction e_j is
#' s_j = -2 eta D_j, with D_j = f'(V) Mres_j minus its projection onto the
#' profile design and Mres_j the residual of M_j from the regression on the
#' index. The statistic is sum_i eta_i D_ij / sqrt(sum_i eta_i^2 D_ij^2). It
#' is zero in expectation when no index weight is missing on mediator j, and
#' ranks the mediators that the fitted direction leaves out.
#'
#' @param idx Object of class "sime_index" fitted on these data
#' @param Y,X,M,Z Training data
#' @return Vector of length ncol(M)
tangent_score_statistics <- function(idx, Y, X, M, Z) {
  M <- as.matrix(M)
  pd <- profile_design(idx, Y, X, M, Z)
  Mc <- sweep(M, 2, colMeans(M))
  Vc <- pd$V - idx$link$center
  Tm <- (Mc - outer(Vc, as.numeric(crossprod(Mc, Vc)) / sum(Vc^2))) * pd$fp
  U <- profile_design_chol(pd$D, idx$link)
  Dhat <- Tm - pd$D %*% backsolve(U, backsolve(U, crossprod(pd$D, Tm), transpose = TRUE))
  w <- Dhat * pd$eta
  den <- sqrt(colSums(w^2))
  ifelse(den > 0, colSums(w) / den, 0)
}


# ---------------------------------------------------------------------------
# 7.3 Broader tangent directions: coordinate set, profile score and gradient
# ---------------------------------------------------------------------------

#' Broader coordinate set for the tangent correction (training data)
#'
#' The set always contains the active set of the fitted direction.
#'   "all":      every mediator;
#'   "screened": the screened support of the working-LASSO step;
#'   "score":    the mediators with the largest absolute score statistics;
#'   a vector of mediator indices chosen without the data at hand.
#' With broad_max, the mediators outside the active set are limited to those
#' with the largest statistics.
#'
#' @param idx Object of class "sime_index" fitted on these data
#' @param Y,X,M,Z Training data
#' @param broad Rule, or mediator indices
#' @param broad_max Largest set (NULL = no limit for "all", "screened" and
#'   given indices, 2 floor(sqrt(N)) for "score")
#' @return Sorted mediator indices
broad_tangent_set <- function(idx, Y, X, M, Z, broad = c("all", "screened", "score"),
                              broad_max = NULL) {
  p <- ncol(as.matrix(M))
  A <- idx$active_set
  if (is.numeric(broad)) {
    if (anyNA(broad) || any(broad < 1) || any(broad > p)) stop("broad must index columns of M.")
    set <- union(A, as.integer(broad))
  } else {
    broad <- match.arg(broad)
    if (broad == "score" && is.null(broad_max)) broad_max <- 2 * floor(sqrt(length(Y)))
    set <- switch(broad, all = seq_len(p), screened = union(A, idx$screened_set),
                  score = seq_len(p))
  }
  if (!is.null(broad_max) && length(set) > max(broad_max, length(A))) {
    stat <- tangent_score_statistics(idx, Y, X, M, Z)
    extra <- setdiff(set, A)
    keep <- max(as.integer(broad_max) - length(A), 0L)
    set <- c(A, extra[order(abs(stat[extra]), decreasing = TRUE)][seq_len(keep)])
  }
  sort(set)
}


#' Training-fold profile score on a broader coordinate set
#'
#' The tangent space at the fitted direction, within the coordinates of set,
#' is parametrised by W = diag(U, I): U is the tangent basis of the active
#' coordinates (profile_score_nuisance()) and every added coordinate is a
#' tangent direction of its own, because the direction is zero there. With
#' Mres the mediators residualised on the index,
#'   D_B = f'(V) W'Mres - Pi{f'(V) W'Mres},  s_B = -2 eta D_B,
#'   H_B = 2 E(D_B D_B'),
#' and Pi the fitted projection onto the profile design. When set is the
#' active set this is the profile score of profile_score_nuisance().
#'
#' @param idx Object of class "sime_index" fitted on these data
#' @param set Coordinate set containing idx$active_set
#' @param Y,X,M,Z Training data
#' @return List: set (active coordinates first), n_active_dir (number of
#'   tangent directions of the active block), W, m_center, slope_V, Gamma,
#'   Dhat (training values of D_B), H
broad_profile_score <- function(idx, set, Y, X, M, Z) {
  A <- idx$active_set
  if (!all(A %in% set)) stop("set must contain the active set.")
  new <- sort(setdiff(set, A))
  set <- c(A, new)
  s <- length(A); m <- length(new)
  U <- if (s >= 2L) idx$profile_score$U else matrix(0, s, 0)
  W <- rbind(cbind(U, matrix(0, s, m)), cbind(matrix(0, m, ncol(U)), diag(m)))
  pd <- profile_design(idx, Y, X, M, Z)
  M_B <- as.matrix(M)[, set, drop = FALSE]
  m_center <- colMeans(M_B)
  Mc <- sweep(M_B, 2, m_center)
  Vc <- pd$V - idx$link$center
  slope_V <- as.numeric(crossprod(Mc, Vc)) / sum(Vc^2)
  out <- list(set = set, n_active_dir = ncol(U), W = W, m_center = m_center, slope_V = slope_V)
  Tm <- tangent_columns(Mc - outer(Vc, slope_V), out) * pd$fp
  R <- profile_design_chol(pd$D, idx$link)
  Gamma <- backsolve(R, backsolve(R, crossprod(pd$D, Tm), transpose = TRUE))
  Dhat <- Tm - pd$D %*% Gamma
  c(out, list(Gamma = Gamma, Dhat = Dhat, H = 2 * crossprod(Dhat) / nrow(Dhat)))
}


#' Product Mres %*% W for W = diag(U, I): only the active block is rotated
tangent_columns <- function(M_res, bps) {
  s <- nrow(bps$W) - (ncol(bps$W) - bps$n_active_dir)
  cbind(M_res[, seq_len(s), drop = FALSE] %*% bps$W[seq_len(s), seq_len(bps$n_active_dir), drop = FALSE],
        M_res[, -seq_len(s), drop = FALSE])
}


#' Held-out profile score s_B(O) = -2 eta D_B(O) on the broader set
#'
#' @param bps Output of broad_profile_score()
#' @param idx The training-fold index fit
#' @param Y,X,M,Z Evaluation data
#' @return n_eval x ncol(bps$W) matrix
broad_profile_score_eval <- function(bps, idx, Y, X, M, Z) {
  pd <- profile_design(idx, Y, X, M, Z)
  M_res <- sweep(as.matrix(M)[, bps$set, drop = FALSE], 2, bps$m_center) -
    outer(pd$V - idx$link$center, bps$slope_V)
  -2 * pd$eta * (tangent_columns(M_res, bps) * pd$fp - pd$D %*% bps$Gamma)
}


#' Gaussian mediation gradient on a broader coordinate set (training data)
#'
#' G_B = W'[-cbar {alpha_B - (theta'alpha / theta'Sigma theta) (Sigma theta)_B}],
#' with the exposure coefficients and the covariance action of every
#' coordinate of the set and cbar the average expected link slope under the
#' control index law, computed as in sime().
#'
#' @param idx The training-fold index fit
#' @param bps Output of broad_profile_score()
#' @param X,M,Z Training exposure, mediators and covariates
#' @param control Output of sime_control()
#' @param rows Optional subset of training rows for the mediator regressions
#' @param cbar Optional expected link slope (computed when NULL)
#' @return List: G (length ncol(bps$W)), cbar
broad_mediation_gradient <- function(idx, bps, X, M, Z, control, rows = NULL,
                                     cbar = NULL) {
  M <- as.matrix(M); Z <- as.matrix(Z)
  A <- idx$active_set
  theta_B <- c(idx$theta[A], rep(0, length(bps$set) - length(A)))
  if (is.null(cbar)) {
    im <- estimate_index_mediator_model(idx$theta[A], M[, A, drop = FALSE], X, Z)
    V <- as.numeric(M[, A, drop = FALSE] %*% idx$theta[A])
    sd_V <- sqrt(im$sigma2_V)
    m0 <- im$a0 + as.numeric(Z %*% im$b)
    N <- length(X)
    n_grid <- max(control$grid_min, ceiling(control$grid_rate * N^(1 / 3)))
    grid <- make_link_grid(idx$link,
                           lower = min(V, m0 + min(im$ax, 0) - control$grid_tail * sd_V),
                           upper = max(V, m0 + max(im$ax, 0) + control$grid_tail * sd_V),
                           n_grid = n_grid)
    pick <- unique(round(seq(1, N, length.out = min(N, control$gradient_points))))
    cbar <- mean(gaussian_link_integral(grid, m0[pick], sd_V, slope = TRUE))
  }
  if (is.null(rows)) rows <- seq_along(X)
  im <- estimate_index_mediator_model(theta_B, M[rows, bps$set, drop = FALSE],
                                      X[rows], Z[rows, , drop = FALSE])
  G <- -cbar * (im$alpha - (im$ax / im$sigma2_V) * im$Sigma_theta)
  list(G = as.numeric(crossprod(bps$W, G)), cbar = cbar)
}


# ---------------------------------------------------------------------------
# 7.4 Regularised direction approximating H_B a_B = G_B
# ---------------------------------------------------------------------------

#' Reduced form of the direction problem a'Ha / 2 - G'a + penalty
#'
#' The coordinates with penalized = FALSE are free. They are eliminated
#' (Schur complement), and the penalised coordinates are put on the scale of
#' unit curvature, so one penalty level is comparable across coordinates.
#'
#' @param H Symmetric nonnegative definite matrix
#' @param G Vector
#' @param penalized Logical vector; FALSE marks free coordinates
#' @return List: S and g (standardised reduced problem), sc (scales), Kf
#'   (free-block solutions), fr, pe, lambda_max
direction_problem <- function(H, G, penalized = rep(TRUE, length(G))) {
  H <- as.matrix(H); G <- as.numeric(G)
  d <- length(G)
  if (nrow(H) != d || ncol(H) != d || length(penalized) != d) {
    stop("H, G and penalized must have matching dimensions.")
  }
  fr <- which(!penalized); pe <- which(penalized)
  Kf <- NULL
  if (length(fr)) {
    eig <- eigen((H[fr, fr, drop = FALSE] + t(H[fr, fr, drop = FALSE])) / 2, symmetric = TRUE)
    keep <- eig$values > 1e-10 * max(eig$values, 0)
    Q <- eig$vectors[, keep, drop = FALSE]
    Kf <- Q %*% (crossprod(Q, cbind(G[fr], H[fr, pe, drop = FALSE])) / eig$values[keep])
  }
  S <- H[pe, pe, drop = FALSE]; g <- G[pe]
  if (length(fr) && length(pe)) {
    S <- S - H[pe, fr, drop = FALSE] %*% Kf[, -1, drop = FALSE]
    g <- g - as.numeric(H[pe, fr, drop = FALSE] %*% Kf[, 1])
  }
  S <- (S + t(S)) / 2
  sc <- sqrt(pmax(diag(S), 0))
  sc[sc <= 1e-12 * max(sc, 1e-300)] <- 1
  list(S = S / outer(sc, sc), g = g / sc, sc = sc, Kf = Kf, fr = fr, pe = pe, d = d,
       lambda_max = if (length(pe)) max(abs(g / sc)) else 0)
}

#' Solve the reduced direction problem at one penalty level
#'
#' "lasso": coordinate descent on an active set that grows by the coordinates
#' violating the stationarity condition |g_j - (S b)_j| <= lambda. The search
#' stops, with saturated = TRUE, when more than max_selected coordinates
#' would enter. relax = TRUE then solves the unpenalised system on the
#' selected coordinates. "ridge": closed form.
#'
#' @return List: b (standardised penalised part), saturated
direction_solve <- function(prob, lambda, penalty = "lasso", relax = FALSE, start = NULL,
                            max_selected = Inf, ridge_eps = 1e-8, max_iter = 500,
                            tol = 1e-9) {
  S <- prob$S; g <- prob$g
  m <- length(g)
  if (!m) return(list(b = numeric(0), saturated = FALSE))
  if (penalty == "ridge") {
    if (is.null(prob$eigen)) prob$eigen <- eigen(S, symmetric = TRUE)
    e <- prob$eigen
    return(list(b = as.numeric(e$vectors %*% (crossprod(e$vectors, g) /
                                               (pmax(e$values, 0) + lambda + ridge_eps))),
                saturated = FALSE))
  }
  if (lambda == 0 && m <= max_selected) {
    # no penalty: the linear system itself
    return(list(b = as.numeric(solve(S + diag(ridge_eps, m), g)), saturated = FALSE))
  }
  b <- if (is.null(start)) numeric(m) else as.numeric(start)
  r <- g - as.numeric(S %*% b)
  saturated <- FALSE
  for (outer in seq_len(max_iter)) {
    viol <- which(b == 0 & abs(r) > lambda)
    if (outer > 1L && !length(viol)) break
    act <- sort(c(which(b != 0), viol))
    if (!length(act)) break
    if (length(act) > max_selected) {
      saturated <- TRUE
      break
    }
    Sa <- S[act, act, drop = FALSE]
    ba <- b[act]; ra <- r[act]
    for (it in seq_len(max_iter)) {
      change <- 0
      for (j in seq_along(act)) {
        zj <- ra[j] + Sa[j, j] * ba[j]
        new <- sign(zj) * max(abs(zj) - lambda, 0) / (Sa[j, j] + ridge_eps)
        delta <- new - ba[j]
        if (delta != 0) {
          ra <- ra - delta * Sa[, j]
          ba[j] <- new
          change <- max(change, abs(delta))
        }
      }
      if (change < tol) break
    }
    b[act] <- ba
    r <- g - as.numeric(S[, act, drop = FALSE] %*% ba)
  }
  if (relax && any(b != 0)) {
    sel <- which(b != 0)
    b[sel] <- as.numeric(solve(S[sel, sel, drop = FALSE] + diag(ridge_eps, length(sel)), g[sel]))
  }
  list(b = b, saturated = saturated)
}

#' Direction in the original coordinates from a reduced solution
direction_expand <- function(prob, b) {
  a <- numeric(prob$d)
  a[prob$pe] <- b / prob$sc
  if (length(prob$fr)) {
    a[prob$fr] <- prob$Kf[, 1] -
      if (length(prob$pe)) as.numeric(prob$Kf[, -1, drop = FALSE] %*% a[prob$pe]) else 0
  }
  a
}


#' Regularised direction a approximating H a = G
#'
#' Minimises a'Ha / 2 - G'a + lambda sum_j pen_j(a_j) over a, with the
#' penalised coordinates on the scale of unit curvature (direction_problem()).
#'   "lasso": pen_j = |a_j|; relax = TRUE refits the selected coordinates
#'            without penalty, which removes their shrinkage.
#'   "ridge": pen_j = a_j^2 / 2.
#' ridge_eps adds a small quadratic term that keeps the problem bounded when
#' H is singular (more directions than training observations).
#'
#' @param H Symmetric nonnegative definite matrix
#' @param G Vector
#' @param lambda Penalty level on the standardised scale (>= 0)
#' @param penalized Logical vector; FALSE marks free coordinates
#' @param penalty "lasso" or "ridge"
#' @param relax Refit the selected lasso coordinates without penalty
#' @param max_selected Largest number of nonzero penalised coordinates
#' @return List: a, selected (penalised coordinates with a nonzero entry),
#'   lambda, lambda_max, saturated
regularized_direction <- function(H, G, lambda, penalized = rep(TRUE, length(G)),
                                  penalty = c("lasso", "ridge"), relax = FALSE,
                                  max_selected = Inf, ridge_eps = 1e-8) {
  penalty <- match.arg(penalty)
  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0) {
    stop("lambda must be a single nonnegative number.")
  }
  prob <- direction_problem(H, G, penalized)
  sol <- direction_solve(prob, lambda, penalty = penalty, relax = relax,
                         max_selected = max_selected, ridge_eps = ridge_eps)
  list(a = direction_expand(prob, sol$b), selected = prob$pe[sol$b != 0],
       lambda = lambda, lambda_max = prob$lambda_max, saturated = sol$saturated)
}


#' Penalty level of the regularised direction by cross-validation
#'
#' Splits the training sample into inner folds. For each inner fold, H and G
#' are computed without it and the directions of the whole lambda grid are
#' scored on it by the loss a'Ha / 2 - G'a, whose population minimiser solves
#' H a = G. The nuisance projection and the link are those of the complete
#' training sample. The lasso grid runs from the smallest level that selects
#' no added coordinate down to lambda_ratio times that level and stops where
#' more than max_selected coordinates would enter.
#'
#' @param idx,bps Training-fold index fit and broad profile score
#' @param X,M,Z Training data
#' @param control Output of sime_control()
#' @param cbar Expected link slope of the training sample
#' @param penalized,penalty,relax,max_selected See regularized_direction()
#' @param nlambda,lambda_ratio Grid size and ratio of its smallest to its
#'   largest value
#' @param nfolds Inner folds
#' @return List: lambda, lambda_grid, cv_loss
select_direction_lambda <- function(idx, bps, X, M, Z, control, cbar, penalized,
                                    penalty = "lasso", relax = FALSE, max_selected = Inf,
                                    nlambda = 15, lambda_ratio = 0.5, nfolds = 5) {
  N <- nrow(bps$Dhat)
  inner <- sample(rep(seq_len(nfolds), length.out = N))
  if (penalty == "ridge") {
    # unit curvature: lambda = 1 doubles the curvature of an added coordinate
    grid <- 100 * exp(seq(0, log(1e-4), length.out = nlambda))
  } else {
    G <- broad_mediation_gradient(idx, bps, X, M, Z, control, cbar = cbar)$G
    top <- direction_problem(bps$H, G, penalized)$lambda_max
    if (!is.finite(top) || top <= 0) return(list(lambda = 0, lambda_grid = 0, cv_loss = 0))
    grid <- top * exp(seq(0, log(lambda_ratio), length.out = nlambda))
  }
  loss <- matrix(NA_real_, nfolds, nlambda)
  for (v in seq_len(nfolds)) {
    va <- which(inner == v); tr <- which(inner != v)
    H_va <- 2 * crossprod(bps$Dhat[va, , drop = FALSE]) / length(va)
    H_tr <- (N * bps$H - length(va) * H_va) / length(tr)
    G_tr <- broad_mediation_gradient(idx, bps, X, M, Z, control, rows = tr, cbar = cbar)$G
    G_va <- tryCatch(broad_mediation_gradient(idx, bps, X, M, Z, control, rows = va,
                                              cbar = cbar)$G, error = function(e) NULL)
    if (is.null(G_va)) next
    prob <- direction_problem(H_tr, G_tr, penalized)
    if (penalty == "ridge") prob$eigen <- eigen(prob$S, symmetric = TRUE)
    start <- NULL
    for (l in seq_len(nlambda)) {
      sol <- direction_solve(prob, grid[l], penalty = penalty, start = start,
                             max_selected = max_selected)
      if (sol$saturated) break
      start <- sol$b
      b <- sol$b
      if (relax && penalty == "lasso" && any(b != 0)) {
        sel <- which(b != 0)
        b[sel] <- as.numeric(solve(prob$S[sel, sel, drop = FALSE] + diag(1e-8, length(sel)),
                                   prob$g[sel]))
      }
      a <- direction_expand(prob, b)
      loss[v, l] <- sum(a * (H_va %*% a)) / 2 - sum(G_va * a)
    }
  }
  # levels reached in every inner fold
  cv <- colMeans(loss)
  if (all(is.na(cv))) return(list(lambda = grid[1], lambda_grid = grid, cv_loss = cv))
  list(lambda = grid[which.min(cv)], lambda_grid = grid, cv_loss = cv)
}


# ---------------------------------------------------------------------------
# 7.5 Settings and the correction of one fold
# ---------------------------------------------------------------------------

#' Settings of inference = "broad" in sime()
#'
#' The defaults give the combined strategy: link refit by the
#' one-standard-error rule, then a lasso-regularised correction over the
#' tangent directions of all mediators.
#'
#' @param relink "1se": before the correction, refit the link, the nuisance
#'   projection and the profile-score quantities of every fold at its fixed
#'   direction, with the roughness parameter chosen by the one-standard-error
#'   rule (relink_index()); this replaces the Stage 1 roughness parameter.
#'   "none": keep the links of the Stage 1 fits, for example fits already
#'   passed through sime_index_folds_relink().
#' @param kappa_folds,kappa_se Inner folds and number of standard errors of
#'   the one-standard-error rule.
#' @param broad,broad_max Broader coordinate set; see broad_tangent_set().
#' @param penalty "lasso" or "ridge" penalty on the added coordinates.
#' @param lambda Penalty level on the standardised scale (NULL = inner
#'   cross-validation in every training fold).
#' @param relax Refit the selected lasso coordinates without penalty.
#' @param penalize_active Also penalise the tangent directions of the active
#'   set. They are free by default, so the active-space augmentation is
#'   nested: with the active set as broad set the two coincide.
#' @param max_selected Largest number of added coordinates with a nonzero
#'   lasso entry (NULL = 2 floor(sqrt(N)) in a training sample of size N).
#' @param nlambda,lambda_ratio,lambda_folds Cross-validation of the penalty
#'   level: grid size, ratio of the smallest to the largest value, inner
#'   folds.
sime_broad_control <- function(relink = c("1se", "none"), kappa_folds = 5, kappa_se = 1,
                               broad = c("all", "screened", "score"), broad_max = NULL,
                               penalty = c("lasso", "ridge"), lambda = NULL,
                               relax = TRUE, penalize_active = FALSE,
                               max_selected = NULL, nlambda = 15,
                               lambda_ratio = 0.5, lambda_folds = 5) {
  relink <- match.arg(relink)
  if (!is.numeric(broad)) broad <- match.arg(broad)
  penalty <- match.arg(penalty)
  one_number <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!flag(relax) || !flag(penalize_active)) {
    stop("relax and penalize_active must be TRUE or FALSE.")
  }
  if (!is.null(lambda) && (!one_number(lambda) || !is.finite(lambda) || lambda < 0)) {
    stop("lambda must be a single nonnegative number.")
  }
  if ((!is.null(broad_max) && (!one_number(broad_max) || broad_max < 0)) ||
      (!is.null(max_selected) && (!one_number(max_selected) || max_selected < 0)) ||
      !one_number(kappa_folds) || kappa_folds < 2 ||
      !one_number(kappa_se) || kappa_se < 0 ||
      !one_number(nlambda) || nlambda < 1 ||
      !one_number(lambda_ratio) || lambda_ratio <= 0 || lambda_ratio > 1 ||
      !one_number(lambda_folds) || lambda_folds < 2) {
    stop("Invalid numerical setting in sime_broad_control().")
  }
  list(relink = relink, kappa_folds = kappa_folds, kappa_se = kappa_se,
       broad = broad, broad_max = broad_max, penalty = penalty, lambda = lambda,
       relax = relax, penalize_active = penalize_active, max_selected = max_selected,
       nlambda = nlambda, lambda_ratio = lambda_ratio, lambda_folds = lambda_folds)
}


#' Regularised broad-tangent correction of one fold
#'
#' On the training complement: the broader coordinate set, s_B, H_B, G_B and
#' the regularised direction a_B. On the held-out fold: the correction
#' -a_B's_B(O_i) that replaces the active-space augmentation.
#'
#' @param idx Training-fold index fit
#' @param Y,X,M,Z Complete data
#' @param tr,te Training and held-out rows
#' @param cbar Expected link slope of the training sample, as in sime()
#' @param control Output of sime_control()
#' @param settings Output of sime_broad_control()
#' @param fold Fold label used in warnings
#' @return List: correction (held-out values), selected (mediators outside
#'   the active set with a nonzero entry of a_B), n_broad, lambda, n_selected,
#'   saturated, G_norm, a_norm
broad_correction_fold <- function(idx, Y, X, M, Z, tr, te, cbar, control, settings,
                                  fold = NA) {
  Y_tr <- Y[tr]; X_tr <- X[tr]
  M_tr <- M[tr, , drop = FALSE]; Z_tr <- Z[tr, , drop = FALSE]
  set <- broad_tangent_set(idx, Y_tr, X_tr, M_tr, Z_tr, broad = settings$broad,
                           broad_max = settings$broad_max)
  bps <- broad_profile_score(idx, set, Y_tr, X_tr, M_tr, Z_tr)
  d <- ncol(bps$W)
  out <- list(correction = numeric(length(te)), selected = integer(0),
              n_broad = length(set), lambda = NA_real_, n_selected = 0L,
              saturated = FALSE, G_norm = NA_real_, a_norm = NA_real_)
  if (d == 0L) return(out)
  G <- broad_mediation_gradient(idx, bps, X_tr, M_tr, Z_tr, control, cbar = cbar)$G
  penalized <- rep(TRUE, d)
  if (!settings$penalize_active) penalized[seq_len(bps$n_active_dir)] <- FALSE
  cap <- if (is.null(settings$max_selected)) 2 * floor(sqrt(length(tr))) else
    settings$max_selected
  lam <- 0
  if (any(penalized)) {
    lam <- if (!is.null(settings$lambda)) settings$lambda else
      select_direction_lambda(idx, bps, X_tr, M_tr, Z_tr, control, cbar, penalized,
                              penalty = settings$penalty, relax = settings$relax,
                              max_selected = cap, nlambda = settings$nlambda,
                              lambda_ratio = settings$lambda_ratio,
                              nfolds = settings$lambda_folds)$lambda
  }
  dir <- regularized_direction(bps$H, G, lam, penalized = penalized,
                               penalty = settings$penalty, relax = settings$relax,
                               max_selected = cap)
  if (dir$saturated) {
    warning("Fold ", fold, ": lambda admits more than ", cap, " added coordinates; ",
            "the direction uses those found before the limit.")
  }
  s_B <- broad_profile_score_eval(bps, idx, Y[te], X[te], M[te, , drop = FALSE],
                                  Z[te, , drop = FALSE])
  new <- dir$selected[dir$selected > bps$n_active_dir] - bps$n_active_dir
  out$correction <- -as.numeric(s_B %*% dir$a)
  out$selected <- bps$set[length(idx$active_set) + new]
  out$lambda <- lam
  out$n_selected <- length(new)
  out$saturated <- dir$saturated
  out$G_norm <- sqrt(sum(G^2))
  out$a_norm <- sqrt(sum(dir$a^2))
  out
}


# ===========================================================================
# 8. STAGE 3 — EFFECT SCORES
# ===========================================================================

#' Multiply robust score of theta_0 = E[Y(1, M(0))]
#' via the efficient influence function of Tchetgen & Shpitser (2012)
#'
#' IF(O) = phi(0,Z)
#'       + X/pi(Z) * r(M,Z) * {Y - mu(1,M,Z)}
#'       + (1-X)/(1-pi(Z)) * {mu(1,M,Z) - phi(0,Z)}
#'
#' @param Y,X Observed outcome and treatment
#' @param pi_hat Propensity P(X=1|Z)
#' @param mu1_hat Outcome regression mu(1, M_i, Z_i)
#' @param phi0_hat Blended outcome phi(0, Z_i)
#' @param r_hat Density ratio (full or index)
#' @return List: estimate, IF (uncentred score values)
mr_theta0 <- function(Y, X, pi_hat, mu1_hat, phi0_hat, r_hat) {
  IF_vals <- phi0_hat +
    (X / pi_hat) * r_hat * (Y - mu1_hat) +
    ((1 - X) / (1 - pi_hat)) * (mu1_hat - phi0_hat)
  list(estimate = mean(IF_vals), IF = IF_vals)
}


#' Standard AIPW estimator of delta_x = E[Y(x)]
#'
#' @param Y,X Observed outcome and treatment
#' @param pi_hat Propensity
#' @param xi_hat Conditional mean E[Y | X=x_val, Z]
#' @param x_val 0 or 1
#' @return List: estimate, IF
aipw_delta <- function(Y, X, pi_hat, xi_hat, x_val) {
  if (x_val == 1) {
    IF_vals <- xi_hat + (X / pi_hat) * (Y - xi_hat)
  } else {
    IF_vals <- xi_hat + ((1 - X) / (1 - pi_hat)) * (Y - xi_hat)
  }
  list(estimate = mean(IF_vals), IF = IF_vals)
}


# ===========================================================================
# 9. MAIN WRAPPER — sime()
# ===========================================================================

#' Sparse Single-Index Mediation Estimator (SIME)
#'
#' Fully cross-fitted pipeline: for every fold, the index, the link and all
#' nuisance components are fitted on the training complement and the scores
#' are evaluated on the held-out observations. The principal estimator is the
#' index-ratio estimator with projected residual variance and profile-score
#' augmentation; its standard errors come from the complete augmented scores,
#' which include the effect--index covariance.
#'
#' @param Y  Response vector (n)
#' @param X  Binary treatment vector (n)
#' @param M  Mediator matrix (n x p)
#' @param Z  Covariate matrix (n x q)
#' @param K  Number of cross-fitting folds (default 5)
#' @param ratio_type "index" (principal; one-dimensional ratio of theta'M) or
#'        "full" (SIME-F comparator; full mediator density ratio).
#' @param covariance "projected" (default for the index ratio: scalar
#'   projected residual variance with degrees-of-freedom correction), or a
#'   covariance comparison option "LW-shrinkage" (default for the full
#'   ratio), "shrinkage", "diagonal", "sample", "identity". The full ratio
#'   needs a covariance matrix and does not accept "projected".
#' @param cov_lambda Fixed shrinkage intensity in [0,1] for
#'   covariance="shrinkage"; separate from the SCAD tuning.
#' @param augment Add the profile-score augmentation to the index-ratio
#'   score. Not used for the full ratio (zero population index gradient) or
#'   for a fixed known index.
#' @param oracle_set If non-NULL, the candidate index support; screening is
#'   skipped in every fold (support oracle). The index is still estimated.
#' @param fixed_theta If non-NULL, a known index direction used in every fold
#'   (fixed-index benchmark, unaugmented).
#' @param trim Propensity trimming bound (default 0.01)
#' @param folds Optional fold labels 1..K; overrides K
#' @param index_fits Optional output of sime_index_folds() computed on the
#'   same data; its folds and fold-specific indices are reused, so
#'   K, folds, oracle_set, fixed_theta and control are taken from it.
#' @param descriptive_fit Also fit Stage 1 on the full sample for reporting.
#'   theta, active_set and gamma then describe that fit; it does not enter
#'   the effect estimator.
#' @param control Output of sime_control()
#' @param verbose Print progress messages
#' @param inference How the index-estimation term of the augmented score is
#'   computed.
#'   "broad" (default; the combined strategy, the principal estimator): the link,
#'   the nuisance projection and the profile-score quantities of every fold
#'   are first refitted at the fixed fold direction with the roughness
#'   parameter chosen by the one-standard-error rule; the index term is then
#'   the regularised correction -a_B's_B over the tangent directions of a
#'   broader coordinate set (all mediators by default), which can restore
#'   directions that the screening or the SCAD refit left out. Available for the
#'   principal estimator: index ratio, projected residual variance, estimated
#'   index; when inference is not supplied and the call asks for something
#'   else (ratio_type = "full", a covariance option other than "projected",
#'   augment = FALSE, or a fixed known index), the default falls back to
#'   "active", and requesting "broad" explicitly there is an error. The inner
#'   folds of both steps are random, so set the seed before the call for
#'   reproducible results. The descriptive full-sample fit keeps its Stage 1
#'   link.
#'   "active": the profile-score augmentation -G_T'H_T^{-1}s_T on the tangent
#'   space of the fitted active set, with the Stage 1 link.
#' @param broad_control Output of sime_broad_control(); used only by
#'   inference = "broad".
#' @return Object of class "sime" with NDE, NIE, TE, SEs, CIs, the
#'   unaugmented benchmarks, fold-specific indices, diagnostics and the
#'   Stage 1 fits (index_fits). With inference = "broad", also the mediators
#'   added to the correction in each fold (selected_folds), the benchmarks
#'   with the active-space augmentation at the same links (NDE_active,
#'   NIE_active, their standard errors and intervals), and the fold links
#'   used (index_fits holds the refitted fits).
sime <- function(Y, X, M, Z, K = 5, ratio_type = c("index", "full"),
                 covariance = NULL, cov_lambda = 0.1, augment = TRUE,
                 oracle_set = NULL, fixed_theta = NULL, trim = 0.01,
                 folds = NULL, index_fits = NULL, descriptive_fit = TRUE,
                 control = sime_control(), verbose = FALSE,
                 inference = c("broad", "active"),
                 broad_control = sime_broad_control()) {

  ratio_type <- match.arg(ratio_type)
  options <- c("projected", "LW-shrinkage", "shrinkage", "diagonal", "sample", "identity")
  if (is.null(covariance)) {
    covariance <- if (ratio_type == "index") "projected" else "LW-shrinkage"
  }
  covariance <- match.arg(covariance, options)
  if (ratio_type == "full" && covariance == "projected") {
    stop("The full density ratio needs a covariance matrix; ",
         "covariance='projected' is available only with ratio_type='index'.")
  }
  projected <- covariance == "projected"
  settings <- if (projected) list(covariance = "projected", cov_lambda = NA_real_) else
    mediator_covariance_settings(covariance, cov_lambda)
  if (projected) mediator_covariance_settings("sample", cov_lambda)   # validate cov_lambda
  if (!is.logical(augment) || length(augment) != 1L || is.na(augment)) {
    stop("augment must be TRUE or FALSE.")
  }
  inference_given <- !missing(inference)
  inference <- match.arg(inference)
  # The default is "broad", which exists only for the principal estimator.
  # Left unspecified, it gives way to "active" wherever "broad" is undefined;
  # an explicit request is checked below and stops with an error instead.
  if (!inference_given && inference == "broad" &&
      (ratio_type != "index" || !projected || !augment ||
       !is.null(fixed_theta) || !is.null(index_fits$fixed_theta))) {
    inference <- "active"
  }
  broad <- inference == "broad"
  if (broad) {
    if (ratio_type != "index" || !projected || !augment) {
      stop("inference = 'broad' is implemented for the principal estimator: ",
           "ratio_type = 'index', covariance = 'projected' and augment = TRUE.")
    }
    if (!is.null(fixed_theta) || !is.null(index_fits$fixed_theta)) {
      stop("inference = 'broad' is not defined for a fixed known index.")
    }
    if (!is.list(broad_control) ||
        !all(names(sime_broad_control()) %in% names(broad_control))) {
      stop("broad_control must come from sime_broad_control().")
    }
  }

  Y <- as.numeric(Y); X <- as.numeric(X)
  M <- as.matrix(M); Z <- as.matrix(Z)
  n <- length(Y); p <- ncol(M); q <- ncol(Z)
  if (length(X) != n || nrow(M) != n || nrow(Z) != n || !all(X %in% c(0, 1))) {
    stop("Y, X, M and Z must have matching rows, with binary X.")
  }

  # ================================================================
  # Stage 1: index estimation inside every training complement
  # ================================================================
  if (is.null(index_fits)) {
    index_fits <- sime_index_folds(Y, X, M, Z, K = K, folds = folds,
                                   oracle_set = oracle_set, fixed_theta = fixed_theta,
                                   descriptive_fit = descriptive_fit,
                                   control = control, verbose = verbose)
  } else {
    if (!inherits(index_fits, "sime_index_folds")) {
      stop("index_fits must come from sime_index_folds().")
    }
    signature <- c(n = n, p = p, q = q, Y = sum(Y), X = sum(X), M = sum(M), Z = sum(Z))
    if (!isTRUE(all.equal(signature, index_fits$signature))) {
      stop("index_fits was computed on different data.")
    }
  }
  folds <- index_fits$folds
  K <- max(folds)
  control <- index_fits$control
  known_index <- !is.null(index_fits$fixed_theta)
  augment <- augment && ratio_type == "index" && !known_index

  # inference = "broad", link refit: link, nuisance projection and
  # profile-score quantities of every fold refitted at its fixed direction
  if (broad && broad_control$relink == "1se") {
    if (verbose) message("=== Link refit at the fold directions (one-standard-error rule) ===")
    for (k in seq_len(K)) {
      tr <- which(folds != k)
      index_fits$fits[[k]] <- relink_index(
        index_fits$fits[[k]], Y[tr], X[tr], M[tr, , drop = FALSE], Z[tr, , drop = FALSE],
        kappa_rule = "1se", gcv_gamma = control$gcv_gamma,
        nfolds = broad_control$kappa_folds, se_factor = broad_control$kappa_se)
    }
    index_fits$link_settings <- list(kappa_rule = "1se", gcv_gamma = control$gcv_gamma,
                                     nfolds = broad_control$kappa_folds,
                                     se_factor = broad_control$kappa_se)
  }

  # ================================================================
  # Stages 2-3: training-fold nuisances, held-out scores
  # ================================================================
  if (verbose) message("=== Stages 2-3: cross-fitted nuisances and scores ===")

  pi_hat    <- numeric(n)
  mu1_hat   <- numeric(n)     # mu(1, V_i, Z_i), deployed link
  phi0_hat  <- numeric(n)     # phi(0, Z_i)
  log_r_hat <- numeric(n)     # log density ratio
  xi0_hat   <- numeric(n)     # E[Y|X=0, Z]
  xi1_hat   <- numeric(n)     # E[Y|X=1, Z]
  aug       <- numeric(n)     # index term: aug_active, or -a_B' s_B(O_i)
  aug_active <- numeric(n)    # -G_T' H_T^{-1} s_T(O_i)
  selected_folds <- vector("list", K)   # inference = "broad": added mediators
  fold_diag <- vector("list", K)
  theta_folds <- matrix(0, p, K)

  for (k in seq_len(K)) {
    if (verbose) message("  Fold ", k, "/", K)
    te <- which(folds == k)
    tr <- which(folds != k)
    idx <- index_fits$fits[[k]]
    theta_k <- idx$theta
    A <- idx$active_set
    theta_folds[, k] <- theta_k
    if (isFALSE(idx$diagnostics$opt_converged)) {
      warning("Fold ", k, ": the profile refit did not reach the stationarity tolerance ",
              "(see fold_diagnostics$kkt_active and kkt_inactive).")
    }

    X_tr <- X[tr]
    Z_tr <- Z[tr, , drop = FALSE]; Z_te <- Z[te, , drop = FALSE]
    M_tr_A <- M[tr, A, drop = FALSE]
    V_tr <- as.numeric(M_tr_A %*% theta_k[A])
    V_te <- as.numeric(M[te, A, drop = FALSE] %*% theta_k[A])

    # (a) Propensity score
    ps_k       <- estimate_propensity(X_tr, Z_tr, trim = 0)
    pi_raw     <- predict_propensity(ps_k, Z_te)
    pi_hat[te] <- pmin(pmax(pi_raw, trim), 1 - trim)

    # (b) Mediator means and the Gaussian index law
    med_k <- NULL
    if (projected) {
      im <- estimate_index_mediator_model(theta_k[A], M_tr_A, X_tr, Z_tr)
    } else {
      med_k <- estimate_mediator_model(M[tr, , drop = FALSE], X_tr, Z_tr,
                                       covariance = settings$covariance,
                                       cov_lambda = cov_lambda,
                                       allow_singular = ratio_type == "index")
      im <- list(a0 = sum(theta_k * med_k$alpha0), ax = sum(theta_k * med_k$alpha),
                 b = as.numeric(med_k$beta %*% theta_k),
                 sigma2_V = mediator_index_variance(theta_k, med_k),
                 alpha = med_k$alpha[A],
                 Sigma_theta = mediator_covariance_action(theta_k, med_k)[A],
                 residual_df = med_k$residual_df)
    }
    sd_V  <- sqrt(im$sigma2_V)
    m0_tr <- im$a0 + as.numeric(Z_tr %*% im$b)
    m0_te <- im$a0 + as.numeric(Z_te %*% im$b)

    # (c) Prediction grid from training information; deployed link
    n_grid <- max(control$grid_min, ceiling(control$grid_rate * length(tr)^(1 / 3)))
    grid <- make_link_grid(
      idx$link,
      lower = min(V_tr, m0_tr + min(im$ax, 0) - control$grid_tail * sd_V),
      upper = max(V_tr, m0_tr + max(im$ax, 0) + control$grid_tail * sd_V),
      n_grid = n_grid)
    lin_te <- idx$gamma0 + as.numeric(Z_te %*% idx$delta)
    mu1_hat[te] <- lin_te + idx$gamma + link_deployed(grid, V_te)

    # (d) Density ratio
    if (ratio_type == "full") {
      log_r_hat[te] <- compute_density_ratio(M[te, , drop = FALSE], Z_te, med_k, log = TRUE)
    } else {
      # log r = {-(v - m0)^2 + (v - m1)^2} / (2 sigma2) with m1 = m0 + ax
      log_r_hat[te] <- -im$ax * (V_te - m0_te - im$ax / 2) / im$sigma2_V
    }

    # (e) Blended outcome and arm means by exact Gaussian integration
    #   xi(0, z) = gamma0 + E[f(V)|X=0,Z] + Z'delta = phi(0,z) - gamma
    #   xi(1, z) = gamma0 + gamma + E[f(V)|X=1,Z] + Z'delta = phi(1,z)
    phi0_hat[te] <- lin_te + idx$gamma + gaussian_link_integral(grid, m0_te, sd_V)
    xi0_hat[te]  <- phi0_hat[te] - idx$gamma
    xi1_hat[te]  <- lin_te + idx$gamma + gaussian_link_integral(grid, m0_te + im$ax, sd_V)

    # (f) Profile-score augmentation
    G_T <- A_T <- NULL
    h_condition <- NA_real_
    if (augment && !is.null(idx$profile_score)) {
      pick <- unique(round(seq(1, length(tr),
                               length.out = min(length(tr), control$gradient_points))))
      cbar <- mean(gaussian_link_integral(grid, m0_tr[pick], sd_V, slope = TRUE))
      G_T <- mediation_gradient(cbar, im$alpha, im$ax, im$sigma2_V, im$Sigma_theta,
                                idx$profile_score$U)
      eig <- eigen(idx$profile_score$H, symmetric = TRUE)
      h_condition <- max(eig$values) / min(eig$values)
      keep <- eig$values > 1e-10 * max(eig$values)
      if (!all(keep)) {
        warning("Fold ", k, ": the tangent Hessian is numerically singular; ",
                "a pseudo-inverse is used for the augmentation.")
      }
      A_T <- as.numeric(eig$vectors[, keep, drop = FALSE] %*%
                          (crossprod(eig$vectors[, keep, drop = FALSE], G_T) / eig$values[keep]))
      s_T <- profile_score_eval(idx, Y[te], X[te], M[te, , drop = FALSE], Z_te)
      aug_active[te] <- -as.numeric(s_T %*% A_T)
    }
    aug[te] <- aug_active[te]

    # (g) inference = "broad": regularised correction over broader tangent
    #     directions in place of the active-space augmentation
    bk <- NULL
    if (broad) {
      pick <- unique(round(seq(1, length(tr),
                               length.out = min(length(tr), control$gradient_points))))
      cbar <- mean(gaussian_link_integral(grid, m0_tr[pick], sd_V, slope = TRUE))
      bk <- broad_correction_fold(idx, Y, X, M, Z, tr, te, cbar, control,
                                  broad_control, fold = k)
      aug[te] <- bk$correction
      selected_folds[[k]] <- bk$selected
    }

    tail_mass <- max(pnorm((grid$t[1] - pmin(m0_te, m0_te + im$ax)) / sd_V),
                     pnorm((grid$t[n_grid] - pmax(m0_te, m0_te + im$ax)) / sd_V,
                           lower.tail = FALSE))
    d <- idx$diagnostics
    fold_diag[[k]] <- data.frame(
      fold = k, n_train = length(tr), n_test = length(te),
      n_screened = d$n_screened, n_active = d$n_active, mu = d$mu,
      kappa = d$kappa, link_edf = d$link_edf, gamma = unname(idx$gamma),
      kkt_active = d$kkt_active, kkt_inactive = d$kkt_inactive,
      n_penalized = d$n_penalized, opt_converged = d$opt_converged,
      start_distance = d$start_distance, certificate_ratio = d$certificate_ratio,
      index_variance = im$sigma2_V, residual_df = im$residual_df,
      cov_lambda = if (is.null(med_k)) NA_real_ else med_k$cov_lambda,
      min_eigen = if (is.null(med_k)) NA_real_ else unname(med_k$covariance_diagnostics["min_eigen"]),
      max_eigen = if (is.null(med_k)) NA_real_ else unname(med_k$covariance_diagnostics["max_eigen"]),
      condition_number = if (is.null(med_k)) NA_real_ else unname(med_k$covariance_diagnostics["condition_number"]),
      cov_target_variance = if (is.null(med_k)) NA_real_ else med_k$cov_target_variance,
      H_min_eigen = d$H_min_eigen, H_condition = h_condition,
      G_norm = if (is.null(G_T)) NA_real_ else sqrt(sum(G_T^2)),
      A_norm = if (is.null(A_T)) NA_real_ else sqrt(sum(A_T^2)),
      aug_mean = mean(aug[te]), aug_sd = if (length(te) > 1L) sd(aug[te]) else NA_real_,
      grid_size = n_grid, grid_lower = grid$t[1], grid_upper = grid$t[n_grid],
      interp_bound = grid$interp_bound, tail_mass = tail_mass,
      ps_clipped = sum(pi_raw < trim | pi_raw > 1 - trim),
      max_log_r = max(log_r_hat[te])
    )
    if (broad) {
      fold_diag[[k]] <- cbind(fold_diag[[k]], data.frame(
        n_broad = bk$n_broad, lambda_dir = bk$lambda, n_selected = bk$n_selected,
        dir_saturated = bk$saturated, G_broad_norm = bk$G_norm,
        A_broad_norm = bk$a_norm, aug_active_mean = mean(aug_active[te])))
    }
  }
  r_hat <- exp(log_r_hat)

  # Density-ratio diagnostics. Extremely large
  # cross-fitted ratios can dominate the cross-world EIF term in finite samples.
  density_ratio_summary <- c(
    max = max(r_hat, na.rm = TRUE),
    q99 = unname(quantile(r_hat, 0.99, na.rm = TRUE)),
    max_log = max(log_r_hat, na.rm = TRUE),
    q99_log = unname(quantile(log_r_hat, 0.99, na.rm = TRUE)),
    any_nonfinite = as.numeric(any(!is.finite(r_hat)))
  )

  # ================================================================
  # Stage 3: Effect estimation
  # ================================================================
  if (verbose) message("=== Stage 3: Effect estimation ===")

  # theta_0 = E[Y(1, M(0))]: multiply robust score, plus the index augmentation
  res_t0 <- mr_theta0(Y, X, pi_hat, mu1_hat, phi0_hat, r_hat)
  h_aug  <- res_t0$IF + aug

  # delta_x = E[Y(x)] via standard AIPW
  res_d0 <- aipw_delta(Y, X, pi_hat, xi0_hat, x_val = 0)
  res_d1 <- aipw_delta(Y, X, pi_hat, xi1_hat, x_val = 1)

  # ================================================================
  # Stage 4: inference from the complete subject-level scores
  # ================================================================
  # NDE = theta_0 - delta_0; NIE = delta_1 - theta_0; TE = delta_1 - delta_0.
  # The augmentation enters NDE and NIE with opposite signs and cancels in TE.
  IF_NDE <- h_aug - res_d0$IF
  IF_NIE <- res_d1$IF - h_aug
  IF_TE  <- res_d1$IF - res_d0$IF
  IF_NDE_unaug <- res_t0$IF - res_d0$IF
  IF_NIE_unaug <- res_d1$IF - res_t0$IF

  z_crit <- qnorm(0.975)
  se <- function(v) sqrt(var(v) / n)
  ci <- function(v) mean(v) + c(-1, 1) * z_crit * se(v)

  gammas <- vapply(index_fits$fits, function(f) unname(f$gamma), numeric(1))
  active_folds <- lapply(index_fits$fits, function(f) f$active_set)
  selection_frequency <- rowMeans(theta_folds != 0)
  desc <- index_fits$descriptive

  out <- list(
    # Point estimates (augmented when augment = TRUE)
    NDE = mean(IF_NDE), NIE = mean(IF_NIE), TE = mean(IF_TE),
    NDE_param = mean(gammas),
    # Standard errors
    se_NDE = se(IF_NDE), se_NIE = se(IF_NIE), se_TE = se(IF_TE),
    # 95 % confidence intervals
    ci_NDE = ci(IF_NDE), ci_NIE = ci(IF_NIE), ci_TE = ci(IF_TE),
    # Unaugmented benchmarks with fixed-index effect-score variances
    NDE_unaug = mean(IF_NDE_unaug), NIE_unaug = mean(IF_NIE_unaug),
    se_NDE_unaug = se(IF_NDE_unaug), se_NIE_unaug = se(IF_NIE_unaug),
    ci_NDE_unaug = ci(IF_NDE_unaug), ci_NIE_unaug = ci(IF_NIE_unaug),
    # Descriptive full-sample index (not used by the effect estimator); when
    # it is not fitted, active_set holds the majority-of-folds support.
    theta = if (is.null(desc)) NULL else desc$theta,
    active_set = if (is.null(desc)) which(selection_frequency > 0.5) else desc$active_set,
    lasso_active = if (is.null(desc)) NULL else desc$lasso_active,
    gamma = if (is.null(desc)) NULL else unname(desc$gamma),
    theta_se = if (is.null(desc)) NULL else desc$theta_se,
    # Fold-specific indices used by the effect estimator
    theta_folds = theta_folds, active_folds = active_folds,
    screened_folds = lapply(index_fits$fits, function(f) f$screened_set),
    selection_frequency = selection_frequency, gamma_folds = gammas,
    # Estimand components
    theta0 = mean(h_aug), theta0_unaug = res_t0$estimate,
    delta0 = res_d0$estimate,
    delta1 = res_d1$estimate,
    # Augmentation
    augment = augment, augmentation_mean = mean(aug), inference = inference,
    # Density-ratio diagnostics
    density_ratio_summary = density_ratio_summary,
    ratio_type = ratio_type,
    # Settings and training-fold diagnostics
    covariance = settings$covariance,
    cov_lambda = settings$cov_lambda,
    fold_diagnostics = do.call(rbind, fold_diag),
    folds = folds, control = control,
    oracle_set = index_fits$oracle_set, fixed_theta = index_fits$fixed_theta,
    # Stage 1 fits used (with the refitted links when inference = "broad")
    index_fits = index_fits,
    # Complete subject-level scores (for diagnostics)
    IF_NDE = IF_NDE, IF_NIE = IF_NIE, IF_TE = IF_TE,
    IF_NDE_unaug = IF_NDE_unaug, IF_NIE_unaug = IF_NIE_unaug,
    augmentation = aug
  )
  if (broad) {
    # Benchmark with the active-space augmentation at the same fold links
    # (the link refit alone when the links were refitted)
    IF_NDE_active <- res_t0$IF + aug_active - res_d0$IF
    IF_NIE_active <- res_d1$IF - res_t0$IF - aug_active
    out <- c(out, list(
      broad_control = broad_control, selected_folds = selected_folds,
      NDE_active = mean(IF_NDE_active), NIE_active = mean(IF_NIE_active),
      se_NDE_active = se(IF_NDE_active), se_NIE_active = se(IF_NIE_active),
      ci_NDE_active = ci(IF_NDE_active), ci_NIE_active = ci(IF_NIE_active),
      aug_active_mean = mean(aug_active),
      IF_NDE_active = IF_NDE_active, IF_NIE_active = IF_NIE_active,
      augmentation_active = aug_active))
  }

  class(out) <- "sime"
  out
}


# ===========================================================================
# PRINT / SUMMARY METHOD
# ===========================================================================

print.sime <- function(x, ...) {
  cat("Sparse Single-Index Mediation Estimator (SIME)\n")
  cat(paste(rep("-", 62), collapse = ""), "\n")
  cat(sprintf("NDE:  %7.4f  (SE %.4f)  95%% CI [%.4f, %.4f]\n",
              x$NDE, x$se_NDE, x$ci_NDE[1], x$ci_NDE[2]))
  cat(sprintf("NIE:  %7.4f  (SE %.4f)  95%% CI [%.4f, %.4f]\n",
              x$NIE, x$se_NIE, x$ci_NIE[1], x$ci_NIE[2]))
  cat(sprintf("TE:   %7.4f  (SE %.4f)  95%% CI [%.4f, %.4f]\n",
              x$TE, x$se_TE, x$ci_TE[1], x$ci_TE[2]))
  cat(paste(rep("-", 62), collapse = ""), "\n")
  cat(sprintf("density ratio type: %s\n", x$ratio_type))
  if (isTRUE(x$augment) && identical(x$inference, "broad")) {
    cat("index uncertainty: regularised correction over broader tangent directions",
        "(complete scores)\n")
    cat(sprintf("fold links: %s; mediators added to the correction per fold: %s\n",
                if (x$broad_control$relink == "1se") "refitted, one-standard-error rule" else
                  "as supplied",
                paste(vapply(x$selected_folds, length, integer(1)), collapse = ", ")))
    cat(sprintf("active-space: NDE %7.4f (SE %.4f)   NIE %7.4f (SE %.4f)\n",
                x$NDE_active, x$se_NDE_active, x$NIE_active, x$se_NIE_active))
    cat(sprintf("unaugmented:  NDE %7.4f (SE %.4f)   NIE %7.4f (SE %.4f)\n",
                x$NDE_unaug, x$se_NDE_unaug, x$NIE_unaug, x$se_NIE_unaug))
  } else if (isTRUE(x$augment)) {
    cat("index uncertainty: profile-score augmentation (complete scores)\n")
    cat(sprintf("unaugmented:  NDE %7.4f (SE %.4f)   NIE %7.4f (SE %.4f)\n",
                x$NDE_unaug, x$se_NDE_unaug, x$NIE_unaug, x$se_NIE_unaug))
  } else if (!is.null(x$fixed_theta)) {
    cat("index: fixed known direction (no augmentation)\n")
  } else {
    cat("index uncertainty: not included (unaugmented scores)\n")
  }
  d <- x$fold_diagnostics
  if (identical(x$covariance, "projected")) {
    cat(sprintf("index variance: projected residual variance (folds %.4f to %.4f)\n",
                min(d$index_variance), max(d$index_variance)))
  } else if (identical(x$covariance, "identity")) {
    cat("mediator covariance: identity (fixed I_p)\n")
  } else if (identical(x$covariance, "LW-shrinkage")) {
    cat(sprintf(paste0("mediator covariance: LW-shrinkage (scaled identity; ",
                       "estimated fold weights %.4f to %.4f)\n"),
                min(d$cov_lambda), max(d$cov_lambda)))
  } else {
    cat(sprintf("mediator covariance: %s (effective cov_lambda = %g)\n",
                x$covariance, x$cov_lambda))
  }
  sizes <- vapply(x$active_folds, length, integer(1))
  cat(sprintf("fold-specific active mediators: %s (of %d); selected in every fold: {%s}\n",
              paste(sizes, collapse = ", "), nrow(x$theta_folds),
              paste(which(x$selection_frequency == 1), collapse = ", ")))
  if (!is.null(x$theta)) {
    cat(sprintf("descriptive full-sample index: {%s}\n",
                paste(x$active_set, collapse = ", ")))
  }
  cat(sprintf("gamma (NDE, parametric; fold mean): %.4f\n", x$NDE_param))
  invisible(x)
}

