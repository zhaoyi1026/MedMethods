# =============================================================================
# SIME -- sparse single-index mediation with high-dimensional mediators
# -----------------------------------------------------------------------------
#   Y(x, m) = gamma0 + gamma x + f(theta'm) + g2(Z) + eta
#   M(x)    = alpha0 + alpha x + g1(Z) + epsilon
# The outcome depends on the p mediators only through one sparse index
# theta'M with an unknown smooth link f. Targets the JOINT natural direct and
# indirect effects through the whole mediator vector.
# =============================================================================

sime_app_example <- function() {
  d <- med_fn("sime_example")(n = 1000L, p = 100L, rho = 0.4, link = "sin")
  out <- list(Y = d$Y, X = d$X, M = d$M, Z = d$Z, truth = d$truth)
  out$preview_ui <- sime_preview(out)
  out
}

sime_app_parse <- function(files, opts) {
  Y <- as_num_vector(files$Y, "Y (outcome)")
  n <- length(Y)
  X <- as_num_vector(files$X, "X (treatment)", n = n)
  M <- as_num_matrix(files$M, "M", n = n)
  Z <- as_num_matrix(files$Z, "Z", n = n)
  lev <- sort(unique(X))
  if (!all(lev %in% c(0, 1)) || length(lev) != 2L)
    stop("The treatment X must be binary and coded 0 / 1. Found: ",
         paste(utils::head(lev, 5), collapse = ", "), ".")
  const_m <- colnames(M)[apply(M, 2, function(v) stats::var(v) == 0)]
  if (length(const_m))
    stop("These mediators are constant and cannot enter the index: ",
         paste(utils::head(const_m, 10), collapse = ", "), ".")
  if (n < 50L)
    stop("SIME cross-fits every nuisance and the index; it needs at least 50 subjects ",
         "(several hundred in practice). Found ", n, ".")
  out <- list(Y = Y, X = X, M = M, Z = Z, truth = NULL)
  out$preview_ui <- sime_preview(out)
  out
}

sime_preview <- function(d) {
  tagList(
    bslib::layout_columns(
      col_widths = c(3, 3, 3, 3),
      bslib::value_box("Subjects", length(d$Y), theme = "primary"),
      bslib::value_box("Candidate mediators", ncol(d$M), theme = "secondary"),
      bslib::value_box("Covariates", ncol(d$Z), theme = "secondary"),
      bslib::value_box("Treated / control",
                       sprintf("%d / %d", sum(d$X == 1), sum(d$X == 0)),
                       theme = "secondary")
    ),
    if (!is.null(d$truth))
      tags$p(class = "small text-success mt-2",
             bsicons::bs_icon("check-circle"),
             sprintf(paste0(" Simulated: the outcome depends on the mediators through ",
                            "%s(theta'M), theta spread over mediators 1-5. ",
                            "True NDE = %.3f, NIE = %.3f."),
                     d$truth$link, d$truth$NDE, d$truth$NIE))
  )
}

sime_describe <- function(d)
  sprintf("%d subjects; %d candidate mediators; %d covariates; %d treated.",
          length(d$Y), ncol(d$M), ncol(d$Z), sum(d$X == 1))

sime_run <- function(d, params) {
  est  <- params$estimator %||% "index"
  infr <- params$inference %||% "broad"
  K    <- as.integer(params$K %||% 5L)
  if (!is.finite(K) || K < 2L) K <- 5L
  seed <- as.integer(params$seed %||% 1L)
  if (!is.finite(seed)) seed <- 1L

  # Keep the method's own warnings (non-convergence, singular Hessian, a capped
  # correction) and report them with the results instead of discarding them.
  warns <- character(0)
  set.seed(seed)
  fit <- withCallingHandlers(
    if (est == "full") {
      # the full-ratio score uses no index correction, so `inference` does not apply
      med_fn("sime")(d$Y, d$X, d$M, d$Z, K = K, ratio_type = "full",
                     covariance = "LW-shrinkage")
    } else {
      med_fn("sime")(d$Y, d$X, d$M, d$Z, K = K, inference = infr)
    },
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(fit = fit, d = d, params = params, estimator = est,
       inference = if (est == "full") "none" else infr,
       warnings = unique(warns))
}

# Descriptive full-sample index: the index V = theta'M, the partial residual
# Y - (gamma0 + gamma X + Z'delta) and the fitted link over V.
.sime_index_parts <- function(res) {
  desc <- res$fit$index_fits$descriptive
  if (is.null(desc)) return(NULL)
  d <- res$d
  A <- desc$active_set
  V <- as.numeric(d$M[, A, drop = FALSE] %*% desc$theta[A])
  partial <- as.numeric(d$Y - desc$gamma0 - desc$gamma * d$X - d$Z %*% desc$delta)
  link_at <- function(v) med_internal_fn("hdmediatorsi", "link_predict")(desc$link, v)
  list(desc = desc, V = V, partial = partial, link_at = link_at)
}

.sime_mediator_names <- function(res)
  colnames(res$d$M) %||% paste0("M", seq_len(ncol(res$d$M)))

sime_summarize <- function(res) {
  fit <- res$fit; out <- list()
  K <- ncol(fit$theta_folds)

  eff <- data.frame(
    Effect   = c("NDE (natural direct)", "NIE (natural indirect)", "TE (total)"),
    Estimate = c(fit$NDE, fit$NIE, fit$TE),
    SE       = c(fit$se_NDE, fit$se_NIE, fit$se_TE),
    `Lower 95%` = c(fit$ci_NDE[1], fit$ci_NIE[1], fit$ci_TE[1]),
    `Upper 95%` = c(fit$ci_NDE[2], fit$ci_NIE[2], fit$ci_TE[2]),
    check.names = FALSE)
  eff$z <- eff$Estimate / eff$SE
  eff$`p-value` <- 2 * stats::pnorm(-abs(eff$z))
  out[["Effects"]] <- eff

  # how the index-estimation term changes the NDE / NIE
  if (res$inference == "broad") {
    out[["Index correction comparison"]] <- data.frame(
      Version = c("Link refit + broader correction (reported)",
                  "Link refit + active-space correction",
                  "No index correction"),
      NDE = c(fit$NDE, fit$NDE_active, fit$NDE_unaug),
      `NDE SE` = c(fit$se_NDE, fit$se_NDE_active, fit$se_NDE_unaug),
      NIE = c(fit$NIE, fit$NIE_active, fit$NIE_unaug),
      `NIE SE` = c(fit$se_NIE, fit$se_NIE_active, fit$se_NIE_unaug),
      check.names = FALSE)
  } else if (res$inference == "active") {
    out[["Index correction comparison"]] <- data.frame(
      Version = c("Active-space correction (reported)", "No index correction"),
      NDE = c(fit$NDE, fit$NDE_unaug), `NDE SE` = c(fit$se_NDE, fit$se_NDE_unaug),
      NIE = c(fit$NIE, fit$NIE_unaug), `NIE SE` = c(fit$se_NIE, fit$se_NIE_unaug),
      check.names = FALSE)
  }

  # index weights: full-sample fit, plus how often each fold selected the mediator
  mn <- .sime_mediator_names(res)
  folds_sel <- as.integer(round(fit$selection_frequency * K))
  w <- if (is.null(fit$theta)) rep(0, length(mn)) else fit$theta
  wse <- if (is.null(fit$theta_se)) rep(NA_real_, length(mn)) else fit$theta_se
  keep <- which(w != 0 | folds_sel > 0)
  iw <- data.frame(
    Mediator = mn[keep], Column = keep,
    `Weight (full sample)` = w[keep],
    `SE (given the support)` = ifelse(w[keep] != 0, wse[keep], NA_real_),
    `Folds selecting` = sprintf("%d of %d", folds_sel[keep], K),
    check.names = FALSE)
  iw <- iw[order(-abs(iw$`Weight (full sample)`), -folds_sel[keep]), , drop = FALSE]
  rownames(iw) <- NULL
  out[["Index weights"]] <- iw

  if (res$inference == "broad") {
    out[["Correction mediators by fold"]] <- data.frame(
      Fold = seq_len(K),
      `Active mediators` = vapply(fit$active_folds, length, integer(1)),
      `Mediators added to the correction` = vapply(fit$selected_folds, function(s)
        if (length(s)) paste(mn[s], collapse = ", ") else "none", character(1)),
      check.names = FALSE)
  }

  fd <- fit$fold_diagnostics
  cols <- intersect(c("fold", "n_train", "n_test", "n_screened", "n_active", "mu",
                      "kappa", "link_edf", "gamma", "opt_converged", "index_variance",
                      "H_condition", "n_selected", "ps_clipped", "max_log_r"),
                    names(fd))
  out[["Fold diagnostics"]] <- fd[, cols, drop = FALSE]

  if (!is.null(res$d$truth)) {
    tr <- res$d$truth
    cover <- function(ci, v) if (ci[1] <= v && v <= ci[2]) "yes" else "no"
    S <- tr$support
    every <- which(fit$selection_frequency == 1)
    cos_folds <- apply(fit$theta_folds, 2, abs_cos, b = tr$theta)
    out[["Truth vs estimate"]] <- data.frame(
      Quantity = c("NDE", "NIE", "TE",
                   "index direction, |cos| to truth (full-sample fit)",
                   "index direction, |cos| to truth (mean over folds)",
                   "true index mediators selected in every fold",
                   "other mediators selected in every fold",
                   "true index mediators in the full-sample support",
                   "other mediators in the full-sample support"),
      True = c(tr$NDE, tr$NIE, tr$TE, 1, 1, length(S), 0, length(S), 0),
      Estimate = c(fit$NDE, fit$NIE, fit$TE,
                   if (is.null(fit$theta)) NA else abs_cos(fit$theta, tr$theta),
                   mean(cos_folds),
                   sum(every %in% S), sum(!every %in% S),
                   sum(fit$active_set %in% S), sum(!fit$active_set %in% S)),
      `Within 95% CI` = c(cover(fit$ci_NDE, tr$NDE), cover(fit$ci_NIE, tr$NIE),
                          cover(fit$ci_TE, tr$TE), rep("", 6)),
      check.names = FALSE)
  }

  if (length(res$warnings))
    out[["Fit warnings"]] <- data.frame(Warning = res$warnings)
  out
}

sime_plots <- function(res) {
  fit <- res$fit; plots <- list(); tr <- res$d$truth
  K <- ncol(fit$theta_folds)
  mn <- .sime_mediator_names(res)

  # (a) the three effects with their 95% intervals (and the truth, if known)
  edf <- data.frame(Effect = factor(c("NDE", "NIE", "TE"), levels = c("NDE", "NIE", "TE")),
                    Estimate = c(fit$NDE, fit$NIE, fit$TE),
                    Lower = c(fit$ci_NDE[1], fit$ci_NIE[1], fit$ci_TE[1]),
                    Upper = c(fit$ci_NDE[2], fit$ci_NIE[2], fit$ci_TE[2]))
  p <- plotly::plot_ly(edf, x = ~Effect, y = ~Estimate, type = "scatter", mode = "markers",
                       name = "estimate", marker = list(size = 11, color = "#2c7fb8"),
                       error_y = list(type = "data", symmetric = FALSE,
                                      array = edf$Upper - edf$Estimate,
                                      arrayminus = edf$Estimate - edf$Lower))
  if (!is.null(tr)) {
    p <- plotly::add_trace(p, x = edf$Effect, y = c(tr$NDE, tr$NIE, tr$TE),
                           inherit = FALSE, type = "scatter", mode = "markers",
                           name = "truth",
                           marker = list(symbol = "x", size = 12, color = "#d7301f"))
    edf$Truth <- c(tr$NDE, tr$NIE, tr$TE)
  }
  plots[["Effects"]] <- list(
    plot = p |> plotly::layout(
      title = "Joint natural effects with 95% intervals",
      yaxis = list(title = "effect", zeroline = TRUE),
      xaxis = list(title = "")),
    data = edf)

  # (b) index weights over all candidate mediators
  w <- if (is.null(fit$theta)) rep(0, length(mn)) else fit$theta
  grp <- ifelse(fit$selection_frequency == 1, "selected in every fold",
                ifelse(fit$selection_frequency > 0, "selected in some folds",
                       "never selected in a fold"))
  if (!is.null(tr)) grp <- ifelse(seq_along(mn) %in% tr$support,
                                  paste(grp, "(true index mediator)"), grp)
  wdf <- data.frame(Column = seq_along(mn), Mediator = mn, Weight = w,
                    Folds = round(fit$selection_frequency * K), Group = grp)
  plots[["Index weights"]] <- list(
    plot = plotly::plot_ly(wdf, x = ~Column, y = ~Weight, color = ~Group, type = "bar",
                           text = ~paste0(Mediator, ": ", signif(Weight, 3),
                                          " (", Folds, " of ", K, " folds)"),
                           hoverinfo = "text") |>
      plotly::layout(title = "Index weights theta (full-sample fit)",
                     xaxis = list(title = "mediator (column of M)"),
                     yaxis = list(title = "weight"), bargap = 0.1),
    data = wdf)

  # (c) the estimated link with partial residuals, by treatment arm
  ip <- .sime_index_parts(res)
  if (!is.null(ip)) {
    vg <- seq(min(ip$V), max(ip$V), length.out = 200)
    fv <- ip$link_at(vg)
    ldf <- data.frame(Index = ip$V, Partial = ip$partial,
                      Arm = factor(ifelse(res$d$X == 1, "treated", "control")))
    p <- plotly::plot_ly(ldf, x = ~Index, y = ~Partial, color = ~Arm, type = "scatter",
                         mode = "markers", marker = list(size = 4, opacity = 0.35)) |>
      plotly::add_trace(x = vg, y = fv, inherit = FALSE, type = "scatter",
                        mode = "lines", name = "estimated f",
                        line = list(color = "black", width = 3))
    if (!is.null(tr) && is.function(tr$f0)) {
      # the link is identified up to an additive constant: align the means
      shift <- mean(ip$link_at(ip$V)) - mean(tr$f0(ip$V))
      p <- plotly::add_trace(p, x = vg, y = tr$f0(vg) + shift, inherit = FALSE,
                             type = "scatter", mode = "lines", name = "true f",
                             line = list(color = "#d7301f", dash = "dash", width = 2))
    }
    plots[["Estimated link"]] <- list(
      plot = p |> plotly::layout(
        title = "Outcome link f over the index theta'M",
        xaxis = list(title = "index theta'M (full-sample fit)"),
        yaxis = list(title = "Y - gamma0 - gamma X - Z'delta")),
      data = data.frame(Index = vg, Link = fv))

    # (d) how treatment shifts the index distribution
    hdf <- data.frame(Index = ip$V,
                      Arm = factor(ifelse(res$d$X == 1, "treated", "control")))
    plots[["Index by treatment arm"]] <- list(
      plot = plotly::plot_ly(hdf, x = ~Index, color = ~Arm, type = "histogram",
                             nbinsx = 40, opacity = 0.6) |>
        plotly::layout(title = "Distribution of the index by treatment arm",
                       barmode = "overlay",
                       xaxis = list(title = "index theta'M (full-sample fit)"),
                       yaxis = list(title = "subjects")),
      data = hdf)
  }

  # (e) fold-specific selection
  sel <- which(fit$selection_frequency > 0)
  if (length(sel)) {
    sdf <- data.frame(Mediator = factor(mn[sel], levels = mn[sel]),
                      Folds = round(fit$selection_frequency[sel] * K))
    plots[["Selection across folds"]] <- list(
      plot = plotly::plot_ly(sdf, x = ~Mediator, y = ~Folds, type = "bar",
                             marker = list(color = "#41ab5d")) |>
        plotly::layout(title = sprintf("Folds (of %d) whose index includes each mediator", K),
                       xaxis = list(title = ""),
                       yaxis = list(title = "folds", dtick = 1, range = c(0, K))),
      data = sdf)
  }
  plots
}

register_method(list(
  id = "sime",
  name = "SIME",
  full_name = "Sparse Single-Index Mediation with High-Dimensional Mediators",
  short = "The outcome depends on many candidate mediators through one sparse, outcome-relevant index with an unknown smooth link; estimates the joint natural direct and indirect effects with cross-fitted, multiply robust scores.",
  status = "ready",
  tags = c("high-dimensional mediators", "joint indirect effect", "single-index model",
           "nonlinear link", "cross-fitting"),
  paper = list(
    citation = "Zhao, Y., Ping, S., Tu, W., & Li, F. (2026). Semiparametric causal mediation analysis with high-dimensional mediators: A sparse single-index model approach. arXiv preprint arXiv:2611.41881.",
    url = "https://arxiv.org/abs/2611.41881"),
  explain = file.path(APP_DIR, "methods", "sime", "explain.md"),
  example_note = paste("1000 subjects, 100 candidate mediators with AR(1) errors",
                       "(rho = 0.4) and 5 covariates. The outcome depends on the mediators",
                       "through sin(theta'M), theta spread equally over mediators 1-5.",
                       "True NDE = 0.5, NIE = 0.279."),
  data_inputs = list(
    list(id = "Y", label = "Outcome (n values)",
         help = "One numeric value per subject. A CSV column or an .rds numeric vector."),
    list(id = "X", label = "Treatment (n values, coded 0 / 1)",
         help = "Binary exposure, one value per subject in the same order as the outcome."),
    list(id = "M", label = "Candidate mediators (n x p)",
         help = "An n x p numeric matrix, one row per subject and one column per candidate mediator. Mediators are standardised internally when the index is estimated."),
    list(id = "Z", label = "Baseline covariates (n x q)",
         help = "An n x q numeric matrix of pre-treatment covariates, entering the propensity, mediator and outcome models linearly. Do not add an intercept column.")
  ),
  params = list(
    list(id = "estimator", label = "Density ratio", type = "select",
         choices = c("SIME-I: index density ratio" = "index",
                     "SIME-F: full mediator density ratio" = "full"),
         default = "index",
         help = "SIME-I reweights by the one-dimensional law of the index and needs only its projected residual variance. SIME-F reweights by the joint law of all p mediators and needs their full covariance (Ledoit-Wolf shrinkage here); it is suited to p small relative to n."),
    list(id = "inference", label = "Index-estimation correction (SIME-I)", type = "select",
         choices = c("Link refit + broader correction" = "broad",
                     "Active-space correction" = "active"),
         default = "broad",
         help = "How the uncertainty from estimating the index enters the effect scores. The combined strategy refits the link at each fold's direction and extends the correction to the tangent directions of all mediators. SIME-F needs no index correction, so this setting does not apply to it."),
    list(id = "K", label = "Cross-fitting folds", type = "integer",
         default = 5L, min = 2L, max = 10L,
         help = "The index, the link and every nuisance are fitted on the other folds; each fold's effect scores use only fits it did not take part in."),
    list(id = "seed", label = "Random seed", type = "integer", default = 1L, min = 1L,
         help = "The fold assignment and the inner cross-validations are random. Fix the seed to reproduce a fit, and try a few to see how much the estimates move.")
  ),
  example = sime_app_example,
  export_example = function(d) list(
    Y = data.frame(Y = d$Y), X = data.frame(X = d$X),
    M = matrix_to_df(d$M), Z = matrix_to_df(d$Z)),
  parse = sime_app_parse,
  describe_data = sime_describe,
  run = sime_run,
  summarize = sime_summarize,
  plots = sime_plots
))
