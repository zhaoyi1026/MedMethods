# =============================================================================
# cfma -- causal functional mediation analysis
# -----------------------------------------------------------------------------
# Treatment, mediator and outcome are all functions of time, and each response
# accumulates over an influence window of the recent past:
#   M(t) = int_{t-d1}^{t} Z(s) alpha(s,t) ds + e1(t)
#   Y(t) = int_{t-d2}^{t} Z(s) gamma(s,t) ds + int_{t-d3}^{t} M(s) beta(s,t) ds + e2(t)
# so the coefficients are bivariate surfaces. Effects for Z1(t)=1 vs Z0(t)=0:
#   DE(t) = int_{t-d2}^{t} gamma(s,t) ds
#   IE(t) = int_{t-d3}^{t} { int_{u-d1}^{u} alpha(s,u) ds } beta(u,t) du
# The concurrent model is the special case in which every window is one instant.
# =============================================================================

cfma_app_example <- function() {
  gen <- med_fn("cfma_example")
  if (!("model.type" %in% names(formals(gen))))
    stop("The installed MedMethods has no cfma_example(model.type = ), so it ",
         "cannot generate data from the influence-window model. Update the ",
         "package and RESTART R -- see the banner on the home page.",
         call. = FALSE)
  d <- gen("historical")                     # N = 50 subjects, 151 points, TR = 2 s
  out <- list(Z = d$Z, M = d$M, Y = d$Y, timeinv = d$timeinv,
              delta.grid = d$delta.grid, truth = d$truth)
  out$preview_ui <- cfma_preview(out)
  out
}

cfma_app_parse <- function(files, opts) {
  Z <- as_num_matrix(files$Z, "Z", drop_id = FALSE)
  M <- as_num_matrix(files$M, "M", n = nrow(Z), drop_id = FALSE)
  Y <- as_num_matrix(files$Y, "Y", n = nrow(Z), drop_id = FALSE)
  if (ncol(M) != ncol(Z) || ncol(Y) != ncol(Z))
    stop(sprintf("Z, M and Y must share the same number of time points (got %d, %d, %d).",
                 ncol(Z), ncol(M), ncol(Y)))
  out <- list(Z = Z, M = M, Y = Y, timeinv = c(0, 1), delta.grid = 3L, truth = NULL)
  out$preview_ui <- cfma_preview(out)
  out
}

cfma_preview <- function(d) {
  tagList(
    bslib::layout_columns(
      col_widths = c(4, 4, 4),
      bslib::value_box("Subjects", nrow(d$Z), theme = "primary"),
      bslib::value_box("Time points", ncol(d$Z), theme = "secondary"),
      bslib::value_box("Time range",
                       paste(d$timeinv, collapse = " to "), theme = "secondary")
    ),
    tags$p(class = "small text-muted mt-2",
           paste("Each of the treatment, mediator and outcome is one curve per subject.",
                 "Because each response integrates over a window of the recent past,",
                 "the coefficients are surfaces in (input time, response time).")),
    if (!is.null(d$truth))
      tags$p(class = "small text-success", bsicons::bs_icon("check-circle"),
             paste(" Simulated: the true alpha(s,t), beta(s,t) and gamma(s,t) surfaces",
                   "are known, so the results compare the estimates against them and",
                   "overlay the true effect curves."))
  )
}

cfma_describe <- function(d)
  sprintf("%d subjects, each with %d time points.", nrow(d$Z), ncol(d$Z))

# Adding intercept curves gives them the same basis as the coefficient surfaces,
# and over a short influence window their integrated columns are close to
# collinear with the treatment's -- so the normal equations go singular and the
# solver reports a bare Lapack failure. Translate it into something the reader
# can act on.
.cfma_fit <- function(expr, intercept) {
  tryCatch(expr, error = function(e) {
    # only reword the singular-design failure; anything else propagates verbatim
    if (!grepl("singular", conditionMessage(e), ignore.case = TRUE)) stop(e)
    stop(if (intercept)
      paste("The fit is singular with intercept curves included. The intercept",
            "is expanded in the same basis as the coefficient surfaces, and over",
            "a short influence window the two are nearly collinear. Untick",
            "\"Include intercept curves\", or widen the windows / reduce the",
            "number of basis functions.")
      else
        paste("The fit is singular at these settings: the design does not identify",
              "this many coefficients. Reduce the number of basis functions, or",
              "widen the influence windows."),
      call. = FALSE)
  })
}

cfma_run <- function(d, params) {
  model <- params$model %||% "historical"
  nb    <- params$nbasis %||% 11
  ls    <- params$lambda_s %||% 1
  lt    <- params$lambda_t %||% 1
  if (model == "concurrent") {
    # one basis and one penalty per model: the coefficients are curves in t only
    fit <- .cfma_fit(med_fn("cfma_concurrent")(d$Z, d$M, d$Y,
                                     intercept = isTRUE(params$intercept),
                                     nbasis = nb,
                                     timeinv = d$timeinv,
                                     lambda.m = lt, lambda.y = lt),
                     isTRUE(params$intercept))
    dg <- NULL
  } else {
    dg <- c(params$delta1 %||% 3L, params$delta2 %||% 3L, params$delta3 %||% 3L)
    fit <- .cfma_fit(med_fn("cfma_historical")(d$Z, d$M, d$Y,
                                     delta.grid1 = dg[1], delta.grid2 = dg[2],
                                     delta.grid3 = dg[3],
                                     intercept = isTRUE(params$intercept),
                                     nbasis1 = nb, nbasis2 = nb,
                                     timeinv = d$timeinv,
                                     lambda1.m = ls, lambda2.m = lt,
                                     lambda1.y = ls, lambda2.y = lt),
                     isTRUE(params$intercept))
  }
  list(fit = fit, d = d, model = model, delta.grid = dg, params = params)
}

# Pull the coefficients out of a fit. The two models return different shapes:
# concurrent gives one row per coefficient of a matrix, the influence-window
# model gives a named list of ntp x ntp surfaces indexed [input time, response
# time]. Normalised here to a common list, with `surface` flagging which it is.
.cfma_coefs <- function(res) {
  fit <- res$fit
  g <- function(x) if (is.null(x)) NULL else as.numeric(x)
  if (res$model == "concurrent") {
    alpha <- if (is.matrix(fit$M$curve)) g(fit$M$curve[1, ]) else NULL
    gamma <- if (is.matrix(fit$Y$curve) && nrow(fit$Y$curve) >= 1) g(fit$Y$curve[1, ]) else NULL
    beta  <- if (is.matrix(fit$Y$curve) && nrow(fit$Y$curve) >= 2) g(fit$Y$curve[2, ]) else NULL
    return(list(surface = FALSE, alpha = alpha, beta = beta, gamma = gamma,
                IE = g(fit$IE$curve), DE = g(fit$DE$curve)))
  }
  list(surface = TRUE,
       alpha = fit$M$curve$alpha, beta = fit$Y$curve$beta, gamma = fit$Y$curve$gamma,
       IE = g(fit$IE$curve), DE = g(fit$DE$curve))
}

# Only the band s in [t - delta, t] is identified -- outside the window the
# surface is whatever the basis extrapolates, and nothing in the model uses it.
# Re-express the band as a lag profile: rows are lag = t - s, columns are t.
.cfma_lag_profile <- function(S, dg, timegrids) {
  ntp <- ncol(S)
  out <- matrix(NA_real_, dg + 1L, ntp)
  for (i in seq_len(ntp)) {
    for (l in 0:dg) if (i - l >= 1L) out[l + 1L, i] <- S[i - l, i]
  }
  dimnames(out) <- list(sprintf("%.4g", (0:dg) * (timegrids[2] - timegrids[1])), NULL)
  out
}

.cfma_band_values <- function(S, dg) {
  ntp <- ncol(S)
  unlist(lapply(seq_len(ntp), function(i) S[max(i - dg, 1L):i, i]))
}

cfma_summarize <- function(res) {
  cf <- .cfma_coefs(res); d <- res$d; tr <- d$truth; out <- list()
  L  <- length(cf$IE %||% numeric(0))
  if (!L) L <- ncol(d$Z)
  tg <- if (!is.null(tr$timegrids)) tr$timegrids else
    seq(d$timeinv[1], d$timeinv[2], length.out = L)
  pad <- function(v) if (is.null(v) || !length(v)) rep(NA_real_, L) else
    c(v, rep(NA_real_, L - length(v)))[seq_len(L)]

  if (cf$surface) {
    out[["Effect curves"]] <- data.frame(
      time = tg, IE = pad(cf$IE), DE = pad(cf$DE), check.names = FALSE)
  } else {
    out[["Estimated curves"]] <- data.frame(
      time = tg, alpha = pad(cf$alpha), beta = pad(cf$beta), gamma = pad(cf$gamma),
      IE = pad(cf$IE), DE = pad(cf$DE), check.names = FALSE)
  }

  summ <- function(v) if (is.null(v) || !length(v)) c(NA, NA, NA) else
    c(mean(v, na.rm = TRUE), min(v, na.rm = TRUE), max(v, na.rm = TRUE))
  eff <- list(`IE(t)  indirect` = cf$IE, `DE(t)  direct` = cf$DE)
  out[["Effect summaries"]] <- data.frame(
    Curve = names(eff),
    Mean = vapply(eff, function(v) summ(v)[1], numeric(1)),
    Min  = vapply(eff, function(v) summ(v)[2], numeric(1)),
    Max  = vapply(eff, function(v) summ(v)[3], numeric(1)),
    row.names = NULL, check.names = FALSE)

  if (cf$surface && !is.null(res$delta.grid)) {
    # how much of each response the window actually spans
    TR <- tg[2] - tg[1]
    out[["Influence windows"]] <- data.frame(
      Window = c("d1  treatment -> mediator", "d2  treatment -> outcome",
                 "d3  mediator -> outcome"),
      `Time points` = res$delta.grid,
      `Width` = res$delta.grid * TR,
      row.names = NULL, check.names = FALSE)
  }

  if (!is.null(tr)) {
    cmp <- function(est, tru) {
      if (is.null(est) || is.null(tru) || !length(est) || length(est) != length(tru))
        return(c(NA_real_, NA_real_))
      ok <- is.finite(est) & is.finite(tru)
      if (sum(ok) < 2L) return(c(NA_real_, NA_real_))
      c(stats::cor(est[ok], tru[ok]), sqrt(mean((est[ok] - tru[ok])^2)))
    }
    rows <- list()
    add <- function(nm, est, tru) rows[[nm]] <<- cmp(est, tru)
    if (cf$surface && !is.null(res$delta.grid) && is.matrix(tr$alpha)) {
      # compare surfaces only where they are identified
      add("alpha(s,t)", .cfma_band_values(cf$alpha, res$delta.grid[1]),
          .cfma_band_values(tr$alpha, res$delta.grid[1]))
      add("beta(s,t)",  .cfma_band_values(cf$beta,  res$delta.grid[3]),
          .cfma_band_values(tr$beta,  res$delta.grid[3]))
      add("gamma(s,t)", .cfma_band_values(cf$gamma, res$delta.grid[2]),
          .cfma_band_values(tr$gamma, res$delta.grid[2]))
    } else if (!cf$surface && !is.matrix(tr$alpha)) {
      add("alpha(t)", cf$alpha, tr$alpha)
      add("beta(t)",  cf$beta,  tr$beta)
      add("gamma(t)", cf$gamma, tr$gamma)
    }
    add("IE(t)", cf$IE, tr$IE)
    add("DE(t)", cf$DE, tr$DE)
    keep <- vapply(rows, function(x) any(is.finite(x)), logical(1))
    if (any(keep)) {
      rows <- rows[keep]
      out[["Truth vs estimate"]] <- data.frame(
        Quantity = names(rows),
        Correlation = vapply(rows, `[`, numeric(1), 1),
        RMSE = vapply(rows, `[`, numeric(1), 2),
        row.names = NULL, check.names = FALSE)
    }
  }
  out
}

cfma_plots <- function(res) {
  cf <- .cfma_coefs(res); d <- res$d; tr <- d$truth; plots <- list()
  L <- length(cf$IE %||% numeric(0))
  if (!L) return(plots)
  tg <- if (!is.null(tr$timegrids)) tr$timegrids else
    seq(d$timeinv[1], d$timeinv[2], length.out = L)

  one <- function(est, tru, title, ylab) {
    if (is.null(est) || !length(est)) return(NULL)
    n <- min(length(est), L)
    df <- data.frame(time = tg[seq_len(n)], estimate = est[seq_len(n)])
    has_truth <- !is.null(tru) && length(tru) == n
    # The truth column must exist BEFORE plot_ly(): plot_ly captures the data
    # frame by value, so a column added afterwards is invisible to add_trace()'s
    # ~formula. That resolves only at render time, which is why building the
    # plot object succeeds and the page then fails with "object 'truth' not
    # found".
    if (has_truth) df$truth <- tru
    p <- plotly::plot_ly(df, x = ~time, y = ~estimate, type = "scatter",
                         mode = "lines", name = "estimate",
                         line = list(color = "#c0392b", width = 2))
    if (has_truth)
      p <- plotly::add_trace(p, y = ~truth, name = "truth",
                             line = list(color = "grey40", width = 5, dash = "dot"))
    list(plot = p |> plotly::layout(title = title, xaxis = list(title = "time"),
                                    yaxis = list(title = ylab)),
         data = df)
  }
  add <- function(nm, obj) if (!is.null(obj)) plots[[nm]] <<- obj

  add("IE(t): indirect effect",
      one(cf$IE, tr$IE, "Indirect-effect curve, Z = 1 versus Z = 0", "IE(t)"))
  add("DE(t): direct effect",
      one(cf$DE, tr$DE, "Direct-effect curve, Z = 1 versus Z = 0", "DE(t)"))

  if (cf$surface && !is.null(res$delta.grid)) {
    # A coefficient surface, shown as its identified band: how strongly an input
    # `lag` seconds earlier contributes to the response at time t.
    surf <- function(S, dg, title, lab) {
      if (is.null(S) || !is.matrix(S)) return(NULL)
      P <- .cfma_lag_profile(S, dg, tg)
      df <- data.frame(time = rep(tg, each = nrow(P)),
                       lag = rep(as.numeric(rownames(P)), times = ncol(P)),
                       value = as.numeric(P))
      list(plot = plotly::plot_ly(x = tg, y = as.numeric(rownames(P)), z = P,
                                  type = "heatmap", colors = "RdBu",
                                  colorbar = list(title = lab)) |>
             plotly::layout(title = title,
                            xaxis = list(title = "response time t"),
                            yaxis = list(title = "lag  t - s")),
           data = df)
    }
    add("alpha(s,t): treatment -> mediator",
        surf(cf$alpha, res$delta.grid[1],
             "Treatment -> mediator surface, by lag", "alpha"))
    add("beta(s,t): mediator -> outcome",
        surf(cf$beta, res$delta.grid[3],
             "Mediator -> outcome surface, by lag", "beta"))
    add("gamma(s,t): direct",
        surf(cf$gamma, res$delta.grid[2],
             "Treatment -> outcome (direct) surface, by lag", "gamma"))
  } else {
    add("alpha(t): treatment -> mediator",
        one(cf$alpha, tr$alpha, "Treatment -> mediator curve", "alpha(t)"))
    add("beta(t): mediator -> outcome",
        one(cf$beta, tr$beta, "Mediator -> outcome curve", "beta(t)"))
    add("gamma(t): direct",
        one(cf$gamma, tr$gamma, "Direct-effect curve", "gamma(t)"))
  }

  # a few subject trajectories, so the input shape is visible
  ns <- min(nrow(d$Z), 6L)
  tt <- seq(d$timeinv[1], d$timeinv[2], length.out = ncol(d$Z))
  traj <- function(X, title, ylab) {
    tdf <- do.call(rbind, lapply(seq_len(ns), function(i)
      data.frame(time = tt, value = as.numeric(X[i, ]), subject = paste0("S", i))))
    list(plot = plotly::plot_ly(tdf, x = ~time, y = ~value, color = ~subject,
                                type = "scatter", mode = "lines") |>
           plotly::layout(title = title, xaxis = list(title = "time"),
                          yaxis = list(title = ylab)),
         data = tdf)
  }
  plots[["Treatment trajectories"]] <-
    traj(d$Z, sprintf("Treatment curves for the first %d subjects", ns), "Z(t)")
  plots[["Mediator trajectories"]] <-
    traj(d$M, sprintf("Mediator curves for the first %d subjects", ns), "M(t)")
  plots
}

register_method(list(
  id = "cfma",
  name = "cfma",
  full_name = "Causal Functional Mediation Analysis",
  short = paste("Treatment, mediator and outcome are all curves over time, and each",
                "response accumulates over an influence window of the recent past --",
                "so the mediation coefficients are surfaces in (input time, response",
                "time) and the direct and indirect effects are curves."),
  status = "ready",
  tags = c("functional data", "time-varying effects", "fMRI"),
  paper = list(
    citation = "Zhao, Y., Luo, X., Sobel, M. E., Lindquist, M. A., & Caffo, B. S. (2025). Causal functional mediation analysis with an application to functional magnetic resonance imaging data. Biostatistics, 26(1), kxaf019.",
    url = "https://doi.org/10.1093/biostatistics/kxaf019"),
  explain = file.path(APP_DIR, "methods", "cfma", "explain.md"),
  example_note = paste("50 subjects observed at 151 time points with a repetition time",
                       "of 2 s, generated from the influence-window model with",
                       "d1 = d2 = d3 = 6 s. The true coefficient surfaces are known, so",
                       "the results compare the estimates against them and overlay the",
                       "true effect curves."),
  data_inputs = list(
    list(id = "Z", label = "Treatment curves (N x T)",
         help = "One row per subject, one column per time point. All three files must share the same dimensions."),
    list(id = "M", label = "Mediator curves (N x T)",
         help = "One row per subject, one column per time point, same order as the treatment."),
    list(id = "Y", label = "Outcome curves (N x T)",
         help = "One row per subject, one column per time point, same order as the treatment.")
  ),
  params = list(
    list(id = "model", label = "Model", type = "select",
         choices = c("Influence window" = "historical",
                     "Concurrent (special case)" = "concurrent"),
         default = "historical",
         help = "The influence-window model lets each response accumulate over the preceding d seconds, so the coefficients are surfaces. The concurrent model is the special case in which every window is a single instant; it is much faster but assumes the response reacts within one time point."),
    list(id = "delta1", label = "Window d1: treatment -> mediator (time points)",
         type = "integer", default = 3, min = 1, max = 40,
         help = "How far back the treatment reaches in shaping the mediator. With a repetition time of 2 s, 3 points is a 6 s window. Ignored by the concurrent model."),
    list(id = "delta2", label = "Window d2: treatment -> outcome (time points)",
         type = "integer", default = 3, min = 1, max = 40,
         help = "How far back the treatment reaches in shaping the outcome directly. The widths need not agree with each other. Ignored by the concurrent model."),
    list(id = "delta3", label = "Window d3: mediator -> outcome (time points)",
         type = "integer", default = 3, min = 1, max = 40,
         help = "How far back the mediator reaches in shaping the outcome. Ignored by the concurrent model."),
    list(id = "nbasis", label = "Fourier basis functions", type = "integer",
         default = 11, min = 3, max = 15,
         help = "Used in both the lag and the time direction, so the cost grows quickly: on the built-in example 5 takes about 3 s, 11 about 20 s. Estimation error falls sharply up to about 11 and levels off after."),
    list(id = "lambda_s", label = "Roughness penalty across lag (lambda_s)",
         type = "numeric", default = 1, min = 0, max = 1000, step = 0.5,
         help = "Penalises curvature of each coefficient surface in the input-time direction. Ignored by the concurrent model, whose coefficients have no lag direction."),
    list(id = "lambda_t", label = "Roughness penalty across time (lambda_t)",
         type = "numeric", default = 1, min = 0, max = 1000, step = 0.5,
         help = "Penalises curvature in the response-time direction. This is the only penalty the concurrent model uses."),
    list(id = "intercept", label = "Include intercept curves",
         type = "checkbox", default = FALSE,
         help = "Adds the intercept curves i1(t) and i2(t). They are expanded in the same basis as the coefficient surfaces, so over a short influence window they can be nearly collinear with the treatment and the fit goes singular; if that happens, widen the windows or use fewer basis functions.")
  ),
  example = cfma_app_example,
  export_example = function(d) list(Z = matrix_to_df(d$Z), M = matrix_to_df(d$M),
                                    Y = matrix_to_df(d$Y)),
  parse = cfma_app_parse,
  describe_data = cfma_describe,
  run = cfma_run,
  summarize = cfma_summarize,
  plots = cfma_plots
))
