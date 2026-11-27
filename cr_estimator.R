# Fit and predict the competing-risks label-shift transformation model; compute OPG standard errors.
source("utility_functions.R")

# Competing-risks estimator -----------------------------------------------

cr_working_data <- function(source_data, target_data,
                            n_intervals, degree, z_bounds) {
  time <- source_data$time
  cause <- source_data$cause
  z <- as.matrix(source_data[, grep("^z", names(source_data))])
  target_z <- as.matrix(target_data[, grep("^z", names(target_data))])
  if (is.null(z_bounds)) z_bounds <- t(apply(rbind(z, target_z), 2, range))
  z_grid <- as.matrix(expand.grid(
    z1 = sort(unique(c(z[, 1], target_z[, 1]))),
    z2 = seq(z_bounds[2, 1], z_bounds[2, 2], length.out = 5)
  ))
  event_time <- sort(unique(time[cause > 0L]))
  risk <- vapply(event_time, function(t) sum(time >= t), numeric(1))
  deaths <- sapply(1:2, function(k) {
    vapply(event_time, function(t) sum(time == t & cause == k), numeric(1))
  })
  deaths <- t(deaths)
  all_deaths <- colSums(deaths)
  survival_before <- c(1, head(cumprod(1 - all_deaths / risk), -1L))
  jump <- sweep(deaths, 2L, survival_before / risk, "*")
  list(
    time = time, cause = cause, z = z, target_z = target_z,
    event_time = event_time, jump = jump,
    spline = ls_bspline(event_time, n_intervals, degree),
    z_bounds = z_bounds, z_grid = z_grid,
    event_subject = which(cause > 0L),
    event_index = match(time[cause > 0L], event_time),
    censored_subject = which(cause == 0L)
  )
}

cr_unpack <- function(par, p, m) {
  beta <- matrix(0, 2L, p)
  phi <- matrix(0, 2L, m)
  for (k in 1:2) {
    index <- ((k - 1L) * (p + m) + 1L):(k * (p + m))
    beta[k, ] <- par[index[seq_len(p)]]
    phi[k, ] <- par[index[p + seq_len(m)]]
  }
  list(beta = beta, phi = phi)
}

cr_loglik <- function(par, data, links) {
  p <- ncol(data$z)
  m <- data$spline$m
  pars <- cr_unpack(par, p, m)
  log_ratio <- vector("list", 2L)

  for (k in 1:2) {
    H <- as.vector(data$spline$B_u %*% pars$phi[k, ])
    log_h_target <- ls_log_h(
      outer(H, as.vector(data$target_z %*% pars$beta[k, ]), "+"), links[k]
    )
    log_denominator <- ls_log_sum_exp_rows(log_h_target) -
      log(nrow(data$target_z))
    log_ratio[[k]] <- sweep(
      ls_log_h(
        outer(H, as.vector(data$z %*% pars$beta[k, ]), "+"), links[k]
      ),
      1L, log_denominator, "-"
    )
  }

  event_part <- sum(vapply(seq_along(data$event_subject), function(r) {
    i <- data$event_subject[r]
    k <- data$cause[i]
    log_ratio[[k]][data$event_index[r], i]
  }, numeric(1)))

  censored_part <- sum(vapply(data$censored_subject, function(i) {
    after <- which(data$event_time > data$time[i])
    if (!length(after)) return(0)
    pieces <- unlist(lapply(1:2, function(k) {
      log(data$jump[k, after]) + log_ratio[[k]][after, i]
    }))
    ls_log_sum_exp(pieces)
  }, numeric(1)))

  event_part + censored_part
}

cr_gradient <- function(par, data, links) {
  p <- ncol(data$z)
  m <- data$spline$m
  pars <- cr_unpack(par, p, m)
  pieces <- vector("list", 2L)
  gradient_beta <- matrix(0, 2L, p)
  gradient_phi <- matrix(0, 2L, m)

  for (k in 1:2) {
    H <- as.vector(data$spline$B_u %*% pars$phi[k, ])
    s_target <- outer(H, as.vector(data$target_z %*% pars$beta[k, ]), "+")
    s_source <- outer(H, as.vector(data$z %*% pars$beta[k, ]), "+")
    log_h_target <- ls_log_h(s_target, links[k])
    log_denominator <- ls_log_sum_exp_rows(log_h_target) -
      log(nrow(data$target_z))
    k_target <- ls_log_h_derivative(s_target, links[k])
    k_source <- ls_log_h_derivative(s_source, links[k])
    target_weight <- ls_softmax_rows(log_h_target)
    mean_k_target <- rowSums(target_weight * k_target)
    denominator_beta <- sapply(seq_len(p), function(j) {
      rowSums(target_weight * k_target *
        rep(data$target_z[, j], each = nrow(s_target)))
    })
    pieces[[k]] <- list(
      log_ratio = sweep(ls_log_h(s_source, links[k]), 1L, log_denominator, "-"),
      k_source = k_source,
      mean_k_target = mean_k_target,
      denominator_beta = denominator_beta
    )
  }

  for (r in seq_along(data$event_subject)) {
    i <- data$event_subject[r]
    k <- data$cause[i]
    ell <- data$event_index[r]
    kap <- pieces[[k]]$k_source[ell, i]
    gradient_beta[k, ] <- gradient_beta[k, ] +
      kap * data$z[i, ] - pieces[[k]]$denominator_beta[ell, ]
    gradient_phi[k, ] <- gradient_phi[k, ] +
      data$spline$B_u[ell, ] * (kap - pieces[[k]]$mean_k_target[ell])
  }

  for (i in data$censored_subject) {
    after <- which(data$event_time > data$time[i])
    if (!length(after)) next
    log_piece <- score_beta <- score_phi <- list()
    for (k in 1:2) {
      ell <- after
      mass <- data$jump[k, after]
      kap <- pieces[[k]]$k_source[ell, i]
      log_piece[[k]] <- log(mass) + pieces[[k]]$log_ratio[ell, i]
      score_beta[[k]] <-
        kap * rep(data$z[i, ], each = length(kap)) -
        pieces[[k]]$denominator_beta[ell, , drop = FALSE]
      score_phi[[k]] <- data$spline$B_u[ell, , drop = FALSE] *
        (kap - pieces[[k]]$mean_k_target[ell])
    }
    all_log <- unlist(log_piece)
    weight <- exp(all_log - ls_log_sum_exp(all_log))
    start <- 1L
    for (k in 1:2) {
      index <- start:(start + length(log_piece[[k]]) - 1L)
      gradient_beta[k, ] <- gradient_beta[k, ] +
        colSums(score_beta[[k]] * weight[index])
      gradient_phi[k, ] <- gradient_phi[k, ] +
        colSums(score_phi[[k]] * weight[index])
      start <- max(index) + 1L
    }
  }

  unlist(lapply(1:2, function(k) {
    c(gradient_beta[k, ], gradient_phi[k, ])
  }))
}

cr_constraints <- function(par, data, links) {
  p <- ncol(data$z)
  pars <- cr_unpack(par, p, data$spline$m)
  monotonicity <- unlist(lapply(1:2, function(k) -diff(pars$phi[k, ])))
  # For two PH/PO causes, the endpoints cover the continuous z2 interval
  # at each discrete z1 support point; z_grid also includes interior points.
  cif_sum <- rowSums(sapply(1:2, function(k) {
    ls_inverse_link(
      pars$phi[k, ncol(pars$phi)] +
        as.vector(data$z_grid %*% pars$beta[k, ]), links[k]
    )
  }))
  c(monotonicity, cif_sum - 1)
}

predict_cr_cif <- function(fit, time, z) {
  z <- as.matrix(z)
  output <- array(0, c(length(time), nrow(z), 2L))
  for (k in 1:2) {
    H <- as.vector(fit$spline$basis(time) %*% fit$phi[k, ])
    output[, , k] <- ls_inverse_link(
      outer(H, as.vector(z %*% fit$beta[k, ]), "+"), fit$links[k]
    )
  }
  output
}

# Regression covariance, standard errors and 95% Wald intervals using OPG.
# Includes both first-stage estimates; the fitted spline basis is held fixed.
vcov_cr <- function(fit, source_data, target_data,
                    merge_equal = FALSE, tolerance = 1e-6) {
  ls_vcov_opg(fit, source_data, target_data, merge_equal, tolerance)
}

# Original-time cubic B-splines with an integrated squared second derivative penalty.
fit_cr <- function(source_data, target_data, links = c("PH", "PH"),
                   n_intervals = 5L, degree = 3L, z_bounds = NULL,
                   penalty = 0.01) {
  stopifnot(degree == 3L)
  data <- cr_working_data(source_data, target_data, n_intervals, degree, z_bounds)
  p <- ncol(data$z)
  m <- data$spline$m
  u <- data$event_time
  edges <- as.numeric(quantile(u, seq(0, 1, length.out = n_intervals + 1)))
  knots <- c(rep(edges[1], degree + 1), edges[-c(1, length(edges))],
    rep(tail(edges, 1), degree + 1))
  # For cubic splines the product of second derivatives is quadratic.
  grid <- as.vector(rbind(head(edges, -1),
    (head(edges, -1) + tail(edges, -1)) / 2, tail(edges, -1)))
  weight <- rep(diff(edges) / 6, each = 3) * rep(c(1, 4, 1), n_intervals)
  D <- splines::splineDesign(knots, grid, ord = degree + 1,
    derivs = rep(2L, length(grid)))
  R <- crossprod(D * sqrt(weight))
  nuisance <- unlist(lapply(0:1, function(k) k * (p + m) + p + seq_len(m)))
  objective <- function(par) {
    phi <- cr_unpack(par, p, m)$phi
    cr_loglik(par, data, links) - penalty * sum((phi %*% R) * phi)
  }
  gradient <- function(par) {
    phi <- cr_unpack(par, p, m)$phi
    g <- cr_gradient(par, data, links)
    g[nuisance] <- g[nuisance] - 2 * penalty * as.vector(t(phi %*% R))
    g
  }
  initial <- rep(c(rep(0, p), seq(-3.5, -2.5, length.out = m)), 2L)
  optimizer <- nloptr::slsqp(initial,
    fn = function(par) -objective(par), gr = function(par) -gradient(par),
    lower = rep(c(rep(-3, p), rep(-10, m)), 2L),
    upper = rep(c(rep(3, p), rep(5, m)), 2L),
    hin = function(par) cr_constraints(par, data, links),
    deprecatedBehavior = FALSE,
    control = list(xtol_rel = 1e-7, maxeval = 1000L))
  constraint <- max(cr_constraints(optimizer$par, data, links))
  if (!(optimizer$convergence %in% 1:4) || constraint > 1e-6)
    stop("Penalized CR optimization did not produce a feasible converged fit.")
  pars <- cr_unpack(optimizer$par, p, m)
  curvature <- matrix(0, length(initial), length(initial))
  for (k in 0:1) {
    j <- k * (p + m) + p + seq_len(m)
    curvature[j, j] <- 2 * penalty * R
  }
  list(beta = pars$beta, phi = pars$phi, spline = data$spline,
    links = links, z_bounds = data$z_bounds,
    loglik = cr_loglik(optimizer$par, data, links),
    convergence = optimizer$convergence, constraint = constraint,
    optimizer = optimizer, penalty = penalty, time_scale = "identity",
    penalty_curvature = curvature)
}
