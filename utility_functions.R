# Shared spline, link, and two-sample OPG variance calculations.
# `ls_` means label shift and avoids name clashes with other functions.

# Handy calculations ------------------------------------------------------

# log-sum-exp: log(sum(exp(x))) = a + log(sum(exp(x - a)))
ls_log_sum_exp <- function(x) {
  a <- max(x)
  a + log(sum(exp(x - a)))
}

# Row-wise log-sum-exp of a matrix
ls_log_sum_exp_rows <- function(M) {
  mx <- M[cbind(
    seq_len(nrow(M)),
    max.col(M, ties.method = "first")
  )]
  mx + log(rowSums(exp(M - mx)))
}

# inverse link g^{-1}(s)
ls_inverse_link <- function(s, link) {
  if (link == "PH") {
    return(-expm1(-exp(s)))
  }
  if (link == "PO") {
    return(plogis(s))
  }
  stop("Unknown link.")
}

# link g(u), the inverse of ls_inverse_link()
ls_link <- function(u, link) {
  if (link == "PH") {
    return(log(-log1p(-u)))
  }
  if (link == "PO") {
    return(qlogis(u))
  }
  stop("Unknown link.")
}

# log h(s), where h is the derivative of the inverse link
ls_log_h <- function(s, link) {
  if (link == "PH") {
    return(s - exp(s))
  }
  if (link == "PO") {
    return(-abs(s) - 2 * log1p(exp(-abs(s))))
  }
  stop("Unknown link.")
}

# Derivative of log h(s)
ls_log_h_derivative <- function(s, link) {
  if (link == "PH") {
    return(1 - exp(s))
  }
  if (link == "PO") {
    return(-tanh(s / 2))
  }
  stop("Unknown link.")
}

# softmax by row
ls_softmax_rows <- function(log_M) {
  row_max <- log_M[cbind(
    seq_len(nrow(log_M)),
    max.col(log_M, ties.method = "first")
  )]
  weights <- exp(log_M - row_max)
  weights / rowSums(weights)
}

# Baseline CIF F_0(t) = mass * (1 - exp(-rate * t))
ls_true_cif <- function(t, mass, rate) {
  mass * (-expm1(-rate * t))
}

# H(t) = g(F_0(t))
ls_true_baseline <- function(t, mass, rate, link) {
  if (link == "PH") {
    return(log(-log1p(-ls_true_cif(t, mass, rate))))
  }
  if (link == "PO") {
    return(qlogis(ls_true_cif(t, mass, rate)))
  }
  stop("Unknown link.")
}

# d/dt H(t)
ls_true_baseline_deriv <- function(t, mass, rate, link) {
  f0 <- ls_true_cif(t, mass, rate)
  fp <- mass * rate * exp(-rate * t)
  if (link == "PH") {
    return(fp / ((1 - f0) * -log1p(-f0)))
  }
  if (link == "PO") {
    return(fp / (f0 * (1 - f0)))
  }
  stop("Unknown link.")
}

# Spline functions --------------------------------------------------------

ls_bspline_log_time <- function(u, n_intervals = 3, degree = 3) {
  if (any(u <= 0) || n_intervals < 2 || degree < 1) {
    stop("Positive event times, at least two intervals, and degree >= 1 needed.")
  }
  a <- min(u)
  b <- max(u)
  u_scale <- log(u)
  a_scale <- log(a)
  b_scale <- log(b)
  knot_fraction <- seq_len(n_intervals - 1) / n_intervals
  interior <- as.numeric(quantile(u_scale, knot_fraction, names = FALSE))
  if (any(diff(interior) <= 0)) stop("Repeated interior knots.")
  knots <- c(
    rep(a_scale, degree + 1), interior,
    rep(b_scale, degree + 1)
  )
  m <- length(knots) - degree - 1
  greville <- vapply(seq_len(m), function(j) {
    mean(knots[(j + 1):(j + degree)])
  }, numeric(1))
  basis <- function(t) {
    t <- as.numeric(t)
    if (any(!is.finite(t))) stop("Prediction times must be finite.")
    B <- matrix(0, nrow = length(t), ncol = m)
    below <- t < a
    above <- t > b
    inside <- !(below | above)
    if (any(inside)) {
      B[inside, ] <- splines::splineDesign(
        knots, log(t[inside]),
        ord = degree + 1, outer.ok = FALSE
      )
    }
    B[below, 1] <- 1
    B[above, m] <- 1
    B
  }
  list(
    m = m, greville = greville,
    B_u = basis(u), basis = basis
  )
}

ls_bspline <- function(u, n_intervals = 3, degree = 3) {
  if (any(u <= 0) || n_intervals < 2 || degree < 1) {
    stop("Positive event times, at least two intervals, and degree >= 1 needed.")
  }
  a <- min(u)
  b <- max(u)
  knot_fraction <- seq_len(n_intervals - 1) / n_intervals
  interior <- as.numeric(quantile(u, knot_fraction, names = FALSE))
  if (any(diff(interior) <= 0)) stop("Repeated interior knots.")
  knots <- c(
    rep(a, degree + 1), interior,
    rep(b, degree + 1)
  )
  m <- length(knots) - degree - 1
  greville <- vapply(seq_len(m), function(j) {
    mean(knots[(j + 1):(j + degree)])
  }, numeric(1))
  basis <- function(t) {
    t <- as.numeric(t)
    if (any(!is.finite(t))) stop("Prediction times must be finite.")
    B <- matrix(0, nrow = length(t), ncol = m)
    below <- t < a
    above <- t > b
    inside <- !(below | above)
    if (any(inside)) {
      B[inside, ] <- splines::splineDesign(
        knots, t[inside],
        ord = degree + 1, outer.ok = FALSE
      )
    }
    B[below, 1] <- 1
    B[above, m] <- 1
    B
  }
  list(
    m = m, greville = greville,
    B_u = basis(u), basis = basis
  )
}

# KM/AJ derivatives and two-sample OPG sandwich variance -------------------
# The selected spline basis and event times are held fixed. No tail completion.

ls_mass_influence <- function(time, cause, event_time, n_causes) {
  n <- length(time)
  L <- length(event_time)
  mass <- matrix(0, L, n_causes)
  alpha <- lapply(seq_len(n_causes), function(k) matrix(0, n, L))
  survival <- 1
  survival_deriv <- numeric(n)
  for (l in seq_len(L)) {
    at_risk <- as.numeric(time >= event_time[l])
    risk <- sum(at_risk)
    hazard <- vapply(seq_len(n_causes), function(k) {
      sum(time == event_time[l] & cause == k) / risk
    }, numeric(1))
    delta <- sapply(seq_len(n_causes), function(k) {
      (as.numeric(time == event_time[l] & cause == k) - hazard[k] * at_risk) / (risk / n)
    })
    mass[l, ] <- survival * hazard
    for (k in seq_len(n_causes)) {
      alpha[[k]][, l] <- hazard[k] * survival_deriv + survival * delta[, k]
    }
    survival_deriv <- (1 - sum(hazard)) * survival_deriv - survival * rowSums(delta)
    survival <- survival * (1 - sum(hazard))
  }
  list(mass = as.vector(mass), alpha = do.call(cbind, alpha))
}

ls_vcov_opg <- function(fit, source_data, target_data,
                       merge_equal = FALSE, tolerance = 1e-6) {
  links <- if (is.null(fit$links)) fit$link else fit$links
  K <- length(links)
  cause <- if (K == 1) source_data$status else source_data$cause
  z <- as.matrix(source_data[, grep("^z", names(source_data))])
  zq <- as.matrix(target_data[, grep("^z", names(target_data))])
  time <- source_data$time
  n <- nrow(z)
  nq <- nrow(zq)
  p <- ncol(z)
  m <- fit$spline$m
  block_size <- p + m
  d <- K * block_size
  beta <- if (K == 1) matrix(fit$beta, 1) else fit$beta
  phi <- if (K == 1) matrix(fit$phi, 1) else fit$phi
  u <- sort(unique(time[cause > 0]))
  L <- length(u)
  B <- fit$spline$basis(u)
  V <- K * L
  masses <- ls_mass_influence(time, cause, u, K)
  score_p <- array(0, c(V, n, d))
  score_q <- array(0, c(V, nq, d))
  log_ratio <- matrix(0, V, n)
  ratio_q <- matrix(0, V, nq)

  for (k in seq_len(K)) {
    term <- (k - 1) * L + seq_len(L)
    coordinate <- (k - 1) * block_size + seq_len(block_size)
    H <- as.vector(B %*% phi[k, ])
    eta_p <- outer(H, as.vector(z %*% beta[k, ]), "+")
    eta_q <- outer(H, as.vector(zq %*% beta[k, ]), "+")
    log_hq <- ls_log_h(eta_q, links[k])
    log_den <- ls_log_sum_exp_rows(log_hq) - log(nq)
    log_ratio[term, ] <- ls_log_h(eta_p, links[k]) - log_den
    ratio_q[term, ] <- exp(log_hq - log_den)
    weight <- ls_softmax_rows(log_hq)
    kp <- ls_log_h_derivative(eta_p, links[k])
    kq <- ls_log_h_derivative(eta_q, links[k])
    mean_k <- rowSums(weight * kq)
    mu <- cbind((weight * kq) %*% zq, B * mean_k)
    for (j in seq_len(p)) {
      score_p[term, , coordinate[j]] <- sweep(kp, 2, z[, j], "*") - mu[, j]
      score_q[term, , coordinate[j]] <- sweep(kq, 2, zq[, j], "*") - mu[, j]
    }
    for (j in seq_len(m)) {
      score_p[term, , coordinate[p + j]] <- (kp - mean_k) * B[, j]
      score_q[term, , coordinate[p + j]] <- (kq - mean_k) * B[, j]
    }
  }

  individual_score <- matrix(0, n, d)
  term_weight <- numeric(V)
  source_correction <- matrix(0, V, d)
  target_correction <- matrix(0, V, d)
  for (i in seq_len(n)) {
    if (cause[i] > 0) {
      k <- cause[i]
      l <- match(time[i], u)
      v <- (k - 1) * L + l
      individual_score[i, ] <- score_p[v, i, ]
      term_weight[v] <- term_weight[v] + 1
    } else {
      after <- which(u > time[i])
      if (!length(after)) next
      term <- unlist(lapply(seq_len(K), function(k) (k - 1) * L + after))
      term <- term[masses$mass[term] > 0]
      log_piece <- log(masses$mass[term]) + log_ratio[term, i]
      lambda <- exp(log_piece - ls_log_sum_exp(log_piece))
      e <- matrix(score_p[term, i, ], length(term), d)
      c_i <- colSums(e * lambda)
      individual_score[i, ] <- c_i
      term_weight[term] <- term_weight[term] + lambda
      centered_e <- sweep(e, 2, c_i, "-")
      source_correction[term, ] <- source_correction[term, ] +
        centered_e * (lambda / masses$mass[term]) / n
      target_correction[term, ] <- target_correction[term, ] + centered_e * lambda / n
    }
  }
  J <- crossprod(individual_score) / n
  if (!is.null(fit$penalty_curvature)) J <- J + fit$penalty_curvature / n
  xi_p <- sweep(individual_score, 2, colMeans(individual_score), "-") +
    masses$alpha %*% source_correction
  xi_q <- -crossprod(ratio_q, target_correction)
  for (j in seq_len(d)) {
    xi_q[, j] <- xi_q[, j] - colSums(ratio_q * score_q[, , j] * (term_weight / n))
  }
  xi_p <- sweep(xi_p, 2, colMeans(xi_p), "-")
  xi_q <- sweep(xi_q, 2, colMeans(xi_q), "-")
  regression <- unlist(lapply(seq_len(K), function(k) (k - 1) * block_size + seq_len(p)))
  scale <- sqrt(diag(J))
  omega_p <- crossprod(xi_p) / n^2
  omega_q <- crossprod(xi_q) / nq^2
  groups <- lapply(seq_len(K), function(k) seq_len(m))
  reduced_information <- J
  reduced_rcond <- rcond(J / outer(scale, scale))
  if (merge_equal) {
    groups <- lapply(seq_len(K), function(k) {
      c(1L, 1L + cumsum(abs(diff(phi[k, ])) > tolerance))
    })
    group_count <- vapply(groups, max, numeric(1))
    T <- matrix(0, d, K * p + sum(group_count))
    next_column <- 0L
    for (k in seq_len(K)) {
      offset <- (k - 1L) * block_size
      T[offset + seq_len(p), next_column + seq_len(p)] <- diag(p)
      T[cbind(offset + p + seq_len(m), next_column + p + groups[[k]])] <- 1
      next_column <- next_column + p + group_count[k]
    }
    reduced_information <- crossprod(T, J %*% T)
    reduced_scale <- sqrt(diag(reduced_information))
    reduced_inverse <- solve(reduced_information /
      outer(reduced_scale, reduced_scale)) / outer(reduced_scale, reduced_scale)
    inverse_beta <- T[regression, , drop = FALSE] %*% reduced_inverse %*% t(T)
    reduced_rcond <- rcond(reduced_information / outer(reduced_scale, reduced_scale))
  } else {
    inverse <- solve(J / outer(scale, scale)) / outer(scale, scale)
    inverse_beta <- inverse[regression, , drop = FALSE]
  }
  vp <- inverse_beta %*% omega_p %*% t(inverse_beta)
  vq <- inverse_beta %*% omega_q %*% t(inverse_beta)
  covariance <- vp + vq
  estimate <- as.vector(t(beta))
  coefficient_names <- if (K == 1L) colnames(z) else {
    unlist(lapply(seq_len(K), function(k) paste0("cause", k, ".", colnames(z))))
  }
  dimnames(covariance) <- list(coefficient_names, coefficient_names)
  se <- setNames(sqrt(diag(covariance)), coefficient_names)
  coefficients <- cbind(estimate = estimate, se = se,
    lower = estimate - qnorm(.975) * se,
    upper = estimate + qnorm(.975) * se)
  rownames(coefficients) <- coefficient_names
  list(vcov = covariance, se = se, coefficients = coefficients,
       source_vcov = vp, target_vcov = vq, information = J,
       source_influence = xi_p, target_influence = xi_q,
       individual_score = individual_score,
       score = colMeans(individual_score), rcond = rcond(J / outer(scale, scale)),
       variance_method = paste0(if (merge_equal) "grouped_opg" else "opg",
         if (!is.null(fit$penalty_curvature)) "_penalized" else ""),
       groups = groups, group_count = vapply(groups, max, numeric(1)),
       reduced_information = reduced_information, reduced_rcond = reduced_rcond)
}
