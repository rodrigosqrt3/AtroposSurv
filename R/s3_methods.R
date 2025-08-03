# ===========================================================================
# SECAO 3.3: METODOS S3 PARA A CLASSE "survatropos.reg"
# ===========================================================================

#' Imprime um objeto survatropos.reg
#'
#' @param x Um objeto da classe \code{survatropos.reg}.
#' @param ... Argumentos adicionais (nao usados).
#'
#' @method print survatropos.reg
#' @export
print.survatropos.reg <- function(x, ...) {
  cat("Modelo de Regressao de Sobrevivencia Atropos\n\n")
  cat("Formula: ")
  print(x$formula)
  cat("\nCoeficientes de Regressao (betas):\n")
  print(x$coefficients)
  cat("\nParametros de Forma (theta, psi):\n")
  print(x$shape_params)
  cat("\nLog-Verossimilhanca:", x$loglik, "\n")
  invisible(x)
}


#' Sumariza um objeto survatropos.reg
#'
#' @param object Um objeto da classe \code{survatropos.reg}.
#' @param ... Argumentos adicionais (nao usados).
#' @importFrom stats vcov
#' @return Um objeto da classe \code{summary.survatropos.reg}.
#' @method summary survatropos.reg
#' @export
summary.survatropos.reg <- function(object, ...) {

  # Extrair vcov (agora com o metodo vcov.survatropos.reg)
  vcov_mat <- tryCatch(vcov(object), error = function(e) NULL)

  # Tabela para os coeficientes de regressao (betas)
  betas <- object$coefficients
  n_beta <- length(betas)
  beta_table <- matrix(NA, nrow = n_beta, ncol = 4)
  colnames(beta_table) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  rownames(beta_table) <- names(betas)
  beta_table[, "Estimate"] <- betas

  # Tabela para os parametros de forma (theta, psi)
  shapes <- object$shape_params
  n_shape <- length(shapes)
  shape_table <- matrix(NA, nrow = n_shape, ncol = 2)
  colnames(shape_table) <- c("Estimate", "Std. Error")
  rownames(shape_table) <- names(shapes)
  shape_table[, "Estimate"] <- shapes

  # Preencher erros padrao e estatisticas se a vcov estiver disponivel
  if (!is.null(vcov_mat)) {
    # Erros padrao para betas (direto da vcov)
    se_beta <- sqrt(diag(vcov_mat)[1:n_beta])
    beta_table[, "Std. Error"] <- se_beta
    z_vals <- betas / se_beta
    beta_table[, "z value"] <- z_vals
    beta_table[, "Pr(>|z|)"] <- 2 * stats::pnorm(abs(z_vals), lower.tail = FALSE)

    # Metodo Delta para os erros padrao de theta e psi
    log_theta_est <- log(shapes["theta"])
    log_psi_est <- log(shapes["psi"])
    var_log_theta <- vcov_mat[n_beta + 1, n_beta + 1]
    var_log_psi <- vcov_mat[n_beta + 2, n_beta + 2]

    se_theta <- sqrt(exp(log_theta_est)^2 * var_log_theta)
    se_psi <- sqrt(exp(log_psi_est)^2 * var_log_psi)

    shape_table["theta", "Std. Error"] <- se_theta
    shape_table["psi", "Std. Error"] <- se_psi
  }

  summary_obj <- list(
    formula = object$formula,
    beta_table = beta_table,
    shape_table = shape_table,
    loglik = object$loglik,
    n = object$n,
    events = object$events,
    convergence = object$convergence,
    vcov_available = !is.null(vcov_mat)
  )

  class(summary_obj) <- "summary.survatropos.reg"
  return(summary_obj)
}


#' @method print summary.survatropos.reg
#' @export
print.summary.survatropos.reg <- function(x, digits = 4, ...) {
  cat("Modelo de Regressao de Sobrevivencia Atropos\n\n")
  cat("Formula: ")
  print(x$formula)
  cat("\nCoeficientes de Regressao:\n")
  stats::printCoefmat(x$beta_table, digits = digits, na.print = "NA")
  cat("\nParametros de Forma:\n")
  stats::printCoefmat(x$shape_table, digits = digits, na.print = "NA")

  if (!x$vcov_available) {
    cat("\n(Erros padrao nao puderam ser calculados - Hessiana singular)\n")
  }

  cat("\nLog-Verossimilhanca:", format(x$loglik, digits = digits))
  aic_val <- -2 * x$loglik + 2 * (nrow(x$beta_table) + nrow(x$shape_table))
  cat(" | AIC:", format(aic_val, digits = digits))
  cat("\nObservacoes:", x$n, ", Eventos:", x$events, "\n")

  if (x$convergence != 0) {
    cat("Aviso: Otimizador nao convergiu (codigo:", x$convergence, ")\n")
  }
  invisible(x)
}


#' Previsao para um Modelo de Sobrevivencia Atropos
#'
#' @param object Um objeto da classe \code{survatropos.reg}.
#' @param newdata Um data.frame contendo as covariaveis para a previsao.
#' @param time_grid Um vetor numerico de pontos de tempo para calcular a sobrevivencia.
#' @param interval Tipo de intervalo a ser retornado. "none" para a estimativa pontual,
#'   "confidence" para incluir um intervalo de confianca por bootstrap parametrico.
#' @param level O nivel de confianca para o intervalo.
#' @param n_sim O numero de simulacoes a serem usadas para o intervalo de confianca.
#' @param ... Argumentos adicionais (nao usados).
#' @importFrom stats vcov
#' @return Se \code{interval = "none"}, um vetor numerico com a probabilidade de
#'   sobrevivencia media. Se \code{interval = "confidence"}, um data.frame com
#'   \code{time}, \code{surv}, \code{lower}, e \code{upper}.
#' @method predict survatropos.reg
#' @export
predict.survatropos.reg <- function(object, newdata, time_grid,
                                    interval = c("none", "confidence"),
                                    level = 0.95, n_sim = 1000, ...) {

  interval <- match.arg(interval)

  calculate_mean_surv <- function(fit_obj, data, times) {
    beta <- stats::coef(fit_obj)
    shape <- fit_obj$shape_params
    theta <- shape["theta"]
    psi <- shape["psi"]
    if (is.na(theta) || theta <= 1e-6) return(rep(NA, length(times)))

    formula <- fit_obj$formula
    rhs_formula <- formula
    rhs_formula[[2]] <- NULL
    X_mat <- stats::model.matrix(rhs_formula, data = data)

    eta <- X_mat %*% beta
    mu_i <- exp(eta)

    alpha <- 1 / (theta + 1)
    term_num_phi_factor <- 1 - (1 + psi)^(alpha - 1)
    term_den_phi_factor <- expm1(alpha * log1p(psi))
    if (abs(term_den_phi_factor) < 1e-9) return(rep(NA, length(times)))

    log_phi_i <- log(alpha) - log(mu_i) + log(term_num_phi_factor) - log(term_den_phi_factor)
    phi_i <- exp(log_phi_i)
    omega_i <- psi * phi_i

    surv_individual <- matrix(NA, nrow = length(times), ncol = nrow(data))
    for (i in 1:nrow(data)) {
      surv_individual[, i] <- 1 - patropos(q = times, theta = theta, phi = phi_i[i], omega = omega_i[i])
    }
    return(rowMeans(surv_individual, na.rm = TRUE))
  }

  mean_survival_curve <- calculate_mean_surv(object, newdata, time_grid)

  if (interval == "none") {
    return(mean_survival_curve)
  }

  if (interval == "confidence") {
    if (is.null(object$vcov)) {
      warning("Matriz vcov nao disponivel. Impossivel calcular o IC.")
      return(mean_survival_curve)
    }

    params_est <- c(object$coefficients, log(object$shape_params))
    vcov_mat <- vcov(object)

    simulated_params <- MASS::mvrnorm(n = n_sim, mu = params_est, Sigma = vcov_mat)

    n_beta <- length(object$coefficients)
    log_theta_idx <- n_beta + 1
    min_log_theta <- log(0.01)
    max_log_theta <- log(50000)
    simulated_params[, log_theta_idx] <- pmax(min_log_theta, pmin(max_log_theta, simulated_params[, log_theta_idx]))

    surv_sims <- matrix(NA, nrow = length(time_grid), ncol = n_sim)
    fit_sim <- object

    for (i in 1:n_sim) {
      beta_sim <- simulated_params[i, 1:n_beta]
      shape_sim <- exp(simulated_params[i, (n_beta + 1):ncol(simulated_params)])
      fit_sim$coefficients <- beta_sim
      fit_sim$shape_params <- shape_sim
      surv_sims[, i] <- tryCatch(calculate_mean_surv(fit_sim, newdata, time_grid),
                                 error = function(e) { rep(NA, length(time_grid)) })
    }

    alpha_ci <- (1 - level) / 2
    lower_bound <- apply(surv_sims, 1, stats::quantile, probs = alpha_ci, na.rm = TRUE)
    upper_bound <- apply(surv_sims, 1, stats::quantile, probs = 1 - alpha_ci, na.rm = TRUE)

    result_df <- data.frame(time = time_grid, surv = mean_survival_curve, lower = lower_bound, upper = upper_bound)
    return(result_df)
  }
}


#' @method vcov survatropos.reg
#' @export
vcov.survatropos.reg <- function(object, ...) {
  vcov_matrix <- object$vcov
  if (is.null(vcov_matrix)) {
    stop("Matriz de variancia-covariancia nao disponivel no objeto do modelo.")
  }
  return(vcov_matrix)
}


#' Calcula Intervalos de Confianca para os Parametros
#'
#' @param object Um objeto da classe \code{survatropos.reg}.
#' @param parm Parametros a serem incluidos (nao usado, todos sao retornados).
#' @param level O nivel de confianca desejado.
#' @param ... Argumentos adicionais (nao usados).
#' @importFrom stats vcov
#' @return Uma matriz com as estimativas e os limites inferior e superior do
#'   intervalo de confianca para cada parametro.
#' @method confint survatropos.reg
#' @export
confint.survatropos.reg <- function(object, parm, level = 0.95, ...) {
  betas <- object$coefficients
  shape_params_log <- log(object$shape_params)
  beta_names <- names(betas)
  shape_names <- names(shape_params_log)
  estimates_log_scale <- c(betas, shape_params_log)

  vcov_mat <- vcov(object)
  std_errors <- sqrt(diag(vcov_mat))

  alpha <- 1 - level
  z_value <- stats::qnorm(1 - alpha / 2)
  margin_of_error <- z_value * std_errors

  lower_bound_log_scale <- estimates_log_scale - margin_of_error
  upper_bound_log_scale <- estimates_log_scale + margin_of_error

  ci_table <- cbind(Estimate = numeric(length(estimates_log_scale)),
                    "Lower CI" = numeric(length(estimates_log_scale)),
                    "Upper CI" = numeric(length(estimates_log_scale)))
  rownames(ci_table) <- names(estimates_log_scale)

  ci_table[beta_names, "Estimate"] <- betas
  ci_table[beta_names, "Lower CI"] <- lower_bound_log_scale[beta_names]
  ci_table[beta_names, "Upper CI"] <- upper_bound_log_scale[beta_names]

  ci_table[shape_names, "Estimate"] <- exp(shape_params_log)
  ci_table[shape_names, "Lower CI"] <- exp(lower_bound_log_scale[shape_names])
  ci_table[shape_names, "Upper CI"] <- exp(upper_bound_log_scale[shape_names])

  attr(ci_table, "level") <- level
  return(ci_table)
}

#' Extrai a Log-Verossimilhanca
#'
#' @param object Um objeto da classe \code{survatropos.reg}.
#' @param ... Argumentos adicionais (nao usados).
#'
#' @return Um objeto da classe \code{logLik}.
#' @method logLik survatropos.reg
#' @export
logLik.survatropos.reg <- function(object, ...) {
  loglik <- object$loglik
  num_params <- length(object$coefficients) + length(object$shape_params)
  attr(loglik, "df") <- num_params
  attr(loglik, "nobs") <- object$n
  class(loglik) <- "logLik"
  return(loglik)
}


#' Calcula o AIC
#'
#' @param object Um objeto da classe \code{survatropos.reg}.
#' @param ... Argumentos adicionais.
#' @param k A penalidade por parametro.
#'
#' @return O valor do AIC.
#' @method AIC survatropos.reg
#' @export
AIC.survatropos.reg <- function(object, ..., k = 2) {
  loglik <- object$loglik
  num_params <- length(object$coefficients) + length(object$shape_params)
  aic_value <- -2 * loglik + k * num_params
  return(aic_value)
}
