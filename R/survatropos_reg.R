# ===========================================================================
# SECAO 3: MODELO DE REGRESSAO DE SOBREVIVENCIA ATROPOS
# ===========================================================================

# 3.1 --- Funcao de Log-Verossimilhanca para o Modelo de Regressao ---

neg_loglik_surv_reg_atropos <- function(params, X_mat, time, event, link_inv = exp) {
  # 1. Desempacotar parametros
  n_beta <- ncol(X_mat)
  beta <- params[1:n_beta]
  log_theta <- params[n_beta + 1]
  log_psi <- params[n_beta + 2]

  theta <- exp(log_theta)
  psi <- exp(log_psi)

  if (!is.finite(theta) || !is.finite(psi) || theta <= 1e-6 || psi <= 1e-6) return(1e12)

  # 2. Calcular parametros individuais
  eta <- X_mat %*% beta
  mu_i <- link_inv(eta)

  if (any(!is.finite(mu_i)) || any(mu_i <= 0)) return(1e12)

  alpha <- 1 / (theta + 1)
  term_num_phi_factor <- 1 - (1 + psi)^(alpha - 1)
  term_den_phi_factor <- expm1(alpha * log1p(psi))

  if (abs(term_den_phi_factor) < 1e-9) return(1e12)

  log_phi_i <- log(alpha) - log(mu_i) + log(term_num_phi_factor) - log(term_den_phi_factor)
  phi_i <- exp(log_phi_i)
  omega_i <- psi * phi_i

  # Verificar se algum dos parametros calculados e invalido
  if (any(!is.finite(phi_i)) || any(phi_i <= 0) || any(!is.finite(omega_i)) || any(omega_i <= 0)) {
    return(1e12)
  }

  # 3. Calcular a log-verossimilhanca
  loglik <- 0

  # Contribuicoes para eventos observados
  idx_event <- which(event == 1)
  if (length(idx_event) > 0) {
    for (i in seq_along(idx_event)) {
      k <- idx_event[i]
      f_val <- datropos(time[k], theta, phi_i[k], omega_i[k])
      loglik <- loglik + log(f_val + .Machine$double.eps)
    }
  }

  # Contribuicoes para dados censurados
  idx_censored <- which(event == 0)
  if (length(idx_censored) > 0) {
    for (i in seq_along(idx_censored)) {
      k <- idx_censored[i]
      s_val <- S_atropos(time[k], theta, phi_i[k], omega_i[k])
      loglik <- loglik + log(s_val + .Machine$double.eps)
    }
  }

  if (!is.finite(loglik)) {
    return(1e12)
  }

  return(-loglik)
}


#' Ajusta um Modelo de Regressao de Sobrevivencia Atropos
#'
#' @description
#' Esta e a funcao principal para ajustar o modelo de regressao de Tempo de Vida
#' Acelerado (AFT) baseado na distribuicao Atropos de tres parametros.
#'
#' @param formula Um objeto da classe \code{formula}: uma descricao simbolica do
#'   modelo a ser ajustado. A resposta deve ser um objeto \code{Surv}, como em
#'   \code{Surv(time, status) ~ x1 + x2}.
#' @param data Um data.frame contendo as variaveis do modelo.
#' @param initial_params (Opcional) Um vetor de valores iniciais para os
#'   parametros de otimizacao. Se \code{NULL}, uma heuristica interna e usada.
#' @param ... Argumentos adicionais a serem passados para a funcao \code{optim}.
#'
#' @return Um objeto da classe \code{"survatropos.reg"}, que e uma lista contendo:
#' \item{coefficients}{Um vetor nomeado com os coeficientes de regressao (betas).}
#' \item{shape_params}{Um vetor nomeado com os parametros de forma (theta, psi).}
#' \item{vcov}{A matriz de variancia-covariancia dos parametros na escala de otimizacao.}
#' \item{loglik}{O valor da log-verossimilhanca no ponto de maxima.}
#' \item{n}{O numero de observacoes usadas no ajuste.}
#' \item{events}{O numero de eventos (nao censurados) observados.}
#' \item{formula}{A formula do modelo utilizada.}
#' \item{convergence}{O codigo de convergencia retornado pela funcao \code{optim}.}
#'
#' @export
#' @importFrom survival survreg Surv
#' @importFrom stats model.frame model.matrix model.response optim
#'

#' @examples
#' # Exemplo com o conjunto de dados 'veteran' do pacote survival
#' # (Requer que o pacote survival esteja carregado para o exemplo)
#' # if (requireNamespace("survival", quietly = TRUE)) {
#' #   data(veteran, package = "survival")
#' #   # Simplificando os dados para o exemplo
#' #   vet_simple <- veteran[, c("time", "status", "karno", "age")]
#' #   vet_simple <- vet_simple[complete.cases(vet_simple), ]
#' #
#' #   # Ajustando o modelo
#' #   fit <- survatropos.reg(Surv(time, status) ~ karno + age, data = vet_simple)
#' #   print(fit)
#' #   summary(fit)
#' # }
survatropos.reg <- function(formula, data, initial_params = NULL, ...) {

  # 1. Processar a formula e os dados
    mf <- model.frame(formula, data)
    Y <- model.response(mf)
    X_mat <- model.matrix(formula, data)

    if (!inherits(Y, "Surv")) {
      stop("A resposta deve ser um objeto da classe 'Surv'...")
    }
    time <- Y[, 1]
    event <- Y[, 2]

    # Adicione estas linhas de depuracao:
    cat("Dimensoes de X_mat:", dim(X_mat), "\n")
    cat("Comprimento de 'time':", length(time), "\n")
    cat("Resumo de 'time':\n"); print(summary(time))
    cat("Tabela de 'event':\n"); print(table(event))
    if(any(is.na(time)) || any(is.na(event)) || any(is.na(X_mat))) {
      cat("!!! AVISO: NAs encontrados nos dados de entrada da funcao de ajuste !!!\n")
    }

  # 2. Definir valores iniciais
  n_beta <- ncol(X_mat)

  if (is.null(initial_params)) {
    # Heuristica para os betas
    fit_weibull_init <- tryCatch(
      survival::survreg(formula, data, dist = "lognormal"),
      error = function(e) NULL
    )

    if (!is.null(fit_weibull_init)) {
      beta_init <- stats::coef(fit_weibull_init)
      if(length(beta_init) != n_beta) beta_init <- rep(0, n_beta)
    } else {
      beta_init <- rep(0, n_beta) # Fallback
    }

    # Para os parametros de forma
    log_theta_init <- log(1.0)
    log_psi_init <- log(1.0)

    initial_params <- c(beta_init, log_theta_init, log_psi_init)
  }

  # 3. Otimizacao
  mle_fit_reg <- stats::optim(
    par = initial_params,
    fn = neg_loglik_surv_reg_atropos,
    X_mat = X_mat,
    time = time,
    event = event,
    method = "BFGS",
    hessian = TRUE,
    control = list(maxit = 5000, reltol = 1e-8, ...),
    link_inv = exp
  )

  # 4. Processar e estruturar os resultados
  if (mle_fit_reg$convergence != 0) {
    warning("Otimizador do modelo de regressao nao convergiu. Codigo: ", mle_fit_reg$convergence)
  }

  params_est <- mle_fit_reg$par
  beta_est <- params_est[1:n_beta]
  log_theta_est <- params_est[n_beta + 1]
  log_psi_est <- params_est[n_beta + 2]

  names(beta_est) <- colnames(X_mat)

  vcov_log_scale <- NULL
  if (!is.null(mle_fit_reg$hessian)) {
    vcov_log_scale <- tryCatch(solve(mle_fit_reg$hessian), error = function(e) NULL)
  }

  fit_results <- list(
    coefficients = beta_est,
    shape_params = c(theta = exp(log_theta_est), psi = exp(log_psi_est)),
    vcov = vcov_log_scale,
    loglik = -mle_fit_reg$value,
    n = length(time),
    events = sum(event),
    formula = formula,
    convergence = mle_fit_reg$convergence
  )

  class(fit_results) <- "survatropos.reg"
  return(fit_results)
}
