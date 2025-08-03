# ===========================================================================
# SECAO 1: FUNCOES BASE DA DISTRIBUICAO ATROPOS
# ===========================================================================

# 1.1 --- Funcoes de Densidade (f.d.p) e Acumulada (f.d.a) ---

# Funcao densidade f(x) vetorizada
f_densidade_vet <- function(x, theta, phi, omega) {
  # Verifica validade dos parametros
  if (any(theta <= 0 | phi <= 0 | omega <= 0)) {
    warning("Parametros devem ser maiores que zero.")
    return(rep(NaN, length(x)))
  }

  # Inicializa o vetor resultado com zeros
  res <- numeric(length(x))

  # Trabalha apenas para valores de x > 0
  idx <- x > 0
  if (any(idx)) {
    x_pos <- x[idx] # x positivo

    # Expoente
    a_exp <- 1 / (theta + 1)

    # Denominador do fator de normalizacao (sem a constante (theta+1)*Gamma)
    term_diff <- (phi + omega)^a_exp - phi^a_exp

    # Verifica se o denominador e muito pequeno ou zero
    if (abs(term_diff) < .Machine$double.eps) {
      warning("Diferenca de termos elevados a 1/(theta+1) muito proxima de zero.")
      return(rep(NaN, length(x)))
    }

    # Gamma(1 - 1/(theta+1))
    term_gamma <- gamma(1 - a_exp)
    if (!is.finite(term_gamma)) {
      warning("Gamma(1 - 1/(theta+1)) resultou em nao finito.")
      return(rep(NaN, length(x)))
    }

    # Fator de normalizacao completo
    C_inv <- (theta + 1) * term_diff * term_gamma
    if (abs(C_inv) < .Machine$double.eps || !is.finite(C_inv)) {
      warning("Constante de normalizacao C_inv invalida.")
      return(rep(NaN, length(x)))
    }
    C <- 1 / C_inv

    # Calculo da densidade para cada x > 0
    # Numerador: e^{-(\phi+\omega) x}(e^{\omega x} - 1) = e^{-\phi x} - e^{-(\phi+\omega) x}
    term_exp1 <- exp(-phi * x_pos)
    term_exp2 <- exp(-(phi + omega) * x_pos)
    numerador <- term_exp1 - term_exp2

    # Denominador
    denominador <- x_pos^(a_exp + 1)

    # Calcula densidade, evitando divisao por zero
    densidade_pos <- C * numerador / denominador

    # Garante nao negativo
    res[idx] <- pmax(0, densidade_pos)
  }
  return(res)
}

# Funcao acumulada F(x) analitica
F_analitica <- function(x, theta, phi, omega) {
  # Verifica validade dos parametros
  if (any(theta <= 0 | phi <= 0 | omega <= 0)) {
    warning("Parametros devem ser maiores que zero.")
    return(rep(NaN, length(x)))
  }

  # Inicializa o vetor resultado com zeros
  res <- numeric(length(x))

  # Trabalha apenas para valores de x > 0
  idx <- x > 0
  if (any(idx)) {
    x_pos <- x[idx] # Apenas valores positivos de x

    # Expoente comum e seu negativo
    a_exp <- 1 / (theta + 1)
    neg_a_exp <- -a_exp

    # ---- Constante de Normalizacao C ----
    term_diff <- (phi + omega)^a_exp - phi^a_exp
    if (abs(term_diff) < .Machine$double.eps) {
      warning("F_analitica: Diferenca (phi+omega)^a - phi^a proxima de zero.")
      return(rep(NaN, length(x)))
    }
    term_gamma_norm <- gamma(1 - a_exp)
    if (!is.finite(term_gamma_norm)) {
      warning("F_analitica: Gamma(1 - a_exp) na normalizacao nao finito.")
      return(rep(NaN, length(x)))
    }
    C_inv <- (theta + 1) * term_diff * term_gamma_norm
    if (abs(C_inv) < .Machine$double.eps || !is.finite(C_inv)) {
      warning("F_analitica: Constante de normalizacao C_inv invalida.")
      return(rep(NaN, length(x)))
    }
    C <- 1 / C_inv

    # ---- Calculo dos termos da f.d.a. ----
    # Termo 1: Gamma(-a) * (phi^a - (phi+omega)^a)
    gamma_neg_a <- gamma(neg_a_exp)
    if (!is.finite(gamma_neg_a)) {
      # Isso acontece se -1/(theta+1) for um inteiro nao positivo (0, -1, -2, ...).
      # theta = 0 => -1; theta = -1/2 => -2, etc. Como theta > 0, isso nao deve ocorrer.
      warning("F_analitica: Gamma(-1/(theta+1)) nao finito.")
      return(rep(NaN, length(x)))
    }
    term1 <- gamma_neg_a * (phi^a_exp - (phi + omega)^a_exp)

    # Termo 2: -phi^a * Gamma(-a, phi*x)
    # Usando expint::gammainc(a, x) = Gamma(a, x)
    gammainc_term2 <- expint::gammainc(neg_a_exp, phi * x_pos)
    term2 <- -phi^a_exp * gammainc_term2

    # Termo 3: (phi+omega)^a * Gamma(-a, (phi+omega)*x)
    gammainc_term3 <- expint::gammainc(neg_a_exp, (phi + omega) * x_pos)
    term3 <- (phi + omega)^a_exp * gammainc_term3

    # Combina os termos
    resultado_interno <- term1 + term2 + term3
    res[idx] <- C * resultado_interno

    # Garante que o resultado esteja entre 0 e 1 e lida com NaNs
    res[idx] <- ifelse(is.finite(res[idx]), pmin(pmax(res[idx], 0), 1), NaN)
  }
  return(res)
}

# 1.2 --- Funcoes de Sobrevivencia ---

# Funcao de Sobrevivencia S(t) = 1 - F(t)
S_atropos <- function(t, theta, phi, omega) {
  # Reutiliza a sua funcao F_analitica, que ja e vetorizada e robusta.
  # S(t) = 1 - F(t)
  prob_falha <- F_analitica(t, theta, phi, omega)
  return(pmax(0, 1 - prob_falha))
}

# Funcao de Risco (Hazard) h(t) = f(t) / S(t)
h_atropos <- function(t, theta, phi, omega) {
  densidade <- f_densidade_vet(t, theta, phi, omega)
  sobrevivencia <- S_atropos(t, theta, phi, omega)
  hazard <- densidade / (sobrevivencia + .Machine$double.eps)
  return(pmax(0, hazard))
}

# Funcao de Risco Acumulado H(t) = -log(S(t))
H_atropos <- function(t, theta, phi, omega) {
  sobrevivencia <- S_atropos(t, theta, phi, omega)
  risco_acumulado <- -log(sobrevivencia + .Machine$double.eps)
  return(pmax(0, risco_acumulado))
}

# 1.3 --- Funcao Quantil e Funcao "Wrapper" Principal ---

quantil_est <- function(u, theta, phi, omega,
                        limite_inferior_inicial = 1e-9,
                        limite_superior_inicial = 1000,
                        max_iter_intervalo = 10,
                        tol_uniroot = .Machine$double.eps^0.25) {

  # Verificacoes iniciais
  if (any(u < 0) || any(u > 1)) {
    warning("u deve estar entre 0 e 1.")
    return(rep(NA_real_, length(u)))
  }
  if (any(theta <= 0 | phi <= 0 | omega <= 0)) {
    warning("Parametros theta, phi, omega devem ser maiores que zero.")
    return(rep(NA_real_, length(u)))
  }

  FDA_func <- F_analitica

  find_quantile_single_uniroot <- function(u_single) {
    if (u_single == 0) return(0.0)
    if (u_single == 1) return(Inf)
    if (u_single < 1e-15) return(0.0)
    if (u_single > 1 - 1e-15) return(Inf)

    funcao_raiz <- function(x_val) {
      if (x_val < 0) return(-1e10)
      fx <- FDA_func(x_val, theta = theta, phi = phi, omega = omega)
      if (is.na(fx) || !is.finite(fx)) {
        return(ifelse(x_val > 1, 1 - u_single, 0 - u_single))
      }
      return(fx - u_single)
    }

    lower_x <- limite_inferior_inicial
    upper_x <- limite_superior_inicial

    f_lower <- tryCatch(funcao_raiz(lower_x), error = function(e) NA)
    f_upper <- tryCatch(funcao_raiz(upper_x), error = function(e) NA)

    iter <- 0
    while (iter < max_iter_intervalo && (is.na(f_lower) || is.na(f_upper) || (f_lower * f_upper >= 0))) {
      iter <- iter + 1
      if (is.na(f_lower) || f_lower > 0) {
        lower_x <- lower_x / 10
        if(lower_x < 1e-16) {lower_x <- 0; break}
      }
      if (is.na(f_upper) || f_upper < 0) {
        upper_x <- upper_x * 10
        if(upper_x > 1e16) { break }
      }
      f_lower <- tryCatch(funcao_raiz(lower_x), error = function(e) NA)
      f_upper <- tryCatch(funcao_raiz(upper_x), error = function(e) NA)
      if (lower_x == 0 && (is.na(f_lower) || f_lower > 0) && u_single < 1e-10) {
        break
      }
    }

    if (is.na(f_lower) || is.na(f_upper) || f_lower * f_upper >= 0) {
      resultado_uniroot <- tryCatch({
        stats::uniroot(funcao_raiz, interval = c(limite_inferior_inicial, limite_superior_inicial),
                       extendInt = "yes", check.conv = TRUE, tol = tol_uniroot, maxiter=100)
      }, warning = function(w) { return(list(root=NA)) }, error = function(e) { return(list(root=NA)) })
      if (!is.na(resultado_uniroot$root)) {
        return(resultado_uniroot$root)
      } else {
        warning(paste("Falha em encontrar quantil para u =", u_single))
        return(NA_real_)
      }
    }

    resultado_uniroot <- tryCatch({
      stats::uniroot(funcao_raiz, interval = c(lower_x, upper_x),
                     check.conv = TRUE, tol = tol_uniroot, maxiter=100)
    }, warning = function(w) { return(list(root=NA)) }, error = function(e) { return(list(root=NA)) })

    if (!is.na(resultado_uniroot$root)) {
      return(resultado_uniroot$root)
    } else {
      warning(paste("Falha final em encontrar quantil para u =", u_single))
      return(NA_real_)
    }
  }
  sapply(u, find_quantile_single_uniroot)
}

# ---------------------------------------------------------------------------
# PARTE B: FUNCOES EXPORTADAS (d/p/q/r)
# Estas sao as funcoes que os usuarios do pacote irao chamar.
# ---------------------------------------------------------------------------

#' A Familia da Distribuicao Atropos
#'
#' @description
#' Funcoes de densidade, distribuicao acumulada, quantil e geracao de numeros
#' aleatorios para a distribuicao Atropos.
#'
#' @param x,q Vetor de quantis.
#' @param p Vetor de probabilidades.
#' @param n Numero de observacoes a serem geradas.
#' @param theta Parametro de forma `theta` > 0.
#' @param phi Parametro de escala `phi` > 0.
#' @param omega Parametro adicional `omega` > 0.
#'
#' @return `datropos` retorna a densidade, `patropos` retorna a distribuicao
#'   acumulada, `qatropos` retorna a funcao quantil, e `ratropos` gera
#'   observacoes aleatorias.
#'
#' @rdname atropos_family
#' @export
datropos <- function(x, theta, phi, omega) {
  f_densidade_vet(x, theta, phi, omega)
}

#' @rdname atropos_family
#' @export
patropos <- function(q, theta, phi, omega) {
  F_analitica(q, theta, phi, omega)
}

#' @rdname atropos_family
#' @export
qatropos <- function(p, theta, phi, omega) {
  quantil_est(p, theta, phi, omega)
}

#' @rdname atropos_family
#' @export
ratropos <- function(n, theta, phi, omega) {
  if (length(n) > 1) n <- length(n)
  u <- stats::runif(n)
  return(quantil_est(u, theta, phi, omega))
}


# Funcao para criar um objeto com classe 'atropos'
#' Cria um objeto de dados da distribuicao Atropos
#'
#' @param x Vetor de dados
#' @param theta Parametro theta estimado ou conhecido
#' @param phi Parametro phi estimado ou conhecido
#' @param omega Parametro omega estimado ou conhecido
#' @return Um objeto da classe 'atropos'
#' @export
as_atropos <- function(x, theta = NULL, phi = NULL, omega = NULL) {
  obj <- list(
    data = x,
    parameters = list(theta = theta, phi = phi, omega = omega)
  )
  class(obj) <- c("atropos", "list")
  return(obj)
}

#' @export
#' @importFrom utils head
print.atropos <- function(x, ...) {
  cat("Dados da Distribuicao Atropos\n")
  cat("Tamanho da amostra:", length(x$data), "\n")
  if (!is.null(x$parameters$theta)) {
    cat("Parametros: theta =", x$parameters$theta,
        ", phi =", x$parameters$phi,
        ", omega =", x$parameters$omega, "\n")
  }
  cat("Primeiros valores:", head(x$data), "\n")
}

#' Teste de Kolmogorov-Smirnov para objetos da classe atropos
#'
#' @param x Um objeto da classe 'atropos'
#' @param ... Argumentos adicionais para stats::ks.test
#' @return Um objeto da classe htest
#' @importFrom stats ks.test
#' @export
ks.test.atropos <- function(x, ...) {
  if (!inherits(x, "atropos")) {
    stop("x deve ser um objeto da classe 'atropos'")
  }

  params <- x$parameters
  if (is.null(params$theta) || is.null(params$phi) || is.null(params$omega)) {
    stop("Parametros theta, phi e omega devem estar especificados no objeto atropos")
  }

  # Funcao de distribuicao acumulada para o teste
  pfunc <- function(q) {
    patropos(q, params$theta, params$phi, params$omega)
  }

  resultado_teste <- stats::ks.test(x = x$data, y = pfunc, ...)
  resultado_teste$data.name <- "dados da distribuicao Atropos"
  resultado_teste$method <- "One-sample Kolmogorov-Smirnov test for Atropos Distribution"

  return(resultado_teste)
}
