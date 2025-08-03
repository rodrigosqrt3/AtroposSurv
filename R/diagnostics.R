# ===========================================================================
# SECAO DE DIAGNOSTICO E VISUALIZACAO
# ===========================================================================

#' Plota Curvas de Sobrevivencia Comparativas de Multiplos Modelos
#'
#' @description
#' Esta funcao ajusta uma curva de Kaplan-Meier nao-parametrica e sobrepoe as
#' curvas de sobrevivencia medias populacionais de varios modelos ajustados,
#' incluindo o modelo Atropos e modelos de referencia como Weibull, Lognormal,
#' Exponencial e Cox PH.
#'
#' @param formula Uma formula no formato Surv(tempo, evento) ~ cov1 + cov2.
#' @param data Um data.frame contendo as variaveis do modelo.
#' @param fit_atropos Um objeto ajustado da classe \code{survatropos.reg}.
#' @param fit_weibull Um objeto ajustado da classe \code{survreg} (distribuicao Weibull).
#' @param fit_exp Um objeto ajustado da classe \code{survreg} (distribuicao Exponencial).
#' @param fit_lognormal Um objeto ajustado da classe \code{survreg} (distribuicao Lognormal).
#' @param fit_cox Um objeto ajustado da classe \code{coxph}.
#' @param time_max (Opcional) O tempo maximo para o eixo x do grafico. Se NULL,
#'   e calculado como o 95º percentil dos tempos observados.
#' @param n_points O numero de pontos a serem usados para desenhar as curvas.
#' @param ci_atropos Booleano. Se TRUE, calcula e plota o intervalo de confianca
#'   para a curva de sobrevivencia do modelo Atropos.
#' @param ... Argumentos adicionais a serem passados para o metodo \code{predict}
#'   (ex: \code{n_sim} para o calculo do IC).
#'
#' @return Um objeto ggplot e uma lista contendo os dados do grafico e as metricas
#'   de desempenho.
#' @importFrom stats predict
#' @export
#' @importFrom dplyr bind_rows group_by filter summarise ungroup n
#' @importFrom magrittr %>%
#' @importFrom scales percent
plot_modelos_sobrevivencia <- function(formula, data, fit_atropos, fit_weibull, fit_exp, fit_lognormal, fit_cox,
                                       time_max = NULL, n_points = 500, ci_atropos = TRUE, ...) {

  # --- 1. PREPARACAO DOS DADOS ---
  dados_completos <- data[stats::complete.cases(data[, all.vars(formula)]), ]
  n_obs <- nrow(dados_completos)
  if(is.null(time_max)) {
    time_max <- stats::quantile(dados_completos$time, 0.95, na.rm = TRUE)
  }
  time_grid <- seq(0, time_max, length.out = n_points)

  # --- 2. KAPLAN-MEIER ---
  km_fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dados_completos)
  km_surv_interp <- stats::stepfun(km_fit$time, c(1, km_fit$surv))(time_grid)
  df_km <- data.frame(time = time_grid, surv = km_surv_interp, model = "Kaplan-Meier")

  # --- 3. MODELOS DE REFERENCIA ---
  weibull_shape <- 1 / fit_weibull$scale
  eta_weibull <- stats::predict(fit_weibull, newdata = dados_completos, type = 'lp')
  surv_weibull_individual <- sapply(eta_weibull, function(eta) exp(-(time_grid / exp(eta))^weibull_shape))
  df_weibull <- data.frame(time = time_grid, surv = rowMeans(surv_weibull_individual, na.rm = TRUE), model = "Weibull AFT")

  eta_exp <- stats::predict(fit_exp, newdata = dados_completos, type = 'lp')
  surv_exp_individual <- sapply(eta_exp, function(eta) exp(-time_grid / exp(eta)))
  df_exp <- data.frame(time = time_grid, surv = rowMeans(surv_exp_individual, na.rm = TRUE), model = "Exponencial AFT")

  lognormal_scale <- fit_lognormal$scale
  eta_lognormal <- stats::predict(fit_lognormal, newdata = dados_completos, type = 'lp')
  surv_lognormal_individual <- sapply(eta_lognormal, function(eta) 1 - stats::pnorm((log(time_grid) - eta) / lognormal_scale))
  df_lognormal <- data.frame(time = time_grid, surv = rowMeans(surv_lognormal_individual, na.rm = TRUE), model = "Lognormal AFT")

  cox_baseline <- survival::basehaz(fit_cox, centered = TRUE)
  H0_interp <- stats::approx(x = c(0, cox_baseline$time), y = c(0, cox_baseline$hazard), xout = time_grid, method = "constant", f = 0, yleft = 0)$y
  eta_cox <- stats::predict(fit_cox, newdata = dados_completos, type = 'lp')
  hr_medio <- exp(mean(eta_cox, na.rm = TRUE))
  df_cox <- data.frame(time = time_grid, surv = exp(-H0_interp * hr_medio), model = "Cox PH")

  # --- 4. ATROPOS ---
  if (ci_atropos) {
    pred_atropos_df <- predict(fit_atropos, newdata = dados_completos, time_grid = time_grid, interval = "confidence", ...)
    df_atropos <- data.frame(time = pred_atropos_df$time, surv = pred_atropos_df$surv, model = "Atropos")
    df_atropos_ci <- pred_atropos_df[, c("time", "lower", "upper")]
  } else {
    pred_atropos_surv <- predict(fit_atropos, newdata = dados_completos, time_grid = time_grid, interval = "none")
    df_atropos <- data.frame(time = time_grid, surv = pred_atropos_surv, model = "Atropos")
    df_atropos_ci <- data.frame(time = time_grid, lower = NA_real_, upper = NA_real_)
  }

  # --- 5. VISUALIZACAO ---
  df_combined <- dplyr::bind_rows(df_km, df_weibull, df_exp, df_lognormal, df_cox, df_atropos)
  df_combined <- df_combined %>%
    dplyr::group_by(model) %>%
    dplyr::filter(sum(is.na(surv)) < 0.5 * dplyr::n()) %>%
    dplyr::ungroup()

  colors_simple <- c("Kaplan-Meier"="#000000", "Atropos"="#E31A1C", "Weibull AFT"="#1F78B4",
                     "Exponencial AFT"="#FF7F00", "Lognormal AFT"="#6A3D9A", "Cox PH"="#33A02C")

  p <- ggplot2::ggplot(df_combined, ggplot2::aes(x = time, y = surv, color = model)) +
    ggplot2::geom_ribbon(data = df_atropos_ci,
                         ggplot2::aes(x = time, ymin = lower, ymax = upper),
                         fill = "#E31A1C", alpha = 0.20, inherit.aes = FALSE) +
    ggplot2::geom_line(linewidth = 1.2, alpha = 0.85) +
    ggplot2::scale_x_continuous(name = "Tempo (dias)", expand = c(0.01, 0)) +
    ggplot2::scale_y_continuous(name = "Probabilidade de Sobrevivencia S(t)", labels = scales::percent) +
    ggplot2::scale_color_manual(name = "Modelo", values = colors_simple) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(legend.position = "bottom",
                   plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                   plot.subtitle = ggplot2::element_text(hjust = 0.5),
                   legend.title = ggplot2::element_text(face = "bold")) +
    ggplot2::labs(title = "Comparacao de Modelos de Sobrevivencia",
                  subtitle = sprintf("n = %d observacoes", n_obs),
                  caption = "Curvas de sobrevivencia medias. Faixa sombreada representa IC 95% para o modelo Atropos.")

  print(p)

  # --- 6. METRICAS ---
  km_surv_for_comparison <- df_km$surv
  metricas <- df_combined %>%
    dplyr::filter(model != "Kaplan-Meier") %>%
    dplyr::group_by(model) %>%
    dplyr::summarise(
      RMSE_vs_KM = sqrt(mean((surv - km_surv_for_comparison)^2, na.rm = TRUE)),
      MAE_vs_KM = mean(abs(surv - km_surv_for_comparison), na.rm = TRUE),
      Cor_vs_KM = stats::cor(surv, km_surv_for_comparison, use = "complete.obs"),
      .groups = "drop"
    )
  print(metricas)

  return(invisible(list(plot = p, data = df_combined, ci_data_atropos = df_atropos_ci, performance = metricas)))
}


#' Diagnostico de Residuos de Cox-Snell para Modelos de Sobrevivencia
#'
#' @description
#' Esta funcao universal calcula os residuos de Cox-Snell para varios tipos de
#' modelos de sobrevivencia (Atropos, survreg, coxph) e gera uma suite de
#' graficos de diagnostico para avaliar a adequacao do modelo.
#'
#' @param fit_object Um objeto de modelo ajustado. Classes suportadas:
#'   \code{survatropos.reg}, \code{survreg}, \code{coxph}.
#' @param data O data.frame original usado para ajustar o modelo.
#' @param model_name Uma string com o nome do modelo para usar nos titulos dos graficos.
#' @param extended_diagnostics Booleano. Se TRUE, gera graficos Q-Q e histogramas
#'   adicionais, alem de um teste de Kolmogorov-Smirnov.
#'
#' @return Uma lista invisivel contendo os graficos ggplot e um sumario das
#'   metricas de diagnostico.
#'
#' @export
#' @importFrom dplyr %>%
#' @importFrom ggplot2 ggplot aes geom_point geom_abline labs theme_bw geom_histogram after_stat stat_function
#' @importFrom survival Surv survfit psurvreg
#' @importFrom stats formula complete.cases model.response model.frame coef model.matrix qexp ks.test var
#' @importFrom survminer ggsurvplot
diagnosticar_modelo_sobrevivencia <- function(fit_object, data, model_name, extended_diagnostics = TRUE) {

  model_class <- class(fit_object)[1]
  formula <- stats::formula(fit_object)
  data_complete <- data[stats::complete.cases(data[, all.vars(formula)]), ]
  Y <- stats::model.response(stats::model.frame(formula, data_complete))
  time_obs <- Y[, 1]
  event_obs <- Y[, 2]

  cox_snell_residuals <- switch(
    model_class,
    "survatropos.reg" = {
      beta_est <- stats::coef(fit_object)
      shape_params <- fit_object$shape_params
      theta <- shape_params["theta"]
      psi <- shape_params["psi"]
      X_mat <- stats::model.matrix(formula, data_complete)
      eta <- X_mat %*% beta_est
      mu_i <- exp(eta)
      alpha <- 1 / (theta + 1)
      term_num_phi_factor <- 1 - (1 + psi)^(alpha - 1)
      term_den_phi_factor <- expm1(alpha * log1p(psi))
      log_phi_i <- log(alpha) - log(mu_i) + log(term_num_phi_factor) - log(term_den_phi_factor)
      phi_i <- exp(log_phi_i)
      omega_i <- psi * phi_i
      surv_prob_i <- 1 - patropos(q = time_obs,
                                  theta = theta,
                                  phi = phi_i,
                                  omega = omega_i)
      -log(surv_prob_i)
    },
    "survreg" = {
      lp <- stats::predict(fit_object, newdata = data_complete, type = "lp")
      -log(1 - survival::psurvreg(time_obs, mean = lp, scale = fit_object$scale, dist = fit_object$dist))
    },
    "coxph" = {
      stats::predict(fit_object, newdata = data_complete, type = "expected")
    },
    stop(paste("Classe de modelo nao suportada:", model_class))
  )

  data_residuals <- data.frame(residuals = cox_snell_residuals, status = event_obs)
  data_residuals <- data_residuals[is.finite(data_residuals$residuals), ]
  km_fit_residuals <- survival::survfit(survival::Surv(residuals, status) ~ 1, data = data_residuals)

  p_main <- survminer::ggsurvplot(km_fit_residuals, data = data_residuals, fun = "cumhaz", conf.int = TRUE,
                                  palette = "#1F78B4", legend = "none", risk.table = FALSE, ggtheme = ggplot2::theme_bw(base_size = 14))
  p_main$plot <- p_main$plot +
    ggplot2::geom_abline(intercept = 0, slope = 1, color = "#E31A1C", linetype = "dashed", linewidth = 1.2) +
    ggplot2::labs(title = paste("Diagnostico de Residuos de Cox-Snell - Modelo", model_name),
                  x = "Residuos de Cox-Snell (r)", y = "Risco Acumulado Estimado, H(r)")
  print(p_main)

  return_list <- list(plot_main = p_main, residuals_data = data_residuals)

  if (extended_diagnostics) {
    residuals_events_only <- data_residuals$residuals[data_residuals$status == 1]
    n_events <- length(residuals_events_only)
    theoretical_quantiles <- stats::qexp((1:n_events) / (n_events + 1), rate = 1)

    p_qq <- ggplot2::ggplot(data.frame(x = theoretical_quantiles, y = sort(residuals_events_only)), ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_point(alpha = 0.6, color = "#1F78B4") +
      ggplot2::geom_abline(intercept = 0, slope = 1, color = "#E31A1C", linetype = "dashed", linewidth = 1) +
      ggplot2::labs(title = paste("Q-Q Plot: Residuos vs. Exponencial(1) - Modelo", model_name),
                    x = "Quantis Teoricos - Exp(1)", y = "Residuos Observados (Apenas Eventos)") + ggplot2::theme_bw(base_size = 14)
    print(p_qq)

    p_hist <- ggplot2::ggplot(data_residuals, ggplot2::aes(x = residuals)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 30, alpha = 0.7, fill = "#1F78B4", color = "white") +
      ggplot2::stat_function(fun = stats::dexp, args = list(rate = 1), color = "#E31A1C", linewidth = 1.2) +
      ggplot2::labs(title = paste("Histograma dos Residuos - Modelo", model_name), x = "Residuos", y = "Densidade") + ggplot2::theme_bw(base_size = 14)
    print(p_hist)

    ks_test <- stats::ks.test(residuals_events_only, "pexp", rate = 1)
    diagnostics_summary <- list(
      n_total = nrow(data_complete), n_valid_residuals = nrow(data_residuals), n_events = sum(data_residuals$status),
      mean_residuals_events = mean(residuals_events_only), var_residuals_events = stats::var(residuals_events_only),
      ks_statistic = ks_test$statistic, ks_p_value = ks_test$p.value)

    cat(sprintf("\n--- RESUMO DIAGNOSTICO PARA O MODELO: %s ---\n", model_name))
    cat(sprintf("Media dos residuos (eventos): %.4f (Esperado: 1.0)\n", diagnostics_summary$mean_residuals_events))
    cat(sprintf("Variancia dos residuos (eventos): %.4f (Esperado: 1.0)\n", diagnostics_summary$var_residuals_events))
    cat(sprintf("Teste Kolmogorov-Smirnov: D = %.4f, p-valor = %.4f\n", diagnostics_summary$ks_statistic, diagnostics_summary$ks_p_value))
    if (ks_test$p.value > 0.05) {cat("Conclusao: O teste KS nao rejeita a hipotese de que os residuos (dos eventos) seguem uma distribuicao Exponencial(1).\n")}
    else {cat("Conclusao: O teste KS sugere que os residuos (dos eventos) nao seguem uma distribuicao Exponencial(1).\n")}

    return_list$plot_qq <- p_qq
    return_list$plot_hist <- p_hist
    return_list$diagnostics_summary <- diagnostics_summary
  }

  return(invisible(return_list))
}
