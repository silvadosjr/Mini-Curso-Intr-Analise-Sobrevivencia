# ------------------------------------------------------------
# 📘 Exemplo: Kaplan–Meier vs. Modelos Paramétricos
# ------------------------------------------------------------
library(survival)
library(flexsurv)
library(ggplot2)
library(dplyr)
library(tidyr)

# ===== Diretório para salvar a figura =====
# Ajuste o caminho conforme necessário
fig_dir <- "~/GitHub/Mini-Curso-Intr-Analise-Sobrevivencia/Parte VI - Comparação de Modelos Paramétricos/Figuras"
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)


# ===== Dados do exemplo (Pacientes com câncer de bexiga) =====
time   <- c(3, 5, 6, 7, 8, 9, 10, 10, 12, 15, 15, 18, 19, 20, 22, 25, 28, 30, 40, 45)
status <- c(1, 1, 1, 1, 1, 1, 1,  0,  1,  1,  0,  1,  1,  1,  1,  1,  1,  1,  1,  0)
surv_obj <- Surv(time, status)

# ===== Ajustes =====
exp_fit <- flexsurvreg(surv_obj ~ 1, dist = "exponential")
wei_fit <- flexsurvreg(surv_obj ~ 1, dist = "weibull")
ln_fit  <- flexsurvreg(surv_obj ~ 1, dist = "lognormal")
km_fit  <- survfit(surv_obj ~ 1)

# ===== Função auxiliar para extrair S(t) =====
get_surv <- function(fit, tgrid) {
  out <- summary(fit, t = tgrid, type = "survival")
  if (is.data.frame(out)) out$est else do.call(rbind, out)$est
}

# ===== Curvas teóricas =====
tgrid <- seq(0, max(time), length.out = 400)
S_exp <- get_surv(exp_fit, tgrid)
S_wei <- get_surv(wei_fit, tgrid)
S_ln  <- get_surv(ln_fit,  tgrid)

df_models <- data.frame(
  t = rep(tgrid, 3),
  S = c(S_exp, S_wei, S_ln),
  Modelo = factor(rep(c("Exponencial", "Weibull", "Log-normal"), each = length(tgrid)))
)

df_km <- data.frame(t = km_fit$time, S = km_fit$surv)

# ===== Gráfico =====
p <- ggplot() +
  geom_step(data = df_km, aes(x = t, y = S), color = "black", linewidth = 1.1) +
  geom_line(data = df_models, aes(x = t, y = S, color = Modelo, linetype = Modelo), linewidth = 1) +
  scale_color_manual(values = c("steelblue", "darkorange", "darkgreen")) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
  labs(
    title = "Kaplan–Meier vs. Modelos Paramétricos",
    x = "Tempo (meses)",
    y = "Função de sobrevivência S(t)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p)

# ===== Salvar figura =====
ggsave(filename = file.path(fig_dir, "Fig_KM_Modelos_Parametricos.png"), plot = p, width = 8, height = 5, dpi = 300)
cat("\nFigura salva em:", fig_dir, "\n")


# ===== Tempos e S(t) do Kaplan–Meier (nos pontos de salto) =====
df_km <- data.frame(t = km_fit$time, KM = km_fit$surv)


# ===== S(t) dos modelos nos MESMOS tempos do KM =====
S_exp <- get_surv(exp_fit, df_km$t)
S_wei <- get_surv(wei_fit, df_km$t)
S_ln  <- get_surv(ln_fit,  df_km$t)

df_compare <- df_km |>
  mutate(Exponencial = S_exp, Weibull = S_wei, `Log-normal` = S_ln) |>
  pivot_longer(cols = c("Exponencial","Weibull","Log-normal"),
               names_to = "Modelo", values_to = "S_modelo")

# ===== Painel de dispersão: y = S_modelo, x = KM =====
p_panel <- ggplot(df_compare, aes(x = KM, y = S_modelo)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.8, linetype = "dashed", color = "grey40") +
  geom_point(aes(color = Modelo), alpha = 0.9, size = 2) +
  facet_wrap(~ Modelo, nrow = 1) +
  coord_equal(xlim = c(0,1), ylim = c(0,1), expand = TRUE) +
  labs(
    title = "",
    x = expression(hat(S)(t)~" (Kaplan–Meier)"),
    y = expression(S[modelo](t))
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_panel)


# ===== Salvar figura =====
ggsave(filename = file.path(fig_dir, "Painel_KM_vs_Modelos.png"), plot = p_panel, width = 8, height = 5, dpi = 300)
cat("\nFigura salva em:", fig_dir, "\n")



# ------------------------------------------------------------
# Painel: Linearização da função de sobrevivência (KM)
#   - Exponencial:     y = -log S(t)        vs x = t
#   - Weibull:         y = log(-log S(t))   vs x = log t
#   - Log-normal:      y = Phi^{-1}[1 - S(t)] vs x = log t
# ------------------------------------------------------------

# Pontos de KM (apenas onde S(t) está estritamente entre 0 e 1)
df_km <- data.frame(t = km_fit$time, S = km_fit$surv) |>
  filter(S > 0 & S < 1)

# ----- Transformações para linearização
df_lin <- bind_rows(
  transmute(df_km, Modelo = "Exponencial", x = t,      y = -log(S)),
  transmute(df_km, Modelo = "Weibull",     x = log(t), y = log(-log(S))),
  transmute(df_km, Modelo = "Log-normal",  x = log(t), y = qnorm(1 - S))
)

# ----- Rótulos das faixas como EXPRESSÕES (usando strings + label_parsed)
facet_labs <- c(
  "Exponencial" = "Exponencial:~-log(S(t))~vs.~t",
  "Weibull"     = "Weibull:~log(-log(S(t)))~vs.~log(t)",
  "Log-normal"  = "Log-normal:~Phi^-1*(1-S(t))~vs.~log(t)"
)
lab_fun <- as_labeller(facet_labs, label_parsed)

# ----- Painel
p_lin <- ggplot(df_lin, aes(x = x, y = y)) +
  geom_point(size = 2) +
  facet_wrap(~ Modelo, nrow = 1, scales = "free", labeller = lab_fun) +
  labs(
    title = "Gráficos de linearização da função de sobrevivência (a partir de KM)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_lin)


# Salvar figura
ggsave(filename = file.path(fig_dir, "Painel_Linearizacao_Sobrevivencia.png"), plot = p_lin, width = 11, height = 4, dpi = 300)
cat("\nFigura salva em:", fig_dir, "\n")


# Tabela de AIC e BIC -----------------------------------------
tab_ic <- data.frame(
  Modelo = c("Exponencial", "Weibull", "Log-normal"),
  AIC    = c(AIC(exp_fit), AIC(wei_fit), AIC(ln_fit)),
  BIC    = c(BIC(exp_fit), BIC(wei_fit), BIC(ln_fit))
)
print(tab_ic)



# Se precisar (apenas para a tabela bonita):
# install.packages("knitr")

library(knitr)

# 1) Ajuste da Gama Generalizada (modelo completo, 3 parâmetros)
gg_fit <- flexsurvreg(surv_obj ~ 1, dist = "gengamma")

# 2) Coletar log-verossimilhanças e nº de parâmetros ----------------------
logL <- c(
  "Gama generalizada" = gg_fit$loglik,
  "Exponencial"       = exp_fit$loglik,
  "Weibull"           = wei_fit$loglik,
  "Log-normal"        = ln_fit$loglik
)

k <- c(
  "Gama generalizada" = 3,
  "Exponencial"       = 1,
  "Weibull"           = 2,
  "Log-normal"        = 2
)

# 3) Estatísticas TRV, g.l. e valores-p -----------------------------------
# referência: modelo completo (maior logL) — aqui, Gama generalizada
ref_name <- names(which.max(logL))
LL_ref   <- logL[ref_name]

TRV <- 2 * (LL_ref - logL)
df  <- k[ref_name] - k
pval <- ifelse(names(logL) == ref_name, NA_real_,
               pchisq(TRV, df = df, lower.tail = FALSE))

# 4) Formatação (vírgula decimal, TRV mostrando a conta) -------------------
fmt  <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
dash <- function(x) ifelse(is.na(x), "\u2014", x)    # en dash

TRV_txt <- mapply(function(name, trv){
  if (name == ref_name) return("\u2014")
  paste0("2(", fmt(abs(logL[name])), " \u2212 ", fmt(abs(LL_ref)), ") = ", fmt(trv))
}, names(logL), TRV, USE.NAMES = FALSE)

tab_trv <- data.frame(
  Modelo       = names(logL),
  `log[L(θ̂)]` = fmt(logL),
  TRV          = TRV_txt,
  `Valor p`    = dash(ifelse(is.na(pval), NA, fmt(pval, 3))),
  check.names = FALSE
)

# 5) Exibir (LaTeX/HTML) ---------------------------------------------------
kable(
  tab_trv,
  align   = c("l","r","l","r"),
  booktabs = TRUE,
  caption = "Resultados do TRV associados aos modelos ajustados"
)

# Se preferir apenas ver o data.frame:
# print(tab_trv, row.names = FALSE)



## ---------------------------------------------
## ICs assintóticos (método delta) - Modelo Log-normal
## ---------------------------------------------

# Suponha que o modelo já está ajustado:
# ln_fit <- flexsurvreg(surv_obj ~ 1, dist = "lognormal")

# Extraia as estimativas e matriz de covariância

#ln_fit<-survreg(surv_obj ~ 1, dist = "lognormal")

coef_ln <- ln_fit$res[, "est"]
names(coef_ln) <- c("mu", "sigma")
vcov_ln <- ln_fit$cov   # matriz 2x2 com var(mu), var(sigma) e cov(mu,sigma)

# Converte para a ESCALA NATURAL (mu, sigma)
# J = diag(c(1, sigma_hat))

mu_hat    <- coef_ln["mu"]
sigma_hat <- coef_ln["sigma"]

J <- matrix(c(1, 0, 0, sigma_hat), nrow = 2, byrow = TRUE)

vcov_ln<- J%*%vcov_ln%*%t(J)  # Cov(mu, sigma) na escala natural

# --- Funções auxiliares para o método delta -------------------------

# Média: E(T) = exp(mu + sigma^2 / 2)
E_T <- exp(mu_hat + sigma_hat^2 / 2)

# Gradiente (derivadas parciais)
d_mu    <- E_T                      # d/dmu
d_sigma <- E_T * sigma_hat          # d/dsigma

grad_E <- c(d_mu, d_sigma)

# Variância delta: Var[E(T)] ≈ grad' * Cov * grad
var_E <- t(grad_E) %*% vcov_ln %*% grad_E
se_E  <- sqrt(var_E)

# Intervalo de 95% IC(E(T))
z <- qnorm(0.975)
IC_E <- c(E_T - z * se_E, E_T + z * se_E)

# --- Mediana: t_0.5 = exp(mu + sigma * z_0.5) = exp(mu)
t_med <- exp(mu_hat)

# Gradiente da mediana
d_mu_med    <- t_med
d_sigma_med <- 0

grad_med <- c(d_mu_med, d_sigma_med)

# Variância e IC(delta)
var_med <- t(grad_med) %*% vcov_ln %*% grad_med
se_med  <- sqrt(var_med)

IC_med <- c(t_med - z * se_med, t_med + z * se_med)

# --- Resultados finais --------------------------------------------
cat("\nEstimativas sob modelo log-normal\n")
cat(sprintf("Média estimada: %.2f meses (IC95%%: %.1f ; %.1f)\n", 
            E_T, IC_E[1], IC_E[2]))
cat(sprintf("Mediana estimada: %.2f meses (IC95%%: %.1f ; %.1f)\n", 
            t_med, IC_med[1], IC_med[2]))





# ------------------------------------------------------------
# Dados: isoladores a 200°C (Tabela 3.5) — censura tipo II
# 45 falhas observadas; 15 censuras em 2729+
# ------------------------------------------------------------


# 45 tempos de falha (horas)
failures <- c(
  151, 164, 336, 365, 403, 454, 455, 473, 538, 577, 592, 628, 632, 647, 675, 727, 785,
  801, 811, 816, 867, 893, 930, 937, 976, 1008, 1040, 1051, 1060, 1183, 1329, 1334,
  1379, 1380, 1633, 1769, 1827, 1831, 1849, 2016, 2282, 2415, 2430, 2686, 2729
)

length(failures)  # 45

# 15 observações censuradas à direita no tempo 2729+
censor_time <- 2729
n_cens      <- 15

# Vetores finais
time   <- c(failures, rep(censor_time, n_cens))
status <- c(rep(1, length(failures)), rep(0, n_cens))  # 1 = falha, 0 = censura

length(time)      # 60
sum(status)       # 45 falhas
table(status)     # checagem

# Objeto de sobrevivência
surv_obj <- Surv(time, status, type = "right")


# --- Ajustes dos modelos (assumindo que 'surv_obj' já foi criado) ----
exp_fit   <- flexsurvreg(surv_obj ~ 1, dist = "exponential")
wei_fit   <- flexsurvreg(surv_obj ~ 1, dist = "weibull")
ln_fit    <- flexsurvreg(surv_obj ~ 1, dist = "lognormal")
llogis_fit<- flexsurvreg(surv_obj ~ 1, dist = "llogis")
# --- Kaplan–Meier com bandas de confiança ------------------------------
# (conf.int TRUE por padrão; você pode ajustar o tipo com conf.type = "log", "plain", "log-log", etc.)
km_fit  <- survfit(surv_obj ~ 1, conf.type = "log")

km_sum <- summary(km_fit, times = km_fit$time)
df_km <- data.frame(
  t     = km_sum$time,
  S     = pmin(pmax(km_sum$surv, 0), 1),
  lower = pmin(pmax(km_sum$lower, 0), 1),
  upper = pmin(pmax(km_sum$upper, 0), 1)
)

# --- Função robusta para extrair S(t) de flexsurvreg -----------------
get_surv <- function(fit, tgrid) {
  out <- summary(fit, t = tgrid, type = "survival")
  if (is.data.frame(out)) out$est else dplyr::bind_rows(out)$est
}

# --- Curvas teóricas em grade de tempos ------------------------------
tgrid <- seq(0, max(surv_obj[, "time"]), length.out = 400)

S_exp    <- get_surv(exp_fit,    tgrid)
S_wei    <- get_surv(wei_fit,    tgrid)
S_ln     <- get_surv(ln_fit,     tgrid)
S_llogis <- get_surv(llogis_fit, tgrid)

df_models <- tibble(
  t = rep(tgrid, 4),
  S = c(S_exp, S_wei, S_ln, S_llogis),
  Modelo = factor(
    rep(c("Exponencial", "Weibull", "Log-normal", "Log-logística"),
        each = length(tgrid)),
    levels = c("Exponencial", "Weibull", "Log-normal", "Log-logística")
  )
)



# --- Gráfico (adicionando as bandas em cinza claro) ---------------------
p <- ggplot() +
  # faixa de confiança (fica por baixo da curva)
  geom_ribbon(
    data = df_km,
    aes(x = t, ymin = lower, ymax = upper),
    fill = "grey80", alpha = 0.5
  ) +
  # curva Kaplan–Meier
  geom_step(
    data = df_km,
    aes(x = t, y = S),
    color = "black", linewidth = 1.1
  ) +
  # curvas dos modelos 
  geom_line(
    data = df_models,
    aes(x = t, y = S, color = Modelo, linetype = Modelo),
    linewidth = 1
  ) +
  scale_color_manual(values = c("steelblue", "darkorange", "darkgreen", "firebrick")) +
  scale_linetype_manual(values = c("solid", "dashed", "dotted", "dotdash")) +
  labs(
    title = "Kaplan–Meier vs. Modelos Paramétricos",
    x = "Tempo (horas)",
    y = "Função de sobrevivência S(t)"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p)

# --- Salvar figura ----------------------------------------------------
ggsave(file.path(fig_dir, "Fig_KM_Modelos_Parametricos_Isoladores.png"),
       plot = p, width = 8, height = 5, dpi = 300)
cat("\nFigura salva em:", file.path(fig_dir, "Fig_KM_Modelos_Parametricos_Isoladores.png"), "\n")




# --- Estimativas de KM nos pontos de salto -----------------------
km_sum <- summary(km_fit, times = km_fit$time)
df_km <- tibble(
  t   = km_sum$time,
  KM  = km_sum$surv
) %>% filter(!is.na(KM), KM > 0 & KM < 1)  # evita 0/1 para logs, etc.

# --- Estimativas dos modelos NOS MESMOS tempos do KM -------------
S_exp    <- get_surv(exp_fit,    df_km$t)
S_wei    <- get_surv(wei_fit,    df_km$t)
S_ln     <- get_surv(ln_fit,     df_km$t)
S_llogis <- get_surv(llogis_fit, df_km$t)

df_compare <- df_km %>%
  mutate(`Exponencial`   = S_exp,
         `Weibull`       = S_wei,
         `Log-normal`    = S_ln,
         `Log-logística` = S_llogis) %>%
  pivot_longer(cols = c(`Exponencial`, `Weibull`, `Log-normal`, `Log-logística`),
               names_to = "Modelo", values_to = "S_modelo")

# --- Painel de dispersão -----------------------------------------
p_panel <- ggplot(df_compare, aes(x = KM, y = S_modelo)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.8, color = "grey40") +
  geom_point(alpha = 0.9, size = 2) +
  facet_wrap(~ Modelo, nrow = 1) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = TRUE) +
  labs(
    title = "Comparação pontual: Kaplan–Meier vs. Modelos Paramétricos",
    #subtitle = "Pontos calculados nos mesmos tempos da curva de Kaplan–Meier",
    x = expression(hat(S)[KM](t)),
    y = expression(S[modelo](t))
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_panel)

# --- Salvar (opcional) -------------------------------------------
ggsave(file.path(fig_dir, "Painel_KM_vs_Modelos_Isoladores.png"),
       plot = p_panel, width = 11, height = 4, dpi = 300)


# ------------------------------------------------------------
# Painel: Linearização da função de sobrevivência (KM)
#   - Exponencial:     y = -log S(t)        vs x = t
#   - Weibull:         y = log(-log S(t))   vs x = log t
#   - Log-normal:      y = Phi^{-1}[1 - S(t)] vs x = log t
# ------------------------------------------------------------


# --- Transformações para linearização ----------------------------
df_lin <- bind_rows(
  transmute(df_km,
            Modelo = "Exponencial",
            x = t,
            y = -log(KM)),
  transmute(df_km,
            Modelo = "Weibull",
            x = log(t),
            y = log(-log(KM))),
  transmute(df_km,
            Modelo = "Log-normal",
            x = log(t),
            y = qnorm(1 - KM)),  # Phi^{-1}[1 - S(t)]
  transmute(df_km,
            Modelo = "Log-logística",
            x = log(t),
            y = log((1 - KM) / KM))
)

df_lin$Modelo <- factor(df_lin$Modelo,
                        levels = c("Exponencial", "Weibull", "Log-normal", "Log-logística"))



# ----- Rótulos das faixas como EXPRESSÕES (usando strings + label_parsed)
facet_labs <- c(
  "Exponencial" = "Exponencial:~-log(S(t))~vs.~t",
  "Weibull"     = "Weibull:~log(-log(S(t)))~vs.~log(t)",
  "Log-normal"  = "Log-normal:~Phi^-1*(1-S(t))~vs.~log(t)",
  "Log-logística" = "Log-logística:  log((1-S(t))/S(t))~vs.~log(t)"
)
lab_fun <- as_labeller(facet_labs, label_parsed)

# ----- Painel
p_lin <- ggplot(df_lin, aes(x = x, y = y)) +
  geom_point(size = 2) +
  facet_wrap(~ Modelo, nrow = 1, scales = "free", labeller = lab_fun) +
  labs(
    title = "Gráficos de linearização da função de sobrevivência (a partir de KM)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_lin)


ggsave(file.path(fig_dir, "Painel_Linearizacao_Sobrevivencia_Isoladores.png"),
       plot = p_lin, width = 11, height = 4, dpi = 300)



# Tabela de AIC e BIC -----------------------------------------
tab_ic <- data.frame(
  Modelo = c("Exponencial", "Weibull", "Log-normal",'Log-logística'),
  AIC    = c(AIC(exp_fit), AIC(wei_fit), AIC(ln_fit), AIC(llogis_fit)),
  BIC    = c(BIC(exp_fit), BIC(wei_fit), BIC(ln_fit), BIC(llogis_fit))
)
print(tab_ic)


# Se precisar (apenas para a tabela bonita):
# install.packages("knitr")

library(knitr)

# 1) Ajuste da Gama Generalizada (modelo completo, 3 parâmetros)
gg_fit <- flexsurvreg(surv_obj ~ 1, dist = "gengamma")

# 2) Coletar log-verossimilhanças e nº de parâmetros ----------------------
logL <- c(
  "Gama generalizada" = gg_fit$loglik,
  "Exponencial"       = exp_fit$loglik,
  "Weibull"           = wei_fit$loglik,
  "Log-normal"        = ln_fit$loglik
)

k <- c(
  "Gama generalizada" = 3,
  "Exponencial"       = 1,
  "Weibull"           = 2,
  "Log-normal"        = 2
)

# 3) Estatísticas TRV, g.l. e valores-p -----------------------------------
# referência: modelo completo (maior logL) — aqui, Gama generalizada
ref_name <- names(which.max(logL))
LL_ref   <- logL[ref_name]

TRV <- 2 * (LL_ref - logL)
df  <- k[ref_name] - k
pval <- ifelse(names(logL) == ref_name, NA_real_,
               pchisq(TRV, df = df, lower.tail = FALSE))

# 4) Formatação (vírgula decimal, TRV mostrando a conta) -------------------
fmt  <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
dash <- function(x) ifelse(is.na(x), "\u2014", x)    # en dash

TRV_txt <- mapply(function(name, trv){
  if (name == ref_name) return("\u2014")
  paste0("2(", fmt(abs(logL[name])), " \u2212 ", fmt(abs(LL_ref)), ") = ", fmt(trv))
}, names(logL), TRV, USE.NAMES = FALSE)

tab_trv <- data.frame(
  Modelo       = names(logL),
  `log[L(θ̂)]` = fmt(logL),
  TRV          = TRV_txt,
  `Valor p`    = dash(ifelse(is.na(pval), NA, fmt(pval, 3))),
  check.names = FALSE
)

# 5) Exibir (LaTeX/HTML) ---------------------------------------------------
kable(
  tab_trv,
  align   = c("l","r","l","r"),
  booktabs = TRUE,
  caption = "Resultados do TRV associados aos modelos ajustados"
)



## ---------------------------------------------
## ICs assintóticos (método delta) - Modelo Log-normal
## ---------------------------------------------

# Suponha que o modelo já está ajustado:
# ln_fit <- flexsurvreg(surv_obj ~ 1, dist = "lognormal")

# Extraia as estimativas e matriz de covariância

coef_ln <- ln_fit$res[, "est"]
names(coef_ln) <- c("mu", "sigma")
vcov_ln <- ln_fit$cov   # matriz 2x2 com var(mu), var(sigma) e cov(mu,sigma)

# Converte para a ESCALA NATURAL (mu, sigma)
# J = diag(c(1, sigma_hat))
mu_hat    <- coef_ln["mu"]
sigma_hat <- coef_ln["sigma"]

J <- matrix(c(1, 0, 0, sigma_hat), nrow = 2, byrow = TRUE)

vcov_ln<- J%*%vcov_ln%*%t(J)  # Cov(mu, sigma) na escala natural



# --- Funções auxiliares para o método delta -------------------------

# Média: E(T) = exp(mu + sigma^2 / 2)
E_T <- exp(mu_hat + sigma_hat^2 / 2)

# Gradiente (derivadas parciais)
d_mu    <- E_T                      # d/dmu
d_sigma <- E_T * sigma_hat          # d/dsigma

grad_E <- c(d_mu, d_sigma)

# Variância delta: Var[E(T)] ≈ grad' * Cov * grad
var_E <- t(grad_E) %*% vcov_ln %*% grad_E
se_E  <- sqrt(var_E)

# Intervalo de 95% IC(E(T))
z <- qnorm(0.975)
IC_E <- c(E_T - z * se_E, E_T + z * se_E)

# --- Mediana: t_0.5 = exp(mu + sigma * z_0.5) = exp(mu)
t_med <- exp(mu_hat)

# Gradiente da mediana
d_mu_med    <- t_med
d_sigma_med <- 0

grad_med <- c(d_mu_med, d_sigma_med)

# Variância e IC(delta)
var_med <- t(grad_med) %*% vcov_ln %*% grad_med
se_med  <- sqrt(var_med)

IC_med <- c(t_med - z * se_med, t_med + z * se_med)

# --- Resultados finais --------------------------------------------
cat("\nEstimativas sob modelo log-normal\n")
cat(sprintf("Média estimada: %.2f horas (IC95%%: %.1f ; %.1f)\n", 
            E_T, IC_E[1], IC_E[2]))
cat(sprintf("Mediana estimada: %.2f horas (IC95%%: %.1f ; %.1f)\n", 
            t_med, IC_med[1], IC_med[2]))














