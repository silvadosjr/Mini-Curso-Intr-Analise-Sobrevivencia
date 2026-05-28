# ============================================================
# Regressão paramétrica para dados de sobrevivência
# Exemplo: pacientes com leucemia aguda
# ============================================================

rm(list = ls(all = TRUE))

library(survival)

# ------------------------------------------------------------
# 1. Declaração dos dados
# ------------------------------------------------------------

tempo <- c(
  65, 156, 100, 134, 16, 108, 121, 4, 39,
  143, 56, 26, 22, 1, 1, 5, 65
)

# status = 1 indica falha observada
# status = 0 indica censura
status <- rep(1, 17)

wbc <- c(
  2300, 750, 4300, 2600, 6000, 10500, 10000, 17000, 5400,
  7000, 9400, 32000, 35000, 100000, 100000, 52000, 100000
)

lwbc <- c(
  3.36, 2.88, 3.63, 3.41, 3.78, 4.02, 4.00, 4.23, 3.73,
  3.85, 3.97, 4.51, 4.54, 5.00, 5.00, 4.72, 5.00
)

dados <- data.frame(
  tempo = tempo,
  status = status,
  wbc = wbc,
  lwbc = lwbc
)

dados <- dados[order(dados$tempo), ]

print(dados)


# ============================================================
# 2. Kaplan-Meier sem covariáveis
# ============================================================

ekm <- survfit(Surv(tempo, status) ~ 1, data = dados)

summary(ekm)

st <- ekm$surv
tt <- ekm$time

# Evita problemas numéricos caso S(t) seja 0 ou 1
st_plot <- pmin(pmax(st, 1e-6), 1 - 1e-6)

invst <- qnorm(st_plot)


# ============================================================
# 3. Gráficos de linearização
# ============================================================

par(mfrow = c(1, 3))

plot(
  tt, -log(st_plot),
  pch = 16,
  xlab = "Tempos",
  ylab = expression(-log(hat(S)(t))),
  main = "Exponencial"
)

plot(
  log(tt), log(-log(st_plot)),
  pch = 16,
  xlab = "log(Tempos)",
  ylab = expression(log(-log(hat(S)(t)))),
  main = "Weibull"
)

plot(
  log(tt), invst,
  pch = 16,
  xlab = "log(Tempos)",
  ylab = expression(Phi^{-1}(hat(S)(t))),
  main = "Log-normal"
)

par(mfrow = c(1, 1))


# ============================================================
# 4. Ajuste dos modelos paramétricos
# ============================================================

ajust_exp <- survreg(
  Surv(tempo, status) ~ lwbc,
  data = dados,
  dist = "exponential"
)

ajust_wei <- survreg(
  Surv(tempo, status) ~ lwbc,
  data = dados,
  dist = "weibull"
)

cat("\nModelo exponencial\n")
print(summary(ajust_exp))

cat("\nModelo Weibull\n")
print(summary(ajust_wei))

loglik_exp <- ajust_exp$loglik[2]
loglik_wei <- ajust_wei$loglik[2]

gamma_hat <- 1 / ajust_wei$scale

cat("\nLog-verossimilhanças\n")
cat("Exponencial:", round(loglik_exp, 4), "\n")
cat("Weibull    :", round(loglik_wei, 4), "\n")

cat("\nParâmetro de forma da Weibull\n")
cat("gamma =", round(gamma_hat, 4), "\n")


# ============================================================
# 5. Comparação entre Exponencial e Weibull
# ============================================================

TRV <- 2 * (loglik_wei - loglik_exp)
p_TRV <- 1 - pchisq(TRV, df = 1)

cat("\nTeste da razão de verossimilhanças\n")
cat("H0: modelo exponencial adequado, isto é, gamma = 1\n")
cat("TRV     =", round(TRV, 4), "\n")
cat("Valor-p =", signif(p_TRV, 4), "\n")


# ============================================================
# 6. Resíduos de Cox-Snell para o modelo exponencial
# ============================================================

beta0_exp <- ajust_exp$coefficients[1]
beta1_exp <- ajust_exp$coefficients[2]

res_cs <- dados$tempo * exp(-(beta0_exp + beta1_exp * dados$lwbc))

dados$res_cs <- res_cs

cat("\nDados com resíduos de Cox-Snell\n")
print(dados)

ekm_res <- survfit(
  Surv(res_cs, status) ~ 1,
  data = dados,
  type = "kaplan-meier"
)

summary(ekm_res)


# ============================================================
# 7. Diagnóstico gráfico com resíduos de Cox-Snell
# ============================================================

par(mfrow = c(1, 2))

plot(
  ekm_res,
  conf.int = FALSE,
  lty = 1,
  lwd = 2,
  xlab = "Resíduos de Cox-Snell",
  ylab = expression(hat(S)(e[i])),
  main = "Resíduos de Cox-Snell",
  cex.lab = 1.2,
  cex.axis = 1.2
)

res_ord <- sort(res_cs)

lines(
  res_ord,
  exp(-res_ord),
  lty = 2,
  lwd = 2
)

legend(
  "topright",
  lty = c(1, 2),
  lwd = 2,
  legend = c("Kaplan-Meier", "Exponencial padrão"),
  bty = "n"
)

st_res <- ekm_res$surv
t_res <- ekm_res$time
sexp_res <- exp(-t_res)

plot(
  st_res,
  sexp_res,
  ylim = c(0, 1),
  xlim = c(0, 1),
  xlab = expression(hat(S)(e[i])~": Kaplan-Meier"),
  ylab = expression(S(e[i])~": exponencial padrão"),
  main = "Comparação das sobrevivências",
  pch = 16,
  cex.lab = 1.2,
  cex.axis = 1.2
)

abline(a = 0, b = 1, col = "gray", lty = 2, lwd = 2)

par(mfrow = c(1, 1))


# ============================================================
# 8. Curvas de sobrevivência estimadas
# ============================================================

tempo_grid <- 0:150

x_lwbc_4 <- 4.0
x_lwbc_3 <- 3.0

alpha_4 <- exp(beta0_exp + beta1_exp * x_lwbc_4)
alpha_3 <- exp(beta0_exp + beta1_exp * x_lwbc_3)

S_4 <- exp(-(tempo_grid / alpha_4))
S_3 <- exp(-(tempo_grid / alpha_3))

plot(
  tempo_grid,
  S_4,
  type = "l",
  lty = 2,
  lwd = 2,
  ylim = c(0, 1),
  xlim = c(0, 150),
  xlab = "Tempo (em semanas)",
  ylab = "S(t) estimada",
  main = "Curvas estimadas - Modelo exponencial",
  bty = "n"
)

lines(
  tempo_grid,
  S_3,
  lty = 5,
  lwd = 2
)

abline(v = 100, col = "gray", lty = 2)

S100_4 <- exp(-(100 / alpha_4))
S100_3 <- exp(-(100 / alpha_3))

points(100, S100_4, pch = 20)
points(100, S100_3, pch = 20)

legend(
  "bottomleft",
  lty = c(2, 5),
  lwd = 2,
  legend = c(
    expression(log[10](WBC) == 4),
    expression(log[10](WBC) == 3)
  ),
  bty = "n"
)

cat("\nSobrevivências estimadas na semana 100\n")
cat("S(100 | log10(WBC)=4) =", round(S100_4, 3), "\n")
cat("S(100 | log10(WBC)=3) =", round(S100_3, 3), "\n")


# ============================================================
# 9. Interpretação do coeficiente da covariável
# ============================================================

TR_lwbc <- exp(beta1_exp)

cat("\nInterpretação do modelo exponencial AFT\n")
cat("Beta1       =", round(beta1_exp, 4), "\n")
cat("exp(Beta1)  =", round(TR_lwbc, 3), "\n")

cat(
  "\nCada aumento de uma unidade em log10(WBC) multiplica",
  "os tempos de sobrevivência por aproximadamente",
  round(TR_lwbc, 3), ".\n"
)

cat(
  "Como esse valor é menor que 1, maiores valores de WBC",
  "estão associados a menores tempos de sobrevivência.\n"
)