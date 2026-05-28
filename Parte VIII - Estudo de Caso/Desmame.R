# ============================================================
# Análise dos dados de aleitamento materno
# Colosimo & Giolo (2006)
# ============================================================

rm(list = ls(all = TRUE))

# ------------------------------------------------------------
# 1. Pacotes
# ------------------------------------------------------------

if (!requireNamespace("survival", quietly = TRUE)) {
  install.packages("survival")
}

if (!requireNamespace("flexsurv", quietly = TRUE)) {
  install.packages("flexsurv")
}

library(survival)
library(flexsurv)

# ------------------------------------------------------------
# 2. Leitura dos dados
# ------------------------------------------------------------

url_dados <- "https://docs.ufpr.br/~giolo/asa/dados/desmame.txt"

desmame <- read.table(
  url_dados,
  header = TRUE
)

# Visualização inicial
head(desmame)
str(desmame)
summary(desmame)

# Variáveis esperadas:
# tempo: tempo até o desmame
# cens : 1 = desmame observado; 0 = censura
# V1, ..., V11: covariáveis

# ------------------------------------------------------------
# 3. Conferência básica dos dados
# ------------------------------------------------------------

cat("\nNúmero de observações:", nrow(desmame), "\n")
cat("Número de eventos observados:", sum(desmame$cens == 1), "\n")
cat("Número de censuras:", sum(desmame$cens == 0), "\n")

cat("\nDistribuição das covariáveis binárias:\n")
for (v in paste0("V", 1:11)) {
  cat("\n", v, "\n")
  print(table(desmame[[v]], useNA = "ifany"))
}

# ------------------------------------------------------------
# 4. Curva de Kaplan-Meier global
# ------------------------------------------------------------

km_global <- survfit(
  Surv(tempo, cens) ~ 1,
  data = desmame
)

summary(km_global)

plot(
  km_global,
  conf.int = TRUE,
  mark.time = TRUE,
  xlab = "Tempo até o desmame (em meses)",
  ylab = "S(t) estimada",
  main = "Kaplan-Meier global",
  lwd = 2
)

# ------------------------------------------------------------
# 5. Kaplan-Meier segundo dificuldade para amamentar
# ------------------------------------------------------------

# V4: dificuldade para amamentar nos primeiros dias pós-parto
# Pela codificação usual:
# 0 = não
# 1 = sim

desmame$V4_fator <- factor(
  desmame$V4,
  levels = c(0, 1),
  labels = c("Não", "Sim")
)

km_V4 <- survfit(
  Surv(tempo, cens) ~ V4_fator,
  data = desmame
)

summary(km_V4)

plot(
  km_V4,
  lty = c(1, 4),
  lwd = 2,
  mark.time = FALSE,
  conf.int = FALSE,
  xlab = "Tempo até o desmame (em meses)",
  ylab = "S(t) estimada",
  main = "Kaplan-Meier segundo dificuldade para amamentar"
)

legend(
  "topright",
  legend = c("Não", "Sim"),
  lty = c(1, 4),
  lwd = 2,
  bty = "n",
  title = "Dificuldade"
)

# Teste log-rank para V4
logrank_V4 <- survdiff(
  Surv(tempo, cens) ~ V4_fator,
  data = desmame,
  rho = 0
)

print(logrank_V4)

p_logrank_V4 <- 1 - pchisq(
  logrank_V4$chisq,
  df = length(logrank_V4$n) - 1
)

cat("\nTeste log-rank para V4\n")
cat("Qui-quadrado =", round(logrank_V4$chisq, 4), "\n")
cat("Valor-p =", signif(p_logrank_V4, 4), "\n")

# Teste Wilcoxon/Gehan-Breslow para V4
wilcox_V4 <- survdiff(
  Surv(tempo, cens) ~ V4_fator,
  data = desmame,
  rho = 1
)

print(wilcox_V4)

p_wilcox_V4 <- 1 - pchisq(
  wilcox_V4$chisq,
  df = length(wilcox_V4$n) - 1
)

cat("\nTeste ponderado rho = 1 para V4\n")
cat("Qui-quadrado =", round(wilcox_V4$chisq, 4), "\n")
cat("Valor-p =", signif(p_wilcox_V4, 4), "\n")

# ------------------------------------------------------------
# 6. Testes não paramétricos para todas as covariáveis
# ------------------------------------------------------------

teste_survdiff <- function(var, rho = 0) {
  
  form <- as.formula(
    paste("Surv(tempo, cens) ~", var)
  )
  
  fit <- survdiff(
    form,
    data = desmame,
    rho = rho
  )
  
  gl <- length(fit$n) - 1
  pvalor <- 1 - pchisq(fit$chisq, df = gl)
  
  data.frame(
    variavel = var,
    rho = rho,
    chisq = fit$chisq,
    gl = gl,
    valor_p = pvalor
  )
}

variaveis <- paste0("V", 1:11)

tab_logrank <- do.call(
  rbind,
  lapply(variaveis, teste_survdiff, rho = 0)
)

tab_wilcox <- do.call(
  rbind,
  lapply(variaveis, teste_survdiff, rho = 1)
)

tab_testes <- merge(
  tab_logrank[, c("variavel", "chisq", "valor_p")],
  tab_wilcox[, c("variavel", "chisq", "valor_p")],
  by = "variavel",
  suffixes = c("_logrank", "_wilcoxon")
)

tab_testes[, -1] <- round(tab_testes[, -1], 4)

cat("\nTestes não paramétricos por covariável\n")
print(tab_testes)

# ------------------------------------------------------------
# 7. Modelos gama generalizada univariados
# ------------------------------------------------------------

# Modelo nulo
fit_gengamma_nulo <- flexsurvreg(
  Surv(tempo, cens) ~ 1,
  data = desmame,
  dist = "gengamma"
)

cat("\nModelo gama generalizado nulo\n")
print(fit_gengamma_nulo)

# Função para ajustar modelo gama generalizado univariado
ajusta_gengamma_uni <- function(var) {
  
  form <- as.formula(
    paste("Surv(tempo, cens) ~", var)
  )
  
  fit <- flexsurvreg(
    form,
    data = desmame,
    dist = "gengamma"
  )
  
  loglik_nulo <- fit_gengamma_nulo$loglik
  loglik_var <- fit$loglik
  
  TRV <- 2 * (loglik_var - loglik_nulo)
  pvalor <- 1 - pchisq(TRV, df = 1)
  
  data.frame(
    variavel = var,
    loglik = loglik_var,
    menos2loglik = -2 * loglik_var,
    TRV = TRV,
    valor_p = pvalor
  )
}

tab_gengamma_uni <- do.call(
  rbind,
  lapply(variaveis, ajusta_gengamma_uni)
)

tab_gengamma_uni[, -1] <- round(tab_gengamma_uni[, -1], 4)

cat("\nModelos gama generalizada univariados\n")
print(tab_gengamma_uni)

# ------------------------------------------------------------
# 8. Modelo log-normal final
# ------------------------------------------------------------

# Modelo final discutido no exemplo:
# V1 + V3 + V4 + V6

fit_lognormal <- survreg(
  Surv(tempo, cens) ~ V1 + V3 + V4 + V6,
  data = desmame,
  dist = "lognormal"
)

cat("\nModelo log-normal final\n")
print(fit_lognormal)

cat("\nResumo do modelo log-normal final\n")
print(summary(fit_lognormal))

# ------------------------------------------------------------
# 9. Tabela organizada do modelo final
# ------------------------------------------------------------

coef_tab <- summary(fit_lognormal)$table

tab_modelo <- data.frame(
  parametro = rownames(coef_tab),
  estimativa = coef_tab[, "Value"],
  erro_padrao = coef_tab[, "Std. Error"],
  z = coef_tab[, "z"],
  valor_p = coef_tab[, "p"]
)

tab_modelo$TR_mediana <- NA
idx_beta <- !(tab_modelo$parametro %in% c("Log(scale)"))

tab_modelo$TR_mediana[idx_beta] <- exp(tab_modelo$estimativa[idx_beta])

tab_modelo[, -1] <- round(tab_modelo[, -1], 4)

cat("\nTabela organizada do modelo final\n")
print(tab_modelo)

# ------------------------------------------------------------
# 10. Interpretação em termos de razão de tempos medianos
# ------------------------------------------------------------

beta <- coef(fit_lognormal)
TR <- exp(beta)

cat("\nRazões de tempos medianos: exp(beta)\n")
print(round(TR, 4))

cat("\nInterpretação:\n")
cat("Valores de exp(beta) menores que 1 indicam redução no tempo mediano até o desmame.\n")
cat("Valores de exp(beta) maiores que 1 indicam aumento no tempo mediano até o desmame.\n")

# ------------------------------------------------------------
# 11. Resíduos padronizados do modelo log-normal
# ------------------------------------------------------------

# No modelo log-normal:
# log(T) = x'beta + sigma * erro
# resíduo padronizado:
# e_i* = [log(t_i) - x_i'beta] / sigma

X <- model.matrix(fit_lognormal)
xb <- as.vector(X %*% coef(fit_lognormal))
sigma <- fit_lognormal$scale

res_pad <- (log(desmame$tempo) - xb) / sigma

# Exponencial dos resíduos padronizados
res_pad_exp <- exp(res_pad)

desmame$res_pad <- res_pad
desmame$res_pad_exp <- res_pad_exp

# Kaplan-Meier dos resíduos transformados
km_res_pad <- survfit(
  Surv(res_pad_exp, cens) ~ 1,
  data = desmame
)

# Sobrevivência log-normal padrão para comparação
t_res_pad <- km_res_pad$time
S_lognorm_pad <- pnorm(-log(t_res_pad))

# ------------------------------------------------------------
# 12. Gráficos dos resíduos padronizados
# ------------------------------------------------------------

par(mfrow = c(1, 2))

plot(
  km_res_pad$surv,
  S_lognorm_pad,
  xlab = expression(hat(S)(e[i]^"*")~": Kaplan-Meier"),
  ylab = expression(S(e[i]^"*")~": log-normal padrão"),
  main = "Resíduos padronizados",
  pch = 16,
  xlim = c(0, 1),
  ylim = c(0, 1)
)

abline(a = 0, b = 1, col = "gray", lty = 2)

plot(
  km_res_pad,
  conf.int = FALSE,
  mark.time = FALSE,
  xlab = expression("Resíduos "*(e[i]^"*")),
  ylab = "Sobrevivência estimada",
  main = "KM dos resíduos padronizados",
  lwd = 2
)

lines(
  t_res_pad,
  S_lognorm_pad,
  lty = 2,
  lwd = 2
)

legend(
  "topright",
  lty = c(1, 2),
  lwd = 2,
  legend = c("Kaplan-Meier", "Log-normal padrão"),
  bty = "n",
  cex = 0.8
)

par(mfrow = c(1, 1))

# ------------------------------------------------------------
# 13. Resíduos de Cox-Snell
# ------------------------------------------------------------

# Para o modelo log-normal:
# S(t | x) = 1 - Phi{ [log(t) - x'beta] / sigma }
# H(t | x) = -log S(t | x)

S_hat <- 1 - pnorm(res_pad)

res_cs <- -log(S_hat)

desmame$res_cs <- res_cs

km_res_cs <- survfit(
  Surv(res_cs, cens) ~ 1,
  data = desmame
)

t_cs <- km_res_cs$time
S_exp_pad <- exp(-t_cs)

# ------------------------------------------------------------
# 14. Gráficos dos resíduos de Cox-Snell
# ------------------------------------------------------------

par(mfrow = c(1, 2))

plot(
  km_res_cs$surv,
  S_exp_pad,
  xlab = expression(hat(S)(e[i])~": Kaplan-Meier"),
  ylab = expression(S(e[i])~": exponencial padrão"),
  main = "Resíduos de Cox-Snell",
  pch = 16,
  xlim = c(0, 1),
  ylim = c(0, 1)
)

abline(a = 0, b = 1, col = "gray", lty = 2)

plot(
  km_res_cs,
  conf.int = FALSE,
  mark.time = FALSE,
  xlab = "Resíduos de Cox-Snell",
  ylab = "Sobrevivência estimada",
  main = "KM dos resíduos de Cox-Snell",
  lwd = 2
)

lines(
  t_cs,
  S_exp_pad,
  lty = 4,
  lwd = 2
)

legend(
  "topright",
  lty = c(1, 4),
  lwd = 2,
  legend = c("Kaplan-Meier", "Exponencial padrão"),
  bty = "n",
  cex = 0.8
)

par(mfrow = c(1, 1))

# ------------------------------------------------------------
# 15. Curvas de sobrevivência previstas para perfis específicos
# ------------------------------------------------------------

# Exemplo de perfis:
# Perfil 1: V1=0, V3=0, V4=0, V6=0
# Perfil 2: V1=1, V3=1, V4=1, V6=1

novo <- data.frame(
  V1 = c(0, 1),
  V3 = c(0, 1),
  V4 = c(0, 1),
  V6 = c(0, 1)
)

tempo_grid <- seq(
  0.1,
  max(desmame$tempo),
  length.out = 200
)

pred_surv <- function(novo_dado) {
  
  xb_novo <- as.numeric(
    model.matrix(~ V1 + V3 + V4 + V6, data = novo_dado) %*%
      coef(fit_lognormal)
  )
  
  S <- 1 - pnorm(
    (log(tempo_grid) - xb_novo) / sigma
  )
  
  return(S)
}

S_perfil1 <- pred_surv(novo[1, , drop = FALSE])
S_perfil2 <- pred_surv(novo[2, , drop = FALSE])

plot(
  tempo_grid,
  S_perfil1,
  type = "l",
  lwd = 2,
  lty = 1,
  ylim = c(0, 1),
  xlab = "Tempo até o desmame (em meses)",
  ylab = "S(t) estimada",
  main = "Curvas previstas - Modelo log-normal"
)

lines(
  tempo_grid,
  S_perfil2,
  lwd = 2,
  lty = 2
)

legend(
  "topright",
  lty = c(1, 2),
  lwd = 2,
  legend = c(
    "Perfil 1: V1=V3=V4=V6=0",
    "Perfil 2: V1=V3=V4=V6=1"
  ),
  bty = "n",
  cex = 0.8
)

# ------------------------------------------------------------
# 16. Salvando resultados principais
# ------------------------------------------------------------

dir_resultados <- path.expand(
  "~/GitHub/Mini-Curso-Intr-Analise-Sobrevivencia/Parte VIII - Estudo de Caso/Resultados"
)

if (!dir.exists(dir_resultados)) {
  dir.create(dir_resultados, recursive = TRUE)
}

write.csv(
  tab_testes,
  file = file.path(dir_resultados, "testes_nao_parametricos_desmame.csv"),
  row.names = FALSE
)

write.csv(
  tab_gengamma_uni,
  file = file.path(dir_resultados, "modelos_gengamma_univariados_desmame.csv"),
  row.names = FALSE
)

write.csv(
  tab_modelo,
  file = file.path(dir_resultados, "modelo_lognormal_final_desmame.csv"),
  row.names = FALSE
)

# Opcional: salvar também o banco com resíduos
write.csv(
  desmame,
  file = file.path(dir_resultados, "desmame_com_residuos.csv"),
  row.names = FALSE
)

cat("\nArquivos salvos em:\n")
cat(dir_resultados, "\n\n")

cat("Arquivos gerados:\n")
cat("1. testes_nao_parametricos_desmame.csv\n")
cat("2. modelos_gengamma_univariados_desmame.csv\n")
cat("3. modelo_lognormal_final_desmame.csv\n")
cat("4. desmame_com_residuos.csv\n")