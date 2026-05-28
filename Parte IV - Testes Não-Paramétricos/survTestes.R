# ============================================================
# Testes não paramétricos para comparação de curvas de sobrevivência
# Kaplan-Meier, Log-rank, Wilcoxon/Gehan-Breslow,
# Tarone-Ware e Fleming-Harrington
# ============================================================

# ------------------------------------------------------------
# Pacotes
# ------------------------------------------------------------

if (!requireNamespace("survival", quietly = TRUE)) install.packages("survival")
if (!requireNamespace("survMisc", quietly = TRUE)) install.packages("survMisc")

library(survival)
library(survMisc)

# ------------------------------------------------------------
# Função auxiliar para obter valor-p do survdiff
# ------------------------------------------------------------

valor_p_survdiff <- function(obj) {
  gl <- length(obj$n) - 1
  p <- 1 - pchisq(obj$chisq, df = gl)
  return(p)
}

# ============================================================
# 1. Exemplo didático: teste log-rank para duas amostras
# ============================================================

# Grupo A: 3, 5, 7, 9+, 18
# Grupo B: 12, 19, 20, 20+, 33+
# status: 1 = falha, 0 = censura

A_time   <- c(3, 5, 7, 9, 18)
A_status <- c(1, 1, 1, 0, 1)

B_time   <- c(12, 19, 20, 20, 33)
B_status <- c(1, 1, 1, 0, 0)

tempo_ex1 <- c(A_time, B_time)
status_ex1 <- c(A_status, B_status)

grupo_ex1 <- factor(
  rep(c("A", "B"), c(length(A_time), length(B_time)))
)

dados_ex1 <- data.frame(
  tempo = tempo_ex1,
  status = status_ex1,
  grupo = grupo_ex1
)

# Kaplan-Meier por grupo
km_ex1 <- survfit(Surv(tempo, status) ~ grupo, data = dados_ex1)

plot(
  km_ex1,
  lty = c(1, 2),
  lwd = 2,
  mark.time = TRUE,
  xlab = "Tempo",
  ylab = "S(t) estimada",
  main = "Curvas de Kaplan-Meier - Exemplo didático"
)

legend(
  "bottomleft",
  legend = c("Grupo A", "Grupo B"),
  lty = c(1, 2),
  lwd = 2,
  bty = "n"
)

# Teste log-rank
lr_ex1 <- survdiff(Surv(tempo, status) ~ grupo,
                   data = dados_ex1,
                   rho = 0)

print(lr_ex1)

p_ex1 <- valor_p_survdiff(lr_ex1)

cat("\nExemplo didático - Log-rank\n")
cat("Qui-quadrado =", round(lr_ex1$chisq, 4), "\n")
cat("Valor-p =", signif(p_ex1, 4), "\n")


# ============================================================
# 2. Dados de hepatite
# ============================================================

# status/delta: 1 = falha, 0 = censura

tempo_hep <- c(
  1, 2, 3, 3, 3, 5, 5, 16, 16, 16, 16, 16, 16, 16, 16,
  1, 1, 1, 1, 4, 5, 7, 8, 10, 10, 12, 16, 16, 16
)

status_hep <- c(
  0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0
)

grupo_hep <- factor(
  c(rep("Controle", 15), rep("Esteroide", 14)),
  levels = c("Controle", "Esteroide")
)

hepatite <- data.frame(
  tempo = tempo_hep,
  status = status_hep,
  grupo = grupo_hep
)

# Kaplan-Meier por grupo
km_hep <- survfit(Surv(tempo, status) ~ grupo,
                  data = hepatite,
                  conf.type = "plain")

plot(
  km_hep,
  lty = c(1, 2),
  lwd = 2,
  xlab = "Tempo (semanas)",
  ylab = "S(t) estimada",
  main = "Kaplan-Meier - Dados de hepatite",
  conf.int = FALSE,
  mark.time = TRUE
)

legend(
  "bottomleft",
  legend = c("Controle", "Esteroide"),
  lty = c(1, 2),
  lwd = 2,
  bty = "n"
)

# Teste log-rank
lr_hep <- survdiff(Surv(tempo, status) ~ grupo,
                   data = hepatite,
                   rho = 0)

print(lr_hep)

cat("\nHepatite - Log-rank\n")
cat("Qui-quadrado =", round(lr_hep$chisq, 4), "\n")
cat("Valor-p =", signif(valor_p_survdiff(lr_hep), 4), "\n")

# Teste Wilcoxon/Gehan-Breslow
wil_hep <- survdiff(Surv(tempo, status) ~ grupo,
                    data = hepatite,
                    rho = 1)

print(wil_hep)

cat("\nHepatite - Wilcoxon/Gehan-Breslow\n")
cat("Qui-quadrado =", round(wil_hep$chisq, 4), "\n")
cat("Valor-p =", signif(valor_p_survdiff(wil_hep), 4), "\n")


# ============================================================
# 3. Testes ponderados usando os dados veteran
# ============================================================

veteran

# No objeto veteran:
# time   = tempo de sobrevivência
# status = 1 evento, 0 censura
# trt    = grupo de tratamento

veteran$trt <- factor(
  veteran$trt,
  levels = c(1, 2),
  labels = c("Tratamento 1", "Tratamento 2")
)

# Kaplan-Meier
km_vet <- survfit(Surv(time, status) ~ trt, data = veteran)

plot(
  km_vet,
  lty = c(1, 2),
  lwd = 2,
  xlab = "Tempo",
  ylab = "S(t) estimada",
  main = "Kaplan-Meier - Dados veteran",
  mark.time = TRUE
)

legend(
  "topright",
  legend = levels(veteran$trt),
  lty = c(1, 2),
  lwd = 2,
  bty = "n"
)

# ------------------------------------------------------------
# 3.1 Log-rank
# ------------------------------------------------------------

lr_vet <- survdiff(Surv(time, status) ~ trt,
                   data = veteran,
                   rho = 0)

print(lr_vet)

cat("\nVeteran - Log-rank\n")
cat("Qui-quadrado =", round(lr_vet$chisq, 4), "\n")
cat("Valor-p =", signif(valor_p_survdiff(lr_vet), 4), "\n")

# ------------------------------------------------------------
# 3.2 Wilcoxon/Gehan-Breslow
# ------------------------------------------------------------

wil_vet <- survdiff(Surv(time, status) ~ trt,
                    data = veteran,
                    rho = 1)

print(wil_vet)

cat("\nVeteran - Wilcoxon/Gehan-Breslow\n")
cat("Qui-quadrado =", round(wil_vet$chisq, 4), "\n")
cat("Valor-p =", signif(valor_p_survdiff(wil_vet), 4), "\n")

# ------------------------------------------------------------
# 3.3 Tarone-Ware
# ------------------------------------------------------------

tw_vet <- survdiff(Surv(time, status) ~ trt,
                   data = veteran,
                   rho = 0.5)

print(tw_vet)

cat("\nVeteran - Tarone-Ware\n")
cat("Qui-quadrado =", round(tw_vet$chisq, 4), "\n")
cat("Valor-p =", signif(valor_p_survdiff(tw_vet), 4), "\n")



# ============================================================
# 4. Extensão para r curvas: dados de malária
# ============================================================

# status: 1 = falha, 0 = censura

tempo_mal <- c(
  7, 8, 8, 8, 8, 12, 12, 17, 18, 22, 30, 30, 30, 30, 30, 30,
  8, 8, 9, 10, 10, 14, 15, 15, 18, 19, 21, 22, 22, 23, 25,
  8, 8, 8, 8, 8, 8, 9, 10, 10, 10, 11, 17, 19
)

status_mal <- c(
  rep(1, 10), rep(0, 6),
  rep(1, 15),
  rep(1, 13)
)

grupo_mal <- factor(
  c(rep("Grupo 1", 16), rep("Grupo 2", 15), rep("Grupo 3", 13)),
  levels = c("Grupo 1", "Grupo 2", "Grupo 3")
)

malaria <- data.frame(
  tempo = tempo_mal,
  status = status_mal,
  grupo = grupo_mal
)

# Kaplan-Meier para os três grupos
km_mal <- survfit(Surv(tempo, status) ~ grupo,
                  data = malaria)

plot(
  km_mal,
  lty = c(1, 4, 2),
  lwd = 2,
  xlab = "Tempo",
  ylab = "S(t) estimada",
  main = "Kaplan-Meier - Dados de malária",
  mark.time = TRUE
)

legend(
  "bottomleft",
  legend = levels(malaria$grupo),
  lty = c(1, 4, 2),
  lwd = 2,
  bty = "n",
  cex = 1.1
)

# ------------------------------------------------------------
# 4.1 Teste global para r = 3 grupos
# ------------------------------------------------------------

lr_mal_global <- survdiff(Surv(tempo, status) ~ grupo,
                          data = malaria,
                          rho = 0)

print(lr_mal_global)

cat("\nMalária - Log-rank global\n")
cat("Qui-quadrado =", round(lr_mal_global$chisq, 4), "\n")
cat("Valor-p =", signif(valor_p_survdiff(lr_mal_global), 4), "\n")

wil_mal_global <- survdiff(Surv(tempo, status) ~ grupo,
                           data = malaria,
                           rho = 1)

print(wil_mal_global)

cat("\nMalária - Wilcoxon/Gehan-Breslow global\n")
cat("Qui-quadrado =", round(wil_mal_global$chisq, 4), "\n")
cat("Valor-p =", signif(valor_p_survdiff(wil_mal_global), 4), "\n")

# ------------------------------------------------------------
# 4.2 Comparações dois a dois
# ------------------------------------------------------------

comparacao_2a2 <- function(dados, g1, g2, rho = 0) {
  
  dados_sub <- subset(dados, grupo %in% c(g1, g2))
  dados_sub$grupo <- droplevels(dados_sub$grupo)
  
  teste <- survdiff(Surv(tempo, status) ~ grupo,
                    data = dados_sub,
                    rho = rho)
  
  p <- valor_p_survdiff(teste)
  
  saida <- data.frame(
    comparacao = paste(g1, "vs", g2),
    rho = rho,
    chisq = teste$chisq,
    gl = length(teste$n) - 1,
    valor_p = p
  )
  
  return(saida)
}

# Log-rank dois a dois
comp_lr <- rbind(
  comparacao_2a2(malaria, "Grupo 1", "Grupo 2", rho = 0),
  comparacao_2a2(malaria, "Grupo 1", "Grupo 3", rho = 0),
  comparacao_2a2(malaria, "Grupo 2", "Grupo 3", rho = 0)
)

comp_lr$p_ajustado_bonferroni <- p.adjust(comp_lr$valor_p, method = "bonferroni")

cat("\nMalária - Comparações dois a dois: Log-rank\n")
print(comp_lr)

# Wilcoxon/Gehan-Breslow dois a dois
comp_wil <- rbind(
  comparacao_2a2(malaria, "Grupo 1", "Grupo 2", rho = 1),
  comparacao_2a2(malaria, "Grupo 1", "Grupo 3", rho = 1),
  comparacao_2a2(malaria, "Grupo 2", "Grupo 3", rho = 1)
)

comp_wil$p_ajustado_bonferroni <- p.adjust(comp_wil$valor_p, method = "bonferroni")

cat("\nMalária - Comparações dois a dois: Wilcoxon/Gehan-Breslow\n")
print(comp_wil)


# ------------------------------------------------------------
# 4.3 Verificação matricial da estatística global
# ------------------------------------------------------------

diff_mal <- survdiff(Surv(tempo, status) ~ grupo,
                     data = malaria,
                     rho = 0)

O <- diff_mal$obs
E <- diff_mal$exp
V <- diff_mal$var

U <- O - E

cat("\nVetor O - E\n")
print(U)

cat("\nMatriz de variâncias e covariâncias\n")
print(V)

# Como os elementos de U somam zero, usa-se uma submatriz
# removendo um dos grupos. Aqui removemos o grupo 2, usando grupos 1 e 3.

idx <- c(1, 3)

Q_mat <- t(U[idx]) %*% solve(V[idx, idx]) %*% U[idx]

cat("\nEstatística calculada pela forma matricial\n")
print(Q_mat)

cat("\nEstatística retornada por survdiff\n")
print(diff_mal$chisq)
