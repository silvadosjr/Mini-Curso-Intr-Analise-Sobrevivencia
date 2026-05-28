# ============================================================
# Dados de hepatite - Kaplan-Meier com ggplot2
# ============================================================

library(survival)
library(ggplot2)

# ------------------------------------------------------------
# 1. Declaração dos dados
# ------------------------------------------------------------

tempo <- c(
  1, 2, 3, 3, 3, 5, 5, 16, 16, 16, 16, 16, 16, 16, 16,
  1, 1, 1, 1, 4, 5, 7, 8, 10, 10, 12, 16, 16, 16
)

# status = 1 indica evento observado
# status = 0 indica censura à direita
status <- c(
  0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0
)

grupo <- factor(
  c(rep("Controle", 15), rep("Esteroide", 14)),
  levels = c("Controle", "Esteroide")
)

hepatite <- data.frame(
  tempo = tempo,
  status = status,
  grupo = grupo
)


# ------------------------------------------------------------
# Função auxiliar
# ------------------------------------------------------------

km_dataframe <- function(fit) {
  s <- summary(fit)
  
  df <- data.frame(
    tempo = s$time,
    n_risco = s$n.risk,
    n_eventos = s$n.event,
    n_censuras = s$n.censor,
    S_t = s$surv,
    erro_padrao = s$std.err,
    IC_inf = s$lower,
    IC_sup = s$upper
  )
  
  if (!is.null(s$strata)) {
    df$grupo <- gsub("grupo=", "", s$strata)
  } else {
    df$grupo <- "Global"
  }
  
  df
}

# ------------------------------------------------------------
# Kaplan-Meier global
# ------------------------------------------------------------

km_global <- survfit(
  Surv(tempo, status) ~ 1,
  data = hepatite,
  conf.type = "log-log"
)

df_global <- km_dataframe(km_global)

ggplot(df_global, aes(x = tempo, y = S_t)) +
  geom_step(linewidth = 1) +
  geom_step(aes(y = IC_inf), linetype = "dashed") +
  geom_step(aes(y = IC_sup), linetype = "dashed") +
  geom_point(
    data = subset(df_global, n_censuras > 0),
    aes(x = tempo, y = S_t),
    shape = 3,
    size = 3
  ) +
  labs(
    title = "Kaplan-Meier - Dados de hepatite",
    x = "Tempo (semanas)",
    y = "S(t) estimada"
  ) +
  ylim(0, 1) +
  theme_classic()


# ------------------------------------------------------------
# 3. Kaplan-Meier por grupo
# ------------------------------------------------------------

km_grupo <- survfit(Surv(tempo, status) ~ grupo,
                    data = hepatite,
                    conf.type = "log-log")

summary(km_grupo)



# Curvas de Kaplan-Meier por grupo
plot(
  km_grupo,
  xlab = "Tempo (semanas)",
  ylab = "S(t) estimada",
  main = "Kaplan-Meier por grupo - Dados de hepatite",
  conf.int = FALSE,
  mark.time = TRUE,
  lty = c(1, 2),
  lwd = 2,
  col = c("black", "black")
)

legend(
  "bottomleft",
  legend = c("Controle", "Esteroide"),
  lty = c(1, 2),
  lwd = 2,
  bty = "n"
)















