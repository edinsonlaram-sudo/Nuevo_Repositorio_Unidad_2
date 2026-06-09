
# ── Paquetes ──────────────────────────────────────────────
library(go1oglesheets4)
library(tidyverse)
library(car)
library(agricolae)
library(e1071)
library(patchwork)

# ── 1. CARGA DE DATOS ─────────────────────────────────────
ss_id    <- "15r7ZwcZZHbEgltlF6gSFvCTFA-CFzVBWwg3mFlRyKPs"
lfa_data <- read_sheet(ss_id, sheet = "fb")

# Selección de columnas relevantes
lfa_df <- lfa_data |> dplyr::select(riego, geno, block, lfa)

# ── 2. ESTADÍSTICOS DESCRIPTIVOS ──────────────────────────

## 2.1 Resumen general
summary(lfa_df$lfa)

## 2.2 Estadísticos detallados
lfa_df |>
  summarise(
    n         = sum(!is.na(lfa)),
    na        = sum(is.na(lfa)),
    media     = round(mean(lfa, na.rm = TRUE), 2),
    mediana   = round(median(lfa, na.rm = TRUE), 2),
    ds        = round(sd(lfa, na.rm = TRUE), 2),
    cv_pct    = round(sd(lfa, na.rm = TRUE) / mean(lfa, na.rm = TRUE) * 100, 2),
    min       = round(min(lfa, na.rm = TRUE), 2),
    max       = round(max(lfa, na.rm = TRUE), 2),
    rango     = round(max(lfa, na.rm = TRUE) - min(lfa, na.rm = TRUE), 2),
    q25       = round(quantile(lfa, 0.25, na.rm = TRUE), 2),
    q75       = round(quantile(lfa, 0.75, na.rm = TRUE), 2),
    iqr       = round(IQR(lfa, na.rm = TRUE), 2),
    asimetria = round(skewness(lfa, na.rm = TRUE), 4),
    curtosis  = round(kurtosis(lfa, na.rm = TRUE), 4)
  )

## 2.3 Por riego
lfa_df |>
  group_by(riego) |>
  summarise(
    n       = n(),
    media   = round(mean(lfa, na.rm = TRUE), 2),
    mediana = round(median(lfa, na.rm = TRUE), 2),
    ds      = round(sd(lfa, na.rm = TRUE), 2),
    cv_pct  = round(sd(lfa, na.rm = TRUE) / mean(lfa, na.rm = TRUE) * 100, 2),
    min     = round(min(lfa, na.rm = TRUE), 2),
    max     = round(max(lfa, na.rm = TRUE), 2)
  )

## 2.4 Por genotipo
lfa_df |>
  group_by(geno) |>
  summarise(
    n       = n(),
    media   = round(mean(lfa, na.rm = TRUE), 2),
    mediana = round(median(lfa, na.rm = TRUE), 2),
    ds      = round(sd(lfa, na.rm = TRUE), 2),
    cv_pct  = round(sd(lfa, na.rm = TRUE) / mean(lfa, na.rm = TRUE) * 100, 2),
    min     = round(min(lfa, na.rm = TRUE), 2),
    max     = round(max(lfa, na.rm = TRUE), 2)
  ) |> arrange(desc(media))

## 2.5 Por interacción riego × genotipo
lfa_df |>
  group_by(riego, geno) |>
  summarise(
    n     = n(),
    media = round(mean(lfa, na.rm = TRUE), 2),
    ds    = round(sd(lfa, na.rm = TRUE), 2),
    .groups = "drop"
  ) |>
  arrange(riego, desc(media))

# ── 3. DETECCIÓN DE VALORES ATÍPICOS (método IQR) ─────────
q1      <- quantile(lfa_df$lfa, 0.25, na.rm = TRUE)
q3      <- quantile(lfa_df$lfa, 0.75, na.rm = TRUE)
iqr_val <- q3 - q1

outliers_lfa <- lfa_df |>
  filter(lfa < (q1 - 1.5 * iqr_val) | lfa > (q3 + 1.5 * iqr_val))

cat("Límite inferior:", round(q1 - 1.5 * iqr_val, 2), "\n")
cat("Límite superior:", round(q3 + 1.5 * iqr_val, 2), "\n")
cat("Número de atípicos:", nrow(outliers_lfa), "\n")

# ── 4. GRÁFICOS EXPLORATORIOS ─────────────────────────────

## 4.1 Histograma + curva de densidad
ggplot(lfa_df, aes(x = lfa)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20,
                 fill = "steelblue", color = "white", alpha = 0.8) +
  geom_density(color = "darkred", linewidth = 1) +
  geom_vline(aes(xintercept = mean(lfa, na.rm = TRUE)),
             color = "red", linetype = "dashed", linewidth = 0.8) +
  geom_vline(aes(xintercept = median(lfa, na.rm = TRUE)),
             color = "orange", linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = mean(lfa_df$lfa, na.rm = TRUE) + 500,
           y = 0.00018, label = "Media", color = "red", size = 3.5) +
  annotate("text", x = median(lfa_df$lfa, na.rm = TRUE) + 500,
           y = 0.00015, label = "Mediana", color = "orange", size = 3.5) +
  labs(title = "Distribución de LFA (Área Foliar)",
       x = "LFA (cm²)", y = "Densidad") +
  theme_bw()

## 4.2 Boxplot por riego
ggplot(lfa_df, aes(x = riego, y = lfa, fill = riego)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.2) +
  stat_summary(fun = mean, geom = "point", shape = 23,
               size = 3, fill = "white", color = "black") +
  labs(title = "LFA por Tratamiento de Riego",
       x = "Riego", y = "LFA (cm²)") +
  theme_bw() +
  theme(legend.position = "none")

## 4.3 Boxplot por genotipo (ordenado por mediana)
orden_geno <- lfa_df |>
  group_by(geno) |>
  summarise(med = median(lfa, na.rm = TRUE)) |>
  arrange(med) |>
  pull(geno)

lfa_df |>
  mutate(geno = factor(geno, levels = orden_geno)) |>
  ggplot(aes(x = lfa, y = geno, fill = geno)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 2, alpha = 0.7) +
  geom_jitter(height = 0.15, alpha = 0.4, size = 1.2) +
  labs(title = "LFA por Genotipo (ordenado por mediana)",
       x = "LFA (cm²)", y = "Genotipo") +
  theme_bw() +
  theme(legend.position = "none")

## 4.4 Gráfico de interacción riego × genotipo (medias ± SE)
lfa_df |>
  group_by(riego, geno) |>
  summarise(
    media = mean(lfa, na.rm = TRUE),
    se    = sd(lfa, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) |>
  mutate(geno = factor(geno, levels = orden_geno)) |>
  ggplot(aes(x = geno, y = media, color = riego, group = riego)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = media - se, ymax = media + se), width = 0.2) +
  labs(title = "Interacción Riego × Genotipo para LFA",
       x = "Genotipo", y = "LFA media (cm²)", color = "Riego") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## 4.5 Violín + Boxplot por riego
ggplot(lfa_df, aes(x = riego, y = lfa, fill = riego)) +
  geom_violin(alpha = 0.5, trim = FALSE) +
  geom_boxplot(width = 0.15, alpha = 0.8, outlier.shape = NA) +
  stat_summary(fun = mean, geom = "point", shape = 23,
               size = 3, fill = "white") +
  labs(title = "Distribución de LFA por Riego (Violín + Boxplot)",
       x = "Riego", y = "LFA (cm²)") +
  theme_bw() +
  theme(legend.position = "none")

## 4.6 Mapa de calor riego × genotipo
lfa_df |>
  group_by(riego, geno) |>
  summarise(media = mean(lfa, na.rm = TRUE), .groups = "drop") |>
  mutate(geno = factor(geno, levels = orden_geno)) |>
  ggplot(aes(x = riego, y = geno, fill = media)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = round(media, 0)), size = 3, color = "white") +
  scale_fill_gradient(low = "#d73027", high = "#1a9641",
                      name = "LFA\nmedia (cm²)") +
  labs(title = "Mapa de calor: LFA media por Riego × Genotipo",
       x = "Riego", y = "Genotipo") +
  theme_bw()

# ── 5. ANOVA FACTORIAL ────────────────────────────────────
lfa_df_f <- lfa_df |>
  mutate(riego = factor(riego), geno = factor(geno), block = factor(block))

modelo_lfa <- aov(lfa ~ riego * geno + block, data = lfa_df_f)
summary(modelo_lfa)

# ── 6. PRUEBA DE TUKEY HSD ────────────────────────────────

## 6.1 Por riego
tukey_riego <- HSD.test(modelo_lfa, "riego", group = TRUE)
print(tukey_riego$groups)

## 6.2 Por genotipo
tukey_geno <- HSD.test(modelo_lfa, "geno", group = TRUE)
print(tukey_geno$groups)

## 6.3 Gráfico de barras con letras de Tukey
tukey_df <- tukey_geno$groups |>
  rownames_to_column("geno") |>
  arrange(desc(lfa))

ggplot(tukey_df, aes(x = reorder(geno, lfa), y = lfa)) +
  geom_col(fill = "steelblue", alpha = 0.8, width = 0.7) +
  geom_errorbar(
    data = lfa_df |>
      group_by(geno) |>
      summarise(media = mean(lfa, na.rm = TRUE),
                se    = sd(lfa, na.rm = TRUE) / sqrt(n())) |>
      arrange(desc(media)),
    aes(x = reorder(geno, media), y = media,
        ymin = media - se, ymax = media + se),
    width = 0.25, color = "black"
  ) +
  geom_text(aes(label = groups, y = lfa + 200),
            size = 3.5, fontface = "bold") +
  labs(title = "Media de LFA por Genotipo (Tukey HSD)",
       x = "Genotipo", y = "LFA media (cm²)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ── 7. ÍNDICE DE TOLERANCIA A SEQUÍA (STI) ────────────────
sti_df <- lfa_df |>
  group_by(geno, riego) |>
  summarise(media = mean(lfa, na.rm = TRUE), .groups = "drop") |>
  tidyr::pivot_wider(names_from = riego, values_from = media) |>
  mutate(
    reduccion_pct = round((1 - sequia / irrigado) * 100, 1),
    sti           = round((sequia * irrigado) / mean(lfa_df$lfa, na.rm = TRUE)^2, 4)
  ) |>
  arrange(desc(irrigado))

print(sti_df)

## 7.1 Gráfico STI vs Reducción
ggplot(sti_df, aes(x = reduccion_pct, y = sti, label = geno)) +
  geom_point(aes(color = irrigado), size = 3) +
  geom_text(vjust = -0.6, size = 3) +
  scale_color_gradient(low = "#d73027", high = "#1a9641",
                       name = "LFA irrigado\n(cm²)") +
  geom_hline(yintercept = median(sti_df$sti),
             linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = median(sti_df$reduccion_pct),
             linetype = "dashed", color = "gray40") +
  labs(title = "Tolerancia a Sequía: STI vs Reducción de LFA (%)",
       x = "Reducción de LFA bajo sequía (%)",
       y = "Índice de Tolerancia a Sequía (STI)") +
  theme_bw()

# ============================================================
# VALIDACIÓN DE SUPUESTOS DEL ANOVA
# ============================================================

# ── 8. EXTRACCIÓN DE RESIDUOS ─────────────────────────────
res  <- residuals(modelo_lfa)
fits <- fitted(modelo_lfa)

res_df <- tibble(
  residuos  = res,
  ajustados = fits,
  res_std   = scale(res)[, 1],
  obs       = seq_along(res)
)

# ── 9. NORMALIDAD DE RESIDUOS ─────────────────────────────

## 9.1 Shapiro-Wilk
sw <- shapiro.test(res)
cat("SHAPIRO-WILK: W =", round(sw$statistic, 5),
    " p =", format(sw$p.value, digits = 4), "\n")

## 9.2 Kolmogorov-Smirnov
ks <- ks.test(scale(res), "pnorm")
cat("KOLMOGOROV-SMIRNOV: D =", round(ks$statistic, 5),
    " p =", format(ks$p.value, digits = 4), "\n")

# ── 10. HOMOCEDASTICIDAD ──────────────────────────────────

## 10.1 Bartlett
bartlett.test(lfa ~ riego, data = lfa_df_f)
bartlett.test(lfa ~ geno,  data = lfa_df_f)

lfa_df_f2 <- lfa_df_f |> mutate(grupo = interaction(riego, geno))
bartlett.test(lfa ~ grupo, data = lfa_df_f2)

## 10.2 Levene
leveneTest(lfa ~ riego,       data = lfa_df_f)
leveneTest(lfa ~ geno,        data = lfa_df_f)
leveneTest(lfa ~ riego * geno, data = lfa_df_f)

# ── 11. GRÁFICOS DIAGNÓSTICOS DE RESIDUOS ─────────────────
p1 <- ggplot(res_df, aes(x = residuos)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20,
                 fill = "steelblue", color = "white", alpha = 0.8) +
  stat_function(fun = dnorm,
                args = list(mean = mean(res), sd = sd(res)),
                color = "darkred", linewidth = 1) +
  labs(title = "Histograma de Residuos",
       subtitle = paste0("SW: W = ", round(sw$statistic, 4),
                         ", p = ", format(sw$p.value, digits = 3)),
       x = "Residuos", y = "Densidad") +
  theme_bw()

p2 <- ggplot(res_df, aes(sample = residuos)) +
  stat_qq(color = "steelblue", alpha = 0.7) +
  stat_qq_line(color = "darkred", linewidth = 0.8) +
  labs(title = "Q-Q Plot de Residuos",
       x = "Cuantiles teóricos", y = "Cuantiles observados") +
  theme_bw()

p3 <- ggplot(res_df, aes(x = ajustados, y = residuos)) +
  geom_point(alpha = 0.5, color = "steelblue") +
  geom_hline(yintercept = 0, color = "darkred", linetype = "dashed") +
  geom_smooth(method = "loess", se = FALSE, color = "orange",
              linewidth = 0.7) +
  labs(title = "Residuos vs Valores Ajustados",
       x = "Valores ajustados", y = "Residuos") +
  theme_bw()

p4 <- ggplot(res_df, aes(x = ajustados, y = sqrt(abs(res_std)))) +
  geom_point(alpha = 0.5, color = "steelblue") +
  geom_smooth(method = "loess", se = FALSE, color = "orange",
              linewidth = 0.7) +
  labs(title = "Scale-Location (Homocedasticidad)",
       x = "Valores ajustados", y = "√|Residuos estandarizados|") +
  theme_bw()

(p1 | p2) / (p3 | p4) +
  plot_annotation(
    title = "Diagnóstico de Residuos del Modelo ANOVA",
    theme = theme(plot.title = element_text(face = "bold", size = 13))
  )

# ── 12. TRANSFORMACIÓN log(LFA) ───────────────────────────
lfa_df_f <- lfa_df_f |> mutate(log_lfa = log(lfa))

modelo_log <- aov(log_lfa ~ riego * geno + block, data = lfa_df_f)
summary(modelo_log)

res_log <- residuals(modelo_log)
sw_log  <- shapiro.test(res_log)
bt_log  <- bartlett.test(log_lfa ~ riego, data = lfa_df_f)
bt_log_g <- bartlett.test(log_lfa ~ geno, data = lfa_df_f)

cat("\n=== RESULTADOS CON log(LFA) ===\n")
cat("Shapiro-Wilk: W =", round(sw_log$statistic, 5),
    " p =", format(sw_log$p.value, digits = 4), "\n")
cat("Bartlett (riego): K² =", round(bt_log$statistic, 4),
    " p =", format(bt_log$p.value, digits = 4), "\n")
cat("Bartlett (geno):  K² =", round(bt_log_g$statistic, 4),
    " p =", format(bt_log_g$p.value, digits = 4), "\n")

# ── 13. COMPARACIÓN VISUAL: original vs log(LFA) ──────────
p_h1 <- ggplot(tibble(r = res), aes(x = r)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20,
                 fill = "#e07b54", color = "white", alpha = 0.8) +
  stat_function(fun = dnorm,
                args = list(mean = mean(res), sd = sd(res)),
                color = "black", linewidth = 1) +
  labs(title = "Residuos: LFA original",
       subtitle = paste0("SW p = ", format(sw$p.value, digits = 2)),
       x = "Residuos", y = "Densidad") +
  theme_bw()

p_h2 <- ggplot(tibble(r = res_log), aes(x = r)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20,
                 fill = "#5aab61", color = "white", alpha = 0.8) +
  stat_function(fun = dnorm,
                args = list(mean = mean(res_log), sd = sd(res_log)),
                color = "black", linewidth = 1) +
  labs(title = "Residuos: log(LFA)",
       subtitle = paste0("SW p = ", format(sw_log$p.value, digits = 2)),
       x = "Residuos", y = "Densidad") +
  theme_bw()

p_q1 <- ggplot(tibble(r = res), aes(sample = r)) +
  stat_qq(color = "#e07b54", alpha = 0.7) +
  stat_qq_line(color = "black") +
  labs(title = "Q-Q: LFA original",
       x = "Cuantiles teóricos", y = "Observados") +
  theme_bw()

p_q2 <- ggplot(tibble(r = res_log), aes(sample = r)) +
  stat_qq(color = "#5aab61", alpha = 0.7) +
  stat_qq_line(color = "black") +
  labs(title = "Q-Q: log(LFA)",
       x = "Cuantiles teóricos", y = "Observados") +
  theme_bw()

(p_h1 | p_h2) / (p_q1 | p_q2) +
  plot_annotation(
    title = "Comparación de Residuos: LFA original vs log(LFA)",
    theme = theme(plot.title = element_text(face = "bold", size = 13))
  )
