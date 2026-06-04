# ============================================================
# THRESHOLD БОЛОН INTERACTION ШИНЖИЛГЭЭ
# ============================================================

library(plm)
library(dplyr)
library(ggplot2)
library(car)

# 1. ХУВЬСАГЧ БЭЛТГЭЛ

redist_mean <- mean(panel$redist,    na.rm = TRUE)
gdp_mean    <- mean(panel$ln_gdp_ini, na.rm = TRUE)

panel <- panel %>%
  mutate(
    # Quadratic redistribution (5а)
    red_c     = redist - redist_mean,
    red_sq    = red_c^2,
    # GDP interaction (5б)
    gdp_c     = ln_gdp_ini - gdp_mean,
    gdp_red_c = gdp_c * red_c
  )

pdata <- pdata.frame(panel, index = c("isocode", "period_num"))

cat(sprintf("redist дундаж:    %.4f\n", redist_mean))
cat(sprintf("ln_gdp_ini дундаж: %.4f\n\n", gdp_mean))

# 2. ТУСЛАХ ФУНКЦ

print_gmm <- function(obj, label) {
  if (is.null(obj)) {
    cat(sprintf("[%s] — NULL\n\n", label))
    return(invisible(NULL))
  }
  cat(rep("=", 70), "\n", sep = "")
  cat(label, "\n")
  cat(rep("=", 70), "\n", sep = "")
  
  sm <- summary(obj, robust = TRUE)
  cf <- sm$coefficients
  
  cat(sprintf("  %-26s %9s %9s %7s\n", "Хувьсагч", "Coef", "SE", "p"))
  cat(rep("-", 55), "\n", sep = "")
  for (v in rownames(cf)) {
    p    <- cf[v, 4]
    star <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                           ifelse(p < 0.10, "*", "")))
    cat(sprintf("  %-26s %9.4f %9.4f %7.4f %s\n",
                v, cf[v, 1], cf[v, 2], p, star))
  }
  cat(rep("-", 55), "\n", sep = "")
  
  hp      <- sm$sargan$p.value
  ar2     <- tryCatch(plm::mtest(obj, order = 2, vcov = vcovHC)$p.value,
                      error = function(e) NA)
  lg      <- tryCatch(cf["lag(growth5, 1)", 1], error = function(e) NA)
  n_instr <- sm$sargan$parameter + nrow(cf)
  
  cat(sprintf("  Hansen:  p=%.4f  %s\n", hp,
              ifelse(hp > 0.25, "✓✓", ifelse(hp > 0.10, "✓",
                                             ifelse(hp > 0.05, "~", "⚠")))))
  cat(sprintf("  AR(2):   p=%.4f  %s\n",
              ifelse(is.na(ar2), 0, ar2),
              ifelse(!is.na(ar2) & ar2 > 0.10, "✓", "⚠")))
  if (!is.na(lg))
    cat(sprintf("  Bond:    lag(y)=%.4f  %s\n", lg,
                ifelse(lg > 0.053 & lg < 0.280,
                       "✓ [0.053–0.280]", "⚠ outside")))
  cat(sprintf("  N instruments: %d  |  N obs: %d\n\n",
              n_instr, length(residuals(obj))))
  invisible(sm)
}

# 3. BLOCK 5а — QUADRATIC REDISTRIBUTION

cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 5а: QUADRATIC REDISTRIBUTION\n")
cat("Зорилго: Дахин хуваарилалтын өсөлтөд үзүүлэх нөлөө\n")
cat("         тодорхой түвшнээс хойш эргэдэг эсэхийг шалгах\n")
cat(rep("=", 70), "\n\n", sep = "")

# VIF шалгалт — red_c болон red_sq multicollinearity байхгүй эсэх
panel_dm <- panel %>%
  group_by(isocode) %>%
  mutate(across(c(growth5, red_c, red_sq, gini_disp,
                  invest, ln_gdp_ini, ln_trade,
                  pop_growth, education),
                ~ . - mean(., na.rm = TRUE),
                .names = "{.col}_dm")) %>%
  ungroup() %>%
  group_by(period_num) %>%
  mutate(across(ends_with("_dm"),
                ~ . - mean(., na.rm = TRUE),
                .names = "{.col}2")) %>%
  ungroup()

lm_vif <- lm(
  growth5_dm2 ~ red_c_dm2 + red_sq_dm2 + gini_disp_dm2 +
    invest_dm2 + ln_gdp_ini_dm2 + ln_trade_dm2 +
    pop_growth_dm2 + education_dm2 - 1,
  data = panel_dm
)
cat("VIF (two-way demeaned):\n")
print(round(car::vif(lm_vif), 3))
cat("\n")

# --- Q1: Preferred суурь ---
gmm_q1 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + red_c + red_sq + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:3) +
      lag(red_c,     2:3) +
      lag(red_sq,    2:3) +
      lag(gini_disp, 2:3) +
      lag(invest,    1)   +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [Q1]:", e$message, "\n"); NULL }
)
print_gmm(gmm_q1, "Q1: Preferred + quadratic redist")

# --- Q2: Fert only суурь ---
gmm_q2 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + red_c + red_sq + gini_disp +
      invest + ln_gdp_ini + ln_trade + education + ln_fertility |
      lag(growth5,     2:3) +
      lag(red_c,       2:3) +
      lag(red_sq,      2:3) +
      lag(gini_disp,   2:3) +
      lag(invest,      1)   +
      lag(education,   1)   +
      lag(ln_fertility,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [Q2]:", e$message, "\n"); NULL }
)
print_gmm(gmm_q2, "Q2: Fert only + quadratic redist")

# --- Q3: Lag 2:4 robustness ---
gmm_q3 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + red_c + red_sq + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:4) +
      lag(red_c,     2:4) +
      lag(red_sq,    2:4) +
      lag(gini_disp, 2:4) +
      lag(invest,    1)   +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [Q3]:", e$message, "\n"); NULL }
)
print_gmm(gmm_q3, "Q3: Lag 2:4 + quadratic redist")

# 4. TURNING POINT ТООЦООЛОЛ — Delta method

cat(rep("=", 70), "\n", sep = "")
cat("TURNING POINT ТООЦООЛОЛ\n")
cat("Томъёо: redist* = -b1/(2·b2) + mean(redist)\n")
cat(rep("=", 70), "\n\n", sep = "")

calc_turning_point <- function(obj, label) {
  if (is.null(obj)) return(invisible(NULL))
  
  cf    <- summary(obj, robust = TRUE)$coefficients
  if (!all(c("red_c", "red_sq") %in% rownames(cf))) return(invisible(NULL))
  
  b1 <- cf["red_c",  1]
  b2 <- cf["red_sq", 1]
  p1 <- cf["red_c",  4]
  p2 <- cf["red_sq", 4]
  
  tp_red <- -b1 / (2 * b2) + redist_mean
  r_min  <- min(panel$redist, na.rm = TRUE)
  r_max  <- max(panel$redist, na.rm = TRUE)
  
  # Delta method CI — covariance-тай
  vcov_m <- vcovHC(obj)
  idx1   <- which(rownames(vcov_m) == "red_c")
  idx2   <- which(rownames(vcov_m) == "red_sq")
  d1     <- -1 / (2 * b2)
  d2     <- b1 / (2 * b2^2)
  se_tp  <- sqrt(d1^2 * vcov_m[idx1, idx1] +
                   d2^2 * vcov_m[idx2, idx2] +
                   2 * d1 * d2 * vcov_m[idx1, idx2])
  
  cat(sprintf("%s\n", label))
  cat(sprintf("  b1=%.4f (p=%.3f)  b2=%.4f (p=%.3f)\n", b1, p1, b2, p2))
  cat(sprintf("  Turning point: %.2f Gini оноо\n", tp_red))
  cat(sprintf("  95%% CI: [%.2f, %.2f]\n",
              tp_red - 1.96 * se_tp,
              tp_red + 1.96 * se_tp))
  cat(sprintf("  Sample range: [%.1f, %.1f]  → %s\n",
              r_min, r_max,
              ifelse(tp_red >= r_min & tp_red <= r_max,
                     "✓ Хамрах хүрээнд", "⚠ Гадна")))
  cat(sprintf("  Хэлбэр: %s\n\n",
              ifelse(b2 < 0, "Inverted-U (Laffer)", "U-shape")))
  
  return(list(tp = tp_red, se = se_tp,
              lo = tp_red - 1.96 * se_tp,
              hi = tp_red + 1.96 * se_tp))
}

tp_q1 <- calc_turning_point(gmm_q1, "Q1 Preferred")
tp_q2 <- calc_turning_point(gmm_q2, "Q2 Fert only")
tp_q3 <- calc_turning_point(gmm_q3, "Q3 Lag 2:4")

cat(sprintf("Q1 болон Q3 харьцуулалт:\n"))
cat(sprintf("  Q1: %.2f [%.2f, %.2f]\n", tp_q1$tp, tp_q1$lo, tp_q1$hi))
cat(sprintf("  Q3: %.2f [%.2f, %.2f]\n\n", tp_q3$tp, tp_q3$lo, tp_q3$hi))

# 5. ХАРЬЦУУЛАЛТЫН ХҮСНЭГТ — 5а

cat(rep("=", 70), "\n", sep = "")
cat("ХАРЬЦУУЛАЛТЫН ХҮСНЭГТ — Block 5а\n")
cat(rep("=", 70), "\n\n", sep = "")

quad_mods <- list(
  "Q1 Preferred" = gmm_q1,
  "Q2 Fert only" = gmm_q2,
  "Q3 Lag 2:4"   = gmm_q3
)

key_vars <- c("lag(growth5, 1)", "red_c", "red_sq",
              "gini_disp", "invest", "ln_gdp_ini",
              "education", "ln_fertility")

var_labels <- c(
  "lag(growth5, 1)" = "lag(Growth)",
  "red_c"           = "Redist (centered)",
  "red_sq"          = "Redist²",
  "gini_disp"       = "Net Gini",
  "invest"          = "Investment",
  "ln_gdp_ini"      = "ln Initial GDP",
  "education"       = "Education",
  "ln_fertility"    = "ln Fertility"
)

W <- 16; LW <- 22

cat(sprintf("%-*s", LW, ""))
for (nm in names(quad_mods)) cat(sprintf("%*s", W, nm))
cat("\n")
cat(rep("-", LW + W * length(quad_mods)), "\n", sep = "")

for (v in key_vars) {
  lbl <- ifelse(v %in% names(var_labels), var_labels[v], v)
  
  cat(sprintf("%-*s", LW, lbl))
  for (nm in names(quad_mods)) {
    obj <- quad_mods[[nm]]
    if (is.null(obj)) { cat(sprintf("%*s", W, "—")); next }
    cf <- tryCatch(summary(obj, robust = TRUE)$coefficients,
                   error = function(e) NULL)
    if (is.null(cf) || !v %in% rownames(cf)) {
      cat(sprintf("%*s", W, "—")); next
    }
    p    <- cf[v, 4]
    star <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                           ifelse(p < 0.10, "*", "")))
    cat(sprintf("%*s", W, sprintf("%.3f%s", cf[v, 1], star)))
  }
  cat("\n")
  
  cat(sprintf("%-*s", LW, ""))
  for (nm in names(quad_mods)) {
    obj <- quad_mods[[nm]]
    if (is.null(obj)) { cat(sprintf("%*s", W, "")); next }
    cf <- tryCatch(summary(obj, robust = TRUE)$coefficients,
                   error = function(e) NULL)
    if (is.null(cf) || !v %in% rownames(cf)) {
      cat(sprintf("%*s", W, "")); next
    }
    cat(sprintf("%*s", W, sprintf("(%.3f)", cf[v, 2])))
  }
  cat("\n")
}

cat(rep("-", LW + W * length(quad_mods)), "\n", sep = "")

diag_fns <- list(
  "N obs"         = function(o) sprintf("%d", length(residuals(o))),
  "N instruments" = function(o) {
    sm <- summary(o, robust = TRUE)
    sprintf("%d", sm$sargan$parameter + nrow(sm$coefficients))
  },
  "AR(2) p"       = function(o)
    sprintf("%.3f", plm::mtest(o, order = 2, vcov = vcovHC)$p.value),
  "Hansen p"      = function(o)
    sprintf("%.3f", summary(o, robust = TRUE)$sargan$p.value),
  "Bond bracket"  = function(o) {
    lg <- summary(o, robust = TRUE)$coefficients["lag(growth5, 1)", 1]
    ifelse(lg > 0.053 & lg < 0.280, "✓", "⚠")
  },
  "Turning point" = function(o) {
    cf <- summary(o, robust = TRUE)$coefficients
    if (!all(c("red_c", "red_sq") %in% rownames(cf))) return("—")
    sprintf("%.2f", -cf["red_c", 1] / (2 * cf["red_sq", 1]) + redist_mean)
  }
)

for (label in names(diag_fns)) {
  cat(sprintf("%-*s", LW, label))
  for (nm in names(quad_mods)) {
    val <- tryCatch(diag_fns[[label]](quad_mods[[nm]]),
                    error = function(e) "—")
    cat(sprintf("%*s", W, val))
  }
  cat("\n")
}
cat(rep("=", LW + W * length(quad_mods)), "\n\n", sep = "")

# 6. BLOCK 5б — GDP × REDISTRIBUTION INTERACTION

cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 5б: GDP × REDISTRIBUTION INTERACTION\n")
cat("Арга: Mean-centered (Lokshin & Sajaia 2011)\n")
cat(sprintf("gdp_mean=%.4f  redist_mean=%.4f\n", gdp_mean, redist_mean))
cat(rep("=", 70), "\n\n", sep = "")

# --- A2-Q1: Preferred суурь ---
a2_q1 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + red_c + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education +
      gdp_red_c |
      lag(growth5,   2:3) +
      lag(red_c,     2:3) +
      lag(gini_disp, 2:3) +
      lag(gdp_red_c, 2:3) +
      lag(invest,    1)   +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [A2-Q1]:", e$message, "\n"); NULL }
)
print_gmm(a2_q1, "A2-Q1: GDP×Redist interaction — Preferred")

# --- A2-Q3: Lag 2:4 robustness ---
a2_q3 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + red_c + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education +
      gdp_red_c |
      lag(growth5,   2:4) +
      lag(red_c,     2:4) +
      lag(gini_disp, 2:4) +
      lag(gdp_red_c, 2:4) +
      lag(invest,    1)   +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [A2-Q3]:", e$message, "\n"); NULL }
)
print_gmm(a2_q3, "A2-Q3: GDP×Redist interaction — Lag 2:4")

# Marginal effect at different GDP levels
print_me <- function(obj, label) {
  if (is.null(obj)) return(invisible(NULL))
  cf <- summary(obj, robust = TRUE)$coefficients
  if (!all(c("red_c", "gdp_red_c") %in% rownames(cf))) return(invisible(NULL))
  
  b1 <- cf["red_c",     1]; p1 <- cf["red_c",     4]
  b2 <- cf["gdp_red_c", 1]; p2 <- cf["gdp_red_c", 4]
  
  cat(sprintf("%s\n", label))
  cat(sprintf("  red_c:     %.4f (p=%.3f)\n", b1, p1))
  cat(sprintf("  gdp_red_c: %.4f (p=%.3f)\n", b2, p2))
  cat(sprintf("  ME at mean GDP (gdp_c=0): %.4f\n\n", b1))
  
  cat("  GDP түвшнээр marginal effect:\n")
  for (pct in c(0.10, 0.25, 0.50, 0.75, 0.90)) {
    gdp_c_val <- quantile(panel$gdp_c, pct, na.rm = TRUE)
    me <- b1 + b2 * gdp_c_val
    cat(sprintf("    p%02.0f  GDP≈$%6.0f: ME = %7.4f\n",
                pct * 100, exp(gdp_c_val + gdp_mean), me))
  }
  cat("\n")
}

print_me(a2_q1, "A2-Q1 Preferred")
print_me(a2_q3, "A2-Q3 Lag 2:4")

# 7. ДҮГНЭЛТИЙН ГРАФИК — Turning point

country_avg <- panel %>%
  group_by(isocode) %>%
  summarise(
    redist  = mean(redist,  na.rm = TRUE),
    growth5 = mean(growth5, na.rm = TRUE),
    oecd    = first(as.character(oecd)),
    .groups = "drop"
  ) %>%
  filter(!is.na(redist), !is.na(growth5)) %>%
  mutate(group = ifelse(oecd == "OECD", "OECD", "Non-OECD"))

p <- ggplot(country_avg, aes(redist, growth5)) +
  annotate("rect",
           xmin = tp_q1$lo, xmax = tp_q1$hi,
           ymin = -Inf,     ymax = Inf,
           fill = "#D32F2F", alpha = 0.05) +
  geom_point(aes(color = group, shape = group),
             size = 2.2, alpha = 0.75) +
  geom_smooth(method = "loess", formula = y ~ x, span = 0.82,
              se = TRUE, color = "#333333", fill = "#CCCCCC",
              linewidth = 0.9, alpha = 0.18, show.legend = FALSE) +
  geom_hline(yintercept = 0, linetype = "dotted",
             color = "gray60", linewidth = 0.5) +
  geom_vline(xintercept = tp_q1$tp, color = "#D32F2F",
             linetype = "dashed", linewidth = 0.8) +
  annotate("text",
           x = tp_q1$tp - 0.4,
           y = max(country_avg$growth5, na.rm = TRUE) * 0.95,
           hjust = 1, size = 3.0, fontface = "bold", color = "#D32F2F",
           label = sprintf("%.1f Gini pt\n[%.1f, %.1f]",
                           tp_q1$tp, tp_q1$lo, tp_q1$hi),
           lineheight = 1.2) +
  scale_color_manual(
    values = c("OECD" = "#1565C0", "Non-OECD" = "#90A4AE")
  ) +
  scale_shape_manual(
    values = c("OECD" = 17, "Non-OECD" = 16)
  ) +
  scale_x_continuous(breaks = seq(0, 25, 5), expand = c(0.02, 0)) +
  scale_y_continuous(breaks = seq(-8, 8, 2)) +
  labs(
    subtitle = sprintf("Эргэлтийн цэг: %.1f Gini оноо  (95%% CI: %.1f–%.1f)",
                       tp_q1$tp, tp_q1$lo, tp_q1$hi),
    x       = "Дахин хуваарилалт (Gini оноо, улсын дундаж)",
    y       = "5 жилийн дундаж өсөлт (%)",
    caption = "Улс тус бүрийн 1980–2019 дундаж (n=169). Хар шугам = loess."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.subtitle    = element_text(size = 9, color = "gray35"),
    plot.caption     = element_text(size = 7.5, color = "gray50", hjust = 0),
    axis.title       = element_text(size = 9.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray93", linewidth = 0.4),
    legend.position  = "right",
    legend.title     = element_blank()
  )

print(p)
