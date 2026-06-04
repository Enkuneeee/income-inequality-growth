# ============================================================
# SYSTEM GMM ҮНЭЛГЭЭ

library(plm)
library(dplyr)
library(lmtest)
library(sandwich)

# 1. GMM үр дүн хэвлэх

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
  
  cat(sprintf("  Hansen:  Chi²=%.3f  df=%d  p=%.4f  %s\n",
              sm$sargan$statistic, sm$sargan$parameter, hp,
              ifelse(hp > 0.25, "✓✓", ifelse(hp > 0.10, "✓",
                                             ifelse(hp > 0.05, "~", "⚠")))))
  cat(sprintf("  AR(2):   p=%.4f  %s\n",
              ifelse(is.na(ar2), 0, ar2),
              ifelse(!is.na(ar2) & ar2 > 0.10, "✓", "⚠")))
  if (!is.na(lg))
    cat(sprintf("  Bond:    lag(y)=%.4f  %s\n", lg,
                ifelse(lg > 0.053 & lg < 0.280,
                       "✓ [0.053–0.280]", "⚠ outside")))
  cat(sprintf("  N instruments: %d\n", n_instr))
  cat(sprintf("  N obs: %d\n\n", length(residuals(obj))))
  invisible(sm)
}

# 2. INSTRUMENT SET ДӨХӨЛТ

cat(rep("=", 70), "\n", sep = "")
cat("2. INSTRUMENT SET ДӨХӨЛТ — lag depth тохируулах\n")
cat(rep("=", 70), "\n\n", sep = "")

# Алхам 1: growth5 lag-г 2:4 → 2:3 болгох
gmm_try1 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:3) +
      lag(gini_disp, 1:4) +
      lag(redist,    1:4) +
      lag(invest,    1:4) +
      lag(pop_growth,1:4) +
      lag(education, 1:4) +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [try1]:", e$message, "\n"); NULL }
)
print_gmm(gmm_try1, "Алхам 1: growth5 lag 2:3, бусад 1:4")

# Алхам 2: эндоген хувьсагчдын lag 1:4 → 1:3 болгох
gmm_try2 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:3) +
      lag(gini_disp, 1:3) +
      lag(redist,    1:3) +
      lag(invest,    1:3) +
      lag(pop_growth,1:3) +
      lag(education, 1:3) +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [try2]:", e$message, "\n"); NULL }
)
print_gmm(gmm_try2, "Алхам 2: эндоген lag 1:3")

# Алхам 3: эндоген lag 2:3, predetermined lag 1:2
gmm_try3 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:3) +
      lag(gini_disp, 2:3) +
      lag(redist,    2:3) +
      lag(invest,    1:2) +
      lag(pop_growth,1:2) +
      lag(education, 1:2) +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [try3]:", e$message, "\n"); NULL }
)
print_gmm(gmm_try3, "Алхам 3: эндоген 2:3, predetermined 1:2")

# Алхам 4: predetermined lag-г 1 л үлдээх → PREFERRED
gmm_preferred <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:3) +
      lag(redist,    2:3) +
      lag(gini_disp, 2:3) +
      lag(invest,    1)   +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [preferred]:", e$message, "\n"); NULL }
)
print_gmm(gmm_preferred, "Алхам 4 — PREFERRED: BO baseline (1980–2019)")

# 3. ROBUSTNESS ЗАГВАРУУД

cat(rep("=", 70), "\n", sep = "")
cat("3. ROBUSTNESS ШАЛГАЛТ\n")
cat(rep("=", 70), "\n\n", sep = "")

# Robustness 1: + aging_ratio (Bloom et al. 2010)
gmm_r2 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth +
      education + aging_ratio |
      lag(growth5,    2:3) +
      lag(redist,     2:3) +
      lag(gini_disp,  2:3) +
      lag(invest,     1)   +
      lag(education,  1)   +
      lag(pop_growth, 1)   +
      lag(aging_ratio,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [r2]:", e$message, "\n"); NULL }
)
print_gmm(gmm_r2, "Robustness 1: + aging_ratio (Bloom et al. 2010)")

# Robustness 2: pop_growth → ln_fertility (de la Croix & Doepke 2003)
gmm_r3 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      invest + ln_gdp_ini + ln_trade +
      education + ln_fertility |
      lag(growth5,     2:3) +
      lag(redist,      2:3) +
      lag(gini_disp,   2:3) +
      lag(invest,      1)   +
      lag(education,   1)   +
      lag(ln_fertility,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [r3]:", e$message, "\n"); NULL }
)
print_gmm(gmm_r3, "Robustness 2: ln_fertility (de la Croix & Doepke 2003)")

# Robustness 3: lag(2:4) — instrument depth мэдрэмж (Roodman 2009)
gmm_r4 <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      invest + ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:4) +
      lag(redist,    2:4) +
      lag(gini_disp, 2:4) +
      lag(invest,    1)   +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [r4]:", e$message, "\n"); NULL }
)
print_gmm(gmm_r4, "Robustness 3: lag(2:4) instrument sensitivity")

# 4. ХАРЬЦУУЛСАН ХҮСНЭГТ

cat(rep("=", 85), "\n", sep = "")
cat("4. ХАРЬЦУУЛАЛТЫН ХҮСНЭГТ — Preferred + Robustness\n")
cat(rep("=", 85), "\n\n", sep = "")

all_mods <- list(
  "(1) Preferred" = gmm_preferred,
  "(2) +Aging"    = gmm_r2,
  "(3) Fert only" = gmm_r3,
  "(4) Lag 2:4"   = gmm_r4
)

key_vars <- c(
  "lag(growth5, 1)", "redist", "gini_disp",
  "invest", "ln_gdp_ini", "ln_trade",
  "pop_growth", "education", "ln_fertility", "aging_ratio"
)

var_labels <- c(
  "lag(growth5, 1)" = "lag(Growth)",
  "redist"          = "Redistribution",
  "gini_disp"       = "Net Gini",
  "invest"          = "Investment",
  "ln_gdp_ini"      = "ln Initial GDP",
  "ln_trade"        = "ln Trade",
  "pop_growth"      = "Pop. growth",
  "education"       = "Education",
  "ln_fertility"    = "ln Fertility",
  "aging_ratio"     = "Aging ratio"
)

# Хүснэгтийн толгой
cat(sprintf("%-22s", ""))
for (nm in names(all_mods)) cat(sprintf("%16s", nm))
cat("\n")
cat(rep("-", 22 + 16 * length(all_mods)), "\n", sep = "")

# Коэффициент болон SE мөрүүд
for (v in key_vars) {
  lbl <- ifelse(v %in% names(var_labels), var_labels[v], v)
  
  cat(sprintf("%-22s", lbl))
  for (nm in names(all_mods)) {
    obj <- all_mods[[nm]]
    if (is.null(obj)) { cat(sprintf("%16s", "—")); next }
    cf <- tryCatch(summary(obj, robust = TRUE)$coefficients,
                   error = function(e) NULL)
    if (is.null(cf) || !v %in% rownames(cf)) {
      cat(sprintf("%16s", "—")); next
    }
    p    <- cf[v, 4]
    star <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                           ifelse(p < 0.10, "*", "")))
    cat(sprintf("%16s", sprintf("%.3f%s", cf[v, 1], star)))
  }
  cat("\n")
  
  cat(sprintf("%-22s", ""))
  for (nm in names(all_mods)) {
    obj <- all_mods[[nm]]
    if (is.null(obj)) { cat(sprintf("%16s", "")); next }
    cf <- tryCatch(summary(obj, robust = TRUE)$coefficients,
                   error = function(e) NULL)
    if (is.null(cf) || !v %in% rownames(cf)) {
      cat(sprintf("%16s", "")); next
    }
    cat(sprintf("%16s", sprintf("(%.3f)", cf[v, 2])))
  }
  cat("\n")
}

cat(rep("-", 22 + 16 * length(all_mods)), "\n", sep = "")

# Диагностик мөрүүд
diag_fns <- list(
  "N obs" = function(o)
    sprintf("%d", length(residuals(o))),
  "N instruments" = function(o) {
    sm <- summary(o, robust = TRUE)
    sprintf("%d", sm$sargan$parameter + nrow(sm$coefficients))
  },
  "AR(1) p" = function(o)
    sprintf("%.3f", plm::mtest(o, order = 1, vcov = vcovHC)$p.value),
  "AR(2) p" = function(o)
    sprintf("%.3f", plm::mtest(o, order = 2, vcov = vcovHC)$p.value),
  "Hansen p" = function(o)
    sprintf("%.3f", summary(o, robust = TRUE)$sargan$p.value),
  "Bond bracket" = function(o) {
    lg <- summary(o, robust = TRUE)$coefficients["lag(growth5, 1)", 1]
    ifelse(lg > 0.053 & lg < 0.280, "✓", "⚠")
  }
)

for (label in names(diag_fns)) {
  cat(sprintf("%-22s", label))
  for (nm in names(all_mods)) {
    val <- tryCatch(diag_fns[[label]](all_mods[[nm]]),
                    error = function(e) "—")
    cat(sprintf("%16s", val))
  }
  cat("\n")
}

cat(rep("=", 22 + 16 * length(all_mods)), "\n\n", sep = "")


# 5. BOND BRACKET ШАЛГАЛТ

cat(rep("=", 60), "\n", sep = "")
cat("5. BOND BRACKET ШАЛГАЛТ\n")
cat("   sGMM lag(y) нь [FE, OLS] завсарт байх ёстой\n")
cat(rep("=", 60), "\n\n", sep = "")

cat(sprintf("%-22s %10s %10s\n", "Загвар", "lag(y)", "Статус"))
cat(rep("-", 44), "\n", sep = "")

for (nm in names(all_mods)) {
  obj <- all_mods[[nm]]
  if (is.null(obj)) next
  cf <- tryCatch(summary(obj, robust = TRUE)$coefficients,
                 error = function(e) NULL)
  if (is.null(cf) || !"lag(growth5, 1)" %in% rownames(cf)) next
  lg <- cf["lag(growth5, 1)", 1]
  cat(sprintf("%-22s %10.4f %10s\n", nm, lg,
              ifelse(lg > 0.053 & lg < 0.280, "✓ OK", "⚠ Outside")))
}

cat("\n")

# 6. PREFERRED ЗАГВАРЫН ДЭЛГЭРЭНГҮЙ ДҮГНЭЛТ

cat(rep("=", 70), "\n", sep = "")
cat("6. PREFERRED ЗАГВАРЫН ДЭЛГЭРЭНГҮЙ ДҮГНЭЛТ\n")
cat(rep("=", 70), "\n\n", sep = "")

if (!is.null(gmm_preferred)) {
  sm  <- summary(gmm_preferred, robust = TRUE)
  cf  <- sm$coefficients
  hp  <- sm$sargan$p.value
  ar2 <- tryCatch(plm::mtest(gmm_preferred, order = 2,
                             vcov = vcovHC)$p.value,
                  error = function(e) NA)
  lg  <- cf["lag(growth5, 1)", 1]
  
  cat("Загвар:  Berg-Ostry (2018), өргөтгөсөн 1980–2019\n")
  cat("Тодорхойлолт: 2-step sGMM | Two-way FE | collapse=TRUE | lag(2:3)\n\n")
  
  cat("── Коэффициент ────────────────────────────────────────\n")
  for (v in c("lag(growth5, 1)", "redist", "gini_disp",
              "invest", "education", "ln_gdp_ini",
              "ln_trade", "pop_growth")) {
    if (!v %in% rownames(cf)) next
    p    <- cf[v, 4]
    star <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                           ifelse(p < 0.10, "*", "")))
    cat(sprintf("  %-22s %7.4f%-3s  SE=%.4f  p=%.4f\n",
                v, cf[v, 1], star, cf[v, 2], p))
  }
  
  cat("\n── Диагностик ─────────────────────────────────────────\n")
  cat(sprintf("  Hansen:  p=%.4f  %s\n", hp,
              ifelse(hp > 0.10, "✓ Instrument хүчинтэй", "⚠")))
  cat(sprintf("  AR(2):   p=%.4f  %s\n",
              ifelse(is.na(ar2), 0, ar2),
              ifelse(!is.na(ar2) & ar2 > 0.10,
                     "✓ Цуваа корреляц байхгүй", "⚠")))
  cat(sprintf("  Bond:    lag(y)=%.4f  %s\n", lg,
              ifelse(lg > 0.053 & lg < 0.280, "✓ [0.053–0.280]", "⚠")))
  cat(sprintf("  N obs:   %d\n", length(residuals(gmm_preferred))))
  
  cat("\n── Эдийн засгийн тайлбар ──────────────────────────────\n")
  r_p <- cf["redist", 4]
  cat(sprintf("  Redistribution: %.4f  %s\n", cf["redist", 1],
              ifelse(r_p < 0.05,
                     "→ өсөлтөд эерэг (BO full sample: insig.)",
                     "→ ач холбогдолгүй (BO 2018-тай нийцнэ)")))
  cat(sprintf("  Net Gini:       %.4f  → тэгш бус байдал өсөлтийг бууруулна\n",
              cf["gini_disp", 1]))
}

cat("\n")
cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 4 COMPLETE\n")
cat("Дараагийн алхам: Block 5 — Threshold & Interaction analysis\n")
cat(rep("=", 70), "\n\n", sep = "")