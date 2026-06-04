
# OLS, FE, RE ҮНЭЛГЭЭ

library(plm)
library(dplyr)
library(lmtest)
library(sandwich)
library(car)
library(readxl)
library(AER)

# 1. ӨГӨГДӨЛ ОРУУЛАХ

panel <- readxl::read_excel(
  "C:/Users/User/Downloads/panel_full_v5.xlsx",
  sheet = "Бүх өгөгдөл"
) %>%
  mutate(
    oecd         = factor(oecd, levels = c("Non-OECD", "OECD")),
    income_group = factor(income_group, levels = c("Ядуу", "Дунд", "Баян")),
    period_num   = case_when(
      period == "1975-1979" ~ 1L,
      period == "1980-1984" ~ 2L,
      period == "1985-1989" ~ 3L,
      period == "1990-1994" ~ 4L,
      period == "1995-1999" ~ 5L,
      period == "2000-2004" ~ 6L,
      period == "2005-2009" ~ 7L,
      period == "2010-2014" ~ 8L,
      period == "2015-2019" ~ 9L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(period != "1975-1979") %>%
  mutate(period_num = as.integer(period_num))

panel <- panel %>%
  mutate(
    gini_mkt_c   = gini_mkt  - mean(gini_mkt,  na.rm = TRUE),
    democracy_c  = democracy  - mean(democracy,  na.rm = TRUE),
    mkt_x_demo_c = gini_mkt_c * democracy_c
  )

# Lag хувьсагч үүсгэх
panel <- panel %>%
  arrange(isocode, period_num) %>%
  group_by(isocode) %>%
  mutate(
    lag_growth5   = dplyr::lag(growth5,   1),
    lag_redist    = dplyr::lag(redist,    1),
    lag_gini_disp = dplyr::lag(gini_disp, 1),
    lag_invest    = dplyr::lag(invest,    1),
    lag_pop       = dplyr::lag(pop_growth, 1),
    lag_edu       = dplyr::lag(education,  1)
  ) %>%
  ungroup()

# Panel data frame үүсгэх
pdata <- plm::pdata.frame(panel, index = c("isocode", "period_num"))

cat("Өгөгдөл ачаалагдлаа:", nrow(panel), "ажиглалт,",
    n_distinct(panel$isocode), "улс\n\n")

# 2. ТЭГШИТГЭЛИЙН ТОМЪЁО

# Eq1: Өсөлтийн тэгшитгэл (Berg-Ostry суурь)
f_eq1 <- growth5 ~ redist + invest + ln_gdp_ini + ln_trade +
  pop_growth + inflation + education + aging_ratio + ln_fertility

# Eq2: Хөрөнгө оруулалтын тэгшитгэл (суваг шинжилгээ)
f_eq2 <- invest ~ redist + ln_gdp_ini + ln_trade +
  inflation + aging_ratio

# Eq3: Дахин хуваарилалтын тэгшитгэл (Meltzer-Richard)
f_eq3 <- redist ~ gini_mkt_c + democracy_c + mkt_x_demo_c +
  ln_gdp_ini + aging_ratio + pop_growth

# 3. ДИАГНОСТИК ТЕСТҮҮД

cat(rep("=", 65), "\n", sep = "")
cat("3.1  MULTICOLLINEARITY — VIF тест\n")
cat("VIF > 10: хүнд, VIF 5–10: анхааруулга\n")
cat(rep("=", 65), "\n\n", sep = "")

run_vif <- function(formula, label) {
  cat(sprintf("[%s]\n", label))
  m <- lm(formula, data = panel)
  v <- car::vif(m)
  cat(sprintf("  %-20s %6s  %s\n", "Хувьсагч", "VIF", "Дүгнэлт"))
  cat(rep("-", 40), "\n", sep = "")
  for (i in seq_along(v)) {
    dg <- ifelse(v[i] > 10, "⚠ Хүнд",
                 ifelse(v[i] > 5, "~ Анхааруулга", "✓"))
    cat(sprintf("  %-20s %6.3f  %s\n", names(v)[i], v[i], dg))
  }
  cat(sprintf("\n  Max VIF = %.3f → %s\n\n", max(v),
              ifelse(max(v) > 10, "⚠ Multicollinearity",
                     ifelse(max(v) > 5, "~ Дунд", "✓ Асуудалгүй"))))
  return(max(v))
}

vif1 <- run_vif(f_eq1, "Eq1 — Growth")
vif2 <- run_vif(f_eq2, "Eq2 — Investment")
vif3 <- run_vif(f_eq3, "Eq3 — Redistribution")

# ============================================================
cat(rep("=", 65), "\n", sep = "")
cat("3.2  HETEROSKEDASTICITY — Breusch-Pagan тест\n")
cat("H0: Homoskedastic | p < 0.05: Robust SE хэрэгтэй\n")
cat(rep("=", 65), "\n\n", sep = "")

run_bp <- function(formula, label) {
  cat(sprintf("[%s]\n", label))
  m   <- lm(formula, data = panel)
  bpt <- lmtest::bptest(m)
  cat(sprintf("  BP = %.3f  df = %d  p = %.4f  → %s\n\n",
              bpt$statistic, bpt$parameter, bpt$p.value,
              ifelse(bpt$p.value < 0.05,
                     "⚠ Heteroskedasticity → Robust SE",
                     "✓ Homoskedastic")))
  return(bpt$p.value)
}

bp1 <- run_bp(f_eq1, "Eq1 — Growth")
bp2 <- run_bp(f_eq2, "Eq2 — Investment")
bp3 <- run_bp(f_eq3, "Eq3 — Redistribution")

# ============================================================
cat(rep("=", 65), "\n", sep = "")
cat("3.3  CROSS-SECTIONAL DEPENDENCE — Pesaran CD тест\n")
cat("H0: Хамаарал байхгүй | p < 0.05: Улс хоорондын нөлөө бий\n")
cat(rep("=", 65), "\n\n", sep = "")

run_cd <- function(formula, label) {
  cat(sprintf("[%s]\n", label))
  fe  <- plm::plm(formula, data = pdata,
                  model = "within", effect = "individual")
  cdt <- plm::pcdtest(fe, test = "cd")
  cat(sprintf("  Pesaran CD = %.3f  p = %.4f  → %s\n\n",
              cdt$statistic, cdt$p.value,
              ifelse(cdt$p.value < 0.05,
                     "⚠ Cross-sectional dependence → Driscoll-Kraay SE",
                     "✓ Асуудалгүй")))
  return(cdt$p.value)
}

cd1 <- run_cd(f_eq1, "Eq1 — Growth")
cd2 <- run_cd(f_eq2, "Eq2 — Investment")
cd3 <- run_cd(f_eq3, "Eq3 — Redistribution")

# ============================================================
cat(rep("=", 65), "\n", sep = "")
cat("3.4  SERIAL CORRELATION — Wooldridge тест\n")
cat("H0: Цуваа корреляц байхгүй | p < 0.05: Dynamic spec шаардлагатай\n")
cat(rep("=", 65), "\n\n", sep = "")

run_sc <- function(formula, label) {
  cat(sprintf("[%s]\n", label))
  wt <- plm::pwartest(formula, data = pdata)
  cat(sprintf("  F = %.3f  p = %.4f  → %s\n\n",
              wt$statistic, wt$p.value,
              ifelse(wt$p.value < 0.05,
                     "⚠ Serial correlation → Dynamic spec",
                     "✓ Асуудалгүй")))
  return(wt$p.value)
}

sc1 <- run_sc(f_eq1, "Eq1 — Growth")
sc2 <- run_sc(f_eq2, "Eq2 — Investment")
sc3 <- run_sc(f_eq3, "Eq3 — Redistribution")

# ============================================================
cat(rep("=", 65), "\n", sep = "")
cat("3.5  ENDOGENEITY — Wu-Hausman тест\n")
cat("H0: Exogenous | p < 0.05: IV/GMM шаардлагатай\n")
cat(rep("=", 65), "\n\n", sep = "")

panel_iv <- panel %>%
  arrange(isocode, period_num) %>%
  group_by(isocode) %>%
  mutate(
    lag2_redist    = dplyr::lag(redist,    2),
    lag2_invest    = dplyr::lag(invest,    2),
    lag2_gini_disp = dplyr::lag(gini_disp, 2)
  ) %>%
  ungroup()

iv_mod <- AER::ivreg(
  growth5 ~ redist + invest + gini_disp +
    ln_gdp_ini + ln_trade + pop_growth + inflation +
    education + aging_ratio + ln_fertility |
    lag_redist + lag2_redist +
    lag_invest + lag2_invest +
    lag_gini_disp + lag2_gini_disp +
    ln_gdp_ini + ln_trade + pop_growth + inflation +
    education + aging_ratio + ln_fertility,
  data = panel_iv
)

iv_diag <- summary(iv_mod, diagnostics = TRUE)$diagnostics
cat("IV диагностик:\n")
print(round(iv_diag, 4))
cat("\n")

# 4. OLS / FE / RE ҮНЭЛГЭЭ

cat(rep("=", 65), "\n", sep = "")
cat("4.  OLS / FE / RE ҮНЭЛГЭЭ\n")
cat(rep("=", 65), "\n\n", sep = "")

# --- Eq1: Өсөлт ---
ols1   <- lm(f_eq1, data = panel)
fe1_c  <- plm::plm(f_eq1, data = pdata, model = "within", effect = "individual")
fe1_tw <- plm::plm(f_eq1, data = pdata, model = "within", effect = "twoways")
re1    <- plm::plm(f_eq1, data = pdata, model = "random")

# --- Eq2: Хөрөнгө оруулалт ---
ols2   <- lm(f_eq2, data = panel)
fe2_c  <- plm::plm(f_eq2, data = pdata, model = "within", effect = "individual")
fe2_tw <- plm::plm(f_eq2, data = pdata, model = "within", effect = "twoways")
re2    <- plm::plm(f_eq2, data = pdata, model = "random")

# --- Eq3: Дахин хуваарилалт ---
ols3   <- lm(f_eq3, data = panel)
fe3_c  <- plm::plm(f_eq3, data = pdata, model = "within", effect = "individual")
fe3_tw <- plm::plm(f_eq3, data = pdata, model = "within", effect = "twoways")
re3    <- plm::plm(f_eq3, data = pdata, model = "random")

# 5. HAUSMAN болон F-ТЕСТ

cat(rep("=", 65), "\n", sep = "")
cat("5.  HAUSMAN ТЕСТ (FE vs RE) болон F-ТЕСТ (FE vs OLS)\n")
cat(rep("=", 65), "\n\n", sep = "")

run_spec_tests <- function(fe, re, ols_m, label) {
  h  <- plm::phtest(fe, re)
  pf <- plm::pFtest(fe, ols_m)
  cat(sprintf("  %s\n", label))
  cat(sprintf("    Hausman:  Chi²=%.3f  df=%d  p=%.4f  → %s\n",
              h$statistic, h$parameter, h$p.value,
              ifelse(h$p.value < 0.05, "FE сонгоно ***", "RE сонгоно")))
  cat(sprintf("    F-test:   F=%.3f  p=%.4f  → %s\n\n",
              pf$statistic, pf$p.value,
              ifelse(pf$p.value < 0.05, "FE шаардлагатай ***", "OLS хангалттай")))
  return(list(hausman = h, ftest = pf))
}

spec1 <- run_spec_tests(fe1_c, re1, ols1, "Eq1 — Growth")
spec2 <- run_spec_tests(fe2_c, re2, ols2, "Eq2 — Investment")
spec3 <- run_spec_tests(fe3_c, re3, ols3, "Eq3 — Redistribution")

# 6. ҮР ДҮНГИЙН ХҮСНЭГТ

cat(rep("=", 100), "\n", sep = "")
cat("6.  ҮР ДҮНГИЙН ХҮСНЭГТ\n")
cat(rep("=", 100), "\n\n", sep = "")

print_results <- function(formula, dep_label,
                          ols_m, fe_c, fe_tw, re_m,
                          key_vars, var_labels) {
  
  # Robust SE тооцоолол
  ols_ct  <- coeftest(ols_m,  vcov = vcovHC(ols_m, "HC1"))
  fe_c_ct <- coeftest(fe_c,   vcov = plm::vcovHC(fe_c,
                                                 method = "arellano", type = "HC1",
                                                 cluster = "group"))
  fe_tw_ct <- coeftest(fe_tw, vcov = plm::vcovHC(fe_tw,
                                                 method = "arellano", type = "HC1",
                                                 cluster = "group"))
  re_ct   <- coeftest(re_m,   vcov = vcovHC(re_m))
  
  fmt_coef <- function(ct, v) {
    if (!v %in% rownames(ct)) return("—")
    p    <- ct[v, 4]
    star <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                           ifelse(p < 0.10, "*", "")))
    sprintf("%.4f%s", ct[v, 1], star)
  }
  
  fmt_se <- function(ct, v) {
    if (!v %in% rownames(ct)) return("")
    sprintf("(%.4f)", ct[v, 2])
  }
  
  cat(rep("=", 100), "\n", sep = "")
  cat(sprintf("Хамааран хувьсагч: %s\n", dep_label))
  cat(rep("=", 100), "\n", sep = "")
  cat(sprintf("%-26s %18s %18s %18s %18s\n",
              "Хувьсагч", "(1) OLS", "(2) FE-c", "(3) FE-tw", "(4) RE"))
  cat(rep("-", 100), "\n", sep = "")
  
  for (v in key_vars) {
    lbl <- ifelse(v %in% names(var_labels), var_labels[v], v)
    cat(sprintf("%-26s %18s %18s %18s %18s\n",
                lbl,
                fmt_coef(ols_ct, v),
                fmt_coef(fe_c_ct, v),
                fmt_coef(fe_tw_ct, v),
                fmt_coef(re_ct, v)))
    cat(sprintf("%-26s %18s %18s %18s %18s\n",
                "",
                fmt_se(ols_ct, v),
                fmt_se(fe_c_ct, v),
                fmt_se(fe_tw_ct, v),
                fmt_se(re_ct, v)))
  }
  
  cat(rep("-", 100), "\n", sep = "")
  cat(sprintf("%-26s %18.3f %18.3f %18.3f %18.3f\n", "R²",
              summary(ols_m)$r.squared,
              summary(fe_c)$r.squared[["rsq"]],
              summary(fe_tw)$r.squared[["rsq"]],
              summary(re_m)$r.squared[["rsq"]]))
  cat(sprintf("%-26s %18d %18d %18d %18d\n", "Observations",
              nobs(ols_m), nobs(fe_c), nobs(fe_tw), nobs(re_m)))
  cat(sprintf("%-26s %18s %18s %18s %18s\n",
              "Country FE",    "No",  "Yes", "Yes", "—"))
  cat(sprintf("%-26s %18s %18s %18s %18s\n",
              "Time FE",       "No",  "No",  "Yes", "—"))
  cat(sprintf("%-26s %18s %18s %18s %18s\n",
              "Clustered SE",  "No",  "Yes", "Yes", "No"))
  cat(rep("=", 100), "\n\n", sep = "")
}

# --- Eq1 хүснэгт ---
print_results(
  formula    = f_eq1,
  dep_label  = "GDP нэг хүнд ногдох өсөлт (%)",
  ols_m = ols1, fe_c = fe1_c, fe_tw = fe1_tw, re_m = re1,
  key_vars = c("redist", "invest", "ln_gdp_ini", "ln_trade",
               "pop_growth", "inflation", "education",
               "aging_ratio", "ln_fertility"),
  var_labels = c(
    redist       = "Дахин хуваарилалт",
    invest       = "Хөрөнгө оруулалт",
    ln_gdp_ini   = "Эхний ДНБ",
    ln_trade     = "Худалдаа",
    pop_growth   = "Хүн амын өсөлт",
    inflation    = "Инфляц",
    education    = "Боловсрол",
    aging_ratio  = "Насжилт",
    ln_fertility = "Төрөлт"
  )
)

# --- Eq2 хүснэгт ---
print_results(
  formula    = f_eq2,
  dep_label  = "Нийт хөрөнгө оруулалт (% GDP)",
  ols_m = ols2, fe_c = fe2_c, fe_tw = fe2_tw, re_m = re2,
  key_vars = c("redist", "ln_gdp_ini", "ln_trade",
               "inflation", "aging_ratio"),
  var_labels = c(
    redist      = "Дахин хуваарилалт",
    ln_gdp_ini  = "Эхний ДНБ",
    ln_trade    = "Худалдаа",
    inflation   = "Инфляц",
    aging_ratio = "Насжилт"
  )
)

# --- Eq3 хүснэгт ---
print_results(
  formula    = f_eq3,
  dep_label  = "Дахин хуваарилалт — R = M − N (Gini point)",
  ols_m = ols3, fe_c = fe3_c, fe_tw = fe3_tw, re_m = re3,
  key_vars = c("gini_mkt_c", "democracy_c", "mkt_x_demo_c",
               "ln_gdp_ini", "aging_ratio", "pop_growth"),
  var_labels = c(
    gini_mkt_c   = "Market Gini (centered)",
    democracy_c  = "Democracy (centered)",
    mkt_x_demo_c = "M × Democracy",
    ln_gdp_ini   = "Эхний ДНБ",
    aging_ratio  = "Насжилт",
    pop_growth   = "Хүн амын өсөлт"
  )
)

# 7. НИЙТ ДИАГНОСТИК ДҮГНЭЛТ

cat(rep("=", 75), "\n", sep = "")
cat("7.  НИЙТ ДИАГНОСТИК ДҮГНЭЛТ\n")
cat(rep("=", 75), "\n\n", sep = "")

cat(sprintf("%-28s %-15s %-15s %-15s\n",
            "Тест", "Eq1 Growth", "Eq2 Invest", "Eq3 Redist"))
cat(rep("-", 75), "\n", sep = "")

status <- function(p, threshold = 0.05) {
  ifelse(p < threshold, "⚠ Бий", "✓ ОК")
}

cat(sprintf("%-28s %-15s %-15s %-15s\n", "Multicollinearity (VIF)",
            ifelse(vif1 > 5, "~ Дунд", "✓ ОК"),
            ifelse(vif2 > 5, "~ Дунд", "✓ ОК"),
            ifelse(vif3 > 5, "~ Дунд", "✓ ОК")))
cat(sprintf("%-28s %-15s %-15s %-15s\n", "Heteroskedasticity",
            status(bp1), status(bp2), status(bp3)))
cat(sprintf("%-28s %-15s %-15s %-15s\n", "Cross-sect. Dependence",
            status(cd1), status(cd2), status(cd3)))
cat(sprintf("%-28s %-15s %-15s %-15s\n", "Serial Correlation",
            status(sc1), status(sc2), status(sc3)))
cat(sprintf("%-28s %-15s %-15s %-15s\n", "Hausman (FE vs RE)",
            ifelse(spec1$hausman$p.value < 0.05, "FE ***", "RE"),
            ifelse(spec2$hausman$p.value < 0.05, "FE ***", "RE"),
            ifelse(spec3$hausman$p.value < 0.05, "FE ***", "RE")))
cat(rep("-", 75), "\n\n", sep = "")
cat("Дараагийн алхам: Block 4 — System GMM (Arellano-Bond)\n\n")

# 6. MULTI-MODEL EVIEWS-STYLE TABLE

cat(rep("=", 120), "\n", sep = "")
cat("6.  REGRESSION RESULTS\n")
cat(rep("=", 120), "\n\n", sep = "")

print_eviews_multi <- function(dep_label, ols_m, fe_c, fe_tw, re_m, key_vars) {
  
  get_ct <- function(model, type = "ols") {
    if (type == "ols") {
      lmtest::coeftest(model, vcov = sandwich::vcovHC(model, type = "HC1"))
    } else if (type == "re") {
      lmtest::coeftest(model, vcov = plm::vcovHC(model, type = "HC1"))
    } else {
      lmtest::coeftest(
        model,
        vcov = plm::vcovHC(
          model,
          method = "arellano",
          type = "HC1",
          cluster = "group"
        )
      )
    }
  }
  
  ols_ct   <- get_ct(ols_m, "ols")
  fe_c_ct  <- get_ct(fe_c, "fe")
  fe_tw_ct <- get_ct(fe_tw, "fe")
  re_ct    <- get_ct(re_m, "re")
  
  models <- list(ols_m, fe_c, fe_tw, re_m)
  cts    <- list(ols_ct, fe_c_ct, fe_tw_ct, re_ct)
  names  <- c("OLS", "FE-C", "FE-TW", "RE")
  
  get_val <- function(ct, v, col) {
    if (!v %in% rownames(ct)) return("")
    sprintf("%.4f", ct[v, col])
  }
  
  get_r2 <- function(m) {
    tryCatch({
      if (inherits(m, "lm")) summary(m)$r.squared
      else summary(m)$r.squared[["rsq"]]
    }, error = function(e) NA)
  }
  
  get_adj_r2 <- function(m) {
    tryCatch({
      if (inherits(m, "lm")) summary(m)$adj.r.squared
      else summary(m)$r.squared[["adjrsq"]]
    }, error = function(e) NA)
  }
  
  get_sigma <- function(m) {
    tryCatch({
      if (inherits(m, "lm")) {
        summary(m)$sigma
      } else {
        sqrt(sum(residuals(m)^2, na.rm = TRUE) / df.residual(m))
      }
    }, error = function(e) NA)
  }
  
  get_f <- function(m) {
    tryCatch({
      if (inherits(m, "lm")) {
        f <- summary(m)$fstatistic
        c(as.numeric(f[1]), pf(f[1], f[2], f[3], lower.tail = FALSE))
      } else {
        f <- summary(m)$fstatistic
        c(as.numeric(f$statistic), as.numeric(f$p.value))
      }
    }, error = function(e) c(NA, NA))
  }
  
  fmt_num <- function(x, d = 4) {
    ifelse(is.na(x), "", sprintf(paste0("%.", d, "f"), x))
  }
  
  cat("Dependent Variable: ", dep_label, "\n", sep = "")
  cat("Method: Panel Least Squares / Fixed Effects / Random Effects\n")
  cat("Included observations: ", nobs(ols_m), "\n", sep = "")
  cat(rep("=", 120), "\n", sep = "")
  
  cat(sprintf(
    "%-16s %-12s %12s %12s %12s %12s\n",
    "Variable", "Statistic", "OLS", "FE-C", "FE-TW", "RE"
  ))
  
  cat(rep("-", 120), "\n", sep = "")
  
  for (v in key_vars) {
    cat(sprintf(
      "%-16s %-12s %12s %12s %12s %12s\n",
      v, "Coefficient",
      get_val(ols_ct, v, 1),
      get_val(fe_c_ct, v, 1),
      get_val(fe_tw_ct, v, 1),
      get_val(re_ct, v, 1)
    ))
    
    cat(sprintf(
      "%-16s %-12s %12s %12s %12s %12s\n",
      "", "Std. Error",
      get_val(ols_ct, v, 2),
      get_val(fe_c_ct, v, 2),
      get_val(fe_tw_ct, v, 2),
      get_val(re_ct, v, 2)
    ))
    
    cat(sprintf(
      "%-16s %-12s %12s %12s %12s %12s\n",
      "", "t-Statistic",
      get_val(ols_ct, v, 3),
      get_val(fe_c_ct, v, 3),
      get_val(fe_tw_ct, v, 3),
      get_val(re_ct, v, 3)
    ))
    
    cat(sprintf(
      "%-16s %-12s %12s %12s %12s %12s\n",
      "", "Prob.",
      get_val(ols_ct, v, 4),
      get_val(fe_c_ct, v, 4),
      get_val(fe_tw_ct, v, 4),
      get_val(re_ct, v, 4)
    ))
    
    cat(rep("-", 120), "\n", sep = "")
  }
  
  fvals <- lapply(models, get_f)
  
  cat(sprintf(
    "%-28s %12s %12s %12s %12s\n",
    "R-squared",
    fmt_num(get_r2(ols_m)),
    fmt_num(get_r2(fe_c)),
    fmt_num(get_r2(fe_tw)),
    fmt_num(get_r2(re_m))
  ))
  
  cat(sprintf(
    "%-28s %12s %12s %12s %12s\n",
    "Adjusted R-squared",
    fmt_num(get_adj_r2(ols_m)),
    fmt_num(get_adj_r2(fe_c)),
    fmt_num(get_adj_r2(fe_tw)),
    fmt_num(get_adj_r2(re_m))
  ))
  
  cat(sprintf(
    "%-28s %12s %12s %12s %12s\n",
    "S.E. of regression",
    fmt_num(get_sigma(ols_m)),
    fmt_num(get_sigma(fe_c)),
    fmt_num(get_sigma(fe_tw)),
    fmt_num(get_sigma(re_m))
  ))
  
  cat(sprintf(
    "%-28s %12d %12d %12d %12d\n",
    "Included observations",
    nobs(ols_m),
    nobs(fe_c),
    nobs(fe_tw),
    nobs(re_m)
  ))
  
  cat(sprintf(
    "%-28s %12s %12s %12s %12s\n",
    "F-statistic",
    fmt_num(fvals[[1]][1]),
    fmt_num(fvals[[2]][1]),
    fmt_num(fvals[[3]][1]),
    fmt_num(fvals[[4]][1])
  ))
  
  cat(sprintf(
    "%-28s %12s %12s %12s %12s\n",
    "Prob(F-statistic)",
    fmt_num(fvals[[1]][2]),
    fmt_num(fvals[[2]][2]),
    fmt_num(fvals[[3]][2]),
    fmt_num(fvals[[4]][2])
  ))
  
  cat(rep("=", 120), "\n\n", sep = "")
}

# Eq1
print_eviews_multi(
  dep_label = "growth",
  ols_m = ols1,
  fe_c = fe1_c,
  fe_tw = fe1_tw,
  re_m = re1,
  key_vars = c(
    "redist", "invest", "ln_gdp_ini", "ln_trade",
    "pop_growth", "inflation", "education",
    "aging_ratio", "ln_fertility"
  )
)

# Eq2
print_eviews_multi(
  dep_label = "invest",
  ols_m = ols2,
  fe_c = fe2_c,
  fe_tw = fe2_tw,
  re_m = re2,
  key_vars = c(
    "redist", "ln_gdp_ini", "ln_trade",
    "inflation", "aging_ratio"
  )
)

# Eq3
print_eviews_multi(
  dep_label = "redist",
  ols_m = ols3,
  fe_c = fe3_c,
  fe_tw = fe3_tw,
  re_m = re3,
  key_vars = c(
    "gini_mkt_c", "democracy_c", "mkt_x_demo_c",
    "ln_gdp_ini", "aging_ratio", "pop_growth"
  )
)



