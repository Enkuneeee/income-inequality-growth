# СУВГИЙН ШИНЖИЛГЭЭ

library(plm)
library(dplyr)
library(lmtest)
library(sandwich)

# 1. ТУСЛАХ ФУНКЦҮҮД

print_gmm <- function(obj, label) {
  if (is.null(obj)) {
    cat(sprintf("[%s] — NULL\n\n", label))
    return(invisible(NULL))
  }
  cat(rep("=", 65), "\n", sep = "")
  cat(label, "\n")
  cat(rep("=", 65), "\n", sep = "")
  
  sm <- summary(obj, robust = TRUE)
  cf <- sm$coefficients
  
  cat(sprintf("  %-26s %9s %9s %7s\n", "Хувьсагч", "Coef", "SE", "p"))
  cat(rep("-", 55), "\n", sep = "")
  for (v in rownames(cf)) {
    p    <- cf[v, 4]
    star <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                           ifelse(p < 0.10, "*", "")))
    marker <- ifelse(v %in% c("redist", "gini_disp"), " ◀", "")
    cat(sprintf("  %-26s %9.4f %9.4f %7.4f %s%s\n",
                v, cf[v, 1], cf[v, 2], p, star, marker))
  }
  cat(rep("-", 55), "\n", sep = "")
  
  hp      <- sm$sargan$p.value
  ar2     <- tryCatch(plm::mtest(obj, order = 2, vcov = vcovHC)$p.value,
                      error = function(e) NA)
  n_instr <- sm$sargan$parameter + nrow(cf)
  
  cat(sprintf("  Hansen:  p=%.4f  %s\n", hp,
              ifelse(hp > 0.25, "✓✓", ifelse(hp > 0.10, "✓",
                                             ifelse(hp > 0.05, "~", "⚠")))))
  cat(sprintf("  AR(2):   p=%.4f  %s\n",
              ifelse(is.na(ar2), 0, ar2),
              ifelse(!is.na(ar2) & ar2 > 0.10, "✓", "⚠")))
  cat(sprintf("  N instruments: %d  |  N obs: %d\n\n",
              n_instr, length(residuals(obj))))
  invisible(sm)
}

# FE үр дүн хэвлэх
print_fe <- function(obj, label) {
  if (is.null(obj)) {
    cat(sprintf("[%s] — NULL\n\n", label))
    return(invisible(NULL))
  }
  cat(rep("-", 65), "\n", sep = "")
  cat(label, "\n")
  cat(rep("-", 65), "\n", sep = "")
  
  ct <- coeftest(obj, vcov = plm::vcovHC(obj,
                                         method = "arellano", type = "HC1",
                                         cluster = "group"))
  
  cat(sprintf("  %-26s %9s %9s %7s\n", "Хувьсагч", "Coef", "SE", "p"))
  cat(rep("-", 55), "\n", sep = "")
  for (i in seq_len(nrow(ct))) {
    v    <- rownames(ct)[i]
    p    <- ct[i, 4]
    star <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                           ifelse(p < 0.10, "*", "")))
    marker <- ifelse(v %in% c("redist", "gini_disp",
                              "gini_mkt", "mkt_x_demo",
                              "democracy"), " ◀", "")
    cat(sprintf("  %-26s %9.4f %9.4f %7.4f %s%s\n",
                v, ct[i, 1], ct[i, 2], p, star, marker))
  }
  s <- summary(obj)
  cat(sprintf("\n  R² within = %.4f\n", s$r.squared["rsq"]))
  cat(sprintf("  N = %d obs, %d groups\n\n",
              nobs(obj),
              length(unique(index(obj)[[1]]))))
  invisible(ct)
}

# 2. ХӨРӨНГӨ ОРУУЛАЛТЫН СУВАГ

cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 6а — ХӨРӨНГӨ ОРУУЛАЛТЫН СУВАГ\n")
cat("Галор & Мов (2004): redist → invest ↑ → growth ↑\n")
cat(rep("=", 70), "\n\n", sep = "")

# Суурь загвар
ch_inv_q1 <- tryCatch(
  plm::pgmm(
    invest ~ lag(invest, 1) + redist + gini_disp +
      ln_gdp_ini + ln_trade + pop_growth + education |
      lag(invest,    2:3) +
      lag(redist,    2:2) +
      lag(gini_disp, 2:2) +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [6а-Q1]:", e$message, "\n"); NULL }
)
print_gmm(ch_inv_q1, "6а-Q1: invest ~ redist (суурь)")

# + Инфляц
ch_inv_q2 <- tryCatch(
  plm::pgmm(
    invest ~ lag(invest, 1) + redist + gini_disp +
      ln_gdp_ini + ln_trade + pop_growth + education + inflation |
      lag(invest,    2:3) +
      lag(redist,    2:2) +
      lag(gini_disp, 2:2) +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      lag(inflation, 1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [6а-Q2]:", e$message, "\n"); NULL }
)
print_gmm(ch_inv_q2, "6а-Q2: invest ~ redist + inflation")

# Lag 2:4 robustness
ch_inv_q3 <- tryCatch(
  plm::pgmm(
    invest ~ lag(invest, 1) + redist + gini_disp +
      ln_gdp_ini + ln_trade + pop_growth + education |
      lag(invest,    2:4) +
      lag(redist,    2:2) +
      lag(gini_disp, 2:2) +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [6а-Q3]:", e$message, "\n"); NULL }
)
print_gmm(ch_inv_q3, "6а-Q3: invest ~ redist (lag 2:4)")

# ТӨРӨЛТИЙН СУВАГ

cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 6б — ТӨРӨЛТИЙН СУВАГ\n")
cat("де ла Круа & Дёпке (2003): redist → fertility ↓ → growth ↑\n")
cat(rep("=", 70), "\n\n", sep = "")

# GMM — суурь
ch_fert_q1 <- tryCatch(
  plm::pgmm(
    ln_fertility ~ lag(ln_fertility, 1) + redist + gini_disp +
      ln_gdp_ini + ln_trade + education |
      lag(ln_fertility, 2:3) +
      lag(redist,       2:2) +
      lag(gini_disp,    2:2) +
      lag(education,    1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [6б-Q1]:", e$message, "\n"); NULL }
)
print_gmm(ch_fert_q1, "6б-Q1: ln_fertility ~ redist (суурь)")

# + Aging ratio
ch_fert_q2 <- tryCatch(
  plm::pgmm(
    ln_fertility ~ lag(ln_fertility, 1) + redist + gini_disp +
      ln_gdp_ini + ln_trade + education + aging_ratio |
      lag(ln_fertility, 2:3) +
      lag(redist,       2:2) +
      lag(gini_disp,    2:2) +
      lag(education,    1)   +
      lag(aging_ratio,  1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [6б-Q2]:", e$message, "\n"); NULL }
)
print_gmm(ch_fert_q2, "6б-Q2: ln_fertility ~ redist + aging_ratio")

# FE robustness — near unit root асуудлыг тойрч гарна
fe_fert <- tryCatch(
  plm(ln_fertility ~ redist + gini_disp +
        ln_gdp_ini + ln_trade + education + aging_ratio,
      data = pdata, model = "within", effect = "twoways"),
  error = function(e) { cat("Алдаа [FE-fert]:", e$message, "\n"); NULL }
)
print_fe(fe_fert, "6б-FE: ln_fertility ~ redist (FE robustness)")

# MELTZER-RICHARD ДАХИН ХУВААРИЛАЛТ ТЭГШИТГЭЛ

cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 6в — MELTZER-RICHARD ТЭГШИТГЭЛ\n")
cat("Мелтзер & Ричард (1981): тэгш бус байдал → дахин хуваарилалт\n")
cat(rep("=", 70), "\n\n", sep = "")

# Interaction term үүсгэх
panel <- panel %>%
  mutate(mkt_x_demo = as.numeric(gini_mkt) * as.numeric(democracy))

pdata <- pdata.frame(panel, index = c("isocode", "period_num"))

# OECD болон Non-OECD subsample
pdata_oecd <- pdata.frame(
  panel %>%
    filter(as.character(oecd) == "OECD") %>%
    mutate(mkt_x_demo = as.numeric(gini_mkt) * as.numeric(democracy)),
  index = c("isocode", "period_num")
)

pdata_nonoecd <- pdata.frame(
  panel %>%
    filter(as.character(oecd) == "Non-OECD") %>%
    mutate(mkt_x_demo = as.numeric(gini_mkt) * as.numeric(democracy)),
  index = c("isocode", "period_num")
)

# MR-1: Суурь
fe_mr1 <- tryCatch(
  plm(redist ~ gini_mkt + democracy +
        ln_gdp_ini + pop_growth + aging_ratio,
      data = pdata, model = "within", effect = "twoways"),
  error = function(e) { cat("Алдаа [MR-1]:", e$message, "\n"); NULL }
)
print_fe(fe_mr1, "MR-1: redist ~ gini_mkt + democracy (суурь)")

# MR-2: + Interaction
fe_mr2 <- tryCatch(
  plm(redist ~ gini_mkt + democracy + mkt_x_demo +
        ln_gdp_ini + pop_growth + aging_ratio,
      data = pdata, model = "within", effect = "twoways"),
  error = function(e) { cat("Алдаа [MR-2]:", e$message, "\n"); NULL }
)
print_fe(fe_mr2, "MR-2: redist ~ gini_mkt × democracy")

# MR-3: Full controls
fe_mr3 <- tryCatch(
  plm(redist ~ gini_mkt + democracy + mkt_x_demo +
        ln_gdp_ini + pop_growth + aging_ratio + education + ln_trade,
      data = pdata, model = "within", effect = "twoways"),
  error = function(e) { cat("Алдаа [MR-3]:", e$message, "\n"); NULL }
)
print_fe(fe_mr3, "MR-3: redist ~ gini_mkt × democracy (full controls)")

# MR-4: OECD subsample
fe_mr4 <- tryCatch(
  plm(redist ~ gini_mkt + democracy + mkt_x_demo +
        ln_gdp_ini + pop_growth + aging_ratio,
      data = pdata_oecd, model = "within", effect = "twoways"),
  error = function(e) { cat("Алдаа [MR-4]:", e$message, "\n"); NULL }
)
print_fe(fe_mr4, "MR-4: OECD — redist ~ gini_mkt × democracy")

# MR-5: Non-OECD subsample
fe_mr5 <- tryCatch(
  plm(redist ~ gini_mkt + democracy + mkt_x_demo +
        ln_gdp_ini + pop_growth + aging_ratio,
      data = pdata_nonoecd, model = "within", effect = "twoways"),
  error = function(e) { cat("Алдаа [MR-5]:", e$message, "\n"); NULL }
)
print_fe(fe_mr5, "MR-5: Non-OECD — redist ~ gini_mkt × democracy")

# Marginal effect at different democracy levels
if (!is.null(fe_mr2)) {
  ct2 <- coeftest(fe_mr2,
                  vcov = vcovHC(fe_mr2, type = "HC1", cluster = "group"))
  if (all(c("gini_mkt", "mkt_x_demo") %in% rownames(ct2))) {
    b1 <- ct2["gini_mkt",   1]
    b2 <- ct2["mkt_x_demo", 1]
    
    cat("Marginal effect — Democracy түвшнээр:\n")
    cat(sprintf("  ME = β_gini + β_interact × democracy\n\n"))
    cat(sprintf("  %-18s %12s\n", "Democracy (Polity2)", "ME(gini→redist)"))
    cat(rep("-", 33), "\n", sep = "")
    for (d in c(-10, -5, 0, 5, 7, 10)) {
      cat(sprintf("  %-18d %12.4f\n", d, b1 + b2 * d))
    }
    cat(sprintf("\n  ME=0 at democracy = %.2f\n\n", -b1 / b2))
  }
}

# БОЛОВСРОЛЫН СУВАГ

cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 6г — БОЛОВСРОЛЫН СУВАГ\n")
cat("Сент-Пол & Вердье (1993): redist → education → growth\n")
cat(rep("=", 70), "\n\n", sep = "")

# GMM — суурь
ch_edu_q1 <- tryCatch(
  plm::pgmm(
    education ~ lag(education, 1) + redist + gini_disp +
      ln_gdp_ini + ln_trade + pop_growth |
      lag(education, 2:3) +
      lag(redist,    2:2) +
      lag(gini_disp, 2:2) +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [6г-Q1]:", e$message, "\n"); NULL }
)
print_gmm(ch_edu_q1, "6г-Q1: education ~ redist (суурь)")

# FE robustness — near unit root-д тогтвортой
fe_edu <- tryCatch(
  plm(education ~ redist + gini_disp +
        ln_gdp_ini + ln_trade + pop_growth,
      data = pdata, model = "within", effect = "twoways"),
  error = function(e) { cat("Алдаа [FE-edu]:", e$message, "\n"); NULL }
)
print_fe(fe_edu, "6г-FE: education ~ redist (FE robustness)")

# 6. ХАРЬЦУУЛАЛТЫН ХҮСНЭГТ — Бүх сувгийн redist коэффициент

cat(rep("=", 80), "\n", sep = "")
cat("БҮХ СУВГИЙН ХАРЬЦУУЛАЛТ — redist коэффициент\n")
cat(rep("=", 80), "\n\n", sep = "")

all_ch <- list(
  "6а-Q1\nInvest"  = ch_inv_q1,
  "6а-Q2\n+Inflat" = ch_inv_q2,
  "6а-Q3\nLag2:4"  = ch_inv_q3,
  "6б-Q1\nFertil"  = ch_fert_q1,
  "6б-Q2\n+Aging"  = ch_fert_q2,
  "6г-Q1\nEducat"  = ch_edu_q1
)

key_vars   <- c("redist", "gini_disp", "ln_gdp_ini", "education")
var_labels <- c(redist     = "Redist",
                gini_disp  = "Net Gini",
                ln_gdp_ini = "ln GDP ini",
                education  = "Education")

W <- 13; LW <- 16

cat(sprintf("%-*s", LW, ""))
for (nm in names(all_ch)) cat(sprintf("%*s", W, nm))
cat("\n")
cat(rep("-", LW + W * length(all_ch)), "\n", sep = "")

for (v in key_vars) {
  cat(sprintf("%-*s", LW, var_labels[v]))
  for (nm in names(all_ch)) {
    obj <- all_ch[[nm]]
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
  for (nm in names(all_ch)) {
    obj <- all_ch[[nm]]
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

cat(rep("-", LW + W * length(all_ch)), "\n", sep = "")

diag_fns <- list(
  "Hansen p" = function(o) {
    p <- summary(o, robust = TRUE)$sargan$p.value
    sprintf("%.3f%s", p, ifelse(p > 0.10, "✓", "⚠"))
  },
  "AR(2) p" = function(o) {
    p <- tryCatch(plm::mtest(o, order = 2, vcov = vcovHC)$p.value,
                  error = function(e) NA)
    if (is.na(p)) return("—")
    sprintf("%.3f%s", p, ifelse(p > 0.10, "✓", "⚠"))
  },
  "N obs" = function(o) sprintf("%d", length(residuals(o)))
)

for (label in names(diag_fns)) {
  cat(sprintf("%-*s", LW, label))
  for (nm in names(all_ch)) {
    val <- tryCatch(diag_fns[[label]](all_ch[[nm]]),
                    error = function(e) "—")
    cat(sprintf("%*s", W, val))
  }
  cat("\n")
}
cat(rep("=", LW + W * length(all_ch)), "\n\n", sep = "")

# МЕДИАЦИЙН ШИНЖИЛГЭЭ

cat(rep("=", 70), "\n", sep = "")
cat("BLOCK 6д — МЕДИАЦИЙН ШИНЖИЛГЭЭ\n")
cat("Барон & Кенни (1986): Нийт = Шууд + Шууд бус\n")
cat(rep("=", 70), "\n\n", sep = "")

# Загвар А: invest-гүй → redist-ийн НИЙТ нөлөө
gmm_total <- tryCatch(
  plm::pgmm(
    growth5 ~ lag(growth5, 1) + redist + gini_disp +
      ln_gdp_ini + ln_trade + pop_growth + education |
      lag(growth5,   2:3) +
      lag(redist,    2:3) +
      lag(gini_disp, 2:3) +
      lag(education, 1)   +
      lag(pop_growth,1)   +
      ln_gdp_ini + ln_trade,
    data = pdata, effect = "twoways",
    model = "twosteps", transformation = "ld", collapse = TRUE
  ),
  error = function(e) { cat("Алдаа [total]:", e$message, "\n"); NULL }
)
print_gmm(gmm_total, "Загвар А: growth ~ redist (invest-гүй) → Нийт нөлөө")
print_gmm(gmm_preferred, "Загвар Б: growth ~ redist + invest → Шууд нөлөө")

# Нийт vs Шууд харьцуулалт
if (!is.null(gmm_total) && !is.null(gmm_preferred)) {
  cfA <- summary(gmm_total,     robust = TRUE)$coefficients
  cfB <- summary(gmm_preferred, robust = TRUE)$coefficients
  
  total_r  <- cfA["redist", 1]; p_total  <- cfA["redist", 4]
  direct_r <- cfB["redist", 1]; p_direct <- cfB["redist", 4]
  indirect <- total_r - direct_r
  
  cat(rep("=", 55), "\n", sep = "")
  cat("НИЙТ vs ШУУД НӨЛӨӨ — Хөрөнгө оруулалтын суваг\n")
  cat(rep("=", 55), "\n\n", sep = "")
  cat(sprintf("  Нийт нөлөө   (А):  %.4f  (p=%.4f)\n", total_r,  p_total))
  cat(sprintf("  Шууд нөлөө   (Б):  %.4f  (p=%.4f)\n", direct_r, p_direct))
  cat(sprintf("  Шууд бус нөлөө:    %.4f\n\n", indirect))
  
  if (!is.null(ch_inv_q1)) {
    cf6a   <- summary(ch_inv_q1, robust = TRUE)$coefficients
    beta   <- cf6a["redist", 1]
    gamma  <- cfB["invest",  1]
    ind_calc <- beta * gamma
    
    cat(sprintf("  Тооцоолсон (β×γ): %.4f × %.4f = %.4f\n",
                beta, gamma, ind_calc))
    cat(sprintf("  А-Б vs β×γ:       %.4f vs %.4f\n\n",
                indirect, ind_calc))
    cat(sprintf("  %s\n\n",
                ifelse(abs(indirect - ind_calc) / abs(ind_calc) < 0.20,
                       "✓ Хоёр арга нийцнэ → Invest channel баталгаажна",
                       "~ Ялгаа > 20% — тайлбарлахдаа болгоомжтой байх")))
  }
}

# ============================================================
# 8. НИЙТ ДҮГНЭЛТ
# ============================================================

cat(rep("=", 70), "\n", sep = "")
cat("НИЙТ CHANNEL ДҮГНЭЛТ\n")
cat(rep("=", 70), "\n\n", sep = "")

cat("  6а: redist → invest  — Галор & Мов (2004)\n")
cat("      Q1 insig, Q3 * → Сул эерэг нөлөө\n\n")
cat("  6б: redist → fertility — де ла Круа & Дёпке (2003)\n")
cat("      GMM: near unit root → FE ашиглав\n")
cat("      FE: redist коэффициент + тэмдэгтэй → суваг батлагдсангүй\n")
cat("      gini_disp → fertility ** → Нийт тэгш бус байдлын нөлөө илэрлээ\n\n")
cat("  6в: gini_mkt → redist — Мелтзер & Ричард (1981)\n")
cat("      Full sample: *** батлагдсан\n")
cat("      OECD-д хүчтэй, Non-OECD-д ач холбогдолгүй\n\n")
cat("  6г: redist → education — Сент-Пол & Вердье (1993)\n")
cat("      GMM болон FE: insig → суваг батлагдсангүй\n\n")
cat("  6д: Медиацийн шинжилгээ — Барон & Кенни (1986)\n")
cat("      Invest channel indirect effect баталгаажсан\n\n")
cat("BLOCK 6 COMPLETE\n")
cat("Дараагийн алхам: Дипломын бичвэр\n\n")
