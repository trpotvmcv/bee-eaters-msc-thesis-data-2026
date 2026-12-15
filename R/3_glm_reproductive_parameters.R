# =====================================================================
#  03  BURROW LENGTH, YEAR AND REPRODUCTIVE OUTPUT - GLMs
#  Merops apiaster, Gornji Stoj colony (Ulcinj, Montenegro), 2024-2025
#  Author: Timofei Motovilov
#
#  Produces in the thesis: Table 1 (all rows except "Predation event",
#  which is in script 02, and "Daily nest survival", script 04) and the
#  results of sections 4.4.1-4.4.6.
#
#  Response variables modelled against burrow LENGTH (per 10 cm) and YEAR:
#     A. Nest fate ............... apparent nest success  -> binomial
#     B. Maximum brood size ...... offspring ever seen    -> Poisson
#     C. Total fledglings ........ unconditional count    -> negative binomial
#     D. Fledglings | success .... successful nests only  -> Poisson
#     E. Per-chick fledging ...... proportion of brood    -> beta-binomial
#     F. Partial brood loss ...... successful nests only  -> beta-binomial
#  Length x year interactions are tested with LRTs and not retained.
#
#  Needs df_mod_24_sf / df_mod_25_sf from 02_descriptive_fate_predation.R
#  (sourced below). Section F reads FATE_DF.xlsx directly.
#  Packages: dplyr, MASS, glmmTMB; optional: performance, DHARMa.
#  Run from the repository root.
# =====================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(MASS); library(glmmTMB)
})
has <- function(p) requireNamespace(p, quietly = TRUE)

if (!exists("df_mod_24_sf")) source("R/02_descriptive_fate_predation.R")


# ---- 1. Analysis frame -----------------------------------------------
df_all <- bind_rows(
  df_mod_24_sf %>% mutate(year = 2024L),
  df_mod_25_sf %>% mutate(year = 2025L)) %>%
  dplyr::filter(!is.na(length_cm)) %>%
  mutate(
    year      = factor(year),
    length10  = length_cm / 10,                       # effects per 10 cm
    fate      = as.integer(fate_raw %in% c(1, "1")),  # 1 = fledged >= 1 chick
    max_brood = as.integer(max_chick),                # offspring ever recorded
    fledged   = as.integer(total_off),                # chicks that fledged
    died      = pmax(max_brood - fledged, 0L))        # chicks lost
d24 <- dplyr::filter(df_all, year == 2024)
d25 <- dplyr::filter(df_all, year == 2025)
cat("N nests (pooled):", nrow(df_all), "| 2024:", nrow(d24), "| 2025:", nrow(d25), "\n")


# ---- 2. Uniform reporting helpers ------------------------------------
#  Coefficients, Pearson dispersion and exp(beta) with 95% profile CI
#  (odds ratios for binomial, rate ratios for counts).
report_glm <- function(model, label = "") {
  cat("\n=========================================================\n")
  cat("MODEL:", label, "\n")
  cat("=========================================================\n")
  print(summary(model)$coefficients)
  disp <- sum(residuals(model, type = "pearson")^2) / df.residual(model)
  cat(sprintf("Pearson dispersion ratio: %.3f\n", disp))
  est <- exp(cbind(Estimate = coef(model), suppressMessages(confint(model))))
  cat("exp(beta) with 95% CI:\n"); print(round(est, 4))
  invisible(est)
}

# beta-binomial (glmmTMB): odds ratios with 95% Wald CI
report_bb <- function(model, label = "") {
  cat("\n=========================================================\n")
  cat("MODEL:", label, "\n")
  cat("=========================================================\n")
  co <- summary(model)$coefficients$cond
  ci <- confint(model, parm = "beta_")
  tab <- data.frame(OR      = exp(co[, "Estimate"]),
                    CI_low  = exp(ci[rownames(co), "2.5 %"]),
                    CI_high = exp(ci[rownames(co), "97.5 %"]),
                    p       = co[, "Pr(>|z|)"])
  print(round(tab, 4))
  cat(sprintf("Beta-binomial dispersion (sigma): %.3f\n", sigma(model)))
  invisible(tab)
}


# =====================================================================
#  A. NEST FATE  ->  BINOMIAL   (section 4.4.1, Figure 33)
#  Apparent nest success: ignores exposure time, so it is biased high;
#  the unbiased estimate is the logistic-exposure model (script 04).
# =====================================================================
m_fate_24     <- glm(fate ~ length10,        data = d24,    family = binomial())
m_fate_25     <- glm(fate ~ length10,        data = d25,    family = binomial())
m_fate_yr     <- glm(fate ~ length10 + year, data = df_all, family = binomial())  # retained
m_fate_yr_int <- glm(fate ~ length10 * year, data = df_all, family = binomial())

report_glm(m_fate_24, "A1. Fate ~ length (2024)")
report_glm(m_fate_25, "A2. Fate ~ length (2025)")
report_glm(m_fate_yr, "A3. Fate ~ length + year (pooled, retained)")
cat("\n--- LRT: length x year (fate) ---\n")
print(anova(m_fate_yr, m_fate_yr_int, test = "Chisq"))


# =====================================================================
#  B. MAXIMUM BROOD SIZE  ->  POISSON   (section 4.4.2, Figure 34)
#  max_brood is underdispersed, so Poisson SEs are conservative.
# =====================================================================
m_max_24     <- glm(max_brood ~ length10,        data = d24,    family = poisson())
m_max_25     <- glm(max_brood ~ length10,        data = d25,    family = poisson())
m_max_yr     <- glm(max_brood ~ length10 + year, data = df_all, family = poisson())  # retained
m_max_yr_int <- glm(max_brood ~ length10 * year, data = df_all, family = poisson())

report_glm(m_max_24, "B1. Max brood ~ length (2024)")
report_glm(m_max_25, "B2. Max brood ~ length (2025)")
report_glm(m_max_yr, "B3. Max brood ~ length + year (pooled, retained)")
cat("\n--- LRT: length x year (max brood) ---\n")
print(anova(m_max_yr, m_max_yr_int, test = "Chisq"))


# =====================================================================
#  C. TOTAL FLEDGLINGS  ->  NEGATIVE BINOMIAL   (section 4.4.3, Figure 35)
#  Failed nests add structural zeros, so the response is overdispersed;
#  A + D below separate the two processes.
# =====================================================================
m_tot_24     <- glm.nb(fledged ~ length10,        data = d24)
m_tot_25     <- glm.nb(fledged ~ length10,        data = d25)
m_tot_yr     <- glm.nb(fledged ~ length10 + year, data = df_all)   # retained
m_tot_yr_int <- glm.nb(fledged ~ length10 * year, data = df_all)

report_glm(m_tot_24, "C1. Fledglings ~ length (2024, NB)")
report_glm(m_tot_25, "C2. Fledglings ~ length (2025, NB)")
report_glm(m_tot_yr, "C3. Fledglings ~ length + year (pooled NB, retained)")
cat("\n--- LRT: length x year (fledglings) ---\n")
print(anova(m_tot_yr, m_tot_yr_int))

if (has("performance")) {           # observed vs predicted zeros (54 vs 19)
  cat("\nZero-inflation check (fledglings, pooled NB):\n")
  print(performance::check_zeroinflation(m_tot_yr))
}


# =====================================================================
#  D. FLEDGLINGS GIVEN SUCCESS  ->  POISSON   (section 4.4.4, Figure 36)
# =====================================================================
d_succ <- dplyr::filter(df_all, fate == 1)
m_brood_succ_p <- glm(fledged ~ length10 + year, data = d_succ, family = poisson())  # retained
report_glm(m_brood_succ_p, "D1. Fledglings | success ~ length + year (Poisson)")


# =====================================================================
#  E. PER-CHICK FLEDGING, ALL NESTS  ->  BETA-BINOMIAL  (4.4.5, Figure 37)
#  Siblings share a nest fate, so the plain binomial is overdispersed;
#  the beta-binomial models that extra variation.
# =====================================================================
bad <- which(df_all$fledged > df_all$max_brood)
if (length(bad)) print(df_all[bad, c("nest", "year", "max_brood", "fledged")]) else
  cat("\nIntegrity OK: no nest has fledged > max_brood.\n")

d_bb <- df_all %>% dplyr::filter(max_brood > 0, !is.na(length_cm))
m_bb_24 <- glmmTMB(cbind(fledged, died) ~ length10,
                   data = dplyr::filter(d_bb, year == 2024), family = betabinomial())
m_bb_25 <- glmmTMB(cbind(fledged, died) ~ length10,
                   data = dplyr::filter(d_bb, year == 2025), family = betabinomial())
m_bb_yr <- glmmTMB(cbind(fledged, died) ~ length10 + year,
                   data = d_bb, family = betabinomial())       # retained
report_bb(m_bb_24, "E1b. Chick survival ~ length (2024, beta-binomial)")
report_bb(m_bb_25, "E2b. Chick survival ~ length (2025, beta-binomial)")
report_bb(m_bb_yr, "E3b. Chick survival ~ length + year (pooled, beta-binomial)")

# Is the beta-binomial justified? Compare with plain binomial on the same data.
m_bin_yr <- glm(cbind(fledged, died) ~ length10 + year, data = d_bb, family = binomial())
cat("\n--- AIC: binomial vs beta-binomial ---\n"); print(AIC(m_bin_yr, m_bb_yr))


# =====================================================================
#  F. PARTIAL BROOD LOSS IN SUCCESSFUL NESTS  ->  BETA-BINOMIAL
#     (section 4.4.6, Figure 38). Reads all burrows of FATE_DF.xlsx;
#     the set of successful nests is the same with or without the
#     control-plot filter used in script 02.
# =====================================================================
load_fate <- function(sheet, maxcol, yr) {
  read_excel("data/FATE_DF.xlsx", sheet = sheet) %>%
    transmute(nest      = `Nest number`,
              length_cm = suppressWarnings(as.numeric(`Length, cm`)),
              fate      = suppressWarnings(as.integer(Fate)),
              max_brood = suppressWarnings(as.integer(.data[[maxcol]])),
              fledged   = suppressWarnings(as.integer(`TOTAL OFF`)),
              year      = yr)
}
succ <- bind_rows(load_fate("2024", "MAX OFF", 2024L),
                  load_fate("2025", "MAX chick", 2025L)) %>%
  dplyr::filter(fate == 1, !is.na(length_cm), !is.na(max_brood),
                !is.na(fledged), max_brood > 0) %>%
  mutate(died = pmax(max_brood - fledged, 0L), length10 = length_cm / 10,
         year = factor(year))
cat("\nSuccessful nests:", nrow(succ), "| 2024:", sum(succ$year == 2024),
    "| 2025:", sum(succ$year == 2025),
    "| with partial loss:", sum(succ$died > 0), "\n")

m_bin_succ <- glm(cbind(fledged, died) ~ length10 + year, data = succ, family = binomial())
m_bb_succ  <- glmmTMB(cbind(fledged, died) ~ length10 + year,
                      data = succ, family = betabinomial())    # retained
report_bb(m_bb_succ, "F. Chick survival | success ~ length + year (beta-binomial)")
cat("\n--- AIC: binomial vs beta-binomial (successful nests) ---\n")
print(AIC(m_bin_succ, m_bb_succ))


# =====================================================================
#  G. DIAGNOSTICS (DHARMa simulated residuals) for the retained models
# =====================================================================
if (has("DHARMa")) {
  for (nm in c("m_fate_yr", "m_max_yr", "m_tot_yr", "m_brood_succ_p", "m_bb_yr", "m_bb_succ")) {
    cat("\nDHARMa:", nm, "\n")
    print(DHARMa::testResiduals(DHARMa::simulateResiduals(get(nm), plot = FALSE), plot = FALSE))
  }
} else message("Install 'DHARMa' for simulation-based residual diagnostics.")


# =====================================================================
#  Expected (Table 1, effect per 10 cm / year 2025):
#   Fate (binomial)             1.132 (p 0.056)   0.431 (p 0.009)
#   Max offspring (Poisson)     1.010 (p 0.360)   1.024 (p 0.658)
#   Fledged total (NB)          1.034 (p 0.075)   0.934 (p 0.463)
#   Fledged | success (Poisson) 1.007 (p 0.630)   1.119 (p 0.093)
#   Chick survival (beta-bin.)  1.065 (p 0.149)   0.891 (p 0.583)
#   Chick surv. | success (bb)  1.010 (p 0.841)   1.610 (p 0.037)
# =====================================================================
