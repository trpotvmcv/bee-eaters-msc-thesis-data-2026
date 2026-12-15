# =====================================================================
#  02  NEST FATE, FECUNDITY, COLONY SIZE AND PREDATION
#  Merops apiaster, Gornji Stoj colony (Ulcinj, Montenegro), 2024-2025
#  Author: Timofei Motovilov
#
#  Produces in the thesis: Table 3 (colony size), Table 4 (reproductive
#  parameters), the year-only Poisson test of maximum offspring (section 4.2)
#  and the "Predation event" rows of Table 1 (section 4.5).
#  Builds df_mod_24_sf / df_mod_25_sf, which 03_glm_reproductive_parameters.R
#  uses.
#
#  Input (folder data/):
#    FATE_DF.xlsx                    - one row per burrow on the control plot:
#                                      length, fate, max offspring, fledged,
#                                      predation, date of last activity (DoLAC)
#    MAP_2024_length_with_MA596_OA.csv, MAP_2025_length_OA.csv
#                                    - burrows inside the analysed area of the
#                                      control plot (exported by script 01)
#  Run from the repository root.
# =====================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(stringr)
})

DATA <- "data"
fate24 <- read_excel(file.path(DATA, "FATE_DF.xlsx"), sheet = "2024", range = "A1:N166")
fate25 <- read_excel(file.path(DATA, "FATE_DF.xlsx"), sheet = "2025", range = "A1:M163")

# ---- 1. Keep only burrows of the analysed control-plot area -----------
std <- function(x) toupper(str_trim(as.character(x)))
ids24 <- std(read.csv(file.path(DATA, "MAP_2024_length_with_MA596_OA.csv"))[, 1])
ids25 <- std(read.csv(file.path(DATA, "MAP_2025_length_OA.csv"))[, 1])

sort_by_id <- function(d) d %>%
  mutate(id_num = as.integer(str_extract(as.character(.[[1]]), "\\d+"))) %>%
  arrange(id_num) %>% dplyr::select(-id_num)

fate24_sf <- sort_by_id(fate24) %>% filter(std(.[[1]]) %in% ids24)
fate25_sf <- sort_by_id(fate25) %>% filter(std(.[[1]]) %in% ids25)

# 2024 calls the brood column "MAX OFF", 2025 "MAX chick"
fate24_sf <- fate24_sf %>% mutate(
  `Length, cm` = as.integer(`Length, cm`), Fate = as.integer(Fate),
  `MAX OFF` = as.integer(`MAX OFF`), `TOTAL OFF` = as.integer(`TOTAL OFF`),
  `Survival %` = as.integer(`Survival %`), `Predation act` = as.logical(`Predation act`))
fate25_sf <- fate25_sf %>% mutate(
  `Length, cm` = as.integer(`Length, cm`), Fate = as.integer(Fate),
  `MAX chick` = as.integer(`MAX chick`), `TOTAL OFF` = as.integer(`TOTAL OFF`),
  `Survival %` = as.integer(`Survival %`), `Predation act` = as.logical(`Predation act`))

cat("Burrows in analysis: 2024 =", nrow(fate24_sf), "| 2025 =", nrow(fate25_sf), "\n")


# ---- 2. Reproductive parameters (Table 4) ------------------------------
#  All burrows found on the control plot (FATE_DF sheets): 165 (2024), 162 (2025).
#  The analysed (OA-filtered) burrows are the active nests: 145 and 122.
n_burrows <- c(`2024` = nrow(fate24), `2025` = nrow(fate25))

repro <- function(d, maxcol, n_burrows) {
  n_act  <- sum(d[[maxcol]] > 0, na.rm = TRUE)          # held >= 1 egg/chick
  s      <- filter(d, Fate == 1)
  fl     <- sum(d$`TOTAL OFF`, na.rm = TRUE)
  off    <- sum(d[[maxcol]], na.rm = TRUE)
  c(burrows_found         = n_burrows,
    active_nests          = n_act,
    successful_nests      = nrow(s),
    success_per_active    = round(nrow(s) / n_act, 3),
    success_per_burrow    = round(nrow(s) / n_burrows, 3),
    offspring_total       = off,
    offspring_per_active  = round(off / n_act, 2),
    fledged_total         = fl,
    prod_per_burrow       = round(fl / n_burrows, 2),
    prod_per_active       = round(fl / n_act, 2),
    prod_per_success      = round(fl / nrow(s), 2),
    prod_per_success_sd   = round(sd(s$`TOTAL OFF`), 2),
    fledged_prop_all      = round(fl / off, 3),
    fledged_prop_success  = round(sum(s$`TOTAL OFF`) / sum(s[[maxcol]]), 3))
}
tab4 <- cbind(`2024` = repro(fate24_sf, "MAX OFF",   n_burrows[["2024"]]),
              `2025` = repro(fate25_sf, "MAX chick", n_burrows[["2025"]]))
cat("\n--- Table 4: reproductive parameters ---\n"); print(tab4)


# ---- 3. Colony size extrapolation (Table 3) ----------------------------
#  Burrows counted on the accessible ground (0.407 km2, QGIS) are scaled to
#  the whole colony area (0.579 km2), then multiplied by the occupancy and
#  success rates of the control plot and by productivity per successful nest.
AREA_COLONY     <- 578738.734   # m2
AREA_ACCESSIBLE <- 407168.775   # m2
burrows_counted <- c(`2024` = 1126, `2025` = 1072)
colony <- function(y) {
  tot  <- burrows_counted[[y]] * AREA_COLONY / AREA_ACCESSIBLE
  occ  <- tab4["active_nests", y] / tab4["burrows_found", y]
  pairs <- tot * occ
  succ <- tot * tab4["successful_nests", y] / tab4["burrows_found", y]
  c(burrows_found = burrows_counted[[y]], burrows_whole_colony = round(tot),
    occupancy = round(occ, 3), breeding_pairs = round(pairs),
    density_per_km2 = round(pairs / (AREA_COLONY / 1e6)),
    successful_nests = round(succ),
    fledged_young = round(succ * mean_fledged_success[[y]]))
}
#  Mean fledged per successful nest, counting successful nests only
#  (4.434 and 5.045; in 2025 two fledglings are recorded in nests with Fate = 0,
#  so 451/89 = 5.07 in Table 4 vs 449/89 = 5.045 used for the extrapolation).
mean_fledged_success <- c(`2024` = mean(fate24_sf$`TOTAL OFF`[fate24_sf$Fate == 1]),
                          `2025` = mean(fate25_sf$`TOTAL OFF`[fate25_sf$Fate == 1]))
tab3 <- cbind(`2024` = colony("2024"), `2025` = colony("2025"))
cat("\n--- Table 3: colony size ---\n"); print(tab3)


# ---- 4. Analysis frames for the GLMs ----------------------------------
df_mod_24_sf <- fate24_sf %>% transmute(
  nest = `Nest number`, length_cm = as.numeric(`Length, cm`),
  max_chick = as.numeric(`MAX OFF`), total_off = as.numeric(`TOTAL OFF`),
  fate_raw = Fate, survival_pct = as.integer(`Survival %`),
  predation = as.logical(`Predation act`)) %>% filter(!is.na(length_cm))

df_mod_25_sf <- fate25_sf %>% transmute(
  nest = `Nest number`, length_cm = as.numeric(`Length, cm`),
  max_chick = as.numeric(`MAX chick`), total_off = as.numeric(`TOTAL OFF`),
  fate_raw = Fate, survival_pct = as.integer(`Survival %`),
  predation = as.logical(`Predation act`)) %>% filter(!is.na(length_cm))


# ---- 5. Maximum offspring: year only (section 4.2) ---------------------
df_all_267 <- bind_rows(
  fate24_sf %>% transmute(max_off = `MAX OFF`,   year = 2024),
  fate25_sf %>% transmute(max_off = `MAX chick`, year = 2025))
m_max_year <- glm(max_off ~ factor(year), data = df_all_267, family = poisson())
cat("\n--- Maximum offspring ~ year (Poisson) ---\n")
print(summary(m_max_year)$coefficients)
cat("Ratio of expected values 2025/2024:", round(exp(coef(m_max_year)[2]), 3), "\n")


# ---- 6. Predation event ~ burrow length + year (Table 1) ---------------
df_pred_all <- bind_rows(
  df_mod_24_sf %>% mutate(year = 2024),
  df_mod_25_sf %>% mutate(year = 2025)) %>%
  mutate(predation = as.integer(predation), length10 = length_cm / 10,
         year = factor(year)) %>%
  filter(!is.na(length_cm), !is.na(predation))

cat("\nNests with a predation event: 2024 =", sum(df_mod_24_sf$predation, na.rm = TRUE),
    "| 2025 =", sum(df_mod_25_sf$predation, na.rm = TRUE), "\n")

m_pred_noint <- glm(predation ~ length10 + year, data = df_pred_all, family = binomial())
m_pred_int   <- glm(predation ~ length10 * year, data = df_pred_all, family = binomial())
cat("\n--- Predation ~ length/10 + year (binomial) ---\n")
print(summary(m_pred_noint)$coefficients)
cat("Odds ratios with 95% profile CI:\n")
print(round(exp(cbind(OR = coef(m_pred_noint), suppressMessages(confint(m_pred_noint)))), 3))
cat("\nLRT for the length x year interaction:\n")
print(anova(m_pred_noint, m_pred_int, test = "Chisq"))

# Expected (thesis): length OR 0.873 (0.762-0.994), p = 0.044;
#                    year 2025 OR 2.157 (1.134-4.175), p = 0.020
