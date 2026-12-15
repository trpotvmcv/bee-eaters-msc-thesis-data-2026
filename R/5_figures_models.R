# =====================================================================
#  05  FIGURES FOR THE RETAINED MODELS (two panels: 2024 left, 2025 right)
#  Merops apiaster, Gornji Stoj colony (Ulcinj, Montenegro), 2024-2025
#  Author: Timofei Motovilov
#
#  Thesis figures: 33 (A3 nest fate), 34 (B3 max offspring),
#  35 (C3 fledged young), 36 (D1 fledged | success), 37 (E3b proportion
#  fledged, all nests), 38 (F2 proportion fledged, successful nests),
#  39 (LE-A 50-day nest survival), 41 (G3 predation).
#
#  All models are pooled with a year term, so predictions come from one
#  model via predict() on the link scale (not geom_smooth, which would fit
#  a separate model per panel). No retained model has an interaction, so
#  the curves in the two panels are parallel on the link scale.
#  Points are individual nests at their true positions (no jitter); darker
#  spots mean more overlapping nests.
#
#  Figure 39 needs ivA and logexp() from 04_nest_survival_logistic_exposure.R
#  (sourced below). Figures are written to figures/.
#  Set LANG to "me" for the original Montenegrin axis labels.
#  Run from the repository root.
# =====================================================================

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(readxl)
  library(MASS); library(glmmTMB); library(scales)
})

LANG <- "en"     # "en" = English labels, "me" = Montenegrin (as in the thesis)
LAB <- list(
  en = list(x = "Burrow length (cm)",
            A3 = "Probability of nest success",
            B3 = "Maximum number of offspring per nest",
            C3 = "Number of fledged young per nest",
            D1 = "Number of fledged young (successful nests only)",
            E3b = "Proportion of young fledged (all nests)",
            F2 = "Proportion of young fledged (successful nests)",
            G3 = "Probability of predation",
            LEA = "Nest survival over %d days"),
  me = list(x = "Dužina jazbine (cm)",
            A3 = "Vjerovatnoća uspjeha gnijezda",
            B3 = "Maksimalan broj potomaka po gnijezdu",
            C3 = "Broj poletelih mladunaca po gnijezdu",
            D1 = "Broj poletelih mladunaca (samo uspješna gnijezda)",
            E3b = "Udio poletjelih mladunaca (sva gnijezda)",
            F2 = "Udio poletjelih mladunaca (uspješna gnijezda)",
            G3 = "Vjerovatnoća predacije",
            LEA = "Preživljavanje gnijezda kroz %d dana"))[[LANG]]

COLS  <- c("2024" = "#5BA3D0", "2025" = "#E8799F")
THEME <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "none",
        strip.text = element_text(face = "bold", size = 11),
        panel.spacing = unit(1.1, "lines"))
dir.create("figures", showWarnings = FALSE)


# ---- 1. Data (rebuilt from FATE_DF.xlsx) -----------------------------
read_fate <- function(sheet, maxcol, yr) {
  read_excel("data/FATE_DF.xlsx", sheet = sheet) %>%
    transmute(nest      = as.character(`Nest number`),
              length_cm = suppressWarnings(as.numeric(`Length, cm`)),
              fate      = suppressWarnings(as.integer(Fate)),
              max_brood = suppressWarnings(as.integer(.data[[maxcol]])),
              fledged   = suppressWarnings(as.integer(`TOTAL OFF`)),
              pred_act  = as.character(`Predation act`),
              year      = yr)
}
dat <- bind_rows(read_fate("2024", "MAX OFF", 2024L),
                 read_fate("2025", "MAX chick", 2025L)) %>%
  dplyr::filter(!is.na(length_cm), !is.na(max_brood), max_brood > 0) %>%
  mutate(year      = factor(year),
         length10  = length_cm / 10,
         died      = pmax(max_brood - fledged, 0L),
         predation = ifelse(is.na(pred_act), NA_integer_,
                            as.integer(toupper(trimws(pred_act)) == "T")))
d_C3   <- dplyr::filter(dat, !is.na(fledged))
d_succ <- dplyr::filter(dat, fate == 1)
d_pred <- dplyr::filter(dat, !is.na(predation))


# ---- 2. Retained models ----------------------------------------------
m_A3  <- glm(fate ~ length10 + year, data = dat, family = binomial())
m_B3  <- glm(max_brood ~ length10 + year, data = dat, family = poisson())
m_C3  <- glm.nb(fledged ~ length10 + year, data = d_C3)
m_D1  <- glm(fledged ~ length10 + year, data = d_succ, family = poisson())
m_G3  <- glm(predation ~ length10 + year, data = d_pred, family = binomial())
m_E3b <- glmmTMB(cbind(fledged, died) ~ length10 + year, data = d_C3, family = betabinomial())
m_F2  <- glmmTMB(cbind(fledged, died) ~ length10 + year, data = d_succ, family = betabinomial())


# ---- 3. Predictions, within each year's observed length range --------
predictions <- function(model, d, trans) {
  lapply(levels(droplevels(d$year)), function(g) {
    r  <- range(d$length_cm[d$year == g], na.rm = TRUE)
    nd <- data.frame(length_cm = seq(r[1], r[2], length.out = 300),
                     year = factor(g, levels = levels(d$year)))
    nd$length10 <- nd$length_cm / 10
    nd$fledged <- 1L; nd$died <- 1L          # dummy columns needed by glmmTMB
    p <- predict(model, newdata = nd, type = "link", se.fit = TRUE)
    nd$fit <- trans(p$fit)
    nd$lo  <- trans(p$fit - 1.96 * p$se.fit)
    nd$hi  <- trans(p$fit + 1.96 * p$se.fit)
    nd
  }) %>% bind_rows()
}


# ---- 4. Plot builder --------------------------------------------------
panel <- function(nd, d, y, ylab, type = c("count", "binary", "prop")) {
  type <- match.arg(type)
  if (type == "prop") {
    d <- d[!is.na(d$fledged) & d$max_brood > 0, ]
    d$.y <- d$fledged / d$max_brood
  } else d$.y <- d[[y]]
  alpha <- c(count = 0.35, binary = 0.18, prop = 0.30)[[type]]
  p <- ggplot() +
    geom_point(data = d, aes(length_cm, .y), alpha = alpha, size = 1.3, colour = "grey30") +
    geom_ribbon(data = nd, aes(length_cm, ymin = lo, ymax = hi, fill = year),
                alpha = 0.25, colour = NA) +
    geom_line(data = nd, aes(length_cm, fit, colour = year), linewidth = 1) +
    scale_colour_manual(values = COLS) + scale_fill_manual(values = COLS) +
    facet_wrap(~ year) + labs(x = LAB$x, y = ylab) + THEME
  if (type == "count") p + scale_y_continuous(breaks = seq(0, 12, 2)) else
    p + scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1))
}


# ---- 5. Figures 33-38, 41 --------------------------------------------
figs <- list(
  fig33_A3_nest_fate        = panel(predictions(m_A3, dat, plogis), dat, "fate", LAB$A3, "binary"),
  fig34_B3_max_offspring    = panel(predictions(m_B3, dat, exp), dat, "max_brood", LAB$B3, "count"),
  fig35_C3_fledged          = panel(predictions(m_C3, d_C3, exp), d_C3, "fledged", LAB$C3, "count"),
  fig36_D1_fledged_success  = panel(predictions(m_D1, d_succ, exp), d_succ, "fledged", LAB$D1, "count"),
  fig37_E3b_prop_fledged    = panel(predictions(m_E3b, d_C3, plogis), d_C3, NULL, LAB$E3b, "prop"),
  fig38_F2_prop_fledged_success = panel(predictions(m_F2, d_succ, plogis), d_succ, NULL, LAB$F2, "prop"),
  fig41_G3_predation        = panel(predictions(m_G3, d_pred, plogis), d_pred, "predation", LAB$G3, "binary"))


# ---- 6. Figure 39: 50-day nest survival (logistic-exposure, data set A) -
#  No points: the unit is the interval between visits, not the nest.
PERIOD <- 50
if (!exists("ivA") || !exists("logexp")) source("R/04_nest_survival_logistic_exposure.R")
ivA2 <- ivA
centre <- mean(ivA2$length_cm, na.rm = TRUE)
ivA2$length10 <- (ivA2$length_cm - centre) / 10
ivA2$year <- factor(ivA2$year)
m_LEA <- glm(survived ~ length10 + year,
             family = binomial(link = logexp(ivA2$exposure)), data = ivA2)
nd_LEA <- lapply(levels(ivA2$year), function(g) {
  r <- range(ivA2$length_cm[ivA2$year == g], na.rm = TRUE)
  d <- data.frame(length_cm = seq(r[1], r[2], length.out = 300),
                  year = factor(g, levels = levels(ivA2$year)))
  d$length10 <- (d$length_cm - centre) / 10
  p <- predict(m_LEA, newdata = d, type = "link", se.fit = TRUE)  # must be "link"
  d$fit <- plogis(p$fit)^PERIOD
  d$lo  <- plogis(p$fit - 1.96 * p$se.fit)^PERIOD
  d$hi  <- plogis(p$fit + 1.96 * p$se.fit)^PERIOD
  d
}) %>% bind_rows()
figs$fig39_LEA_nest_survival_50d <- ggplot(nd_LEA, aes(length_cm, fit)) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = year), alpha = 0.25, colour = NA) +
  geom_line(aes(colour = year), linewidth = 1) +
  scale_colour_manual(values = COLS) + scale_fill_manual(values = COLS) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  facet_wrap(~ year) + labs(x = LAB$x, y = sprintf(LAB$LEA, PERIOD)) + THEME


# ---- 7. Save -----------------------------------------------------------
for (nm in names(figs))
  ggsave(file.path("figures", paste0(nm, ".png")), figs[[nm]], width = 8, height = 4, dpi = 300)
cat("Saved", length(figs), "figures to figures/\n")
