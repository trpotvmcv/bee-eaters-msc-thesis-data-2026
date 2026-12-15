# =====================================================================
#  06  FIGURES OF THE MONITORING DESIGN
#  Merops apiaster, Gornji Stoj colony (Ulcinj, Montenegro), 2024-2025
#  Author: Timofei Motovilov
#
#  Thesis figures: 16 (number of burrows inspected per date; full rounds vs
#  partial visits) and 17 (length of intervals between inspections, data
#  set A). Needs LONG and ivA from 04_nest_survival_logistic_exposure.R
#  (sourced below). Set LANG to "me" for the original Montenegrin labels.
#  Run from the repository root.
# =====================================================================

suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
if (!exists("LONG") || !exists("ivA")) source("R/04_nest_survival_logistic_exposure.R")

LANG <- "en"
LAB <- list(
  en = list(full = "full round", partial = "partial visit", date = "Date",
            n = "Number of burrows inspected", year = "Year",
            int = "Interval between inspections (days)", nint = "Number of intervals"),
  me = list(full = "puna runda", partial = "parcijalni obilazak", date = "Datum",
            n = "Broj pregledanih jazbina", year = "Godina",
            int = "Dužina intervala između pregleda (dana)", nint = "Broj intervala"))[[LANG]]
dir.create("figures", showWarnings = FALSE)

# ---- Figure 16: monitoring schedule ----------------------------------
vis <- LONG %>%
  group_by(year, date, round) %>%
  summarise(n_nests = n(), .groups = "drop") %>%
  mutate(doy  = as.numeric(format(date, "%j")),
         type = ifelse(round == "partial", LAB$partial, LAB$full))

fig16 <- ggplot(vis, aes(doy, n_nests, fill = type)) +
  geom_col(width = 0.9) +
  facet_wrap(~ year, ncol = 1, strip.position = "right") +
  scale_fill_manual(values = setNames(c("grey25", "grey70"), c(LAB$full, LAB$partial)),
                    name = NULL) +
  scale_x_continuous(breaks = c(131, 152, 166, 182, 197),
                     labels = c("11.05", "01.06", "15.06", "01.07", "16.07")) +
  labs(x = LAB$date, y = LAB$n) +
  theme_minimal(base_size = 11) + theme(legend.position = "top")

# ---- Figure 17: interval lengths (data set A) -------------------------
fig17 <- ggplot(ivA, aes(exposure, fill = factor(year))) +
  geom_histogram(binwidth = 2, position = "identity", alpha = 0.55) +
  scale_fill_manual(values = c("2024" = "#1f77b4", "2025" = "#d62728"), name = LAB$year) +
  labs(x = LAB$int, y = LAB$nint) +
  theme_minimal(base_size = 11)

ggsave("figures/fig16_monitoring_schedule.png", fig16, width = 7, height = 4.2, dpi = 300)
ggsave("figures/fig17_interval_lengths.png",   fig17, width = 6, height = 3.6, dpi = 300)
cat("Saved figures 16 and 17 to figures/\n")
