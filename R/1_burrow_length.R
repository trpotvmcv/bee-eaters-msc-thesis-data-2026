# =====================================================================
#  01  BURROW LENGTH, 2024 vs 2025
#  Merops apiaster, Gornji Stoj colony (Ulcinj, Montenegro)
#  Author: Timofei Motovilov
#
#  Thesis: section 4.3 (descriptive statistics, Shapiro-Wilk, Welch t-test,
#  Wilcoxon rank-sum test), Figure 29 (boxplot) and Figure 30 (overlaid
#  histograms). Only burrows in which eggs or chicks were recorded at least
#  once are used (n = 144 in 2024, n = 122 in 2025).
#
#  Input (folder data/): MA2024R.xlsx (Sheet1), MA2025V1.xlsx (Merops2025)
#  Run from the repository root.
# =====================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(stringr); library(ggplot2)
})
dir.create("figures", showWarnings = FALSE)

# Convert all check columns to numbers (text such as "SNAKE" -> NA)
to_num <- function(x) {
  x <- str_trim(as.character(x))
  x[x %in% c("", "NA", "N/A", "na", "n/a", "null", "NULL", "-", ".")] <- NA_character_
  suppressWarnings(as.numeric(str_replace_all(x, ",", ".")))
}

# Lengths of burrows with any recorded egg/chick (row sum of checks > 0)
occupied_lengths <- function(d) {
  d %>%
    mutate(across(3:last_col(), to_num)) %>%
    mutate(total_row_sum = rowSums(across(3:last_col()), na.rm = TRUE)) %>%
    filter(total_row_sum > 0) %>%
    pull(`Length, cm`) %>% as.numeric() %>% na.omit() %>% as.numeric()
}

d24 <- read_excel("data/MA2024R.xlsx", sheet = "Sheet1", range = "B1:BK199") %>%
  filter(`Nest number` != "NA")
d25 <- read_excel("data/MA2025V1.xlsx", sheet = "Merops2025", range = "A1:AC163")

len24 <- occupied_lengths(d24)
len25 <- occupied_lengths(d25)

find_mode <- function(x) { u <- unique(x); u[tabulate(match(x, u)) == max(tabulate(match(x, u)))] }
describe_len <- function(x) c(n = length(x), mean = mean(x), sd = sd(x), median = median(x),
                              min = min(x), max = max(x), mode = find_mode(x)[1])
cat("--- Burrow length (cm) ---\n")
print(round(rbind(`2024` = describe_len(len24), `2025` = describe_len(len25)), 2))
# Expected: 2024 n 144, mean 172.69 +- 21.62, median 171.5, 113-247.5, mode 186
#           2025 n 122, mean 186.65 +- 25.89, median 184.75, 90-247,  mode 184

print(shapiro.test(len24))   # W = 0.968, p = 0.002
print(shapiro.test(len25))   # W = 0.977, p = 0.038
print(t.test(len24, len25))  # Welch: t = -4.72, df = 236.41, p = 4.02e-06
print(wilcox.test(len24, len25))  # W = 5635.5, p = 4.77e-07


# ---- Figure 29: boxplot -------------------------------------------------
png("figures/fig29_burrow_length_boxplot.png", width = 1200, height = 900, res = 150)
boxplot(len24, len25, names = c("2024", "2025"), ylab = "Length, cm")
dev.off()


# ---- Figure 30: overlaid histograms (5 cm bins) --------------------------
df <- bind_rows(data.frame(length = len24, year = "2024"),
                data.frame(length = len25, year = "2025"))
bw <- 5
xr <- range(df$length)
breaks <- seq(floor(xr[1] / bw) * bw, ceiling(xr[2] / bw) * bw, by = bw)
if (tail(breaks, 1) <= xr[2]) breaks <- c(breaks, tail(breaks, 1) + bw)

binned <- df %>%
  mutate(idx = as.integer(cut(length, breaks = breaks, right = FALSE, include.lowest = TRUE))) %>%
  count(year, idx, name = "n") %>%
  mutate(left = breaks[idx], right = breaks[idx + 1])
wide <- binned %>%
  pivot_wider(names_from = year, values_from = n, values_fill = 0) %>%
  mutate(overlap = pmin(`2024`, `2025`))

fig30 <- ggplot() +
  geom_rect(data = wide, aes(xmin = left, xmax = right, ymin = 0, ymax = overlap),
            fill = "green", alpha = 0.45) +
  geom_rect(data = filter(binned, year == "2024"),
            aes(xmin = left, xmax = right, ymin = 0, ymax = n),
            fill = "navy", alpha = 0.20, colour = "navy") +
  geom_rect(data = filter(binned, year == "2025"),
            aes(xmin = left, xmax = right, ymin = 0, ymax = n),
            fill = "red", alpha = 0.20, colour = "red") +
  geom_freqpoly(data = df, aes(x = length, colour = year, y = after_stat(count)),
                binwidth = bw, linewidth = 1.1) +
  scale_colour_manual(values = c("2024" = "navy", "2025" = "red")) +
  labs(x = "Length, cm", y = "Frequency",
       title = "Burrow length distributions (nests with any chicks)",
       subtitle = "Green = overlap of both histograms; lines are frequency polygons.") +
  theme_minimal(base_size = 12)
ggsave("figures/fig30_burrow_length_histograms.png", fig30, width = 10, height = 5, dpi = 300)
cat("Saved figures 29 and 30 to figures/\n")
