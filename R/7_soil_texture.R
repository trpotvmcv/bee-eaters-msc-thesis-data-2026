# =====================================================================
#  07  SOIL PARTICLE-SIZE COMPOSITION
#  Merops apiaster, Gornji Stoj colony (Ulcinj, Montenegro)
#  Author: Timofei Motovilov
#
#  Thesis: Table 8 (mean of samples Uz.1-3), Figure 46 (all fractions,
#  gravel -> clay) and Figure 47 (total sand + total clay).
#
#  Samples Uz.1-3 are the laboratory results for the Gornji Stoj colony
#  (already grouped into Atterberg classes). For comparison, three sample
#  groups from Heneberg & Simecek (2004) - bee-eater nests, sand martin
#  nests and sites without nests, given in 12 fractions - are regrouped
#  into the same classes by log interpolation.
#  Sampling locations: data/df_soil_cords_w_NA.csv (Figure 21 map).
#  Base R only. Set LANG to "me" for the original Montenegrin labels.
#  Run from the repository root.
# =====================================================================

LANG <- "en"
LAB <- list(
  en = list(frac = c("gravel", "coarse sand", "fine sand", "silt", "clay"),
            sums = c("total sand", "total clay"), y = "Share (%)",
            groups = c("Bee-eater (H. & Š.)", "Sand martin (H. & Š.)",
                       "No nests (H. & Š.)")),
  me = list(frac = c("skelet", "krupni pijesak", "sitni pijesak", "prah", "glina"),
            sums = c("ukupni pijesak", "ukupna glina"), y = "Udio (%)",
            groups = c("Pčelarica (H. & Š.)", "Bregunica (H. & Š.)",
                       "Bez gnijezda (H. & Š.)")))[[LANG]]
dir.create("figures", showWarnings = FALSE)

# ---- Atterberg classes (um) and log-interpolation regrouping ----------
classes <- data.frame(
  name  = c("gravel", "coarse_sand", "fine_sand", "silt", "clay"),
  upper = c(Inf, 2000, 200, 20, 2),
  lower = c(2000, 200, 20, 2, 0), stringsAsFactors = FALSE)

regroup <- function(fu, fl, pct, classes) {
  out <- setNames(numeric(nrow(classes)), classes$name)
  for (i in seq_along(pct)) {
    if (is.na(pct[i]) || pct[i] == 0) next
    for (j in seq_len(nrow(classes))) {
      ov_u <- min(fu[i], classes$upper[j]); ov_l <- max(fl[i], classes$lower[j])
      if (ov_u <= ov_l) next
      prop <- if (ov_u == fu[i] && ov_l == fl[i]) 1 else log(ov_u / ov_l) / log(fu[i] / fl[i])
      out[j] <- out[j] + pct[i] * prop
    }
  }
  out
}

# ---- Heneberg & Simecek (2004): 12 fraction bounds (um), three groups ----
frac_upper <- c(Inf, 60000, 40000, 20000, 10000, 2346, 774, 84, 28, 9.2, 3.0, 1.0)
frac_lower <- c(60000, 40000, 20000, 10000, 2346, 774, 84, 28, 9.2, 3.0, 1.0, 0)
study <- setNames(list(
  c(0, 0, 0, 0, 1.46, 9.40, 37.48, 49.67, 10.56, 0.90, 0.09, 0.11),
  c(0, 0, 0.02, 0.02, 22.74, 18.08, 53.58, 4.88, 0.53, 0.10, 0.20, 0.03),
  c(0.68, 0.84, 1.94, 1.12, 22.32, 19.17, 36.44, 11.18, 4.99, 0.45, 0.18, 0.64)),
  LAB$groups)

# row = 5 classes (% of whole sample) + total sand, total clay (% of fine earth < 2 mm)
study_row <- function(pct) {
  g <- regroup(frac_upper, frac_lower, pct, classes)
  whole  <- 100 * g / sum(g)
  fine   <- g[c("coarse_sand", "fine_sand", "silt", "clay")]
  finepc <- 100 * fine / sum(fine)
  c(whole, total_sand = unname(finepc[1] + finepc[2]),
    total_clay = unname(finepc[3] + finepc[4]))
}
S <- t(sapply(study, study_row))

# ---- Gornji Stoj samples Uz.1-3 (laboratory results; no gravel) --------
#            gravel coarse fine  silt  clay | t.sand t.clay
uz <- rbind(
  "Uz.1 (Motovilov)" = c(0, 84.55,  8.65, 3.72, 3.08, 93.20, 6.80),
  "Uz.2 (Motovilov)" = c(0, 86.13,  8.44, 2.20, 3.23, 94.57, 5.43),
  "Uz.3 (Motovilov)" = c(0, 76.06, 14.49, 4.15, 5.30, 90.55, 9.45))
colnames(uz) <- colnames(S)

cat("--- Table 8: mean of Uz.1-3 ---\n"); print(round(colMeans(uz), 2))
# Expected: coarse sand 82.25, fine sand 10.53, silt 3.36, clay 3.87

allrows <- rbind(S, uz, "Uz. 1-3 (Motovilov)" = colMeans(uz))
mat_frac <- t(allrows[, 1:5]); rownames(mat_frac) <- LAB$frac
mat_sums <- t(allrows[, 6:7]); rownames(mat_sums) <- LAB$sums

label_segments <- function(bp, mat, thr = 4, white_rows = 1) {
  for (j in seq_len(ncol(mat))) {
    v <- mat[, j]; mid <- cumsum(v) - v / 2
    for (i in seq_along(v)) if (v[i] >= thr)
      text(bp[j], mid[i], sprintf("%.1f", v[i]), cex = 0.62,
           col = if (i %in% white_rows) "white" else "black")
  }
}
stacked <- function(file, mat, cols, thr, white_rows) {
  png(file, width = 1150, height = 720, res = 130, type = "cairo")
  par(mar = c(8, 4.5, 4, 9), xpd = NA)
  bp <- barplot(mat, col = cols, border = "white", ylim = c(0, 100),
                ylab = LAB$y, las = 2, cex.names = 0.85)
  label_segments(bp, mat, thr = thr, white_rows = white_rows)
  legend(par("usr")[2], 100, legend = rownames(mat), fill = cols,
         border = NA, bty = "n", cex = 0.85, xjust = 0)
  dev.off()
}

# Figure 46: all fractions
stacked("figures/fig46_soil_fractions.png", mat_frac,
        c("#5b5b5b", "#d9a441", "#f4e3a1", "#9ecae1", "#2b6fae"), thr = 4, white_rows = 1)
# Figure 47: total sand vs total clay
stacked("figures/fig47_total_sand_clay.png", mat_sums,
        c("#FFC125", "#1E90FF"), thr = 2, white_rows = 0)

cat("\nSaved figures 46 and 47 to figures/\n")
print(round(allrows, 2))
