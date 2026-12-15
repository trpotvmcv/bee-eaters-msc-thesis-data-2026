# =====================================================================
#  04  DAILY NEST SURVIVAL - per-visit logistic-exposure model (Shaffer 2004)
#  Merops apiaster, Gornji Stoj colony (Ulcinj, Montenegro), 2024-2025
#  Author: Timofei Motovilov
#
#  Produces in the thesis: Table 2 (cluster-robust SEs, nest bootstrap),
#  Table 5 (data sets A and B), Table 6 (logistic-exposure coefficients),
#  Table 7 (daily and 50-day survival). Objects ivA / logexp are reused by
#  05_figures_models.R (Figure 39) and 06_figures_nest_survival.R.
#
#  Method:
#   - t_found and every interval boundary are the exact date each nest was
#     visited, read from the raw wide files.
#   - One row per (nest, consecutive pair of visits to that nest).
#   - Two data sets:
#        A = full rounds only   (4 rounds 2024, 3 rounds 2025)  <- main
#        B = A + the early partial visits (02-03.06.2024; 11.05-01.06.2025)
#   - Cluster-robust SEs and a nest-level bootstrap check that repeated
#     intervals from the same nest do not inflate significance.
#
#  Input (folder data/): MA2024R.xlsx, MA2025V1.xlsx, FATE_DF.xlsx
# =====================================================================

library(readxl); library(dplyr); library(tidyr); library(stringr); library(purrr)

#  If MASS is attached, MASS::select masks dplyr::select; dplyr verbs are
#  therefore namespace-qualified so the script runs regardless of load order.

DIR <- "data"                   # folder holding the three .xlsx files
F24 <- file.path(DIR, "MA2024R.xlsx")
F25 <- file.path(DIR, "MA2025V1.xlsx")
FFA <- file.path(DIR, "FATE_DF.xlsx")


# =====================================================================
# 0. ROUND STRUCTURE  (reconstructed from the raw column headers)
#    Checked below: for every round the number of active nests (n) and the
#    total offspring incl. dead (m) reproduce the published round totals.
# =====================================================================
ROUNDS <- list(
  `2024` = list(R1 = c("15.06","16.06","17.06","18.06","19.06","20.06"),
                R2 = c("28.06","29.06","30.06","01.07","02.07"),
                R3 = c("11.07","12.07","13.07","14.07","15.07"),
                R4 = c("17.07","18.07","19.07","20.07")),
  `2025` = list(R1 = c("06.06","07.06","08.06"),
                R2 = c("05.07","06.07","07.07"),
                R3 = c("14.07","15.07","16.07"))
)
# every other dated column is a PARTIAL visit (only part of the plot seen):
#   2024: 02.06, 03.06, 07.07     2025: 11.05, 18.05, 01.06


# =====================================================================
# 1. CELL PARSER
#    NA                       -> nest NOT visited that day  (row dropped later)
#    number                   -> the count
#    "Snake" / "Frog" / ...   -> visited, no live bee-eater contents = 0
#    "Snake   3"              -> visited, snake present AND 3 chicks -> 3
#                                (only MA965 on 29.06)
#    "SNAKE *2" / "SNAKE (EGGS)" -> the digit is NOT a chick count -> 0
#
#  Collapsing NA to 0 would invent failures on days with no visit.
# =====================================================================
parse_cell <- function(v) {
  if (is.na(v)) return(c(visited = 0, n = NA_real_))
  if (is.numeric(v)) return(c(visited = 1, n = as.numeric(v)))
  s <- str_trim(as.character(v))
  if (s == "") return(c(visited = 0, n = NA_real_))
  # read_excel turns a whole column to character when one cell holds text
  # ("SNAKE"), so numeric strings such as "5" must be converted back.
  num <- suppressWarnings(as.numeric(s))
  if (!is.na(num)) return(c(visited = 1, n = num))
  m <- str_match(s, "^[A-Za-z ]+?\\s+(\\d+)$")      # e.g. "Snake   3"
  if (!is.na(m[1, 1])) return(c(visited = 1, n = as.numeric(m[1, 2])))
  c(visited = 1, n = 0)                             # "SNAKE", "SNAKE (EGGS)", "SNAKE *2"
}


# =====================================================================
# 2. WIDE -> LONG:  one row per (nest, visit date)
# =====================================================================
load_year <- function(path, sheet, year) {
  d <- read_excel(path, sheet = sheet) %>% dplyr::filter(!is.na(`Nest number`))
  d$nest <- toupper(str_trim(as.character(d$`Nest number`)))
  d$nest <- str_replace(d$nest, "^MA", "A")   # Sheet1 uses MA###, PREDATION uses A###
  d$length_cm <- suppressWarnings(as.numeric(d$`Length, cm`))

  dated <- str_match(names(d), "(egg|chick|corpse) number \\((\\d\\d\\.\\d\\d)\\)")
  idx   <- which(!is.na(dated[, 1]))

  out <- list()
  for (i in seq_len(nrow(d))) {
    for (ds in unique(dated[idx, 3])) {
      k <- idx[dated[idx, 3] == ds]
      vals <- map(k, ~ parse_cell(d[[.x]][i]))
      if (!any(map_dbl(vals, "visited") > 0)) next          # not visited
      kinds <- dated[k, 2]
      gv <- function(w) { j <- which(kinds == w); if (!length(j)) NA_real_ else vals[[j]]["n"] }
      out[[length(out) + 1]] <- data.frame(
        nest = d$nest[i], year = year, length_cm = d$length_cm[i],
        date = as.Date(sprintf("%d-%s-%s", year, substr(ds, 4, 5), substr(ds, 1, 2))),
        eggs = gv("egg"), chicks = gv("chick"), corpses = gv("corpse"))
    }
  }
  L <- bind_rows(out)

  # unname() keeps unlist() from prefixing names ("R1.15.06")
  lab <- unlist(unname(imap(ROUNDS[[as.character(year)]],
                            ~ setNames(rep(.y, length(.x)), .x))))
  key <- format(L$date, "%d.%m")
  L$round <- ifelse(key %in% names(lab), lab[key], "partial")

  # ACTIVE = at least one live egg or chick. Corpses do NOT count as active.
  L$active <- (coalesce(L$eggs, 0) > 0) | (coalesce(L$chicks, 0) > 0)
  arrange(L, nest, date)
}

plot_nests <- function(path) {
  p <- read_excel(path, sheet = "PREDATION")
  toupper(str_trim(as.character(p$`Nest number`)))
}

L24 <- load_year(F24, "Sheet1", 2024)      %>% dplyr::filter(nest %in% plot_nests(F24))
L25 <- load_year(F25, "Merops2025", 2025)  %>% dplyr::filter(nest %in% plot_nests(F25))
LONG <- bind_rows(L24, L25)

# --- validation: must reproduce the published round totals (Fig. 22-23) --
stopifnot(nrow(LONG) > 0)
if (all(LONG$round == "partial"))
  stop("Every visit was labelled 'partial' - the round lookup failed. ",
       "Check the lab/unlist fix in load_year().")
cat("\nvisit rows:", nrow(LONG),
    "| nests 2024:", n_distinct(LONG$nest[LONG$year == 2024]),
    "| nests 2025:", n_distinct(LONG$nest[LONG$year == 2025]), "\n")
cat("--- round totals ---\n")
EXPECTED <- data.frame(
  year  = c(2024,2024,2024,2024, 2025,2025,2025),
  round = c("R1","R2","R3","R4", "R1","R2","R3"),
  n     = c(141,132,116,75,      110,86,38),
  m     = c(763,623,285,126,     638,291,92))
LONG %>% dplyr::filter(round != "partial") %>%
  mutate(incl_dead = coalesce(eggs,0) + coalesce(chicks,0) + coalesce(corpses,0)) %>%
  group_by(year, round, nest) %>% summarise(m = max(incl_dead), .groups = "drop") %>%
  dplyr::filter(m > 0) %>% group_by(year, round) %>%
  summarise(n = n(), m = sum(m), .groups = "drop") %>% as.data.frame() -> GOT
print(GOT)
chk <- merge(EXPECTED, GOT, by = c("year","round"), suffixes = c("_exp","_got"))
if (nrow(chk) != 7 || any(chk$n_exp != chk$n_got) || any(chk$m_exp != chk$m_got)) {
  print(chk)
  stop("Round totals do not match the published totals - check the input files.")
}
cat("PARSER OK - all 7 rounds reproduce the published figure totals.\n")


# =====================================================================
# 3. INTERVAL BUILDER
#
#  For each nest:
#    t_found      = FIRST date it was seen ACTIVE.
#                   A burrow with 0 eggs before laying is NOT a failure -
#                   it simply has not started, so it is not yet at risk.
#    intervals    = every consecutive pair of visits TO THAT NEST from
#                   t_found onward. exposure = difference in days.
#                   survived = 1 if active at the end of the interval.
#    truncation   = monitoring stops at the first inactive observation.
#    fate         = supplied from FATE_DF (see section 5). This is essential:
#                   an empty nest can mean PREDATED (failure) or FLEDGED
#                   (success); this is decided from the field records.
#                   fate == 1 -> the nest is CENSORED at its last active
#                   date and contributes NO failure row.
# =====================================================================
build_intervals <- function(L, fate_tbl, dolac_tbl,
                            use_partial = TRUE, window_start = NULL) {
  if (!use_partial)           L <- dplyr::filter(L, round != "partial")
  if (!is.null(window_start)) L <- filter(L, date >= as.Date(window_start))
  all_dates <- split(sort(unique(L$date)), format(sort(unique(L$date)), "%Y"))

  L %>% inner_join(fate_tbl, by = c("nest", "year")) %>%
    left_join(dolac_tbl, by = c("nest", "year")) %>%
    group_by(year, nest) %>% arrange(date, .by_group = TRUE) %>%
    group_modify(function(g, key) {
      if (!any(g$active)) return(tibble())               # never active -> not at risk
      g <- g[g$date >= min(g$date[g$active]), ]
      # ---- DoLAC is authoritative for "last date alive" -------------------
      # An abandoned clutch keeps its eggs visible for weeks, so eggs > 0 on a
      # later visit does not mean the nest was still alive. Seven nests
      # (A418, A438, B310, B311, B315, B429, B1112) show contents after DoLAC.
      if (!is.na(g$dolac[1])) g <- g[g$date <= g$dolac[1], ]
      if (nrow(g) == 0) return(tibble())
      ia <- which(!g$active)
      if (length(ia)) g <- g[seq_len(ia[1]), ]           # stop at first empty
      failed <- (g$fate[1] == 0)
      Lc <- g$length_cm[1]; made_fail <- FALSE; rows <- list()

      if (nrow(g) >= 2) for (i in seq_len(nrow(g) - 1)) {
        e <- as.numeric(g$date[i + 1] - g$date[i]); if (e <= 0) next
        s <- as.integer(g$active[i + 1])
        # empty but fate = success -> chicks fledged -> censor, no row
        if (s == 0 && !failed) next
        if (s == 0) made_fail <- TRUE
        rows[[length(rows) + 1]] <- tibble(
          d1 = g$date[i], d2 = g$date[i + 1], exposure = e, survived = s,
          length_cm = Lc, midday = as.numeric(format(g$date[i] + e / 2, "%j")))
      }

      # RECOVER failures that were never directly observed:
      # nest has fate = 0 but was still active at its last visit. Add one
      # failed interval running from last-alive to the next colony visit.
      if (failed && !made_fail) {
        la <- g$dolac[1]
        if (is.na(la)) la <- max(g$date[g$active])
        ad  <- all_dates[[as.character(key$year)]]
        nxt <- ad[ad > la]
        end <- if (length(nxt)) nxt[1] else la + 7
        e   <- max(as.numeric(end - la), 1)
        rows[[length(rows) + 1]] <- tibble(
          d1 = la, d2 = end, exposure = e, survived = 0L,
          length_cm = Lc, midday = as.numeric(format(la + e / 2, "%j")))
      }
      bind_rows(rows)
    }) %>% ungroup()
}


# =====================================================================
# 4. LOGISTIC-EXPOSURE LINK  (Shaffer 2004)
#     daily survival s = plogis(eta);  P(survive interval) = s^exposure
# =====================================================================
logexp <- function(exposure = 1) {
  linkfun  <- function(mu)  qlogis(mu^(1 / exposure))
  linkinv  <- function(eta) plogis(eta)^exposure
  mu.eta   <- function(eta) exposure * plogis(eta)^(exposure - 1) * binomial()$mu.eta(eta)
  valideta <- function(eta) TRUE
  structure(list(linkfun = linkfun, linkinv = linkinv, mu.eta = mu.eta,
                 valideta = valideta, name = "logexp"), class = "link-glm")
}


# =====================================================================
# 5. FATE TABLE (from FATE_DF.xlsx; cannot be derived from the raw files)
# =====================================================================
#  Fate has no missing values.
#    2024 sheet: 165 nests, 122 fate = 1, 43 fate = 0
#    2025 sheet: 162 nests,  89 fate = 1, 73 fate = 0
#  Of these, 20 (2024) and 40 (2025) were never active - they produce no
#  intervals at all, because a burrow that never held eggs was never at risk.
#  Among ACTIVE nests this gives exactly 122/145 and 89/122, as reported.
FA <- bind_rows(
  read_excel(FFA, sheet = "2024") %>%
    transmute(nest = str_replace(toupper(str_trim(`Nest number`)), "^MA", "A"),
              year = 2024, fate = as.integer(Fate), DoLAC = as.character(DoLAC)),
  read_excel(FFA, sheet = "2025") %>%
    transmute(nest = toupper(str_trim(`Nest number`)),
              year = 2025, fate = as.integer(Fate), DoLAC = as.character(DoLAC))
)
fate_tbl  <- FA %>% dplyr::select(nest, year, fate) %>% dplyr::filter(!is.na(fate))
dolac_tbl <- FA %>% transmute(nest, year, dolac = as.Date(DoLAC, format = "%d.%m.%Y"))


# =====================================================================
# 6. BUILD BOTH DATASETS
# =====================================================================
ivA <- build_intervals(LONG, fate_tbl, dolac_tbl, use_partial = FALSE)  # full rounds only
ivB <- build_intervals(LONG, fate_tbl, dolac_tbl, use_partial = TRUE)   # + early partial visits

describe <- function(iv, tag) {
  cat("\n===", tag, "===\n")
  iv %>% dplyr::group_by(year) %>%
    summarise(nests = n_distinct(nest), intervals = n(),
              exposure_days = sum(exposure), failures = sum(survived == 0),
              mean_interval = round(mean(exposure), 1), .groups = "drop") %>%
    as.data.frame() %>% print()
}
describe(ivA, "A: full rounds only")
describe(ivB, "B: all visits incl. early partial")


# =====================================================================
# 7. MODEL  survived ~ length/10 + year   (Table 6, Table 7)
#    Daily survival is estimated from all nests pooled.
# =====================================================================
fit <- function(iv, rhs) {
  iv$length10 <- (iv$length_cm - mean(iv$length_cm, na.rm = TRUE)) / 10
  iv$year <- factor(iv$year); iv$day <- scale(iv$midday)[, 1]
  glm(as.formula(paste("survived ~", rhs)),
      family = binomial(link = logexp(iv$exposure)), data = iv)
}
mA <- fit(ivA, "length10 + year")
mB <- fit(ivB, "length10 + year")

# daily and period survival from any fitted model
survival_from <- function(m, iv, period = 50) {  # also try period = 56
  nd <- data.frame(length10 = 0, day = 0, year = factor(levels(factor(iv$year))))
  s <- plogis(predict(m, newdata = nd, type = "link"))
  data.frame(year = levels(factor(iv$year)), daily = round(s, 4),
             period = round(s^period, 3))
}
cat("\n-- A (full rounds) --\n"); print(summary(mA)$coefficients)
print(survival_from(mA, ivA)); print(survival_from(mA, ivA, period = 56))
cat("\n-- B (all visits) --\n"); print(summary(mB)$coefficients)
print(survival_from(mB, ivB)); print(survival_from(mB, ivB, period = 56))


# =====================================================================
# 8. ROBUSTNESS OF THE STANDARD ERRORS  (Table 2)
#
#  glm() treats all 473 intervals as independent. They are NOT: a nest
#  contributes several intervals, and they share its burrow, its location,
#  its neighbours and its parents. That is pseudoreplication, and it makes
#  naive SEs too SMALL and p-values too optimistic.
#
#  Two independent corrections are computed here:
#   (a) CLUSTER-ROBUST (sandwich) SEs, clustering on nest;
#   (b) NEST-LEVEL BOOTSTRAP - resample whole nests with replacement, so
#       every interval of a nest travels together.
#
#  The ratio SE_cluster / SE_naive is the DESIGN EFFECT. If it is near 1,
#  the within-nest correlation is negligible and the naive model is fine.
# =====================================================================
cluster_se <- function(m, iv) {
  X   <- model.matrix(m)
  eta <- pmax(pmin(as.vector(X %*% coef(m)), 30), -30)
  s   <- plogis(eta); e <- iv$exposure
  P   <- s^e; dP <- e * P * (1 - s)                 # dP/d(eta)
  y   <- iv$survived
  U   <- X * as.vector((y / P - (1 - y) / (1 - P)) * dP)   # score contributions
  bread <- vcov(m)
  cl  <- paste(iv$nest, iv$year)
  meat <- matrix(0, ncol(X), ncol(X))
  for (g in unique(cl)) { u <- colSums(U[cl == g, , drop = FALSE]); meat <- meat + tcrossprod(u) }
  sqrt(abs(diag(bread %*% meat %*% bread)))
}

boot_nests <- function(iv, R = 1500, seed = 42) {
  set.seed(seed)
  cl <- paste(iv$nest, iv$year); nests <- unique(cl)
  out <- matrix(NA_real_, R, 3)
  for (r in seq_len(R)) {
    pick <- sample(nests, length(nests), replace = TRUE)
    idx  <- unlist(lapply(pick, function(p) which(cl == p)))
    d    <- iv[idx, ]
    fitr <- try(suppressWarnings(fit(d, "length10 + year")), silent = TRUE)
    if (!inherits(fitr, "try-error") && length(coef(fitr)) == 3) out[r, ] <- coef(fitr)
  }
  out[stats::complete.cases(out) & apply(abs(out) < 50, 1, all), , drop = FALSE]
}

robust_report <- function(iv, tag) {
  m  <- fit(iv, "length10 + year")
  co <- summary(m)$coefficients
  sc <- cluster_se(m, iv)
  B  <- boot_nests(iv)
  cat("\n===== ROBUSTNESS:", tag, "|", n_distinct(paste(iv$nest, iv$year)),
      "nests,", nrow(iv), "intervals =====\n")
  res <- data.frame(
    term      = rownames(co),
    beta      = round(co[, 1], 4),
    SE_naive  = round(co[, 2], 4),
    p_naive   = round(co[, 4], 4),
    SE_clust  = round(sc, 4),
    p_clust   = round(2 * pnorm(-abs(co[, 1] / sc)), 4),
    boot_lo   = round(apply(B, 2, quantile, .025), 4),
    boot_hi   = round(apply(B, 2, quantile, .975), 4))
  print(res, row.names = FALSE)
  cat("design effect (SE_clust / SE_naive):",
      paste(rownames(co), round(sc / co[, 2], 2), collapse = " | "), "\n")
  cat("  ~1.0 => within-nest correlation negligible, naive p-values are sound.\n")
  invisible(res)
}

robust_report(ivA, "A full rounds")
robust_report(ivB, "B all visits")


# =====================================================================
# 9. EXPECTED OUTPUT (as reported in the thesis)
#
#  dataset          year  nests intervals exp.days failures
#  A full rounds    2024   139    341      3520      22
#                   2025   104    132      2878      27
#  B all visits     2024   139    366      3869      22
#                   2025   110    160      3135      33
#
#  model  survived ~ length10 + year     (dataset A)
#    (Intercept)  5.1626  SE 0.2248   p < 0.0001
#    length10     0.1468  SE 0.0597   p = 0.014
#    year2025    -0.6798  SE 0.3010   p = 0.024
#    2024 daily 0.9943 -> 50-day 0.752
#    2025 daily 0.9888 -> 50-day 0.570
#  dataset B:  length10 0.1387 (p = 0.016); year2025 -0.8937 (p = 0.002)
#  Design effect 1.01-1.03 in both data sets.
#
#  Note: nest A467 has Fate = 0 but no DoLAC; its failure is dated from its
#  last active visit.
# =====================================================================
