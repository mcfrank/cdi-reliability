# Reliability estimators for CDI item-response matrices.
#
# Conventions: M is an administrations x items matrix of TRUE/FALSE (or 0/1)
# with no missing values; `g` is a grouping vector (age in months) used to
# compute *within-age* quantities, i.e. with between-age variance removed.
# All functions are deterministic given the RNG seed.

suppressMessages({library(dplyr); library(tidyr)})

# ---- sum scores --------------------------------------------------------------

# Centre a vector or the columns of a matrix within groups.
center_within <- function(x, g) {
  if (is.null(g)) return(scale(x, scale = FALSE))
  g <- as.character(g)
  if (is.matrix(x)) x - (rowsum(x, g) / as.vector(table(g)[rownames(rowsum(x, g))]))[g, , drop = FALSE]
  else x - ave(x, g)
}

# KR-20 / Cronbach's alpha. With `g`, item and total variances are pooled
# within groups, giving the reliability of individual differences among
# same-age children.
kr20 <- function(M, g = NULL) {
  M <- M + 0
  k <- ncol(M)
  df <- nrow(M) - if (is.null(g)) 1 else dplyr::n_distinct(g)
  item_var <- colSums(center_within(M, g)^2) / df
  total_var <- sum(center_within(rowSums(M), g)^2) / df
  k / (k - 1) * (1 - sum(item_var) / total_var)
}

# Spearman-Brown: reliability of a test `n` times as long.
spearman_brown <- function(r, n = 2) n * r / (1 + (n - 1) * r)

# Split-half reliability: mean over random item splits of the
# Spearman-Brown-corrected correlation between half scores (within `g`).
# `method = "spearman"` gives a rank-based version, which (unlike the Pearson
# version) is not dominated by a few high scorers when most children are at floor.
split_half <- function(M, g = NULL, n_splits = 100, method = "pearson") {
  M <- M + 0
  k <- ncol(M)
  total <- rowSums(M)
  r <- vapply(seq_len(n_splits), function(i) {
    h1 <- rowSums(M[, sample(k, floor(k / 2)), drop = FALSE])
    h2 <- total - h1
    spearman_brown(cor(center_within(h1, g), center_within(h2, g), method = method))
  }, numeric(1))
  mean(r)
}

# Within-group SD of a score and the standard error of measurement implied by
# a reliability coefficient, in score units.
sd_within <- function(x, g = NULL) {
  df <- length(x) - if (is.null(g)) 1 else dplyr::n_distinct(g)
  sqrt(sum(center_within(x, g)^2) / df)
}

# One-row summary of sum-score reliability for a response matrix.
sumscore_reliability <- function(M, age, n_splits = 100) {
  s <- rowSums(M)
  k <- ncol(M)
  a_within <- kr20(M, age)
  tibble(
    n = nrow(M), k = k, mean = mean(s), prop_floor = mean(s == 0), prop_ceiling = mean(s == k),
    alpha_pooled = kr20(M), split_half_pooled = split_half(M, NULL, n_splits),
    alpha_within = a_within, split_half_within = split_half(M, age, n_splits),
    alpha_within_100 = spearman_brown(a_within, 100 / k),   # same reliability at a 100-item test length
    sd_within = sd_within(s, age), sem_within = sd_within(s, age) * sqrt(1 - a_within)
  )
}

# Per-age-month reliability (alpha within one age month needs enough children).
sumscore_reliability_by_age <- function(M, age, min_n = 50) {
  ages <- sort(unique(age))
  bind_rows(lapply(ages, function(a) {
    i <- age == a
    if (sum(i) < min_n) return(NULL)
    Ma <- M[i, , drop = FALSE]; s <- rowSums(Ma)
    if (sd(s) == 0) return(NULL)
    al <- kr20(Ma)
    tibble(age = a, n = sum(i), mean = mean(s), sd = sd(s), prop_floor = mean(s == 0),
           alpha = al, sem = sd(s) * sqrt(1 - al),
           split_half_rank = split_half(Ma, NULL, 30, method = "spearman"))
  }))
}

# ---- IRT ---------------------------------------------------------------------

# Fit a unidimensional Rasch or 2PL model with mirt and return EAP scores and
# their posterior SDs for every row. Items with no variance are dropped.
fit_irt <- function(M, itemtype = c("Rasch", "2PL"), ncycles = 2000) {
  itemtype <- match.arg(itemtype)
  M <- M + 0
  keep <- colMeans(M) > 0 & colMeans(M) < 1
  colnames(M) <- paste0("i", seq_len(ncol(M)))
  mod <- mirt::mirt(M[, keep, drop = FALSE], 1, itemtype = itemtype, verbose = FALSE,
                    technical = list(NCYCLES = ncycles))
  fs <- mirt::fscores(mod, method = "EAP", full.scores.SE = TRUE, verbose = FALSE)
  list(theta = fs[, 1], se = fs[, 2], converged = mod@OptimInfo$converged,
       n_items = sum(keep), itemtype = itemtype,
       coefs = mirt::coef(mod, simplify = TRUE, IRTpars = FALSE)$items[, c("a1", "d")])
}

# Marginal ("empirical") reliability of IRT scores:
# var(theta-hat) / (var(theta-hat) + mean(SE^2)). With `g`, the score variance
# is the pooled within-group variance.
empirical_reliability <- function(theta, se, g = NULL) {
  ok <- is.finite(theta) & is.finite(se)   # mirt occasionally returns non-finite scores for extreme patterns
  v <- sd_within(theta[ok], if (is.null(g)) NULL else g[ok])^2
  v / (v + mean(se[ok]^2))
}

# Cohen's kappa for two logical vectors/matrices of the same shape.
kappa2 <- function(a, b) {
  po <- mean(a == b); pe <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b))
  (po - pe) / (1 - pe)
}

# ---- test-retest -------------------------------------------------------------

# Rank-based normal scores within age month, so that scores from different
# ages are comparable and floor/ceiling skew is removed. Ages with fewer than
# `min_n` administrations get NA.
normal_scores <- function(x, age, min_n = 30) {
  z <- rep(NA_real_, length(x))
  for (a in unique(age)) {
    i <- which(age == a)
    if (length(i) < min_n) next
    z[i] <- qnorm((rank(x[i], ties.method = "average") - 0.5) / length(i))
  }
  z
}

# All within-child pairs of administrations (earlier, later) with the gap in
# months. `d` needs child_id, data_id, age and any score columns.
retest_pairs <- function(d) {
  inner_join(d, d, by = "child_id", suffix = c("1", "2"), relationship = "many-to-many") %>%
    filter(age2 > age1 | (age2 == age1 & data_id2 > data_id1)) %>%
    mutate(gap = age2 - age1)
}

# Correlation between occasions by gap, and the exponential-decay fit
# r(gap) = r0 * phi^gap. r0 is the retest correlation extrapolated to a zero
# interval (reliability net of true change); phi is the monthly stability of
# true scores. Fit by weighted least squares on gaps with >= min_n pairs.
retest_by_gap <- function(pairs, v1, v2, min_n = 30) {
  pairs %>% filter(!is.na(.data[[v1]]), !is.na(.data[[v2]])) %>% group_by(gap) %>%
    summarise(n = n(), r = cor(.data[[v1]], .data[[v2]]), .groups = "drop") %>% filter(n >= min_n)
}

fit_retest_curve <- function(by_gap, min_gaps = 4) {
  # The extrapolation to a zero interval needs several distinct intervals.
  if (nrow(by_gap) < min_gaps || any(by_gap$r <= 0)) return(c(r0 = NA_real_, phi = NA_real_))
  start <- coef(lm(log(r) ~ gap, by_gap, weights = n))
  fit <- tryCatch(nls(r ~ r0 * phi^gap, by_gap, weights = n,
                      start = list(r0 = min(exp(start[1]), 0.99), phi = min(exp(start[2]), 0.999))),
                  error = function(e) NULL)
  if (is.null(fit)) c(r0 = unname(exp(start[1])), phi = unname(exp(start[2]))) else coef(fit)
}

# Child-level bootstrap of any statistic computed from a pairs data frame.
boot_children <- function(pairs, stat, n_boot = 1000) {
  by_child <- split(seq_len(nrow(pairs)), pairs$child_id)
  t(vapply(seq_len(n_boot), function(b) {
    rows <- unlist(by_child[sample(length(by_child), replace = TRUE)], use.names = FALSE)
    stat(pairs[rows, , drop = FALSE])
  }, stat(pairs)))
}

ci <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)

# Correlation of two scores among same-group (same-age) children: both are
# centred within group, or first ranked within group for method = "spearman".
within_cor <- function(x, y, g, method = c("pearson", "spearman")) {
  if (match.arg(method) == "spearman") { x <- ave(x, g, FUN = rank); y <- ave(y, g, FUN = rank) }
  cor(center_within(x, g), center_within(y, g))
}

# ---- data loading and exclusions ---------------------------------------------

# Load one cached instrument (see R/pull_data.R) and apply the exclusions used
# throughout the report, returning the filtered matrices plus a log:
#  1. administrations outside the instrument's intended age range;
#  2. administrations with a recorded health condition (clinical samples);
#  3. contributing datasets whose item-level data are corrupt, detected as an
#     item-difficulty profile that fails to correlate (r < min_profile_r) with
#     the rest of the instrument;
#  4. administrations with any missing word item.
load_instrument <- function(file, common = readRDS("data/_common.rds"), health_ids = readRDS("data/_health.rds"),
                            min_profile_r = 0.5, min_profile_n = 30, drop_datasets = character(0)) {
  x <- readRDS(file)
  ins <- common$instruments %>% filter(language == x$language, form == x$form)
  ad <- x$admins %>% mutate(age = as.numeric(age), data_id = as.numeric(data_id),
                            dataset = coalesce(dataset_origin_name, dataset_name))
  P <- x$P; U <- if (ins$form_type == "WG") x$U else NULL   # comprehension only on WG-type forms
  log <- tibble(step = "all administrations", n = nrow(ad))
  keep <- ad$age >= ins$age_min & ad$age <= ins$age_max
  log <- add_row(log, step = sprintf("in age range (%d-%d months)", ins$age_min, ins$age_max), n = sum(keep))
  keep <- keep & !(ad$data_id %in% health_ids)
  log <- add_row(log, step = "no recorded health condition", n = sum(keep))
  if (length(drop_datasets)) {   # whole datasets excluded by hand (clinical studies)
    keep <- keep & !(ad$dataset %in% drop_datasets)
    log <- add_row(log, step = paste0("not a clinical-study dataset (dropped: ", paste(intersect(drop_datasets, ad$dataset), collapse = ", "), ")"), n = sum(keep))
  }
  bad <- character(0)
  for (d in unique(ad$dataset[keep])) {
    i <- keep & ad$dataset == d; j <- keep & ad$dataset != d
    if (sum(i) < min_profile_n || sum(j) < min_profile_n) next
    r <- suppressWarnings(cor(colMeans(P[i, , drop = FALSE], na.rm = TRUE), colMeans(P[j, , drop = FALSE], na.rm = TRUE), use = "complete.obs"))
    if (!is.na(r) && r < min_profile_r) bad <- c(bad, d)
  }
  keep <- keep & !(ad$dataset %in% bad)
  log <- add_row(log, step = paste0("item data not corrupt", if (length(bad)) paste0(" (dropped: ", paste(bad, collapse = ", "), ")") else ""), n = sum(keep))
  # Items that were never administered (missing for most retained children)
  # are removed before the complete-case filter, so one absent item does not
  # empty an instrument.
  miss <- colMeans(is.na(P[keep, , drop = FALSE]))
  if (!is.null(U)) miss <- pmax(miss, colMeans(is.na(U[keep, , drop = FALSE])))
  cols <- miss <= 0.5
  P <- P[, cols, drop = FALSE]; if (!is.null(U)) U <- U[, cols, drop = FALSE]
  complete <- rowSums(is.na(P)) == 0 & (if (is.null(U)) TRUE else rowSums(is.na(U)) == 0)
  keep <- keep & complete
  log <- add_row(log, step = paste0("no missing word items", if (any(!cols)) sprintf(" (after removing %d never-administered items)", sum(!cols)) else ""), n = sum(keep))
  list(language = x$language, form = x$form, admins = ad[keep, ], items = x$items[match(colnames(P), x$items$item_id), ],
       P = P[keep, , drop = FALSE], U = if (is.null(U)) NULL else U[keep, , drop = FALSE],
       log = log, dropped_datasets = bad)
}

# ---- bootstrap helpers ---------------------------------------------------------

# Row indices for a bootstrap resample of children (not rows): some children
# contribute several administrations.
boot_rows <- function(child_id) {
  by_child <- split(seq_along(child_id), child_id)
  unlist(by_child[sample(length(by_child), replace = TRUE)], use.names = FALSE)
}

# Point estimates and child-bootstrap 95% intervals for a named vector of
# statistics computed from a pairs data frame.
summarise_boot <- function(pairs, stat, label, n_boot = 2000) {
  est <- stat(pairs); b <- boot_children(pairs, stat, n_boot)
  tibble(sample = label, stat = names(est), estimate = est,
         lo = apply(b, 2, quantile, .025, na.rm = TRUE), hi = apply(b, 2, quantile, .975, na.rm = TRUE),
         n_pairs = nrow(pairs), n_children = dplyr::n_distinct(pairs$child_id))
}

# ---- were repeat forms completed independently? --------------------------------

# In some longitudinal datasets the parent updates the previous form instead of
# starting from a blank one. The signature is that words credited at the first
# test are almost never missing at the second. For each dataset: among pairs up
# to `max_gap` months apart in which the child had at least `min_words` words
# credited at the first test, the share of pairs with no lost word and the
# pooled share of words lost. A dataset is labelled "updated" when at least
# `cutoff` of its pairs lose nothing; correlations between occasions in such
# data are not test-retest reliabilities. `pairs` needs row1, row2 (rows of M)
# and dataset1.
classify_retest_datasets <- function(pairs, M, max_gap = 6, min_words = 20, min_pairs = 20, cutoff = 0.5) {
  pairs <- pairs[pairs$gap >= 1 & pairs$gap <= max_gap, ]
  if (!nrow(pairs)) return(tibble(dataset = character(0), pairs_checked = integer(0), zero_loss = numeric(0), loss_rate = numeric(0), forms = character(0)))
  A <- M[pairs$row1, , drop = FALSE]; B <- M[pairs$row2, , drop = FALSE]
  tibble(dataset = pairs$dataset1, n1 = rowSums(A), lost = rowSums(A & !B)) %>%
    filter(n1 >= min_words) %>% group_by(dataset) %>%
    summarise(pairs_checked = n(), zero_loss = mean(lost == 0), loss_rate = sum(lost) / sum(n1), .groups = "drop") %>%
    mutate(forms = case_when(pairs_checked < min_pairs ~ "too few pairs to tell", zero_loss >= cutoff ~ "updated", TRUE ~ "independent"))
}

# ---- external validity (Peekbank) --------------------------------------------
# Scores for a partial correlation that holds dataset and age constant: x is
# turned into normal scores within dataset (so skew and dataset differences in
# level or procedure drop out) and age is then regressed out, with a separate
# slope per dataset. `d` needs columns dataset and age, one row per element of x.
partial_scores <- function(x, d) {
  z <- ave(x, d$dataset, FUN = function(v) qnorm((rank(v) - 0.5) / length(v)))
  if (n_distinct(d$dataset) > 1) residuals(lm(z ~ dataset * age, data = d)) else residuals(lm(z ~ age, data = d))
}
# Percentile bootstrap over children (column subject_id) for a statistic
# `stat(d)` that returns a named numeric vector.
boot_subjects <- function(d, stat, label, n_boot = 2000) {
  by_s <- split(seq_len(nrow(d)), d$subject_id); est <- stat(d)
  b <- matrix(vapply(seq_len(n_boot), function(i) tryCatch(stat(d[unlist(by_s[sample(length(by_s), replace = TRUE)], use.names = FALSE), ]), error = function(e) est * NA), est),
              ncol = length(est), byrow = TRUE)
  tibble(sample = label, stat = names(est), estimate = est, lo = apply(b, 2, quantile, .025, na.rm = TRUE), hi = apply(b, 2, quantile, .975, na.rm = TRUE),
         n = nrow(d), n_rt = sum(!is.na(d$log_rt)), children = n_distinct(d$subject_id), datasets = n_distinct(d$dataset))
}
