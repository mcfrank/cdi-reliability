# American English: reliability of WG comprehension, WG production and WS
# production. Writes results/english.rds (small, committed); the report only
# reads that file.   Rscript R/01_english.R
source("R/functions.R")
set.seed(2026)
t0 <- Sys.time(); say <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

# The Edgin datasets come from a study of Down syndrome; children without a
# recorded condition are dropped too, since they were recruited as its comparison group.
CLINICAL <- c("Edgin__English (American)_WG", "Edgin__English (American)_WS")
wg <- load_instrument("data/english_american_wg.rds", drop_datasets = CLINICAL)
ws <- load_instrument("data/english_american_ws.rds", drop_datasets = CLINICAL)
shared <- intersect(wg$items$item_definition, ws$items$item_definition)
meas <- list(
  "WG comprehension" = list(M = wg$U, ad = wg$admins, items = wg$items),
  "WG production"    = list(M = wg$P, ad = wg$admins, items = wg$items),
  "WS production"    = list(M = ws$P, ad = ws$admins, items = ws$items)
)
OVERLAP <- 16:18   # ages covered by both forms

# ---- 1. internal consistency of sum scores ------------------------------------
say("sum-score reliability")
subset_meas <- function(m, ages = NULL, shared_only = FALSE) {
  r <- if (is.null(ages)) rep(TRUE, nrow(m$M)) else m$ad$age %in% ages
  cc <- if (shared_only) m$items$item_definition %in% shared else rep(TRUE, ncol(m$M))
  list(M = m$M[r, cc, drop = FALSE], ad = m$ad[r, ])
}
conditions <- list(
  "All data"                         = list(ages = NULL, shared = FALSE),
  "Same ages (16-18 mo)"             = list(ages = OVERLAP, shared = FALSE),
  "Same ages, same items"            = list(ages = OVERLAP, shared = TRUE)
)
internal <- bind_rows(lapply(names(conditions), function(cn) bind_rows(lapply(names(meas), function(mn) {
  s <- subset_meas(meas[[mn]], conditions[[cn]]$ages, conditions[[cn]]$shared)
  bt <- replicate(200, { i <- boot_rows(s$ad$child_id); kr20(s$M[i, ], s$ad$age[i]) })
  sumscore_reliability(s$M, s$ad$age) %>%
    mutate(condition = cn, measure = mn, alpha_within_lo = ci(bt)[1], alpha_within_hi = ci(bt)[2], .before = 1)
}))))

# Same ages, same items, same number of children: subsample to the smallest n.
n_match <- min(sum(wg$admins$age %in% OVERLAP), sum(ws$admins$age %in% OVERLAP))
matched_n <- bind_rows(lapply(1:20, function(rep) {
  bind_rows(lapply(c("WG", "WS"), function(form) {
    ms <- names(meas)[startsWith(names(meas), form)]
    rows <- sample(which(meas[[ms[1]]]$ad$age %in% OVERLAP), n_match)
    bind_rows(lapply(ms, function(mn) {
      m <- meas[[mn]]; M <- m$M[rows, m$items$item_definition %in% shared]; age <- m$ad$age[rows]
      tibble(rep = rep, measure = mn, n = n_match, k = ncol(M), alpha_within = kr20(M, age),
             split_half_within = split_half(M, age, 20), sem_within = sd_within(rowSums(M), age) * sqrt(1 - kr20(M, age)))
    }))
  }))
}))
internal <- bind_rows(internal, matched_n %>% group_by(measure) %>%
  summarise(condition = "Same ages, same items, same N", n = first(n), k = first(k),
            alpha_within_lo = quantile(alpha_within, .025), alpha_within_hi = quantile(alpha_within, .975),
            alpha_within = mean(alpha_within), split_half_within = mean(split_half_within),
            sem_within = mean(sem_within), .groups = "drop") %>%
  mutate(alpha_within_100 = spearman_brown(alpha_within, 100 / k)))

by_age_sum <- bind_rows(lapply(names(meas), function(mn)
  sumscore_reliability_by_age(meas[[mn]]$M, meas[[mn]]$ad$age) %>% mutate(measure = mn, .before = 1)))

# ---- 2. IRT ------------------------------------------------------------------
fits <- list(); irt <- list(); by_age_irt <- list()
for (mn in names(meas)) for (type in c("Rasch", "2PL")) {
  say("IRT ", type, " ", mn)
  m <- meas[[mn]]
  cache <- file.path("data", paste0("fit_english_", gsub(" ", "_", tolower(mn)), "_", type, "_", nrow(m$M), ".rds"))
  f <- if (file.exists(cache)) readRDS(cache) else { f <- fit_irt(m$M, type); saveRDS(f, cache); f }
  fits[[paste(mn, type)]] <- f
  ov <- m$ad$age %in% OVERLAP
  irt[[length(irt) + 1]] <- tibble(
    measure = mn, model = type, converged = f$converged, n = nrow(m$M), k = f$n_items,
    n_nonfinite = sum(!is.finite(f$theta) | !is.finite(f$se)),
    rxx_pooled = empirical_reliability(f$theta, f$se),
    rxx_within = empirical_reliability(f$theta, f$se, m$ad$age),
    rxx_within_overlap = empirical_reliability(f$theta[ov], f$se[ov], m$ad$age[ov]),
    mean_slope = mean(f$coefs[, "a1"]), sd_log_slope = sd(log(f$coefs[, "a1"])))
  by_age_irt[[length(by_age_irt) + 1]] <- tibble(age = m$ad$age, theta = f$theta, se = f$se) %>%
    group_by(age) %>% filter(n() >= 50) %>%
    summarise(n = n(), rxx = empirical_reliability(theta, se), sd_theta = sd(theta), mean_se = sqrt(mean(se^2)), .groups = "drop") %>%
    mutate(measure = mn, model = type, .before = 1)
}
irt <- bind_rows(irt); by_age_irt <- bind_rows(by_age_irt)

# Rasch refits on matched data: same ages + same items (full n), then same n too.
say("IRT matched refits")
irt_matched <- bind_rows(lapply(names(meas), function(mn) {
  s <- subset_meas(meas[[mn]], OVERLAP, TRUE); f <- fit_irt(s$M, "Rasch")
  tibble(condition = "Same ages, same items", measure = mn, n = nrow(s$M), k = f$n_items,
         rxx_within = empirical_reliability(f$theta, f$se, s$ad$age))
}))
irt_matched_n <- bind_rows(lapply(1:5, function(rep) bind_rows(lapply(names(meas), function(mn) {
  s <- subset_meas(meas[[mn]], OVERLAP, TRUE); rows <- sample(nrow(s$M), n_match); f <- fit_irt(s$M[rows, ], "Rasch")
  tibble(rep = rep, measure = mn, rxx_within = empirical_reliability(f$theta, f$se, s$ad$age[rows]))
})))) %>% group_by(measure) %>%
  summarise(condition = "Same ages, same items, same N", n = n_match, rxx_lo = min(rxx_within), rxx_hi = max(rxx_within),
            rxx_within = mean(rxx_within), .groups = "drop")
irt_matched <- bind_rows(irt_matched, irt_matched_n)

# ---- 3. scores per administration (for retest) --------------------------------
say("retest")
score_tbl <- function(ad, cols) {
  out <- ad %>% select(data_id, child_id, age, dataset, date_of_test) %>% mutate(row = row_number())
  for (nm in names(cols)) { out[[nm]] <- cols[[nm]]; out[[paste0("z_", nm)]] <- normal_scores(cols[[nm]], ad$age) }
  out
}
wg_scores <- score_tbl(wg$admins, list(
  comp_sum = rowSums(wg$U), prod_sum = rowSums(wg$P),
  comp_rasch = fits[["WG comprehension Rasch"]]$theta, prod_rasch = fits[["WG production Rasch"]]$theta,
  comp_2pl = fits[["WG comprehension 2PL"]]$theta, prod_2pl = fits[["WG production 2PL"]]$theta))
ws_scores <- score_tbl(ws$admins, list(
  prod_sum = rowSums(ws$P), prod_rasch = fits[["WS production Rasch"]]$theta, prod_2pl = fits[["WS production 2PL"]]$theta,
  prod_sum_notwg = rowSums(ws$P[, !(ws$items$item_definition %in% shared)])))   # WS items that are not on WG
wg_pairs <- retest_pairs(wg_scores)
ws_pairs <- retest_pairs(ws_scores) %>% mutate(days = as.numeric(date_of_test2 - date_of_test1))

# Which longitudinal datasets re-administered a blank form, and which had the
# parent update the previous one? Only the former give test-retest reliability.
form_types <- bind_rows(
  classify_retest_datasets(wg_pairs, wg$U) %>% mutate(form = "WG", checked_on = "comprehension"),
  classify_retest_datasets(ws_pairs, ws$P) %>% mutate(form = "WS", checked_on = "production"))
updated <- form_types$dataset[form_types$forms == "updated"]

# 3a. WG test-retest: comprehension vs production on the same children and occasions.
score_types <- c(sum = "sum", rasch = "rasch", `2pl` = "2pl")
wg_stat <- function(p) {
  out <- c()
  for (st in score_types) {
    rc <- cor(p[[paste0("z_comp_", st, "1")]], p[[paste0("z_comp_", st, "2")]])
    rp <- cor(p[[paste0("z_prod_", st, "1")]], p[[paste0("z_prod_", st, "2")]])
    out <- c(out, setNames(c(rc, rp, rc - rp), paste0(c("comp_", "prod_", "diff_"), st)))
  }
  rcs <- cor(p$comp_sum1, p$comp_sum2, method = "spearman"); rps <- cor(p$prod_sum1, p$prod_sum2, method = "spearman")
  c(out, comp_spearman = rcs, prod_spearman = rps, diff_spearman = rcs - rps)
}
thal_wg <- wg_pairs %>% filter(dataset1 == "Thal", gap %in% 2:4)
other_wg <- wg_pairs %>% filter(dataset1 != "Thal", !(dataset1 %in% updated), gap >= 1, gap <= 6)
thal_label <- "Thal cohort, 13 -> 16 months"; other_label <- "Other WG datasets, gaps 1-6 months"
wg_retest <- bind_rows(summarise_boot(thal_wg, wg_stat, thal_label), summarise_boot(other_wg, wg_stat, other_label))
desc <- function(p, label) p %>% summarise(
  sample = label, age1 = median(age1), age2 = median(age2), prod_zero_t1 = mean(prod_sum1 == 0), prod_le5_t1 = mean(prod_sum1 <= 5),
  prod_median_t1 = median(prod_sum1), comp_median_t1 = median(comp_sum1), prod_mean_t1 = mean(prod_sum1), comp_mean_t1 = mean(comp_sum1),
  prod_median_t2 = median(prod_sum2), comp_median_t2 = median(comp_sum2), median_days = median(as.numeric(date_of_test2 - date_of_test1), na.rm = TRUE))
wg_retest_desc <- bind_rows(desc(thal_wg, thal_label), desc(other_wg, other_label))
wg_retest_datasets <- count(other_wg, dataset1, name = "pairs")

# Is comprehension's higher stability only because it is a bigger count? Score
# comprehension on random item subsets sized so that its mean count at 13 months
# equals production's, and compare rank-order stability (Spearman, raw scores).
k_match <- round(ncol(wg$U) * mean(thal_wg$prod_sum1) / mean(thal_wg$comp_sum1))
subsets <- replicate(50, sample(ncol(wg$U), k_match))
S1 <- apply(subsets, 2, function(j) rowSums(wg$U[thal_wg$row1, j])); S2 <- apply(subsets, 2, function(j) rowSums(wg$U[thal_wg$row2, j]))
thal_wg$i <- seq_len(nrow(thal_wg))
matched_stat <- function(p) {
  rc <- mean(vapply(seq_len(ncol(S1)), function(j) cor(S1[p$i, j], S2[p$i, j], method = "spearman"), numeric(1)))
  rp <- cor(p$prod_sum1, p$prod_sum2, method = "spearman")
  c(comp_matched = rc, prod = rp, diff_matched = rc - rp, mean_count_comp_matched = mean(S1[p$i, ]), mean_count_prod = mean(p$prod_sum1))
}
wg_matched <- summarise_boot(thal_wg, matched_stat, thal_label, 500) %>% mutate(k_match = k_match)

# 3b. Same child, same age, both forms (Thal at 16 months): production reported
# twice with (almost) no time gap.
alt <- inner_join(wg_scores %>% filter(dataset == "Thal"), ws_scores %>% filter(dataset == "Thal"),
                  by = c("child_id", "age"), suffix = c("_wg", "_ws")) %>%
  mutate(days = abs(as.numeric(date_of_test_ws - date_of_test_wg)))
alt_stat <- function(p) c(
  prod_wg_vs_ws = cor(p$prod_sum_wg, p$prod_sum_ws),
  prod_wg_vs_ws_spearman = cor(p$prod_sum_wg, p$prod_sum_ws, method = "spearman"),
  prod_wg_vs_ws_other_items_spearman = cor(p$prod_sum_wg, p$prod_sum_notwg, method = "spearman"),
  comp_wg_vs_prod_ws = cor(p$comp_sum, p$prod_sum_ws),
  comp_wg_vs_prod_wg = cor(p$comp_sum, p$prod_sum_wg))
alt_forms <- summarise_boot(alt, alt_stat, "Thal cohort, WG and WS at the same age")
alt_days <- c(n = nrow(alt), same_day = mean(alt$days == 0, na.rm = TRUE), within_week = mean(alt$days <= 7, na.rm = TRUE), median_age = median(alt$age))
# Were the two forms filled in independently? Item-level agreement on the shared words.
A <- wg$P[alt$row_wg, match(shared, wg$items$item_definition)]
B <- ws$P[alt$row_ws, match(shared, ws$items$item_definition)]
alt_items <- c(agreement = mean(A == B), kappa = kappa2(A, B), identical_children = mean(rowSums(A != B) == 0),
               median_items_differing = median(rowSums(A != B)), wg_only = mean(A & !B), ws_only = mean(!A & B))

# 3c. WS production: retest correlation as a function of the interval, on
# independently completed forms (main) and with updated forms included (for contrast).
same_day <- ws_pairs %>% filter(gap == 0, !is.na(days), days == 0)
same_day_summary <- c(n = nrow(same_day), identical_scores = mean(same_day$prod_sum1 == same_day$prod_sum2),
                      r = if (nrow(same_day) > 5) cor(same_day$prod_sum1, same_day$prod_sum2) else NA,
                      across_datasets = mean(same_day$dataset1 != same_day$dataset2))
ws_pairs <- ws_pairs %>% filter(gap >= 1, gap <= 14)
ws_ind <- ws_pairs %>% filter(!(dataset1 %in% updated))
curve_stat <- function(v) function(p) {
  bg <- retest_by_gap(p, paste0("z_", v, "1"), paste0("z_", v, "2"))
  c(fit_retest_curve(bg), setNames(bg$r[match(1:14, bg$gap)], paste0("r_gap", 1:14)))
}
ind_label <- "WS production, independently completed forms"
ws_curve <- bind_rows(
  summarise_boot(ws_ind, curve_stat("prod_sum"), ind_label) %>% mutate(score = "prod_sum"),
  summarise_boot(ws_ind, curve_stat("prod_rasch"), ind_label) %>% mutate(score = "prod_rasch"),
  summarise_boot(ws_ind %>% filter(!grepl("Bilingual", dataset1)), curve_stat("prod_sum"), "WS production, independent forms, excluding bilingual samples") %>% mutate(score = "prod_sum"),
  summarise_boot(ws_pairs %>% filter(dataset1 %in% updated), curve_stat("prod_sum"), "WS production, updated forms only") %>% mutate(score = "prod_sum"))
ws_gap_n <- ws_pairs %>% mutate(forms = ifelse(dataset1 %in% updated, "updated", "independent")) %>% count(forms, gap, name = "n_pairs")
ws_pairs_datasets <- ws_pairs %>% mutate(forms = ifelse(dataset1 %in% updated, "updated", "independent")) %>%
  group_by(dataset = dataset1, forms) %>% summarise(pairs = n(), children = n_distinct(child_id), median_gap = median(gap), .groups = "drop")

# 3d. Which 13- and 16-month score predicts production a year later (WS at 28-29 months)?
late <- ws_scores %>% filter(dataset == "Thal", age >= 27) %>% select(child_id, ws28 = z_prod_sum)
w13 <- wg_scores %>% filter(dataset == "Thal", age <= 14) %>% select(child_id, comp13 = z_comp_sum, prod13 = z_prod_sum)
w16 <- wg_scores %>% filter(dataset == "Thal", age >= 16) %>% select(child_id, comp16 = z_comp_sum, prod16 = z_prod_sum)
s16 <- ws_scores %>% filter(dataset == "Thal", age <= 17) %>% select(child_id, ws16 = z_prod_sum)
pred <- late %>% inner_join(w13, by = "child_id") %>% inner_join(w16, by = "child_id") %>% inner_join(s16, by = "child_id") %>% na.omit()
r2 <- function(f, d) summary(lm(f, d))$r.squared
pred_stat <- function(p) c(
  r_comp13 = cor(p$comp13, p$ws28), r_prod13 = cor(p$prod13, p$ws28), diff13 = cor(p$comp13, p$ws28) - cor(p$prod13, p$ws28),
  r_comp16 = cor(p$comp16, p$ws28), r_prod16 = cor(p$prod16, p$ws28), r_ws16 = cor(p$ws16, p$ws28),
  r2_prod13 = r2(ws28 ~ prod13, p), r2_comp13 = r2(ws28 ~ comp13, p), r2_both13 = r2(ws28 ~ prod13 + comp13, p),
  r2_gain13 = r2(ws28 ~ prod13 + comp13, p) - r2(ws28 ~ prod13, p),
  r2_prod16 = r2(ws28 ~ prod16, p), r2_comp16 = r2(ws28 ~ comp16, p), r2_both16 = r2(ws28 ~ prod16 + comp16, p),
  r2_gain16 = r2(ws28 ~ prod16 + comp16, p) - r2(ws28 ~ prod16, p),
  r_comp13_prod13 = cor(p$comp13, p$prod13), r_comp16_prod16 = cor(p$comp16, p$prod16))
prediction <- summarise_boot(pred, pred_stat, "Thal cohort")

saveRDS(list(
  version = wg$admins$dataset_version[1], made = Sys.time(),
  sample_log = bind_rows(mutate(wg$log, form = "WG"), mutate(ws$log, form = "WS")),
  datasets = bind_rows(count(wg$admins, dataset) %>% mutate(form = "WG"), count(ws$admins, dataset) %>% mutate(form = "WS")),
  n_shared_items = length(shared), n_match = n_match,
  internal = internal, by_age_sum = by_age_sum, irt = irt, by_age_irt = by_age_irt, irt_matched = irt_matched,
  form_types = form_types,
  wg_retest = wg_retest, wg_retest_desc = wg_retest_desc, wg_retest_datasets = wg_retest_datasets, wg_matched = wg_matched,
  alt_forms = alt_forms, alt_days = alt_days, alt_items = alt_items,
  ws_curve = ws_curve, ws_gap_n = ws_gap_n, ws_pairs_datasets = ws_pairs_datasets, same_day_summary = same_day_summary,
  prediction = prediction, n_prediction = nrow(pred)
), "results/english.rds")
say("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
