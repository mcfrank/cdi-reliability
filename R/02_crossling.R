# Other languages: comprehension vs production reliability on every WG-type
# instrument with both measures, plus retest wherever children were tested more
# than once. Writes results/crossling.rds.   Rscript R/02_crossling.R
source("R/functions.R")
set.seed(2026)
say <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)
common <- readRDS("data/_common.rds"); health <- readRDS("data/_health.rds")
slug <- function(language, form) gsub("[^a-z0-9]+", "_", tolower(paste(language, form)))
CLINICAL <- c("Edgin__English (American)_WG", "Edgin__English (American)_WS")   # see R/01_english.R
MIN_N <- 200           # administrations needed for internal-consistency estimates
MIN_RETEST <- 40       # children with 2+ administrations needed for retest estimates
AGE_BINS <- c(7, 11, 14, 17, 20, 24, 36); AGE_LABELS <- c("8-11", "12-14", "15-17", "18-20", "21-24", "25+")
WINDOWS <- c(`1-2 months` = 2, `1-4 months` = 4)   # retest intervals used for the by-age comparison

# Retest correlation by age at first test, for each interval window and each
# measure in `vars` (named: label = z-score column stem). Cells need >= 30 pairs.
age_bin_summary <- function(pairs, vars, label, n_boot = 1000) {
  pairs <- pairs %>% mutate(age_bin = as.character(cut(age1, AGE_BINS, labels = AGE_LABELS)))
  cells <- expand.grid(window = names(WINDOWS), age_bin = AGE_LABELS, stringsAsFactors = FALSE)
  stat <- function(p) unlist(lapply(seq_len(nrow(cells)), function(i) {
    q <- p[which(p$gap <= WINDOWS[[cells$window[i]]] & p$age_bin == cells$age_bin[i]), ]
    r <- vapply(vars, function(v) if (nrow(q) < 30) NA_real_ else cor(q[[paste0(v, "1")]], q[[paste0(v, "2")]]), numeric(1))
    out <- setNames(r, paste(names(vars), cells$window[i], cells$age_bin[i], sep = "|"))
    if (length(vars) == 2) out <- c(out, setNames(r[1] - r[2], paste("diff", cells$window[i], cells$age_bin[i], sep = "|")))
    out
  }))
  counts <- bind_rows(lapply(names(WINDOWS), function(w) pairs %>% filter(gap <= WINDOWS[[w]], !is.na(age_bin)) %>% group_by(age_bin) %>%
    summarise(n_bin = n(), kids_bin = n_distinct(child_id), median_gap = median(gap), .groups = "drop") %>% mutate(window = w)))
  summarise_boot(pairs, stat, label, n_boot) %>% separate(stat, c("measure", "window", "age_bin"), sep = "\\|") %>%
    left_join(counts, by = c("window", "age_bin")) %>% filter(!is.na(estimate))
}

wg_forms <- common$instruments %>% filter(form_type == "WG") %>%
  mutate(file = file.path("data", paste0(slug(language, form), ".rds"))) %>% filter(file.exists(file))

internal <- list(); by_age <- list(); retest <- list(); retest_gap <- list(); retest_age <- list()
form_types <- list(); logs <- list(); skipped <- list(); ceiling_tbl <- list()
for (i in seq_len(nrow(wg_forms))) {
  lang <- wg_forms$language[i]; form <- wg_forms$form[i]; inst <- paste(lang, form)
  x <- load_instrument(wg_forms$file[i], common, health, drop_datasets = CLINICAL)
  logs[[inst]] <- x$log %>% mutate(instrument = inst, .before = 1)
  if (is.null(x$U) || nrow(x$P) < MIN_RETEST) { skipped[[inst]] <- "too few administrations or no comprehension"; next }
  comp <- rowSums(x$U); prod <- rowSums(x$P); age <- x$admins$age; k <- ncol(x$P)
  # The form must actually have been used for both measures.
  if (mean(comp > prod) < 0.5 || sd(prod) == 0) { skipped[[inst]] <- "comprehension not distinct from production"; next }
  say(inst, " (n = ", nrow(x$P), ")")

  fc <- fp <- NULL
  if (nrow(x$P) >= MIN_N) {
    fc <- fit_irt(x$U, "Rasch"); fp <- fit_irt(x$P, "Rasch")
    bt <- replicate(200, { r <- boot_rows(x$admins$child_id); kr20(x$U[r, ], age[r]) - kr20(x$P[r, ], age[r]) })
    internal[[inst]] <- bind_rows(
      sumscore_reliability(x$U, age, 50) %>% mutate(measure = "Comprehension", rxx_within = empirical_reliability(fc$theta, fc$se, age)),
      sumscore_reliability(x$P, age, 50) %>% mutate(measure = "Production", rxx_within = empirical_reliability(fp$theta, fp$se, age))) %>%
      mutate(language = lang, form = form, instrument = inst, age_min = min(age), age_max = max(age),
             diff_alpha = kr20(x$U, age) - kr20(x$P, age), diff_lo = ci(bt)[1], diff_hi = ci(bt)[2], .before = 1)
    by_age[[inst]] <- bind_rows(
      sumscore_reliability_by_age(x$U, age) %>% mutate(measure = "Comprehension"),
      sumscore_reliability_by_age(x$P, age) %>% mutate(measure = "Production")) %>%
      mutate(language = lang, form = form, instrument = inst, .before = 1)
    ceiling_tbl[[inst]] <- tibble(instrument = inst, age_bin = as.character(cut(age, AGE_BINS, labels = AGE_LABELS)), comp = comp / k, prod = prod / k) %>%
      filter(!is.na(age_bin)) %>% group_by(instrument, age_bin) %>%
      summarise(n = n(), comp_median = median(comp), comp_over95 = mean(comp > 0.95), prod_median = median(prod), prod_zero = mean(prod == 0), .groups = "drop")
  }

  # Retest: same children, same occasions, both measures. Datasets in which the
  # second form is an update of the first are analysed separately.
  sc <- x$admins %>% select(data_id, child_id, age, dataset) %>%
    mutate(row = row_number(), comp = comp, prod = prod, z_comp = normal_scores(comp, age), z_prod = normal_scores(prod, age))
  pairs_all <- retest_pairs(sc) %>% filter(gap >= 1, gap <= 12, !is.na(z_comp1), !is.na(z_comp2))
  if (!nrow(pairs_all)) next
  cls <- classify_retest_datasets(pairs_all, x$U)
  pairs_all <- pairs_all %>% mutate(forms = ifelse(dataset1 %in% cls$dataset[cls$forms == "updated"], "updated", "independent"))
  form_types[[inst]] <- pairs_all %>% group_by(dataset = dataset1) %>% summarise(pairs = n(), children = n_distinct(child_id), .groups = "drop") %>%
    left_join(cls, by = "dataset") %>% mutate(instrument = inst, .before = 1)
  for (ft in unique(pairs_all$forms)) {
    pairs <- pairs_all %>% filter(forms == ft)
    if (n_distinct(pairs$child_id) < MIN_RETEST) next
    key <- paste(inst, ft)
    stat <- function(p) {
      gc <- retest_by_gap(p, "z_comp1", "z_comp2"); gp <- retest_by_gap(p, "z_prod1", "z_prod2")
      cc <- fit_retest_curve(gc); cp <- fit_retest_curve(gp)
      short <- p[p$gap <= 3, ]; ok <- nrow(short) >= 20
      out <- c(r0_comp = unname(cc["r0"]), r0_prod = unname(cp["r0"]), phi_comp = unname(cc["phi"]), phi_prod = unname(cp["phi"]),
               r_comp_short = if (ok) cor(short$z_comp1, short$z_comp2) else NA, r_prod_short = if (ok) cor(short$z_prod1, short$z_prod2) else NA,
               rho_comp_short = if (ok) cor(short$comp1 - ave(short$comp1, short$age1), short$comp2 - ave(short$comp2, short$age2), method = "spearman") else NA,
               rho_prod_short = if (ok) cor(short$prod1 - ave(short$prod1, short$age1), short$prod2 - ave(short$prod2, short$age2), method = "spearman") else NA)
      c(out, diff_r0 = unname(out["r0_comp"] - out["r0_prod"]), diff_short = unname(out["r_comp_short"] - out["r_prod_short"]))
    }
    retest[[key]] <- summarise_boot(pairs, stat, inst, 1000) %>%
      mutate(language = lang, form = form, forms = ft, median_gap = median(pairs$gap), median_age1 = median(pairs$age1),
             n_short = sum(pairs$gap <= 3), kids_short = n_distinct(pairs$child_id[pairs$gap <= 3]),
             prod_zero_t1 = mean(pairs$prod1 == 0), datasets = paste(unique(pairs$dataset1), collapse = "; "))
    retest_gap[[key]] <- bind_rows(
      retest_by_gap(pairs, "z_comp1", "z_comp2", 15) %>% mutate(measure = "Comprehension"),
      retest_by_gap(pairs, "z_prod1", "z_prod2", 15) %>% mutate(measure = "Production")) %>%
      mutate(language = lang, form = form, instrument = inst, forms = ft, .before = 1)
    if (sum(pairs$gap <= 4) >= 100)
      retest_age[[key]] <- age_bin_summary(pairs, c(comp = "z_comp", prod = "z_prod"), inst) %>% mutate(language = lang, form = form, forms = ft)
  }
}

# Production benchmarks on WS forms with rich retest data, analysed the same
# way. (Mexican Spanish WS also has repeat administrations, but they come almost
# entirely from bilingual samples, so it is not used as a benchmark.)
ws_curves <- list(); ws_gaps <- list(); ws_age <- list()
for (lang in c("English (American)", "Norwegian")) {
  inst <- paste(lang, "WS")
  x <- load_instrument(file.path("data", paste0(slug(lang, "WS"), ".rds")), common, health, drop_datasets = CLINICAL)
  logs[[inst]] <- x$log %>% mutate(instrument = inst, .before = 1)
  say(inst, " (n = ", nrow(x$P), ")")
  sc <- x$admins %>% select(data_id, child_id, age, dataset) %>% mutate(row = row_number(), z_prod = normal_scores(rowSums(x$P), x$admins$age))
  pairs_all <- retest_pairs(sc) %>% filter(gap >= 1, gap <= 14, !is.na(z_prod1), !is.na(z_prod2))
  cls <- classify_retest_datasets(pairs_all, x$P)
  pairs_all <- pairs_all %>% mutate(forms = ifelse(dataset1 %in% cls$dataset[cls$forms == "updated"], "updated", "independent"))
  form_types[[inst]] <- pairs_all %>% group_by(dataset = dataset1) %>% summarise(pairs = n(), children = n_distinct(child_id), .groups = "drop") %>%
    left_join(cls, by = "dataset") %>% mutate(instrument = inst, .before = 1)
  for (ft in unique(pairs_all$forms)) {
    pairs <- pairs_all %>% filter(forms == ft); key <- paste(inst, ft)
    stat <- function(p) { bg <- retest_by_gap(p, "z_prod1", "z_prod2"); c(fit_retest_curve(bg), r_all = cor(p$z_prod1, p$z_prod2)) }
    ws_curves[[key]] <- summarise_boot(pairs, stat, inst, 1000) %>% mutate(language = lang, forms = ft, alpha_within = kr20(x$P, x$admins$age))
    ws_gaps[[key]] <- retest_by_gap(pairs, "z_prod1", "z_prod2", 15) %>% mutate(language = lang, instrument = inst, forms = ft, measure = "Production (WS form)")
    ws_age[[key]] <- age_bin_summary(pairs, c(prod_ws = "z_prod"), inst) %>% mutate(language = lang, form = "WS", forms = ft)
  }
}

saveRDS(list(
  version = common$version, made = Sys.time(),
  internal = bind_rows(internal), by_age = bind_rows(by_age), ceiling = bind_rows(ceiling_tbl),
  retest = bind_rows(retest), retest_gap = bind_rows(retest_gap), retest_age = bind_rows(retest_age), form_types = bind_rows(form_types),
  ws_curves = bind_rows(ws_curves), ws_gaps = bind_rows(ws_gaps), ws_age = bind_rows(ws_age), logs = bind_rows(logs),
  skipped = tibble(instrument = names(skipped), reason = unlist(skipped))
), "results/crossling.rds")
say("done")
