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

wg_forms <- common$instruments %>% filter(form_type == "WG") %>%
  mutate(file = file.path("data", paste0(slug(language, form), ".rds"))) %>% filter(file.exists(file))

internal <- list(); by_age <- list(); retest <- list(); retest_gap <- list(); retest_age <- list(); logs <- list(); skipped <- list()
for (i in seq_len(nrow(wg_forms))) {
  lang <- wg_forms$language[i]; form <- wg_forms$form[i]; inst <- paste(lang, form)
  x <- load_instrument(wg_forms$file[i], common, health, drop_datasets = CLINICAL)
  logs[[inst]] <- x$log %>% mutate(instrument = inst, .before = 1)
  if (is.null(x$U) || nrow(x$P) < MIN_RETEST) { skipped[[inst]] <- "too few administrations or no comprehension"; next }
  comp <- rowSums(x$U); prod <- rowSums(x$P); age <- x$admins$age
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
  }

  # Retest: same children, same occasions, both measures.
  sc <- x$admins %>% select(data_id, child_id, age, dataset) %>%
    mutate(z_comp = normal_scores(comp, age), z_prod = normal_scores(prod, age))
  if (!is.null(fc)) sc <- sc %>% mutate(z_comp_rasch = normal_scores(fc$theta, age), z_prod_rasch = normal_scores(fp$theta, age))
  pairs <- retest_pairs(sc) %>% filter(gap >= 1, gap <= 12, !is.na(z_comp1), !is.na(z_comp2))
  if (n_distinct(pairs$child_id) >= MIN_RETEST) {
    stat <- function(p) {
      gc <- retest_by_gap(p, "z_comp1", "z_comp2"); gp <- retest_by_gap(p, "z_prod1", "z_prod2")
      cc <- fit_retest_curve(gc); cp <- fit_retest_curve(gp)
      short <- p[p$gap <= 3, ]
      out <- c(r_comp = cor(p$z_comp1, p$z_comp2), r_prod = cor(p$z_prod1, p$z_prod2),
               r0_comp = unname(cc["r0"]), r0_prod = unname(cp["r0"]), phi_comp = unname(cc["phi"]), phi_prod = unname(cp["phi"]),
               r_comp_short = if (nrow(short) >= 20) cor(short$z_comp1, short$z_comp2) else NA,
               r_prod_short = if (nrow(short) >= 20) cor(short$z_prod1, short$z_prod2) else NA)
      if ("z_comp_rasch1" %in% names(p)) out <- c(out, r_comp_rasch = cor(p$z_comp_rasch1, p$z_comp_rasch2), r_prod_rasch = cor(p$z_prod_rasch1, p$z_prod_rasch2))
      c(out, diff_r = unname(out["r_comp"] - out["r_prod"]), diff_r0 = unname(out["r0_comp"] - out["r0_prod"]),
        diff_short = unname(out["r_comp_short"] - out["r_prod_short"]))
    }
    retest[[inst]] <- summarise_boot(pairs, stat, inst, 1000) %>%
      mutate(language = lang, form = form, median_gap = median(pairs$gap), median_age1 = median(pairs$age1),
             n_short = sum(pairs$gap <= 3), prod_floor_t1 = mean(pairs$z_prod1 == min(pairs$z_prod1)))
    # Retest at short intervals (<= 4 months) by age at first test: where does
    # the comprehension/production ordering change?
    short <- pairs %>% filter(gap <= 4) %>% mutate(age_bin = cut(age1, AGE_BINS, labels = AGE_LABELS))
    if (nrow(short) >= 200) {
      bin_stat <- function(p) unlist(lapply(AGE_LABELS, function(b) {
        q <- p[which(p$age_bin == b), ]
        if (nrow(q) < 30) return(setNames(c(NA, NA, NA), paste0(c("comp|", "prod|", "diff|"), b)))
        rc <- cor(q$z_comp1, q$z_comp2); rp <- cor(q$z_prod1, q$z_prod2)
        setNames(c(rc, rp, rc - rp), paste0(c("comp|", "prod|", "diff|"), b))
      }))
      retest_age[[inst]] <- summarise_boot(short, bin_stat, inst, 1000) %>%
        separate(stat, c("measure", "age_bin"), sep = "\\|") %>%
        left_join(short %>% group_by(age_bin) %>% summarise(n_bin = n(), median_gap = median(gap), kids_bin = n_distinct(child_id), .groups = "drop") %>% mutate(age_bin = as.character(age_bin)), by = "age_bin") %>%
        mutate(language = lang, form = form)
    }
    retest_gap[[inst]] <- bind_rows(
      retest_by_gap(pairs, "z_comp1", "z_comp2", 15) %>% mutate(measure = "Comprehension"),
      retest_by_gap(pairs, "z_prod1", "z_prod2", 15) %>% mutate(measure = "Production")) %>%
      mutate(language = lang, form = form, instrument = inst, .before = 1)
  }
}

# Production benchmarks on WS forms with rich retest data, analysed the same
# way: retest by interval, and short-interval (<= 4 months) retest by age at
# first test. (Mexican Spanish WS also has repeat administrations, but they come
# almost entirely from bilingual samples, so it is not used as a benchmark.)
ws_curves <- list(); ws_gaps <- list(); ws_age <- list()
for (lang in c("English (American)", "Norwegian")) {
  inst <- paste(lang, "WS")
  x <- load_instrument(file.path("data", paste0(slug(lang, "WS"), ".rds")), common, health, drop_datasets = CLINICAL)
  logs[[inst]] <- x$log %>% mutate(instrument = inst, .before = 1)
  say(inst, " (n = ", nrow(x$P), ")")
  sc <- x$admins %>% select(data_id, child_id, age, dataset, date_of_test) %>% mutate(z_prod = normal_scores(rowSums(x$P), x$admins$age))
  pairs <- retest_pairs(sc) %>% filter(gap >= 1, gap <= 14, !is.na(z_prod1), !is.na(z_prod2))
  stat <- function(p) { bg <- retest_by_gap(p, "z_prod1", "z_prod2"); c(fit_retest_curve(bg), r_all = cor(p$z_prod1, p$z_prod2)) }
  ws_curves[[lang]] <- summarise_boot(pairs, stat, inst, 1000) %>% mutate(language = lang, alpha_within = kr20(x$P, x$admins$age))
  ws_gaps[[lang]] <- retest_by_gap(pairs, "z_prod1", "z_prod2", 15) %>% mutate(language = lang, instrument = inst, measure = "Production (WS)")
  short <- pairs %>% filter(gap <= 4) %>% mutate(age_bin = cut(age1, AGE_BINS, labels = AGE_LABELS))
  bin_stat <- function(p) unlist(lapply(AGE_LABELS, function(b) {
    q <- p[which(p$age_bin == b), ]
    setNames(if (nrow(q) < 30) NA_real_ else cor(q$z_prod1, q$z_prod2), paste0("prod_ws|", b))
  }))
  ws_age[[lang]] <- summarise_boot(short, bin_stat, inst, 1000) %>%
    separate(stat, c("measure", "age_bin"), sep = "\\|") %>%
    left_join(short %>% group_by(age_bin) %>% summarise(n_bin = n(), median_gap = median(gap), kids_bin = n_distinct(child_id), .groups = "drop") %>% mutate(age_bin = as.character(age_bin)), by = "age_bin") %>%
    mutate(language = lang, form = "WS")
}

saveRDS(list(
  version = common$version, made = Sys.time(),
  internal = bind_rows(internal), by_age = bind_rows(by_age), retest = bind_rows(retest), retest_gap = bind_rows(retest_gap), retest_age = bind_rows(retest_age),
  ws_curves = bind_rows(ws_curves), ws_gaps = bind_rows(ws_gaps), ws_age = bind_rows(ws_age), logs = bind_rows(logs),
  skipped = tibble(instrument = names(skipped), reason = unlist(skipped))
), "results/crossling.rds")
say("done")
