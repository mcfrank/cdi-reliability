# External validity: do parent-reported comprehension and production relate to
# children's looking-while-listening (LWL) performance in Peekbank?
# Writes results/peekbank.rds (aggregates only).   Rscript R/03_peekbank.R
#
# Inputs:
#  - data/_peekbank_cdi.rds   CDI summary scores from Peekbank 2026.1, with the WG
#    production scores that release lacks for adams_marchman_2018 (R/pull_peekbank.R)
#  - 1_d_sub.Rds / 1_d_trial.Rds from langcog/peekbank-development (the eLife
#    processing-speed paper's pipeline, same release): per-administration and
#    per-trial LWL accuracy (proportion target looking, 200-4000 ms) and
#    reaction time (first distractor-to-target shift, log ms).
source("R/functions.R")
set.seed(2026)
PB_DEV <- Sys.getenv("PEEKBANK_DEV", "~/Projects/peekbank/peekbank-development/cached_intermediates")
pb <- readRDS("data/_peekbank_cdi.rds")
lwl <- readRDS(file.path(PB_DEV, "1_d_sub.Rds")) %>%
  transmute(dataset = dataset_name, subject_id, administration_id, age, n_trials, n_trials_rt,
            acc = long_window_accuracy, log_rt = log_rt)
trials <- readRDS(file.path(PB_DEV, "1_d_trial.Rds"))

# One CDI occasion per child x form x age, then attach to each LWL session the
# closest occasion within one month (as in the eLife pipeline).
occ <- pb$cdi %>% filter(language == "English (American)") %>%
  group_by(subject_id, instrument_type, cdi_age = age, measure) %>% summarise(score = mean(rawscore), .groups = "drop") %>%
  pivot_wider(names_from = measure, values_from = score)
# The unit of analysis is the CDI occasion: LWL sessions that share an occasion
# (some labs ran two or more sessions per visit) are averaged, weighted by trials.
session_cdi <- function(form) lwl %>%
  inner_join(filter(occ, instrument_type == form), by = "subject_id", relationship = "many-to-many") %>%
  mutate(gap = abs(cdi_age - age)) %>% filter(gap <= 1) %>%
  group_by(administration_id) %>% slice_min(gap, n = 1, with_ties = FALSE) %>% ungroup() %>%
  mutate(occasion = paste(form, subject_id, cdi_age))
by_occasion <- function(d) d %>% group_by(dataset, subject_id, occasion, comp, prod) %>%
  summarise(sessions = n(), age = mean(age), acc = weighted.mean(acc, n_trials),
            log_rt = if (all(is.na(log_rt))) NA_real_ else weighted.mean(log_rt, n_trials_rt, na.rm = TRUE),
            n_trials = sum(n_trials), .groups = "drop")
wg_s <- session_cdi("wg"); ws_s <- session_cdi("ws") %>% filter(!is.na(prod))
wg <- by_occasion(wg_s); ws <- by_occasion(ws_s)
MIN_TRIALS <- 8                              # an accuracy score needs at least eight trials
wg <- filter(wg, n_trials >= MIN_TRIALS); ws <- filter(ws, n_trials >= MIN_TRIALS)
paired <- wg %>% filter(!is.na(comp), !is.na(prod))          # both scores from the same form
stopifnot(nrow(paired) == nrow(wg))
ADAMS <- "adams_marchman_2018"               # two CDIs per child and far more LWL trials than the rest

raw_res <- function(x, d) if (n_distinct(d$dataset) > 1) residuals(lm(x ~ dataset * age, data = d)) else residuals(lm(x ~ age, data = d))

paired_stat <- function(d) {
  out <- c()
  for (m in c("acc", "log_rt")) {
    s <- d[!is.na(d[[m]]), ]; sgn <- if (m == "acc") 1 else -1   # faster RT = better
    y <- partial_scores(s[[m]], s) * sgn; cz <- partial_scores(s$comp, s); pz <- partial_scores(s$prod, s)
    rc <- cor(y, cz); rp <- cor(y, pz)
    b <- coef(lm(scale(y) ~ scale(cz) + scale(pz)))
    out <- c(out, setNames(c(rc, rp, rc - rp, b[2], b[3], cor(raw_res(s[[m]], s) * sgn, raw_res(s$comp, s)), cor(raw_res(s[[m]], s) * sgn, raw_res(s$prod, s))),
                           paste0(c("r_comp_", "r_prod_", "diff_", "beta_comp_", "beta_prod_", "rawr_comp_", "rawr_prod_"), m)))
  }
  c(out, r_comp_prod = cor(partial_scores(d$comp, d), partial_scores(d$prod, d)))
}
single_stat <- function(v) function(d) {
  out <- c()
  for (m in c("acc", "log_rt")) { s <- d[!is.na(d[[m]]), ]; sgn <- if (m == "acc") 1 else -1
    out <- c(out, setNames(cor(partial_scores(s[[m]], s) * sgn, partial_scores(s[[v]], s)), paste0("r_", v, "_", m))) }
  out
}
message("paired WG: ", nrow(paired), " occasions")
young <- paired %>% filter(age < 17); old <- paired %>% filter(age >= 17)
paired_res <- bind_rows(
  boot_subjects(paired, paired_stat, "All ages (6-21 months)"),
  boot_subjects(young, paired_stat, "Under 17 months"),
  boot_subjects(old, paired_stat, "17-21 months"),
  boot_subjects(filter(paired, dataset != ADAMS), paired_stat, "Without adams_marchman_2018"),
  boot_subjects(filter(paired, dataset == ADAMS), paired_stat, "adams_marchman_2018 only"))

# Per-dataset correlations (age partialled within dataset), no intervals: small n.
by_dataset <- paired %>% group_by(dataset) %>% group_modify(~{
  d <- mutate(.x, dataset = .y$dataset); st <- if (nrow(d) >= 20) paired_stat(d) else rep(NA_real_, 15)
  tibble(n = nrow(d), children = n_distinct(d$subject_id), age_min = min(d$age), age_max = max(d$age), median_trials = median(d$n_trials),
         prod_zero = mean(d$prod == 0), comp_median = median(d$comp), prod_median = median(d$prod),
         r_comp_acc = st["r_comp_acc"], r_prod_acc = st["r_prod_acc"], r_comp_rt = st["r_comp_log_rt"], r_prod_rt = st["r_prod_log_rt"]) }) %>% ungroup()

# Production on WS (different, mostly older sessions).
ws_res <- bind_rows(
  boot_subjects(ws, single_stat("prod"), "WS production, all ages"),
  boot_subjects(ws %>% filter(age < 22), single_stat("prod"), "WS production, under 22 months"),
  boot_subjects(ws %>% filter(age >= 22), single_stat("prod"), "WS production, 22 months and older"))
other_sets <- ws %>% group_by(dataset) %>%
  summarise(form = "WS (production)", n = n(), children = n_distinct(subject_id), age_min = min(age), age_max = max(age), .groups = "drop")

# How reliable is the criterion itself? Split-half reliability of LWL accuracy
# (random halves of each session's trials), age and dataset partialled.
lwl_rel <- function(d, sessions, n_splits = 50) {
  key <- sessions %>% filter(occasion %in% d$occasion) %>% select(administration_id, occasion)
  tr <- trials %>% ungroup() %>% filter(!is.na(long_window_accuracy)) %>% select(administration_id, a = long_window_accuracy) %>% inner_join(key, by = "administration_id")
  mean(vapply(seq_len(n_splits), function(i) {
    h <- tr %>% group_by(occasion) %>% mutate(half = sample(rep(1:2, length.out = n()))) %>%
      group_by(occasion, half) %>% summarise(a = mean(a), .groups = "drop") %>% pivot_wider(names_from = half, values_from = a, names_prefix = "h") %>%
      inner_join(d %>% select(occasion, dataset, age), by = "occasion") %>% filter(!is.na(h1), !is.na(h2))
    spearman_brown(cor(partial_scores(h$h1, h), partial_scores(h$h2, h)))
  }, numeric(1)))
}
criterion_reliability <- tibble(sample = c("WG paired occasions", "WS occasions", "adams_marchman_2018 only", "Without adams_marchman_2018"),
                                split_half = c(lwl_rel(paired, wg_s), lwl_rel(ws, ws_s), lwl_rel(filter(paired, dataset == ADAMS), wg_s),
                                               lwl_rel(filter(paired, dataset != ADAMS), wg_s)))

saveRDS(list(release = pb$release, made = Sys.time(),
             paired = paired_res, by_dataset = by_dataset, ws = ws_res, other_sets = other_sets,
             criterion_reliability = criterion_reliability,
             n = c(paired = nrow(paired), paired_children = n_distinct(paired$subject_id), ws = nrow(ws), ws_children = n_distinct(ws$subject_id),
                   paired_median_age = median(paired$age), paired_median_trials = median(paired$n_trials), paired_prod_zero = mean(paired$prod == 0),
                   paired_sessions = sum(paired$sessions), ws_sessions = sum(ws$sessions), min_trials = MIN_TRIALS)),
        "results/peekbank.rds")
message("done")
