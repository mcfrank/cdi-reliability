# How strongly are comprehension and production related? Same-form correlation of
# the two sum scores among same-age children, for every instrument with both
# measures that R/02_crossling.R analysed. Writes results/overlap.rds
# (aggregates only).   Rscript R/04_overlap.R
#
# "Understands" includes every word the child says, so part of the correlation is
# built in. `r_only` therefore also correlates production with the number of words
# understood but NOT said. That version errs the other way: each word a child
# starts to say leaves the count.
source("R/functions.R")
set.seed(2026)
common <- readRDS("data/_common.rds"); health <- readRDS("data/_health.rds")
slug <- function(language, form) gsub("[^a-z0-9]+", "_", tolower(paste(language, form)))
CLINICAL <- c("Edgin__English (American)_WG", "Edgin__English (American)_WS")   # see R/01_english.R
N_BOOT <- 1000
instruments <- readRDS("results/crossling.rds")$internal %>% distinct(language, form, instrument)

by_instrument <- list(); english_by_age <- english_by_dataset <- NULL
for (i in seq_len(nrow(instruments))) {
  inst <- instruments$instrument[i]
  x <- load_instrument(file.path("data", paste0(slug(instruments$language[i], instruments$form[i]), ".rds")), common, health, drop_datasets = CLINICAL)
  comp <- rowSums(x$U); prod <- rowSums(x$P); only <- comp - prod; age <- x$admins$age; child <- x$admins$child_id
  stat <- function(r) c(r = within_cor(comp[r], prod[r], age[r]), rho = within_cor(comp[r], prod[r], age[r], "spearman"),
                        rho_only = within_cor(only[r], prod[r], age[r], "spearman"))
  est <- stat(seq_along(age)); b <- replicate(N_BOOT, stat(boot_rows(child)))
  lim <- apply(b, 1, ci)
  by_instrument[[inst]] <- tibble(instrument = inst, language = instruments$language[i], n = length(age), age_min = min(age), age_max = max(age),
    prod_zero = mean(prod == 0), pooled_r = cor(comp, prod),
    r = est["r"], r_lo = lim[1, "r"], r_hi = lim[2, "r"], rho = est["rho"], rho_lo = lim[1, "rho"], rho_hi = lim[2, "rho"],
    rho_only = est["rho_only"], rho_only_lo = lim[1, "rho_only"], rho_only_hi = lim[2, "rho_only"])
  if (inst == "English (American) WG") {
    english_by_age <- bind_rows(lapply(sort(unique(age)), function(a) {
      k <- which(age == a); s <- function(r) c(cor(comp[r], prod[r], method = "spearman"), cor(only[r], prod[r], method = "spearman"))
      e <- s(k); bb <- replicate(N_BOOT, s(k[boot_rows(child[k])])); l <- apply(bb, 1, ci)
      tibble(age = a, n = length(k), prod_zero = mean(prod[k] == 0), rho = e[1], lo = l[1, 1], hi = l[2, 1], rho_only = e[2], only_lo = l[1, 2], only_hi = l[2, 2])
    }))
    # Which studies contribute changes with age, so also by dataset (30+ children).
    english_by_dataset <- tibble(dataset = x$admins$dataset, age, comp, prod, only) %>% group_by(age, dataset) %>% filter(n() >= 30) %>%
      summarise(n = n(), rho = cor(comp, prod, method = "spearman"), rho_only = cor(only, prod, method = "spearman"), .groups = "drop")
  }
  message(inst, ": r = ", round(est["r"], 2))
}
by_instrument <- bind_rows(by_instrument)
saveRDS(list(version = common$version, made = Sys.time(), by_instrument = by_instrument, english_by_age = english_by_age, english_by_dataset = english_by_dataset), "results/overlap.rds")
message("done: ", nrow(by_instrument), " instruments, ", n_distinct(by_instrument$language), " languages")
