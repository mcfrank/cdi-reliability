# Pull item-level CDI data from Wordbank (Redivis) at a pinned version and cache
# one compact file per instrument in data/ (gitignored).
#   Rscript R/pull_data.R "English (American)"        # one language
#   Rscript R/pull_data.R                              # every WG-type instrument + WS for retest languages
# Needs REDIVIS_API_TOKEN. Each cache file holds: admins (one row per
# administration), items (word items), and logical matrices P (produces) and
# U (understands; NULL where the form has no comprehension), admins x items.

suppressMessages({library(wordbankr); library(dplyr); library(tidyr)})
WB_VERSION <- "v3.4"
dir.create("data", showWarnings = FALSE)

slug <- function(language, form) gsub("[^a-z0-9]+", "_", tolower(paste(language, form)))

pull_instrument <- function(language, form, admins, items) {
  out <- file.path("data", paste0(slug(language, form), ".rds"))
  if (file.exists(out)) return(invisible(out))
  it <- items %>% filter(.data$language == !!language, .data$form == !!form, item_kind == "word")
  d <- get_instrument_data(language, form, items = it$item_id, version = WB_VERSION)
  if (is.null(d) || nrow(d) == 0) { message("no data: ", language, " ", form); return(invisible(NULL)) }
  d$data_id <- as.numeric(d$data_id)
  ad <- admins %>% mutate(data_id = as.numeric(data_id)) %>%
    filter(.data$language == !!language, .data$form == !!form, data_id %in% d$data_id) %>% arrange(data_id)
  to_mat <- function(col) {
    m <- d %>% select(data_id, item_id, v = all_of(col)) %>%
      pivot_wider(names_from = item_id, values_from = v)
    m <- m[match(ad$data_id, m$data_id), ]
    stopifnot(!anyNA(m$data_id), nrow(m) == nrow(ad))
    as.matrix(m[, it$item_id[it$item_id %in% names(m)]])
  }
  P <- to_mat("produces")
  U <- if (all(is.na(d$understands))) NULL else to_mat("understands")
  saveRDS(list(language = language, form = form, version = WB_VERSION,
               admins = ad, items = it, P = P, U = U), out)
  message(sprintf("%-28s %-12s %6d admins x %4d items%s", language, form, nrow(P), ncol(P),
                  if (is.null(U)) "" else "  (+ comprehension)"))
  invisible(out)
}

args <- commandArgs(trailingOnly = TRUE)
instruments <- get_instruments(version = WB_VERSION)
admins <- get_administration_data(filter_age = FALSE, include_demographic_info = TRUE, version = WB_VERSION)
items <- get_item_data(version = WB_VERSION)
saveRDS(list(instruments = instruments, admins = admins, version = WB_VERSION), "data/_common.rds")

# data_ids of administrations with any recorded health condition, which
# load_instrument() excludes. Only the ids are kept, not the conditions.
health <- get_administration_data(filter_age = FALSE, include_health_conditions = TRUE, version = WB_VERSION)
has_condition <- vapply(health$health_conditions, function(x) if (is.data.frame(x)) nrow(x) > 0 else length(x) > 0 && !all(is.na(x)), logical(1))
saveRDS(as.numeric(health$data_id[has_condition]), "data/_health.rds")
message(sum(has_condition), " administrations with a recorded health condition")

# Default: every WG-type instrument (comprehension + production), plus WS for the
# languages used as production retest benchmarks.
WS_LANGS <- c("English (American)", "Norwegian", "Spanish (Mexican)")
todo <- instruments %>% select(language, form, form_type) %>%
  filter(form_type == "WG" | (form == "WS" & language %in% WS_LANGS))
if (length(args)) todo <- instruments %>% select(language, form, form_type) %>% filter(language %in% args)
for (i in seq_len(nrow(todo))) {
  tryCatch(pull_instrument(todo$language[i], todo$form[i], admins, items),
           error = function(e) message("FAILED ", todo$language[i], " ", todo$form[i], ": ", conditionMessage(e)))
}
