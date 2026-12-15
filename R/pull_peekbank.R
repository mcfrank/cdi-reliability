# Pull CDI summary scores (with instrument type) and the administration table
# from Peekbank release 2026.1 into data/_peekbank_cdi.rds (gitignored).
#   Rscript R/pull_peekbank.R        (needs REDIVIS_API_TOKEN)
# The release is named by its Redivis tag because peekbankr 0.4.0 cannot resolve
# release names now that the dataset has v2.x tags (release_map() assumes v1.N).
suppressMessages({library(peekbankr); library(dplyr); library(tidyr)})
con <- structure(list(release = "2026.1", tag = "v1.4"), class = "peekbank_connection")
subjects <- unpack_aux_data(collect(get_subjects(connection = con)))
cdi <- subjects %>% unnest(subject_aux_data) %>% filter(!is.na(cdi_responses)) %>% unnest(cdi_responses) %>%
  select(subject_id, language, instrument_type, measure, rawscore, age)     # no lab identifiers kept
administrations <- collect(get_administrations(connection = con)) %>% select(administration_id, subject_id, dataset_name, age)
saveRDS(list(cdi = cdi, administrations = administrations, release = con$release, tag = con$tag), "data/_peekbank_cdi.rds")
message(nrow(cdi), " CDI records for ", n_distinct(cdi$subject_id), " children; ", nrow(administrations), " administrations")
