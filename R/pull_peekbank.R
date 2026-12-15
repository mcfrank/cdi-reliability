# Pull CDI summary scores (with instrument type) and the administration table
# from Peekbank release 2026.1 into data/_peekbank_cdi.rds (gitignored).
#   Rscript R/pull_peekbank.R        (needs REDIVIS_API_TOKEN)
# The release is named by its Redivis tag because peekbankr 0.4.0 cannot resolve
# release names now that the dataset has v2.x tags (release_map() assumes v1.N).
#
# Peekbank's import of adams_marchman_2018 keeps one score per form and so drops
# WG production. It is restored here from the lab's raw file, which is public:
#   https://osf.io/download/2dpn6/   (Adams_2019_CDIs.xlsx, OSF project pr6wu)
# Save it and set ADAMS_CDI to its path if it is not at the default below.
suppressMessages({library(peekbankr); library(dplyr); library(tidyr)})
con <- structure(list(release = "2026.1", tag = "v1.4"), class = "peekbank_connection")
subjects <- unpack_aux_data(collect(get_subjects(connection = con)))
cdi <- subjects %>% unnest(subject_aux_data) %>% filter(!is.na(cdi_responses)) %>% unnest(cdi_responses) %>%
  select(subject_id, lab_subject_id, language, instrument_type, measure, rawscore, age)
administrations <- collect(get_administrations(connection = con)) %>% select(administration_id, subject_id, dataset_name, age)

ADAMS_CDI <- Sys.getenv("ADAMS_CDI", "~/Projects/peekbank-datapage/migration/osf_mirror/adams_marchman_2018/raw_data/Adams_2019_CDIs.xlsx")
stopifnot("ADAMS_CDI is missing or not the expected file" = identical(unname(tools::md5sum(path.expand(ADAMS_CDI))), "f63d7525a1f83d1095f23216d530a0ae"))
raw <- readxl::read_excel(ADAMS_CDI)
raw <- bind_rows(lapply(c("WG16", "WG18"), function(v) tibble(
  lab_subject_id = as.character(raw[["Subject #"]]), age = as.numeric(raw[[paste0(v, "Age")]]),
  raw_comp = as.numeric(raw[[paste0(v, "Comp")]]), raw_prod = as.numeric(raw[[paste0(v, "Prod")]])))) %>% filter(!is.na(raw_prod))
adams_ids <- unique(administrations$subject_id[administrations$dataset_name == "adams_marchman_2018"])
adams_wg <- cdi %>% filter(subject_id %in% adams_ids, instrument_type == "wg")
# If a later release has the production scores, this fix must be removed, not applied twice.
stopifnot("Peekbank now has Adams WG production" = !any(adams_wg$measure == "prod"))
adams_prod <- adams_wg %>% left_join(raw, by = c("lab_subject_id", "age"), relationship = "one-to-one")
stopifnot("raw file does not line up with Peekbank" =
            nrow(adams_prod) == nrow(raw) && !anyNA(adams_prod$raw_prod) && all(adams_prod$raw_comp == adams_prod$rawscore))
cdi <- bind_rows(cdi, adams_prod %>% mutate(measure = "prod", rawscore = raw_prod)) %>%
  select(subject_id, language, instrument_type, measure, rawscore, age)     # no lab identifiers kept
message("restored ", nrow(adams_prod), " Adams WG production scores")
saveRDS(list(cdi = cdi, administrations = administrations, release = con$release, tag = con$tag), "data/_peekbank_cdi.rds")
message(nrow(cdi), " CDI records for ", n_distinct(cdi$subject_id), " children; ", nrow(administrations), " administrations")
