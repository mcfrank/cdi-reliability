# CDI reliability: comprehension vs production

> **AI-generated.** The code, report and this README were written by Claude Fable 5.2
> (Anthropic) at Mike Frank's direction, December 2026. Not yet reviewed line by line
> by a human. Do not cite.

**Question.** Is parent-reported production on the MacArthur-Bates CDI more reliable
than parent-reported comprehension?

**Answer in one line.** It depends on age: production is the more stable score from
about 18 months; before about 15 months comprehension is. Internal consistency is at
ceiling (~.99) for both. See `report.html` (render `report.qmd`).

## Layout

| Path | What it is |
|---|---|
| `report.qmd` | The report. Reads only `results/*.rds`, so it renders in seconds. |
| `R/pull_data.R` | Pulls item-level data from Wordbank (Redivis) at a pinned version into `data/` (gitignored). Needs `REDIVIS_API_TOKEN`. |
| `R/functions.R` | Estimators (KR-20, split-half, IRT marginal reliability, retest curves, bootstrap) and the shared loading/exclusion function. |
| `R/01_english.R` | American English analyses -> `results/english.rds` (~20 min; IRT fits are cached in `data/`). |
| `R/02_crossling.R` | Every WG-type instrument in every language, plus WS production benchmarks -> `results/crossling.rds` (~10 min). |
| `tests/test_functions.R` | Simulation tests: each estimator must recover a reliability known by construction. |

## Reproduce

```bash
Rscript R/pull_data.R              # once; ~10 min
Rscript tests/test_functions.R
Rscript R/01_english.R
Rscript R/02_crossling.R
quarto render report.qmd
```

R packages: `wordbankr` (>= 2.0, with the `redivis` client), `dplyr`, `tidyr`, `mirt`,
`ggplot2`, `knitr`, `testthat`. If the machine has an `renv` autoloader that interferes,
prefix commands with `RENV_CONFIG_AUTOLOADER_ENABLED=FALSE`.

## Data and privacy

Wordbank data are de-identified and public. `data/` is not committed; `results/` holds
aggregates only (no child-level rows). `child_id` values are not stable across Wordbank
versions, so nothing here should be joined to another version by `child_id`.

## Key analytic choices (see the report's "What a human should check")

- Everything is computed among same-age children (within age month).
- Exclusions: out-of-range ages, recorded health conditions, datasets with corrupt
  item data (automatic rule), incomplete forms; the Edgin (Down syndrome study)
  datasets are dropped in full.
- Retest correlations use within-age normal scores; zero-interval reliability is
  extrapolated with r(gap) = r0 * phi^gap where enough intervals exist.
