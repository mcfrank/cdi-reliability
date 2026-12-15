# CDI reliability: comprehension vs production

> **AI-generated.** The code, report and this README were written by Claude Fable 5.2
> (Anthropic) at Mike Frank's direction, December 2026. Not yet reviewed line by line
> by a human. Do not cite.

**Question.** Is parent-reported production on the MacArthur-Bates CDI more reliable
than parent-reported comprehension?

**Answer in one line.** Not in these data. Both scores are at ceiling on internal
consistency (~.99 among same-age children). On independently completed repeat forms,
comprehension is at least as stable as production from 8 to about 18 months; after
that there are no usable comprehension retest data. See `report.html` (render
`report.qmd`).

**Watch out for updated forms.** In four longitudinal datasets (Smith WS x2, Floccia
longitudinal Oxford CDI, Tsuji Japanese WG) the second form appears to be an update of
the first (words are almost never lost between occasions), so correlations between
occasions are not retest reliabilities. `classify_retest_datasets()` in
`R/functions.R` detects this; the report's main results exclude those datasets.

## Layout

| Path | What it is |
|---|---|
| `report.qmd` | The report. Reads only `results/*.rds`, so it renders in seconds. |
| `R/pull_data.R` | Pulls item-level data from Wordbank (Redivis) at a pinned version into `data/` (gitignored), plus the list of administrations with a recorded health condition. Needs `REDIVIS_API_TOKEN`. |
| `R/functions.R` | Estimators (KR-20, split-half, IRT marginal reliability, retest curves, bootstrap) and the shared loading/exclusion function. |
| `R/01_english.R` | American English analyses -> `results/english.rds` (~20 min; IRT fits are cached in `data/`). |
| `R/02_crossling.R` | Every WG-type instrument in every language, plus WS production benchmarks -> `results/crossling.rds` (~10 min). |
| `R/pull_peekbank.R` | Pulls CDI summary scores and the administration table from Peekbank release 2026.1 (Redivis) into `data/`, and adds the WG production scores that release lacks for `adams_marchman_2018` from the lab's raw file ([Adams_2019_CDIs.xlsx](https://osf.io/download/2dpn6/), public on OSF; set `ADAMS_CDI` to its path). No lab identifiers are kept. |
| `R/03_peekbank.R` | External validity: comprehension and production against looking-while-listening accuracy and speed -> `results/peekbank.rds` (~2 min). Reads the processed LWL files from a local clone of `langcog/peekbank-development` (`cached_intermediates/1_d_sub.Rds`, `1_d_trial.Rds`); set `PEEKBANK_DEV` to that folder if it is not at `~/Projects/peekbank/peekbank-development/cached_intermediates`. |
| `R/04_overlap.R` | Same-age correlation between comprehension and production on every instrument -> `results/overlap.rds`. Run after `R/02_crossling.R`, which defines the instrument list. |
| `tests/test_functions.R` | Simulation tests: each estimator must recover a reliability known by construction. |

## Reproduce

```bash
Rscript R/pull_data.R              # once; ~10 min
Rscript tests/test_functions.R
Rscript R/01_english.R
Rscript R/02_crossling.R
Rscript R/pull_peekbank.R          # once
Rscript R/03_peekbank.R
Rscript R/04_overlap.R
quarto render report.qmd
```

R packages: `wordbankr` (>= 2.0, with the `redivis` client), `dplyr`, `tidyr`, `mirt`,
`ggplot2`, `knitr`, `readxl`, `peekbankr`, `testthat`. If the machine has an `renv` autoloader that interferes,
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
- Retest correlations use within-age normal scores, on independently completed forms
  only; zero-interval reliability is extrapolated with r(gap) = r0 * phi^gap where
  enough intervals exist.

## Published copy

<https://mcfrank.quarto.pub/is-parent-reported-production-more-reliable-than-comprehension-706b/>
(public to anyone with the link). To update it at the same address, which is recorded in `_publish.yml`:

```bash
quarto publish quarto-pub report.qmd --no-prompt
```
