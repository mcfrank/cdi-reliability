# Simulation tests: each estimator must recover a reliability that is known by
# construction. Run with:  Rscript tests/test_functions.R
suppressMessages(library(testthat))
source("R/functions.R")
set.seed(1)

# Rasch data: N children in age groups whose mean ability rises with age, so
# pooled reliability is inflated by age but within-age reliability is not.
sim_rasch <- function(theta, delta) {
  p <- plogis(outer(theta, delta, "-"))
  matrix(runif(length(p)) < p, nrow = length(theta))
}
N <- 3000; k <- 120
age <- sample(10:15, N, replace = TRUE)
theta <- rnorm(N, mean = (age - 12.5) * 0.8, sd = 1)
delta <- rnorm(k, 0, 1.5)
M1 <- sim_rasch(theta, delta); M2 <- sim_rasch(theta, delta)   # two parallel forms

# "True" reliabilities: correlation between parallel forms, pooled and within age.
true_pooled <- cor(rowSums(M1), rowSums(M2))
true_within <- cor(center_within(rowSums(M1), age), center_within(rowSums(M2), age))

test_that("center_within removes group means for vectors and matrices", {
  expect_lt(max(abs(tapply(center_within(theta, age), age, mean))), 1e-10)
  expect_lt(max(abs(rowsum(center_within(M1 + 0, age), age))), 1e-8)
})

test_that("KR-20 and split-half recover parallel-forms reliability", {
  expect_equal(kr20(M1), true_pooled, tolerance = 0.01)
  expect_equal(split_half(M1, n_splits = 50), true_pooled, tolerance = 0.01)
  expect_equal(kr20(M1, age), true_within, tolerance = 0.015)
  expect_equal(split_half(M1, age, n_splits = 50), true_within, tolerance = 0.015)
  expect_gt(true_pooled, true_within)   # age variance inflates pooled reliability
})

test_that("Spearman-Brown is self-consistent", {
  expect_equal(spearman_brown(spearman_brown(0.6, 2), 0.5), 0.6)
})

test_that("IRT empirical reliability matches squared correlation with true ability", {
  fit <- fit_irt(M1, "Rasch")
  expect_true(fit$converged)
  expect_equal(empirical_reliability(fit$theta, fit$se), cor(fit$theta, theta)^2, tolerance = 0.02)
  r_within_true <- cor(center_within(fit$theta, age), center_within(theta, age))^2
  expect_equal(empirical_reliability(fit$theta, fit$se, age), r_within_true, tolerance = 0.03)
})

test_that("retest curve recovers zero-interval reliability and monthly stability", {
  n <- 4000; rel <- 0.8; phi <- 0.95
  d <- bind_rows(lapply(seq_len(n), function(i) {
    ages <- sort(sample(16:30, 3)); tr <- numeric(3); tr[1] <- rnorm(1)
    for (j in 2:3) { s <- phi^(ages[j] - ages[j - 1]); tr[j] <- s * tr[j - 1] + sqrt(1 - s^2) * rnorm(1) }
    tibble(child_id = i, data_id = i * 10 + 1:3, age = ages,
           x = sqrt(rel) * tr + sqrt(1 - rel) * rnorm(3))
  }))
  d$z <- normal_scores(d$x, d$age)
  bg <- retest_by_gap(retest_pairs(d), "z1", "z2")
  est <- fit_retest_curve(bg)
  expect_equal(unname(est["r0"]), rel, tolerance = 0.03)
  expect_equal(unname(est["phi"]), phi, tolerance = 0.01)
})

test_that("normal scores are standard normal within age and NA for sparse ages", {
  z <- normal_scores(c(rexp(500), 1, 2), c(rep(1, 500), 2, 2))
  expect_equal(mean(z[1:500]), 0, tolerance = 1e-6)
  expect_true(all(is.na(z[501:502])))
})
test_that("updated (carried-forward) forms are told apart from independent ones", {
  n <- 300; k <- 200
  th <- rnorm(n); d <- rnorm(k, 0, 1.5)
  t1 <- sim_rasch(th, d)
  indep <- sim_rasch(th + 0.8, d)                 # fresh form at the second test
  upd <- t1 | sim_rasch(th + 0.8, d)              # previous form with additions
  M <- rbind(t1, indep, t1, upd)
  pairs <- tibble(row1 = c(1:n, 2 * n + 1:n), row2 = c(n + 1:n, 3 * n + 1:n), gap = 3,
                  dataset1 = rep(c("fresh", "carried"), each = n))
  cl <- classify_retest_datasets(pairs, M)
  expect_equal(cl$forms[cl$dataset == "fresh"], "independent")
  expect_equal(cl$forms[cl$dataset == "carried"], "updated")
})

test_that("rank-based split-half is lower than Pearson when most children are at floor", {
  th <- rnorm(2000, -4, 1)
  M <- sim_rasch(th, rnorm(150, 0, 1.5))
  expect_lt(split_half(M, n_splits = 20, method = "spearman"), split_half(M, n_splits = 20))
})
test_that("partial scores remove dataset and age confounds and recover a known correlation", {
  n <- 3000
  d <- tibble(dataset = rep(c("a", "b", "c"), each = n / 3), age = runif(n, 12, 20), subject_id = seq_len(n), log_rt = 0)
  shift <- c(a = 0, b = 5, c = -3)[d$dataset]
  u <- rnorm(n); v <- 0.5 * u + sqrt(1 - 0.25) * rnorm(n)        # true partial r = .5
  x <- u + 0.6 * d$age + shift; y <- v + 0.9 * d$age - shift       # age and dataset inflate the raw r
  expect_gt(abs(cor(x, y) - 0.5), 0.2)                             # the raw correlation is badly confounded
  expect_equal(cor(partial_scores(x, d), partial_scores(y, d)), 0.5, tolerance = 0.05)
  b <- boot_subjects(d[1:600, ] %>% mutate(x = x[1:600], y = y[1:600]), function(s) c(r = cor(partial_scores(s$x, s), partial_scores(s$y, s))), "sim", n_boot = 200)
  expect_true(b$lo < 0.5 && b$hi > 0.5)
})
test_that("within-age correlation recovers a known value that pooling over ages inflates", {
  n <- 6000; age <- rep(8:18, length.out = n)
  u <- rnorm(n); v <- 0.5 * u + sqrt(0.75) * rnorm(n)                # true same-age r = .5
  x <- u + age; y <- v + age
  expect_gt(cor(x, y), 0.8)
  expect_equal(within_cor(x, y, age), 0.5, tolerance = 0.06)
  expect_equal(within_cor(exp(x), y, age, "spearman"), within_cor(x, y, age, "spearman"))   # ranks ignore the scale
  expect_equal(within_cor(x, y, age, "spearman"), 6 / pi * asin(0.25), tolerance = 0.06)     # bivariate-normal rho for r = .5
})
cat("all tests passed\n")
