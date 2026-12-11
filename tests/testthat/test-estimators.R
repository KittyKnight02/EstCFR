# Known-answer tests for the estimators and their confidence intervals.

est <- function(d, method, ...) estimate_cfr(d, method, dataset_type = "linelist", ...)

# ---- naive and resolved ------------------------------------------------------------

test_that("naive and resolved on count data are D/C and D/(D+R)", {
  d <- counts_cumulative()
  last <- d[nrow(d), ]
  expect_equal(estimate_cfr(d, "naive")$cfr, last$deaths_total / last$cases_total)
  expect_equal(estimate_cfr(d, "resolved")$cfr,
               last$deaths_total / (last$deaths_total + last$recoveries_total))
})

test_that("naive and resolved on a linelist use only what is known by the time point", {
  d <- make_unresolved(linelist_mixed(60), 10)
  tp <- as.Date("2014-03-20")
  known_cases <- d$start_date <= tp
  known_death <- !is.na(d$event) & d$event == "death" & !is.na(d$outcome_date) & d$outcome_date <= tp
  known_rec <- !is.na(d$event) & d$event == "recovery" & !is.na(d$outcome_date) & d$outcome_date <= tp
  expect_equal(est(d, "naive", time_points = tp)$cfr, sum(known_death) / sum(known_cases))
  expect_equal(est(d, "resolved", time_points = tp)$cfr,
               sum(known_death) / (sum(known_death) + sum(known_rec)))
})

test_that("Clopper-Pearson interval matches binom.test", {
  d <- counts_cumulative()
  last <- d[nrow(d), ]
  r <- estimate_cfr(d, "naive", CI_method = "clopper_pearson")
  ci <- binom.test(last$deaths_total, last$cases_total)$conf.int
  expect_equal(c(r$ci_lower, r$ci_upper), as.numeric(ci), tolerance = 1e-8)
  r2 <- estimate_cfr(d, "resolved", CI_method = "clopper_pearson")
  ci2 <- binom.test(last$deaths_total, last$deaths_total + last$recoveries_total)$conf.int
  expect_equal(c(r2$ci_lower, r2$ci_upper), as.numeric(ci2), tolerance = 1e-8)
})

test_that("Jeffreys interval is the Beta(x + 0.5, n - x + 0.5) quantile interval", {
  d <- counts_cumulative()
  last <- d[nrow(d), ]
  x <- last$deaths_total; n <- last$cases_total
  r <- estimate_cfr(d, "naive", CI_method = "jeffreys")
  expect_equal(c(r$ci_lower, r$ci_upper),
               qbeta(c(0.025, 0.975), x + 0.5, n - x + 0.5), tolerance = 1e-10)
  r90 <- estimate_cfr(d, "naive", CI_method = "jeffreys", alpha = 0.1)
  expect_equal(c(r90$ci_lower, r90$ci_upper),
               qbeta(c(0.05, 0.95), x + 0.5, n - x + 0.5), tolerance = 1e-10)
  expect_gt(r$ci_lower, estimate_cfr(d, "naive")$ci_lower)   # narrower than Clopper-Pearson
})

test_that("Jeffreys interval has limit 0 when x = 0 and 1 when x = n", {
  none <- data.frame(date = as.Date("2014-06-01") + 0:2, cases_total = c(5, 8, 12),
                     deaths_total = c(0, 0, 0))
  r <- estimate_cfr(none, "naive", CI_method = "jeffreys")
  expect_equal(r$cfr, 0)
  expect_equal(r$ci_lower, 0)
  everyone <- data.frame(date = as.Date("2014-06-01") + 0:2, cases_total = c(5, 8, 12),
                         deaths_total = c(5, 8, 12))
  r2 <- estimate_cfr(everyone, "naive", CI_method = "jeffreys")
  expect_equal(r2$cfr, 1)
  expect_equal(r2$ci_upper, 1)
})

test_that("alpha controls the width of the interval", {
  d <- counts_cumulative()
  w95 <- diff(unlist(estimate_cfr(d, "naive", alpha = 0.05)[c("ci_lower", "ci_upper")]))
  w90 <- diff(unlist(estimate_cfr(d, "naive", alpha = 0.10)[c("ci_lower", "ci_upper")]))
  expect_lt(w90, w95)
})

# ---- delay-adjusted ----------------------------------------------------------------

test_that("delay-adjusted on count data is deaths over expected known outcomes", {
  d <- counts_cumulative()
  daily <- diff(c(0, d$cases_total))
  ages <- as.numeric(max(d$date) - d$date)
  expected_known <- sum(daily * gamma_delay(ages))
  deaths <- d$deaths_total[nrow(d)]
  r <- estimate_cfr(d, "delay_adjusted", delay_dist = gamma_delay)
  expect_equal(r$cfr, deaths / round(expected_known), tolerance = 2e-4)   # 1e-4 grid
  expect_lte(r$ci_lower, r$cfr)
  expect_gte(r$ci_upper, r$cfr)
})

test_that("delay-adjusted gives the same answer whether or not reporting days are skipped", {
  full <- counts_cumulative()
  skipped <- full[c(1, 2, 5, 6, 10), ]
  # the same series with the skipped days filled by carrying the totals forward
  filled <- full
  for (i in setdiff(seq_len(nrow(full)), c(1, 2, 5, 6, 10))) {
    filled[i, c("cases_total", "deaths_total", "recoveries_total")] <-
      filled[i - 1, c("cases_total", "deaths_total", "recoveries_total")]
  }
  a <- estimate_cfr(skipped, "delay_adjusted", delay_dist = gamma_delay)
  b <- estimate_cfr(filled, "delay_adjusted", delay_dist = gamma_delay)
  expect_equal(a$cfr, b$cfr)
})

test_that("delay-adjusted on a linelist fits the delay when none is given", {
  d <- make_unresolved(linelist_mixed(90), 10)
  r <- est(d, "delay_adjusted")
  expect_false(is.na(r$cfr))
  expect_gte(r$cfr, 0)
  expect_lte(r$cfr, 1)
  # supplying the delay explicitly is used as given
  r2 <- est(d, "delay_adjusted", delay_dist = function(x) pgamma(x, shape = 4, scale = 3))
  expect_gt(r2$cfr, r$cfr)    # a longer delay means fewer known outcomes, so a higher CFR
})

test_that("delay-adjusted returns NA with a warning if deaths clearly exceed expected outcomes", {
  d <- counts_cumulative()
  never <- function(x) rep(0.01, length(x))     # almost no outcomes known
  expect_warning(r <- estimate_cfr(d, "delay_adjusted", delay_dist = never),
                 "exceed expected known outcomes")
  expect_true(is.na(r$cfr))
})

# ---- competing risks ---------------------------------------------------------------

survfit_death <- function(d, conf_type) {
  tp <- max(d$outcome_date, na.rm = TRUE)
  end <- d$outcome_date
  end[is.na(end)] <- tp
  time <- as.numeric(end - d$start_date)
  status <- factor(ifelse(is.na(d$event), "cens", d$event),
                   levels = c("cens", "death", "recovery"))
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, conf.type = conf_type)
  k <- nrow(fit$pstate)
  c(est = unname(fit$pstate[k, 2]), lower = unname(fit$lower[k, 2]),
    upper = unname(fit$upper[k, 2]))
}

test_that("competing-risks estimate and intervals match survival::survfit", {
  skip_if_not_installed("survival")
  d <- make_unresolved(linelist_mixed(90), 20)
  plain <- est(d, "competing_risks", CI_method = "plain")
  ref <- survfit_death(d, "plain")
  expect_equal(plain$cfr, unname(ref["est"]), tolerance = 1e-8)
  expect_equal(c(plain$ci_lower, plain$ci_upper), unname(ref[c("lower", "upper")]), tolerance = 1e-6)

  loglog <- est(d, "competing_risks", CI_method = "loglog")
  ref2 <- survfit_death(d, "log-log")
  expect_equal(c(loglog$ci_lower, loglog$ci_upper), unname(ref2[c("lower", "upper")]), tolerance = 1e-6)
})

test_that("competing-risks bootstrap is reproducible with a seed", {
  skip_on_cran()
  d <- make_unresolved(linelist_mixed(60), 10)
  set.seed(42); a <- est(d, "competing_risks", CI_method = "bootstrap")
  set.seed(42); b <- est(d, "competing_risks", CI_method = "bootstrap")
  expect_identical(a, b)
  expect_lte(a$ci_lower, a$cfr)
  expect_gte(a$ci_upper, a$cfr)
})

# ---- CI_method contract ------------------------------------------------------------

ci_options <- list(
  naive = c("clopper_pearson", "jeffreys"),
  resolved = c("clopper_pearson", "jeffreys"),
  delay_adjusted = "profile_likelihood",
  competing_risks = c("plain", "loglog", "bootstrap"),
  adapted_kaplan_meier = c("logit", "wald", "greenwood_logit", "greenwood_wald"),
  parametric_mixture = "likelihood_ratio"
)

test_that("every CI option of every method runs and gives an interval around the estimate", {
  skip_on_cran()
  d <- make_unresolved(linelist_mixed(90), 15)
  for (m in names(ci_options)) {
    for (ci in ci_options[[m]]) {
      set.seed(1)
      r <- est(d, m, CI_method = ci)
      label <- paste(m, ci)
      expect_false(is.na(r$cfr), info = label)
      expect_false(is.na(r$ci_lower), info = label)
      expect_lte(r$ci_lower, r$cfr + 1e-9)
      expect_gte(r$ci_upper, r$cfr - 1e-9)
      expect_gte(r$ci_lower, 0)
      expect_lte(r$ci_upper, 1)
    }
  }
})

test_that("CI_method = NULL uses the first option of each method", {
  d <- make_unresolved(linelist_mixed(60), 10)
  for (m in c("naive", "resolved", "competing_risks", "adapted_kaplan_meier")) {
    expect_equal(est(d, m), est(d, m, CI_method = ci_options[[m]][1]), info = m)
  }
})

test_that("an invalid CI_method is refused and lists the valid ones", {
  d <- make_unresolved(linelist_mixed(60), 10)
  expect_error(est(d, "competing_risks", CI_method = "logit"), '"plain", "loglog", "bootstrap"')
  expect_error(est(d, "naive", CI_method = "wald"), "clopper_pearson")
  expect_error(est(d, "naive", CI_method = 1), "CI_method")
  expect_error(est(d, "naive", CI_method = c("jeffreys", "clopper_pearson")), "CI_method")
  expect_error(est(d, "parametric_mixture", CI_method = "profile_likelihood"), "likelihood_ratio")
})

# ---- adapted Kaplan-Meier and mixture ----------------------------------------------

test_that("the adapted Kaplan-Meier CFR equals the naive CFR when nothing is censored", {
  d <- linelist_mixed(60)
  expect_equal(est(d, "adapted_kaplan_meier")$cfr, est(d, "naive")$cfr, tolerance = 1e-8)
})

test_that("Greenwood intervals give NA with a warning if the last event time has no one left", {
  d <- linelist_mixed(60)          # nobody censored, so n == d at the last event time
  expect_warning(r <- est(d, "adapted_kaplan_meier", CI_method = "greenwood_logit"))
  expect_false(is.na(r$cfr))       # the estimate is kept
  expect_true(is.na(r$ci_lower))
})

test_that("the mixture recovers the death probability for each delay family", {
  skip_on_cran()
  set.seed(3)
  n <- 300
  start <- as.Date("2014-03-01") + sample(0:60, n, replace = TRUE)
  dies <- rbinom(n, 1, 0.6) == 1
  delay <- ifelse(dies, rgamma(n, 4, scale = 2), rgamma(n, 6, scale = 3))
  d <- data.frame(start_date = start, outcome_date = start + round(delay),
                  event = ifelse(dies, "death", "recovery"), stringsAsFactors = FALSE)
  for (f in c("gamma", "weibull", "lognormal")) {
    r <- est(d, "parametric_mixture", parametric_delay_type = f)
    expect_lt(abs(r$cfr - 0.6), 0.1, label = f)
    expect_lte(r$ci_lower, r$cfr)
    expect_gte(r$ci_upper, r$cfr)
  }
})

test_that("time points before any outcome give NA estimates, not errors", {
  d <- make_unresolved(linelist_mixed(60), 10)
  r <- suppressWarnings(est(d, "naive", time_points = min(d$start_date)))
  expect_equal(nrow(r), 1)
})

test_that("resolved and competing_risks run but warn when there are no recoveries", {
  d <- linelist_all_deaths()
  expect_warning(r <- estimate_cfr(d, "competing_risks", dataset_type = "linelist"),
                 "no recoveries")
  expect_false(is.na(r$cfr))
  expect_warning(estimate_cfr(d, c("naive", "resolved"), dataset_type = "linelist"),
                 '"resolved"')
  # naive does not warn; data with recoveries does not warn
  expect_no_warning(estimate_cfr(d, "naive", dataset_type = "linelist"))
  expect_no_warning(estimate_cfr(linelist_mixed(), c("resolved", "competing_risks"),
                                 dataset_type = "linelist"))
})
