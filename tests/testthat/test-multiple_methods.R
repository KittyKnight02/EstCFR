# Giving estimate_cfr several methods at once.

est_many <- function(d, method, ...) estimate_cfr(d, method, dataset_type = "linelist", ...)

test_that("several methods give the same results as running each one alone", {
  d <- make_unresolved(linelist_mixed(60), 10)
  ms <- c("naive", "resolved", "competing_risks")
  together <- est_many(d, ms)
  expect_equal(together$method, ms)
  expect_named(together, c("time_point", "method", "cfr", "ci_lower", "ci_upper"))
  for (m in ms) {
    alone <- est_many(d, m)
    expect_equal(together[together$method == m, ], alone, ignore_attr = TRUE, info = m)
  }
})

test_that("with several time points, rows are grouped by method in the order given", {
  d <- make_unresolved(linelist_mixed(60), 10)
  tps <- as.Date("2014-03-20") + c(0, 5, 10)
  r <- est_many(d, c("resolved", "naive"), time_points = tps)
  expect_equal(r$method, rep(c("resolved", "naive"), each = 3))
  expect_equal(r$time_point, rep(tps, 2))
  expect_equal(rownames(r), as.character(1:6))
})

test_that("count data with several methods", {
  counts <- counts_cumulative()
  r <- estimate_cfr(counts, c("naive", "resolved", "delay_adjusted"), delay_dist = gamma_delay)
  expect_equal(r$method, c("naive", "resolved", "delay_adjusted"))
  expect_equal(r$cfr[1:2], c(estimate_cfr(counts, "naive")$cfr, estimate_cfr(counts, "resolved")$cfr))
})

test_that("one method that does not suit the data stops everything, before any calculation", {
  counts <- counts_cumulative()
  expect_error(estimate_cfr(counts, c("naive", "competing_risks")), "individual-level")
  no_rec <- counts[, c("date", "cases_total", "deaths_total")]
  expect_error(estimate_cfr(no_rec, c("naive", "resolved")), "recoveries_total")
  expect_error(estimate_cfr(counts, c("naive", "delay_adjusted")), "delay_dist")
})

test_that("a single CI_method is used for every method and must suit all of them", {
  d <- make_unresolved(linelist_mixed(60), 10)
  j <- est_many(d, c("naive", "resolved"), CI_method = "jeffreys")
  expect_equal(j[j$method == "naive", ], est_many(d, "naive", CI_method = "jeffreys"), ignore_attr = TRUE)
  expect_equal(j[j$method == "resolved", ], est_many(d, "resolved", CI_method = "jeffreys"), ignore_attr = TRUE)
  expect_error(est_many(d, c("naive", "competing_risks"), CI_method = "jeffreys"),
               'method "competing_risks".*"plain", "loglog", "bootstrap"')
})

test_that("CI_method can be given per method; methods not named use their default", {
  d <- make_unresolved(linelist_mixed(60), 10)
  r <- est_many(d, c("naive", "competing_risks", "resolved"),
                CI_method = c(naive = "jeffreys", competing_risks = "loglog"))
  expect_equal(r[r$method == "naive", ], est_many(d, "naive", CI_method = "jeffreys"), ignore_attr = TRUE)
  expect_equal(r[r$method == "competing_risks", ],
               est_many(d, "competing_risks", CI_method = "loglog"), ignore_attr = TRUE)
  expect_equal(r[r$method == "resolved", ], est_many(d, "resolved"), ignore_attr = TRUE)   # default
  # a list works too
  expect_equal(est_many(d, c("naive", "resolved"), CI_method = list(naive = "jeffreys")),
               est_many(d, c("naive", "resolved"), CI_method = c(naive = "jeffreys")))
})

test_that("bad CI_method input with several methods is refused", {
  d <- make_unresolved(linelist_mixed(60), 10)
  ms <- c("naive", "resolved")
  expect_error(est_many(d, ms, CI_method = c("jeffreys", "clopper_pearson")), "named by method")
  expect_error(est_many(d, ms, CI_method = c(naive = "jeffreys", competing_risks = "plain")),
               "not in `method`")
  expect_error(est_many(d, ms, CI_method = c(naive = "plain")), 'method "naive"')
  expect_error(est_many(d, ms, CI_method = c(naive = "jeffreys", naive = "clopper_pearson")), "named by method")
  expect_error(est_many(d, ms, CI_method = 5), "named by method")
})

test_that("the result of several methods can be plotted directly", {
  d <- make_unresolved(linelist_mixed(60), 10)
  r <- est_many(d, c("naive", "resolved", "competing_risks"))
  expect_null(with_null_device(plot_cfr(r, type = "once")))
  over_time <- est_many(d, c("naive", "resolved"), time_points = as.Date("2014-03-20") + c(0, 5, 10))
  expect_null(with_null_device(plot_cfr(over_time)))
})

test_that("each method warns on its own when it cannot be applied", {
  d <- make_unresolved(linelist_all_deaths(60), 15)       # no recoveries
  expect_warning(r <- est_many(d, c("naive", "adapted_kaplan_meier")), "both outcomes")
  expect_false(is.na(r$cfr[r$method == "naive"]))
  expect_true(is.na(r$cfr[r$method == "adapted_kaplan_meier"]))
})
