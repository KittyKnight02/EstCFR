# check_dataset(), check_method_inputs() and the estimate_cfr() argument checks.

counts <- counts_cumulative()
ll <- linelist_mixed(20)

test_that("check_dataset accepts valid data and returns it unchanged", {
  expect_identical(check_dataset(counts, "count"), counts)
  expect_identical(check_dataset(ll, "linelist"), ll)
  expect_invisible(check_dataset(counts, "count"))
})

test_that("check_dataset never changes the data it is given", {
  before <- counts
  try(check_dataset(transform(counts, deaths_total = cases_total + 1), "count"), silent = TRUE)
  expect_identical(counts, before)
})

test_that("count format problems are refused and point to prepare_dataset", {
  bad <- list(
    "must be a data frame" = 1:3,
    "no rows" = counts[0, ],
    "missing required column" = counts[, c("date", "cases_total")],
    "class Date" = transform(counts, date = as.numeric(date)),
    "missing values" = within(counts, date[3] <- NA),
    "duplicated dates" = within(counts, date[3] <- date[2]),
    "increasing `date`" = counts[c(2, 1, 3:10), ],
    "must be numeric" = transform(counts, cases_total = as.character(cases_total)),
    "missing values" = within(counts, cases_total[4] <- NA),
    "negative values" = within(counts, deaths_total[2] <- -1),
    "must be cumulative" = within(counts, cases_total[5] <- 1),
    "exceeds" = transform(counts, deaths_total = cases_total + 1),
    "recoveries_total" = transform(counts, recoveries_total = cases_total)
  )
  for (i in seq_along(bad)) {
    expect_error(check_dataset(bad[[i]], "count"), names(bad)[i], fixed = TRUE, info = names(bad)[i])
    expect_error(check_dataset(bad[[i]], "count"), "prepare_dataset", info = names(bad)[i])
  }
})

test_that("decreases are refused for every count column and every method", {
  d <- within(counts, recoveries_total[6] <- 0)
  expect_error(check_dataset(d, "count"), "recoveries_total")
  d2 <- counts[, c("date", "cases_total", "deaths_total")]
  d2$deaths_total[7] <- 0
  expect_error(estimate_cfr(d2, "naive"), "must be cumulative")
})

test_that("linelist format problems are refused and point to prepare_dataset", {
  bad <- list(
    "class Date" = transform(ll, start_date = as.character(start_date)),
    "class Date" = transform(ll, outcome_date = as.character(outcome_date)),
    "missing values" = within(ll, start_date[2] <- NA),
    "character column" = transform(ll, event = as.integer(event == "death")),
    "death" = within(ll, event[3] <- "died"),
    "missing required column" = ll[, c("start_date", "event")]
  )
  for (i in seq_along(bad)) {
    expect_error(check_dataset(bad[[i]], "linelist"), names(bad)[i], fixed = TRUE, info = names(bad)[i])
    expect_error(check_dataset(bad[[i]], "linelist"), "prepare_dataset", info = names(bad)[i])
  }
  # an outcome without a date, a date without an outcome, an outcome before the start
  expect_error(check_dataset(within(ll, outcome_date[4] <- NA), "linelist"), "prepare_dataset")
  expect_error(check_dataset(within(ll, event[4] <- NA), "linelist"), "prepare_dataset")
  expect_error(check_dataset(within(ll, outcome_date[4] <- start_date[4] - 1), "linelist"),
               "prepare_dataset")
  none <- ll; none$event <- NA_character_; none$outcome_date <- as.Date(NA)
  expect_error(check_dataset(none, "linelist"), "prepare_dataset")
})

test_that("check_method_inputs enforces what each method needs", {
  expect_error(check_method_inputs(counts, "count", "competing_risks"), "individual-level")
  expect_error(check_method_inputs(counts, "count", "adapted_kaplan_meier"), "individual-level")
  expect_error(check_method_inputs(counts, "count", "parametric_mixture"), "individual-level")
  expect_error(check_method_inputs(counts, "count", "delay_adjusted"), "delay_dist")
  expect_no_error(check_method_inputs(counts, "count", "delay_adjusted", gamma_delay))
  no_rec <- counts[, c("date", "cases_total", "deaths_total")]
  expect_error(check_method_inputs(no_rec, "count", "resolved"), "recoveries_total")
  expect_no_error(check_method_inputs(no_rec, "count", "naive"))
  expect_no_error(check_method_inputs(ll, "linelist", "competing_risks"))
})

test_that("estimate_cfr checks its arguments", {
  expect_error(estimate_cfr(counts, "bogus"), "`method` must be one or more of")
  expect_error(estimate_cfr(counts, c("naive", "bogus")), "`method` must be one or more of")
  expect_error(estimate_cfr(counts, character()), "`method`")
  expect_error(estimate_cfr(counts, NA_character_), "`method`")
  expect_error(estimate_cfr(counts, c("naive", "naive")), "more than once")
  expect_error(estimate_cfr(counts, "naive", dataset_type = "table"), "dataset_type")
  expect_error(estimate_cfr(counts, "naive", alpha = 0), "alpha")
  expect_error(estimate_cfr(counts, "naive", alpha = 1), "alpha")
  expect_error(estimate_cfr(counts, "naive", alpha = c(0.1, 0.2)), "alpha")
  expect_error(estimate_cfr(counts, "delay_adjusted", delay_dist = 3), "delay_dist")
  expect_error(estimate_cfr(ll, "parametric_mixture", "linelist", parametric_delay_type = "beta"),
               "parametric_delay_type")
  expect_error(estimate_cfr(1:3, "naive"), "data frame")
  expect_error(estimate_cfr(ll, "naive"), "prepare_dataset")   # a linelist used as count data
})

test_that("estimate_cfr returns the documented columns", {
  r <- estimate_cfr(counts, "naive")
  expect_s3_class(r, "data.frame")
  expect_named(r, c("time_point", "method", "cfr", "ci_lower", "ci_upper"))
  expect_equal(r$method, "naive")
  expect_s3_class(r$time_point, "Date")
})

test_that("estimate_cfr does not modify the data it is given", {
  before_c <- counts; before_l <- ll
  estimate_cfr(counts, "resolved")
  estimate_cfr(ll, "competing_risks", dataset_type = "linelist")
  expect_identical(counts, before_c)
  expect_identical(ll, before_l)
})
