# Edge-case scenarios: all deaths, no recoveries, cumulative decreases, death before onset.

methods_all <- c("naive", "resolved", "delay_adjusted", "competing_risks",
                 "adapted_kaplan_meier", "parametric_mixture")

# the "no recoveries" warning is expected in several scenarios below (tested separately)
est <- function(d, method, ...) {
  withCallingHandlers(
    estimate_cfr(d, method, dataset_type = "linelist", ...),
    warning = function(w) if (grepl("no recoveries", conditionMessage(w))) invokeRestart("muffleWarning")
  )
}

# ---- linelist where every case dies and every case has an outcome ----------------

test_that("all deaths, all resolved: naive, resolved and competing risks give 1", {
  d <- linelist_all_deaths()
  for (m in c("naive", "resolved", "competing_risks")) {
    r <- est(d, m)
    expect_equal(r$cfr, 1, info = m)
    expect_equal(r$ci_upper, 1, info = m)
  }
  expect_lt(est(d, "naive")$ci_lower, 1)           # exact binomial interval has width
  expect_equal(est(d, "competing_risks")$ci_lower, 1)  # no variance when nothing is censored
})

test_that("all deaths: methods that need both outcomes return NA with a warning", {
  d <- linelist_all_deaths()
  for (m in c("adapted_kaplan_meier", "parametric_mixture")) {
    expect_warning(r <- est(d, m), "both outcomes", info = m)
    expect_true(is.na(r$cfr), info = m)
    expect_true(is.na(r$ci_lower) && is.na(r$ci_upper), info = m)
  }
})

test_that("all deaths: delay-adjusted is 1 once enough time has passed after the last outcome", {
  d <- linelist_all_deaths()
  late <- max(d$outcome_date) + 60
  r <- est(d, "delay_adjusted", time_points = late)
  expect_equal(r$cfr, 1)
  expect_equal(r$ci_upper, 1)
  expect_lt(r$ci_lower, 1)
})

# ---- linelist with no recoveries ---------------------------------------------------

test_that("linelist with deaths only and some unresolved cases", {
  d <- make_unresolved(linelist_all_deaths(60), 15)   # 45 deaths, 15 unresolved
  expect_equal(est(d, "naive")$cfr, 45 / 60)
  expect_equal(est(d, "resolved")$cfr, 1)             # 45 / (45 + 0)
  cr <- est(d, "competing_risks")
  expect_gte(cr$cfr, 45 / 60)                         # allows for the unresolved cases
  expect_lt(cr$cfr, 1)
  da <- est(d, "delay_adjusted")
  expect_false(is.na(da$cfr))
  expect_warning(km <- est(d, "adapted_kaplan_meier"), "both outcomes")
  expect_true(is.na(km$cfr))
  expect_warning(mx <- est(d, "parametric_mixture"), "both outcomes")
  expect_true(is.na(mx$cfr))
})

test_that("a linelist with only recoveries gives a CFR of 0 for naive and resolved", {
  d <- linelist_all_deaths(30)
  d$event <- "recovery"
  expect_equal(est(d, "naive")$cfr, 0)
  expect_equal(est(d, "resolved")$cfr, 0)
  expect_equal(est(d, "naive")$ci_lower, 0)
})

# ---- count data with no recoveries --------------------------------------------------

test_that("count data without recoveries: naive and delay-adjusted work, resolved errors", {
  d <- counts_cumulative()[, c("date", "cases_total", "deaths_total")]
  last <- d[nrow(d), ]
  r <- estimate_cfr(d, "naive")
  expect_equal(r$cfr, last$deaths_total / last$cases_total)
  r2 <- estimate_cfr(d, "delay_adjusted", delay_dist = gamma_delay)
  expect_equal(nrow(r2), 1)
  expect_false(is.na(r2$cfr))
  expect_error(estimate_cfr(d, "resolved"), "recoveries_total")
  expect_error(estimate_cfr(d, "competing_risks"), "individual-level")
})

test_that("prepare_dataset drops a missing recoveries column quietly for count data", {
  raw <- data.frame(date = as.Date("2014-06-01") + 0:3, cases_total = c(5, 9, 20, 29),
                    deaths_total = c(1, 3, 8, 11))
  out <- prepare_dataset(raw, "count", cumulative = TRUE)
  expect_named(out, c("date", "cases_total", "deaths_total"))
  expect_equal(estimate_cfr(out, "naive")$cfr, 11 / 29)
})

# ---- cumulative counts that go down ------------------------------------------------

test_that("decreasing cumulative counts are an error by default", {
  d <- data.frame(date = as.Date("2014-06-01") + 0:5, cases_total = c(10, 20, 30, 24, 40, 50),
                  deaths_total = c(1, 3, 5, 6, 4, 8))
  expect_error(prepare_dataset(d, "count", cumulative = TRUE), "cases_total.*goes down on 2014-06-04")
  expect_error(prepare_dataset(d, "count", cumulative = TRUE), "correct_decreases")
  # check_dataset (used by estimate_cfr) also refuses it
  expect_error(estimate_cfr(d, "naive"), "cumulative")
})

test_that("correct_decreases scales earlier values back in time and rounds (no conflict)", {
  d <- data.frame(date = as.Date("2014-06-01") + 0:5, cases_total = c(10, 20, 30, 24, 40, 50),
                  deaths_total = c(1, 3, 5, 6, 4, 8))
  out <- prepare_dataset(d, "count", cumulative = TRUE, correct_decreases = TRUE)
  expect_equal(out$cases_total, c(8, 16, 24, 24, 40, 50))   # 24/30 = 0.8 on the first three
  expect_equal(out$deaths_total, c(1, 2, 3, 4, 4, 8))        # 4/6 on the first four, rounded
  expect_false(is.unsorted(out$cases_total))
  expect_false(is.unsorted(out$deaths_total))
  expect_true(all(out$deaths_total <= out$cases_total))
  expect_no_error(estimate_cfr(out, "naive"))
  expect_equal(d$cases_total, c(10, 20, 30, 24, 40, 50))     # the input is untouched
})

test_that("later revisions act on already corrected earlier values", {
  d <- data.frame(date = as.Date("2014-06-01") + 0:4, cases_total = c(100, 200, 150, 160, 80),
                  deaths_total = c(1, 2, 3, 4, 5))
  out <- prepare_dataset(d, "count", cumulative = TRUE, correct_decreases = TRUE)
  # step 1: 150/200 = 0.75 -> 75, 150, 150, 160, 80; step 2: 80/160 = 0.5 -> 38, 75, 75, 80, 80
  expect_equal(out$cases_total, c(38, 75, 75, 80, 80))
})

test_that("correction that makes deaths exceed cases, when the original did not, gives a specific error", {
  d <- data.frame(date = as.Date("2014-06-01") + 0:3, cases_total = c(10, 20, 30, 25),
                  deaths_total = c(9, 10, 15, 24))
  # originally deaths <= cases everywhere; scaling cases by 25/30 gives 8 < 9 deaths on day 1
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, correct_decreases = TRUE),
               "Correcting the downward revisions.*not the case in your original data")
})

test_that("deaths already above cases in the original data give the ordinary error", {
  d <- data.frame(date = as.Date("2014-06-01") + 0:3, cases_total = c(10, 20, 30, 24),
                  deaths_total = c(11, 12, 15, 16))
  err <- tryCatch(prepare_dataset(d, "count", cumulative = TRUE, correct_decreases = TRUE),
                  error = function(e) conditionMessage(e))
  expect_match(err, "exceeds")
  expect_no_match(err, "Correcting the downward revisions")
})

test_that("a correction that leaves deaths equal to cases is allowed", {
  d <- data.frame(date = as.Date("2014-06-01") + 0:3, cases_total = c(10, 20, 30, 12),
                  deaths_total = c(5, 10, 15, 12))
  out <- prepare_dataset(d, "count", cumulative = TRUE, correct_decreases = TRUE)
  expect_equal(out$cases_total, c(4, 8, 12, 12))
  expect_equal(out$deaths_total, c(4, 8, 12, 12))
})

test_that("correct_decreases must be TRUE or FALSE", {
  d <- counts_cumulative()
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, correct_decreases = "yes"),
               "correct_decreases")
})

# ---- a case with a death before the onset ------------------------------------------

test_that("prepare_dataset drops a case whose outcome is before its start, with a warning", {
  d <- linelist_mixed(20)
  d$outcome_date[5] <- d$start_date[5] - 3      # dies 3 days before onset
  d$event[5] <- "death"
  expect_warning(out <- prepare_dataset(d, "linelist", date_format = "%Y-%m-%d"),
                 "Dropped 1 case.*before the start date")
  expect_equal(nrow(out), 19)
  expect_no_error(estimate_cfr(out, "naive", dataset_type = "linelist"))
})

test_that("a case with a death before onset is refused by estimate_cfr if not prepared", {
  d <- linelist_mixed(20)
  d$outcome_date[5] <- d$start_date[5] - 3
  d$event[5] <- "death"
  for (m in c("naive", "competing_risks")) {
    expect_error(est(d, m), "before.*`start_date`|`outcome_date`.*start", info = m)
    expect_error(est(d, m), "prepare_dataset", info = m)
  }
})

test_that("the death before onset is dropped on the death_date / recovery_date route too", {
  d <- data.frame(onset = as.Date("2014-06-01") + 0:5,
                  died = as.Date(c("2014-06-08", NA, NA, "2014-06-02", "2014-06-10", NA)),
                  recovered = as.Date(c(NA, "2014-06-12", NA, NA, NA, NA)))
  # row 4 started on 06-04 and died on 06-02
  expect_warning(out <- prepare_dataset(d, "linelist", start_date = "onset",
                                        death_date = "died", recovery_date = "recovered"),
                 "Dropped 1 case.*before the start date")
  expect_equal(nrow(out), 5)
  expect_equal(sum(out$event == "death", na.rm = TRUE), 2)
})
