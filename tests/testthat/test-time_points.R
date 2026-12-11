test_that("time_points = 'final' is the last date; a date vector gives one row each", {
  counts <- counts_cumulative()
  expect_equal(estimate_cfr(counts, "naive")$time_point, max(counts$date))
  tps <- counts$date[c(3, 6)]
  r <- estimate_cfr(counts, "naive", time_points = tps)
  expect_equal(r$time_point, tps)
  expect_equal(r$cfr, counts$deaths_total[c(3, 6)] / counts$cases_total[c(3, 6)])
})

test_that("time_points = 'all' on count data uses every date in the data", {
  counts <- counts_cumulative()
  r <- estimate_cfr(counts, "naive", time_points = "all")
  expect_equal(r$time_point, counts$date)
  skipped <- counts[c(1, 2, 5, 6, 10), ]
  expect_equal(estimate_cfr(skipped, "naive", time_points = "all")$time_point, skipped$date)
})

test_that("time_points = 'all' on a linelist uses every calendar day, ending at 'final'", {
  d <- make_unresolved(linelist_mixed(60), 10)
  r <- estimate_cfr(d, "naive", dataset_type = "linelist", time_points = "all")
  last <- max(d$outcome_date, na.rm = TRUE)
  expect_equal(r$time_point, seq(min(d$start_date), last, by = "day"))
  final <- estimate_cfr(d, "naive", dataset_type = "linelist")
  expect_equal(r[nrow(r), c("cfr", "ci_lower", "ci_upper")],
               final[, c("cfr", "ci_lower", "ci_upper")], ignore_attr = TRUE)
})

test_that("each time point uses only the data available by then", {
  d <- make_unresolved(linelist_mixed(60), 10)
  early <- as.Date("2014-03-15")
  r <- estimate_cfr(d, "naive", dataset_type = "linelist", time_points = c(early, max(d$outcome_date, na.rm = TRUE)))
  trimmed <- d[d$start_date <= early, ]
  trimmed$event[!is.na(trimmed$outcome_date) & trimmed$outcome_date > early] <- NA
  trimmed$outcome_date[!is.na(trimmed$outcome_date) & trimmed$outcome_date > early] <- as.Date(NA)
  expect_equal(r$cfr[1], estimate_cfr(trimmed, "naive", dataset_type = "linelist",
                                      time_points = early)$cfr)
})

test_that("a time point after the last outcome is allowed", {
  d <- linelist_mixed(60)
  last <- max(d$outcome_date)
  expect_equal(estimate_cfr(d, "naive", "linelist", time_points = last + 10)$cfr,
               estimate_cfr(d, "naive", "linelist")$cfr)
})

test_that("invalid time_points are refused", {
  counts <- counts_cumulative()
  expect_error(estimate_cfr(counts, "naive", time_points = as.Date("2000-01-01")), "before the start")
  expect_error(estimate_cfr(counts, "naive", time_points = "2014-06-05"), "time_points")
  expect_error(estimate_cfr(counts, "naive", time_points = "everything"), "time_points")
  expect_error(estimate_cfr(counts, "naive", time_points = as.Date(NA)), "time_points")
  expect_error(estimate_cfr(counts, "naive", time_points = as.Date(character())), "time_points")
})

test_that("a time point between two dates in count data uses the latest report on or before it", {
  d <- counts_cumulative()[c(1, 2, 5, 6, 10), ]       # reports on 1, 2, 5, 6 and 10 June
  between <- as.Date("2014-06-04")                    # no report on this date
  expect_false(between %in% d$date)
  for (m in c("naive", "resolved")) {
    inside <- estimate_cfr(d, m, time_points = between)
    at_previous <- estimate_cfr(d, m, time_points = as.Date("2014-06-02"))
    expect_equal(inside$time_point, between, info = m)
    expect_equal(inside[, c("cfr", "ci_lower", "ci_upper")],
                 at_previous[, c("cfr", "ci_lower", "ci_upper")], ignore_attr = TRUE, info = m)
  }
  # and it is not the later report
  expect_false(isTRUE(all.equal(estimate_cfr(d, "naive", time_points = between)$cfr,
                                estimate_cfr(d, "naive", time_points = as.Date("2014-06-05"))$cfr)))
})

test_that("a time point that is not any case's start or outcome date works for a linelist", {
  d <- make_unresolved(linelist_mixed(60), 10)
  all_dates <- c(d$start_date, d$outcome_date)
  tp <- as.Date("2014-03-12")
  expect_true(tp %in% seq(min(d$start_date), max(d$outcome_date, na.rm = TRUE), by = "day"))
  r <- estimate_cfr(d, "naive", dataset_type = "linelist", time_points = tp)
  known <- d$start_date <= tp
  died <- known & !is.na(d$event) & d$event == "death" & !is.na(d$outcome_date) & d$outcome_date <= tp
  expect_equal(r$cfr, sum(died) / sum(known))
})

test_that("delay-adjusted on count data measures case ages from the time point, not the last report", {
  d <- counts_cumulative()[c(1, 2, 5, 6, 10), ]
  between <- as.Date("2014-06-04")
  r <- estimate_cfr(d, "delay_adjusted", delay_dist = gamma_delay, time_points = between)
  known <- d[d$date <= between, ]
  daily <- diff(c(0, known$cases_total))
  expected_known <- sum(daily * gamma_delay(as.numeric(between - known$date)))
  # the likelihood is maximised on a grid of step 1e-4
  expect_lte(abs(r$cfr - known$deaths_total[nrow(known)] / round(expected_known)), 1e-4)
  # two more days have passed than at the last report (2 June), so more outcomes are known
  at_report <- estimate_cfr(d, "delay_adjusted", delay_dist = gamma_delay,
                            time_points = as.Date("2014-06-02"))
  expect_lt(r$cfr, at_report$cfr)
  # at a report date the two ways of measuring age agree
  at_last <- estimate_cfr(d, "delay_adjusted", delay_dist = gamma_delay)
  expect_equal(at_last$time_point, max(d$date))
})
