res_over_time <- function() {
  d <- make_unresolved(linelist_mixed(60), 10)
  tps <- as.Date("2014-03-20") + seq(0, 20, by = 4)
  list(naive = estimate_cfr(d, "naive", "linelist", time_points = tps),
       resolved = estimate_cfr(d, "resolved", "linelist", time_points = tps))
}

res_once <- function() {
  d <- make_unresolved(linelist_mixed(60), 10)
  list(estimate_cfr(d, "naive", "linelist"), estimate_cfr(d, "resolved", "linelist"),
       estimate_cfr(d, "competing_risks", "linelist"))
}

test_that("both plot types draw, from a data frame or a list", {
  expect_null(with_null_device(plot_cfr(res_over_time())))
  expect_null(with_null_device(plot_cfr(do.call(rbind, unname(res_over_time())))))
  expect_null(with_null_device(plot_cfr(res_once(), type = "once")))
  expect_null(with_null_device(plot_cfr(res_once()[[1]], type = "once")))
})

test_that("options are accepted", {
  expect_null(with_null_device(plot_cfr(res_over_time(), plot_ci = FALSE)))
  expect_null(with_null_device(plot_cfr(res_over_time(), dashed_ci = TRUE, ylim = c(0.3, 0.9))))
  expect_null(with_null_device(plot_cfr(res_once(), type = "once", plot_ci = FALSE)))
  expect_null(with_null_device(plot_cfr(res_over_time(), colours = c("black", "red"))))
  expect_null(with_null_device(plot_cfr(res_over_time(), colours = c(naive = "black", resolved = "red"))))
})

test_that("a plot with NA estimates still draws", {
  d <- make_unresolved(linelist_mixed(60), 10)
  r <- suppressWarnings(estimate_cfr(d, "adapted_kaplan_meier", "linelist", time_points = "all"))
  expect_true(anyNA(r$cfr))
  expect_null(with_null_device(plot_cfr(r)))
})

test_that("a named list labels the series, so one method with two settings can be compared", {
  d <- make_unresolved(linelist_mixed(60), 10)
  both <- list(`Clopper-Pearson` = estimate_cfr(d, "naive", "linelist"),
               Jeffreys = estimate_cfr(d, "naive", "linelist", CI_method = "jeffreys"))
  expect_null(with_null_device(plot_cfr(both, type = "once")))
  unnamed <- unname(both)
  expect_error(plot_cfr(unnamed, type = "once"), "same method and time point")
  expect_error(plot_cfr(setNames(both, c("a", "")), type = "once"), "name every element")
})

test_that("plot_cfr refuses bad input with clear messages", {
  over_time <- res_over_time()
  expect_error(plot_cfr(1:3), "not in the right form")
  expect_error(plot_cfr(list()), "not in the right form")
  expect_error(plot_cfr(data.frame(a = 1)), "not in the right form")
  expect_error(plot_cfr(over_time, type = "once"), "single time point")
  expect_error(plot_cfr(res_once()[[1]]), "more than one time point")
  expect_error(plot_cfr(over_time, type = "bars"), '"by_date" or "once"')
  expect_error(plot_cfr(over_time, plot_ci = NA), "plot_ci")
  expect_error(plot_cfr(over_time, dashed_ci = "yes"), "dashed_ci")
  expect_error(plot_cfr(over_time, ylim = c(1, 0)), "ylim")
  expect_error(plot_cfr(over_time, ylim = 0.5), "ylim")
  expect_error(plot_cfr(over_time, colours = c(naive = "black")), "no colour for method")
  expect_error(plot_cfr(over_time, colours = "black"), "1 colour")
})

# ---- outbreak curve and separate panels ----------------------------------------------

curve_data <- function() make_unresolved(linelist_mixed(60), 10)

test_that("the linelist outbreak curve is cumulative, with cases on start date and outcomes on outcome date", {
  d <- curve_data()
  cv <- outbreak_curve(d)
  expect_named(cv, c("date", "cases", "deaths", "recoveries"))
  expect_equal(cv$date, seq(min(c(d$start_date, d$outcome_date), na.rm = TRUE),
                            max(c(d$start_date, d$outcome_date), na.rm = TRUE), by = "day"))
  expect_false(is.unsorted(cv$cases)); expect_false(is.unsorted(cv$deaths))
  expect_equal(cv$cases[nrow(cv)], nrow(d))
  expect_equal(cv$deaths[nrow(cv)], sum(d$event == "death", na.rm = TRUE))
  expect_equal(cv$recoveries[nrow(cv)], sum(d$event == "recovery", na.rm = TRUE))
  day <- as.Date("2014-03-10")
  expect_equal(cv$cases[cv$date == day], sum(d$start_date <= day))
  expect_equal(cv$deaths[cv$date == day],
               sum(d$event == "death" & d$outcome_date <= day, na.rm = TRUE))
})

test_that("the count outbreak curve is the cumulative counts, with NA recoveries if there are none", {
  cn <- counts_cumulative()
  cv <- outbreak_curve(cn)
  expect_equal(cv$cases, cn$cases_total)
  expect_equal(cv$deaths, cn$deaths_total)
  expect_equal(cv$recoveries, cn$recoveries_total)
  expect_true(all(is.na(outbreak_curve(cn[, 1:3])$recoveries)))
})

test_that("outbreak curve and separate panels draw, alone and together, for both data types", {
  d <- curve_data()
  tps <- as.Date("2014-03-15") + seq(0, 30, by = 5)
  r <- suppressWarnings(estimate_cfr(d, c("naive", "resolved", "competing_risks"), "linelist",
                                     time_points = tps))
  expect_null(with_null_device(plot_cfr(r, data = d)))
  expect_null(with_null_device(plot_cfr(r, separate = TRUE)))
  expect_null(with_null_device(plot_cfr(r, data = d, separate = TRUE)))
  expect_null(with_null_device(plot_cfr(r, data = d, separate = TRUE, dashed_ci = TRUE,
                                        plot_ci = FALSE, ylim = c(0.2, 1))))
  cn <- counts_cumulative()
  rc <- suppressWarnings(estimate_cfr(cn, c("naive", "resolved"), time_points = "all"))
  expect_null(with_null_device(plot_cfr(rc, data = cn)))
  # one method with separate = TRUE is just the single panel
  expect_null(with_null_device(plot_cfr(rc[rc$method == "naive", ], separate = TRUE, data = cn)))
})

test_that("plotting leaves the graphics settings as they were", {
  d <- curve_data()
  r <- suppressWarnings(estimate_cfr(d, c("naive", "resolved"), "linelist",
                                     time_points = as.Date("2014-03-15") + c(0, 5, 10)))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  before <- graphics::par("mar", "mfrow")
  plot_cfr(r, data = d, separate = TRUE)
  expect_equal(graphics::par("mar", "mfrow"), before)
})

test_that("outbreak curve and separate need the over-time plot, and data must be a prepared dataset", {
  d <- curve_data()
  r <- estimate_cfr(d, "naive", "linelist")
  expect_error(plot_cfr(r, type = "once", data = d), "only for `type = \"by_date\"`")
  expect_error(plot_cfr(r, type = "once", separate = TRUE), "only for `type = \"by_date\"`")
  over_time <- suppressWarnings(estimate_cfr(d, "naive", "linelist",
                                             time_points = as.Date("2014-03-15") + c(0, 5)))
  expect_error(plot_cfr(over_time, separate = "yes"), "separate")
  expect_error(plot_cfr(over_time, data = 1:3), "prepare_dataset")
  expect_error(plot_cfr(over_time, data = data.frame(a = 1)), "prepare_dataset")
  bad <- d; bad$event[2] <- "died"
  expect_error(plot_cfr(over_time, data = bad), "prepare_dataset")   # fails check_dataset
})

test_that("date_range limits the dates each method is drawn over", {
  r <- rbind(
    data.frame(time_point = as.Date("2014-06-01") + 0:9, method = "naive",
               cfr = 0.5, ci_lower = 0.4, ci_upper = 0.6),
    data.frame(time_point = as.Date("2014-06-01") + 0:9, method = "resolved",
               cfr = 0.5, ci_lower = 0.4, ci_upper = 0.6))
  rng <- list(resolved = as.Date(c("2014-06-05", NA)))
  cut <- restrict_dates(r, rng)
  expect_equal(nrow(cut), 16)
  expect_equal(min(cut$time_point[cut$method == "resolved"]), as.Date("2014-06-05"))
  expect_equal(sum(cut$method == "naive"), 10)
  with_null_device(expect_silent(plot_cfr(r, date_range = rng)))
  expect_error(plot_cfr(r, date_range = list(km = as.Date(c("2014-06-01", NA)))), "not found")
  expect_error(plot_cfr(r, date_range = as.Date("2014-06-01")), "named list")
  expect_error(plot_cfr(r, date_range = list(naive = as.Date(c("2014-07-01", NA)))),
               "No time points")
  expect_error(plot_cfr(r, date_range = list(naive = as.Date(c("2014-06-09", "2014-06-02")))),
               "from <= to")
})

test_that("main gives the plot a title and is validated", {
  r <- rbind(
    data.frame(time_point = as.Date("2014-06-01") + 0:9, method = "naive",
               cfr = 0.5, ci_lower = 0.4, ci_upper = 0.6))
  with_null_device(expect_silent(plot_cfr(r, main = "Kikwit, 1995, Zaire ebolavirus")))
  with_null_device(expect_silent(plot_cfr(r, main = "Title", separate = TRUE)))
  with_null_device(expect_silent(plot_cfr(r[10, ], type = "once", main = "Title")))
  expect_error(plot_cfr(r, main = 1), "single piece of text")
})
