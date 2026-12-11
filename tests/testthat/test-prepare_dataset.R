# prepare_dataset()

test_that("per-day counts become sorted cumulative counts and the input is unchanged", {
  daily <- data.frame(day = c("03/06/2014", "01/06/2014", "02/06/2014", "04/06/2014"),
                      new_cases = c(11, 5, 4, 9), new_deaths = c(5, 1, 2, 3),
                      new_rec = c(1, 0, 1, 2))
  before <- daily
  out <- prepare_dataset(daily, "count", date_format = "%d/%m/%Y", cumulative = FALSE,
                         date = "day", cases_total = "new_cases", deaths_total = "new_deaths",
                         recoveries_total = "new_rec")
  expect_equal(out$date, as.Date("2014-06-01") + 0:3)
  expect_equal(out$cases_total, c(5, 9, 20, 29))
  expect_equal(out$deaths_total, c(1, 3, 8, 11))
  expect_equal(out$recoveries_total, c(0, 1, 2, 4))
  expect_named(out, c("date", "cases_total", "deaths_total", "recoveries_total"))
  expect_identical(daily, before)
})

test_that("already cumulative counts are only renamed, parsed and sorted", {
  raw <- data.frame(d = c("2014-06-02", "2014-06-01"), c = c(9, 5), x = c(3, 1))
  out <- prepare_dataset(raw, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                         date = "d", cases_total = "c", deaths_total = "x")
  expect_equal(out$cases_total, c(5, 9))
  expect_equal(out$date, as.Date(c("2014-06-01", "2014-06-02")))
})

test_that("Date columns need no date_format", {
  out <- prepare_dataset(counts_cumulative(), "count", cumulative = TRUE)
  expect_equal(out, counts_cumulative(), ignore_attr = TRUE)
})

test_that("required arguments are enforced", {
  expect_error(prepare_dataset(counts_cumulative(), cumulative = TRUE), "dataset_type")
  expect_error(prepare_dataset(counts_cumulative(), "table", cumulative = TRUE), "dataset_type")
  expect_error(prepare_dataset(counts_cumulative(), "count"), "cumulative")
  expect_error(prepare_dataset(1:3, "count", cumulative = TRUE), "data frame")
  expect_error(prepare_dataset(counts_cumulative()[0, ], "count", cumulative = TRUE), "no rows")
})

test_that("date problems are reported", {
  txt <- data.frame(date = c("01/06/2014", "02/06/2014"), cases_total = 1:2, deaths_total = 0:1)
  expect_error(prepare_dataset(txt, "count", cumulative = TRUE), "date_format")
  expect_error(prepare_dataset(txt, "count", date_format = "%Y-%m-%d", cumulative = TRUE),
               "do not match")
  nodate <- txt; nodate$date[2] <- NA
  expect_error(prepare_dataset(nodate, "count", date_format = "%d/%m/%Y", cumulative = TRUE),
               "missing date")
  dup <- txt; dup$date[2] <- dup$date[1]
  expect_error(prepare_dataset(dup, "count", date_format = "%d/%m/%Y", cumulative = TRUE),
               "unique|Duplicated")
})

test_that("count problems are reported", {
  base <- data.frame(date = as.Date("2014-06-01") + 0:2, cases_total = c(5, 9, 20),
                     deaths_total = c(1, 3, 8))
  expect_error(prepare_dataset(base[, c("date", "cases_total")], "count", cumulative = TRUE),
               "deaths_total")
  expect_error(prepare_dataset(within(base, cases_total[2] <- NA), "count", cumulative = TRUE),
               "missing value")
  expect_error(prepare_dataset(within(base, deaths_total[2] <- -1), "count", cumulative = TRUE),
               "negative")
  expect_error(prepare_dataset(transform(base, cases_total = c("5", "x", "20")), "count",
                               cumulative = TRUE), "not numbers")
  expect_error(prepare_dataset(transform(base, deaths_total = cases_total + 1), "count",
                               cumulative = TRUE), "exceeds")
  expect_error(prepare_dataset(transform(base, recoveries_total = cases_total), "count",
                               cumulative = TRUE), "recoveries_total")
  expect_error(prepare_dataset(base, "count", cumulative = TRUE, cases_total = "nope"),
               'Column "nope"')
})

test_that("a recoveries column that is not there is dropped, but one named explicitly must exist", {
  base <- data.frame(date = as.Date("2014-06-01") + 0:2, cases_total = c(5, 9, 20),
                     deaths_total = c(1, 3, 8))
  expect_false("recoveries_total" %in% names(prepare_dataset(base, "count", cumulative = TRUE)))
  expect_error(prepare_dataset(base, "count", cumulative = TRUE, recoveries_total = "rec"), '"rec"')
  expect_false("recoveries_total" %in%
                 names(prepare_dataset(counts_cumulative(), "count", cumulative = TRUE,
                                       recoveries_total = NULL)))
})

# ---- linelists ---------------------------------------------------------------------

test_that("linelist labels are recoded, ignoring case and spaces, and vectors are allowed", {
  raw <- data.frame(onset = rep("2014-06-01", 5),
                    out = c("2014-06-08", "2014-06-09", "2014-06-10", "2014-06-11", NA),
                    status = c("Died", " DEAD ", "recovered", "Unknown", "Unknown"))
  expect_warning(
    expect_message(
      res <- prepare_dataset(raw, "linelist", date_format = "%Y-%m-%d", start_date = "onset",
                             outcome_date = "out", event = "status",
                             death_label = c("died", "dead"), recovery_label = "recovered"),
      "Unknown"),
    "outcome date was ignored")
  expect_equal(res$event, c("death", "death", "recovery", NA, NA))
  expect_true(is.na(res$outcome_date[4]))       # the outcome date of an unrecognised event is ignored
})

test_that("linelist problems are reported", {
  raw <- data.frame(start_date = as.Date("2014-06-01") + 0:3,
                    outcome_date = as.Date(c("2014-06-08", NA, "2014-06-10", NA)),
                    event = c("death", NA, "recovery", NA))
  expect_error(suppressWarnings(suppressMessages(
    prepare_dataset(raw, "linelist", death_label = "x", recovery_label = "y"))),
    "No deaths or recoveries")
  expect_error(prepare_dataset(raw, "linelist", death_label = "death", recovery_label = "Death"),
               "share")
  w <- within(raw, outcome_date[1] <- NA)
  expect_warning(out <- prepare_dataset(w, "linelist"), "no outcome date")
  expect_true(is.na(out$event[1]))
  nostart <- within(raw, start_date[2] <- NA)
  expect_warning(out2 <- prepare_dataset(nostart, "linelist"), "missing start date")
  expect_equal(nrow(out2), 3)
})

# ---- death_date / recovery_date ----------------------------------------------------

test_that("death_date and recovery_date columns become outcome_date and event", {
  raw <- data.frame(onset = as.Date("2014-06-01") + 0:3,
                    died = as.Date(c("2014-06-08", NA, NA, "2014-06-12")),
                    rec = as.Date(c(NA, "2014-06-10", NA, NA)))
  out <- prepare_dataset(raw, "linelist", start_date = "onset", death_date = "died",
                         recovery_date = "rec")
  expect_named(out, c("start_date", "outcome_date", "event"))
  expect_equal(out$event, c("death", "recovery", NA, "death"))
  expect_equal(out$outcome_date, as.Date(c("2014-06-08", "2014-06-10", NA, "2014-06-12")))
  expect_no_error(estimate_cfr(out, "naive", dataset_type = "linelist"))
})

test_that("either date column alone is enough, and text dates use date_format", {
  raw <- data.frame(onset = c("01/06/2014", "02/06/2014"), died = c("05/06/2014", NA))
  out <- prepare_dataset(raw, "linelist", date_format = "%d/%m/%Y", start_date = "onset",
                         death_date = "died")
  expect_equal(out$event, c("death", NA))
  expect_equal(out$outcome_date[1], as.Date("2014-06-05"))
})

test_that("a case with both a death date and a recovery date is an error", {
  raw <- data.frame(onset = as.Date("2014-06-01") + 0:2,
                    died = as.Date(c("2014-06-08", NA, "2014-06-09")),
                    rec = as.Date(c(NA, "2014-06-10", "2014-06-11")))
  expect_error(prepare_dataset(raw, "linelist", start_date = "onset", death_date = "died",
                               recovery_date = "rec"), "both a death date and a recovery date.*row 3")
})

test_that("death_date / recovery_date cannot be mixed with outcome_date / event", {
  raw <- data.frame(start_date = as.Date("2014-06-01"), died = as.Date("2014-06-08"), event = "death")
  expect_error(prepare_dataset(raw, "linelist", death_date = "died", event = "event"), "not both")
  expect_error(prepare_dataset(raw, "linelist", death_date = "died", outcome_date = "died"), "not both")
})

test_that("date columns with no dates at all are refused", {
  raw <- data.frame(onset = as.Date("2014-06-01") + 0:1, died = NA, rec = NA)
  expect_error(prepare_dataset(raw, "linelist", start_date = "onset", death_date = "died",
                               recovery_date = "rec"), "have no dates")
  expect_error(prepare_dataset(raw, "linelist", start_date = "onset", death_date = "nope"),
               'Column "nope"')
})

# ---- round trip ----------------------------------------------------------------------

test_that("prepared data always pass check_dataset and run through estimate_cfr", {
  c1 <- prepare_dataset(counts_cumulative(), "count", cumulative = TRUE)
  expect_no_error(check_dataset(c1, "count"))
  expect_no_error(estimate_cfr(c1, "resolved"))
  l1 <- prepare_dataset(linelist_mixed(30), "linelist")
  expect_no_error(check_dataset(l1, "linelist"))
  expect_no_error(estimate_cfr(l1, "competing_risks", dataset_type = "linelist"))
})

# ---- case types ----------------------------------------------------------------------

typed_linelist <- function() {
  data.frame(onset = as.Date("2014-06-01") + 0:7,
             out = as.Date("2014-06-10") + 0:7,
             status = c("death", "recovery", "death", "death", "recovery", "death", "recovery", "death"),
             kind = c("Confirmed", "probable", " confirmed ", "Suspected", NA, "probable", "confirmed", ""),
             stringsAsFactors = FALSE)
}
prep_typed <- function(...) {
  prepare_dataset(typed_linelist(), "linelist", start_date = "onset", outcome_date = "out",
                  event = "status", case_type = "kind", ...)
}

test_that("a single case type keeps only those cases, and stores the type", {
  expect_message(out <- prep_typed(case_types = "confirmed"), "Left out 5 case")
  expect_equal(nrow(out), 3)
  expect_equal(out$event, c("death", "death", "recovery"))      # rows 1, 3 and 7
  expect_equal(out$case_type, rep("confirmed", 3))
  expect_named(out, c("start_date", "outcome_date", "event", "case_type"))
})

test_that("several case types are combined into one dataset, in your spelling", {
  expect_message(out <- prep_typed(case_types = c("Confirmed", "PROBABLE")), "Left out 3 case")
  expect_equal(nrow(out), 5)
  expect_equal(sort(unique(out$case_type)), c("Confirmed", "PROBABLE"))
  expect_equal(out$case_type[out$start_date == as.Date("2014-06-02")], "PROBABLE")
  expect_no_error(estimate_cfr(out, "naive", dataset_type = "linelist"))
})

test_that("the message names the types and the missing ones that were left out", {
  expect_message(prep_typed(case_types = "confirmed"), "Suspected")
  expect_message(prep_typed(case_types = "confirmed"), "no case type")
})

test_that("giving case_type without case_types keeps everything and carries the type", {
  out <- prep_typed()
  expect_equal(nrow(out), 8)
  expect_equal(out$case_type, c("Confirmed", "probable", "confirmed", "Suspected", NA, "probable",
                                "confirmed", NA))
})

test_that("case types are not used unless asked for", {
  out <- prepare_dataset(typed_linelist(), "linelist", start_date = "onset", outcome_date = "out",
                         event = "status")
  expect_named(out, c("start_date", "outcome_date", "event"))
  expect_equal(nrow(out), 8)
})

test_that("case types work with death_date / recovery_date", {
  raw <- data.frame(onset = as.Date("2014-06-01") + 0:3,
                    died = as.Date(c("2014-06-08", NA, "2014-06-09", NA)),
                    rec = as.Date(c(NA, "2014-06-10", NA, NA)),
                    kind = c("confirmed", "probable", "confirmed", "probable"))
  expect_message(out <- prepare_dataset(raw, "linelist", start_date = "onset", death_date = "died",
                                        recovery_date = "rec", case_type = "kind",
                                        case_types = "probable"), "Left out 2 case")
  expect_equal(nrow(out), 2)
  expect_equal(out$event, c("recovery", NA))
})

test_that("cases are filtered by type before other cleaning, so the warnings count only kept cases", {
  d <- typed_linelist()
  d$out[4] <- d$onset[4] - 2                      # a bad record, but a suspected case
  expect_no_warning(suppressMessages(
    prepare_dataset(d, "linelist", start_date = "onset", outcome_date = "out", event = "status",
                    case_type = "kind", case_types = "confirmed")))
  expect_warning(suppressMessages(
    prepare_dataset(d, "linelist", start_date = "onset", outcome_date = "out", event = "status",
                    case_type = "kind", case_types = c("confirmed", "suspected"))),
    "Dropped 1 case.*before the start date")
})

test_that("case type problems are reported", {
  expect_error(prep_typed(case_types = "imaginary"), 'No cases have the case type.*"Confirmed"')
  expect_error(prep_typed(case_types = c("confirmed", "Confirmed")), "more than once")
  expect_error(prep_typed(case_types = 1), "case_types")
  expect_error(prep_typed(case_types = character()), "case_types")
  expect_error(prepare_dataset(typed_linelist(), "linelist", start_date = "onset",
                               outcome_date = "out", event = "status", case_types = "confirmed"),
               "needs `case_type`")
  expect_error(prepare_dataset(typed_linelist(), "linelist", start_date = "onset",
                               outcome_date = "out", event = "status", case_type = "nope"),
               'Column "nope"')
  expect_error(prepare_dataset(counts_cumulative(), "count", cumulative = TRUE, case_type = "kind"),
               "only for linelists")
})

test_that("the input is not modified when filtering by case type", {
  d <- typed_linelist(); before <- d
  suppressMessages(prepare_dataset(d, "linelist", start_date = "onset", outcome_date = "out",
                                   event = "status", case_type = "kind", case_types = "confirmed"))
  expect_identical(d, before)
})

# ---- remove_rows ---------------------------------------------------------------------

test_that("remove_rows drops rows first, so a header-code row does not break the dates", {
  raw <- data.frame(report_date = c("#date +report", "2020-07-10", "2020-07-11", "2020-07-12"),
                    cases = c("#affected", "5", "9", "20"), deaths = c("#killed", "1", "3", "8"),
                    stringsAsFactors = FALSE)
  expect_error(prepare_dataset(raw, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                               date = "report_date", cases_total = "cases", deaths_total = "deaths"),
               "do not match")
  expect_message(
    out <- prepare_dataset(raw, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                           date = "report_date", cases_total = "cases", deaths_total = "deaths",
                           remove_rows = 1),
    "Removed 1 row")
  expect_equal(out$cases_total, c(5, 9, 20))
  expect_equal(out$date, as.Date("2020-07-10") + 0:2)
})

test_that("remove_rows can remove several rows, in any order, and works for linelists", {
  d <- linelist_mixed(20)
  before <- d
  expect_message(out <- prepare_dataset(d, "linelist", remove_rows = c(5, 2, 2, 9)), "Removed 3 row")
  expect_equal(nrow(out), 17)
  expect_identical(d, before)
  expect_equal(out$start_date, d$start_date[-c(2, 5, 9)])
})

test_that("remove_rows refers to the rows as supplied, before any sorting", {
  raw <- data.frame(date = as.Date("2014-06-01") + c(2, 0, 1), cases_total = c(20, 5, 9),
                    deaths_total = c(8, 1, 3))
  out <- suppressMessages(prepare_dataset(raw, "count", cumulative = TRUE, remove_rows = 1))
  expect_equal(out$date, as.Date("2014-06-01") + 0:1)        # the 3 June row (row 1) is gone
})

test_that("remove_rows is checked", {
  d <- counts_cumulative()
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, remove_rows = 0), "remove_rows")
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, remove_rows = -1), "remove_rows")
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, remove_rows = 1.5), "remove_rows")
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, remove_rows = "a"), "remove_rows")
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, remove_rows = NA), "remove_rows")
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, remove_rows = 11), "beyond the end")
  expect_error(prepare_dataset(d, "count", cumulative = TRUE, remove_rows = 1:10), "every row")
})

test_that("drop_no_outcome leaves out cases with no outcome date; default keeps them", {
  ll <- data.frame(
    start_date = c("2014-06-01", "2014-06-02", "2014-06-03", "2014-06-04"),
    outcome_date = c("2014-06-08", NA, "2014-06-10", NA),
    event = c("death", NA, "recovery", NA)
  )
  kept <- prepare_dataset(ll, "linelist", date_format = "%Y-%m-%d")
  expect_equal(nrow(kept), 4)
  expect_message(
    dropped <- prepare_dataset(ll, "linelist", date_format = "%Y-%m-%d", drop_no_outcome = TRUE),
    "Left out 2 case"
  )
  expect_equal(nrow(dropped), 2)
  expect_false(anyNA(dropped$event))
  # dropping everything unresolved leaves no outcomes -> error only if none remain
  none <- ll; none$event <- NA; none$outcome_date <- NA
  expect_error(suppressMessages(
    prepare_dataset(none, "linelist", date_format = "%Y-%m-%d", drop_no_outcome = TRUE)),
    "No deaths or recoveries")
})

test_that("drop_no_start = FALSE errors on cases without a start date", {
  ll <- data.frame(
    start_date = c("2014-06-01", NA, "2014-06-03"),
    outcome_date = c("2014-06-08", "2014-06-09", "2014-06-10"),
    event = c("death", "death", "recovery")
  )
  expect_warning(d <- prepare_dataset(ll, "linelist", date_format = "%Y-%m-%d"),
                 "missing start date")
  expect_equal(nrow(d), 2)
  expect_error(prepare_dataset(ll, "linelist", date_format = "%Y-%m-%d", drop_no_start = FALSE),
               "no start date \\(e.g. row 2\\)")
  expect_error(prepare_dataset(ll, "linelist", date_format = "%Y-%m-%d", drop_no_outcome = NA),
               "must be TRUE or FALSE")
})

test_that("fill_blanks fills blank counts as the Python does, and is off by default", {
  cum <- data.frame(date = as.Date("2014-06-01") + 0:4,
                    cases_total = c(NA, 5, NA, 9, 12),
                    deaths_total = c(NA, 1, 2, NA, 4))
  expect_error(prepare_dataset(cum, "count", cumulative = TRUE), "missing value")
  expect_message(
    d <- prepare_dataset(cum, "count", cumulative = TRUE, fill_blanks = TRUE),
    "Filled 4 blank"
  )
  expect_equal(d$cases_total, c(0, 5, 5, 9, 12))
  expect_equal(d$deaths_total, c(0, 1, 2, 2, 4))

  perday <- data.frame(date = as.Date("2014-06-01") + 0:3,
                       cases_total = c(2, NA, 3, 1), deaths_total = c(0, 1, NA, 1))
  d2 <- suppressMessages(prepare_dataset(perday, "count", cumulative = FALSE, fill_blanks = TRUE))
  expect_equal(d2$cases_total, c(2, 2, 5, 6))
  expect_equal(d2$deaths_total, c(0, 1, 1, 2))

  # rows given out of order are filled in date order
  shuffled <- cum[c(3, 1, 5, 2, 4), ]
  d3 <- suppressMessages(prepare_dataset(shuffled, "count", cumulative = TRUE, fill_blanks = TRUE))
  expect_equal(d3$cases_total, c(0, 5, 5, 9, 12))

  expect_error(prepare_dataset(cum, "count", cumulative = TRUE, fill_blanks = NA),
               "must be TRUE or FALSE")
})

test_that("long_format turns long-format counts into one row per date", {
  long <- data.frame(
    reference_date = rep(as.character(as.Date("2026-05-14") + 0:2), each = 4),
    place = rep(c("A", "B"), 6),
    measure = rep(c("cases", "cases", "deaths", "deaths"), 3),
    class = rep(c("confirmed", "confirmed", "confirmed", "suspected"), 3),
    value = c(1, 2, 0, 9,  2, 3, 1, 9,  4, 5, 2, 9)
  )
  lf <- list(cases = "cases", deaths = "deaths", keep = list(class = "confirmed"))
  d <- prepare_dataset(long, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                       date = "reference_date", long_format = lf)
  expect_equal(d$cases_total, c(3, 5, 9))
  # deaths only counted for place A (place B's deaths are 'suspected' and filtered out)
  expect_equal(d$deaths_total, c(0, 1, 2))
  expect_equal(names(d), c("date", "cases_total", "deaths_total"))

  # a measure missing on a date is blank: error unless fill_blanks
  gap <- long[!(long$reference_date == "2026-05-15" & long$measure == "deaths"), ]
  expect_error(prepare_dataset(gap, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                               date = "reference_date", long_format = lf), "missing value")
  g <- suppressMessages(prepare_dataset(gap, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                       date = "reference_date", long_format = lf, fill_blanks = TRUE))
  expect_equal(g$deaths_total, c(0, 0, 2))

  # recoveries optional, and errors
  expect_error(prepare_dataset(long, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                 date = "reference_date", long_format = list(cases = "cases")), "needs `deaths`")
  expect_error(prepare_dataset(long, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                 date = "reference_date", long_format = list(cases = "cases", deaths = "nope")),
               "No rows have")
  expect_error(prepare_dataset(long, "count", date_format = "%Y-%m-%d", cumulative = TRUE,
                 date = "reference_date", long_format = list(cases = "cases", deaths = "deaths", bad = 1)),
               "Unknown entry")
  expect_error(prepare_dataset(data.frame(start_date = "2014-01-01"), "linelist",
                 long_format = lf), "only for count")
})
