#' Put a dataset into the format needed by estimate_cfr
#'
#' Takes a dataset with your own column names and date format and returns a data
#' frame in the format `estimate_cfr()` requires (see "Data formats" in
#' [estimate_cfr()]). Your data are not modified; a new data frame is returned.
#'
#' For count data, columns are renamed, dates parsed, rows sorted by date and, if
#' the counts are per-day (`cumulative = FALSE`), converted to cumulative counts.
#'
#' For a linelist, columns are renamed, dates parsed and outcomes recoded to
#' `"death"`, `"recovery"` or `NA` (no outcome yet). If your data have separate death
#' and recovery date columns (`death_date`, `recovery_date`) instead of an outcome
#' date and outcome type, these are combined into `outcome_date` and `event`. Outcome values other than the
#' death and recovery labels you give are treated as "no outcome yet" and reported in
#' a message. Cases with a missing start date or an outcome date before the start
#' date are dropped with a warning (see `drop_no_start`). Cases with no outcome date are
#' kept as "no outcome yet" unless `drop_no_outcome = TRUE`. Note that delay distributions used must reflect the
#' start date chosen (e.g. use a first report to death delay for death if start
#' date = first report). Where possible the delay distribution estimate should be from
#' the same outbreak as the data.
#'
#' Problems that cannot be fixed automatically, such as missing, negative or
#' non-numeric counts or duplicated dates, stop with an error that says where the
#' problem is. Cumulative counts that go down also stop with an error, unless
#' `correct_decreases = TRUE`.
#'
#' @param data Your dataset, a data frame.
#' @param dataset_type One of "count" (one row per date) or "linelist" (one row per
#'   case).
#' @param date_format Format of the dates if they are stored as text, as used by
#'   [strptime()], e.g. `"%d/%m/%Y"` for 31/12/2014 or `"%Y-%m-%d"` for 2014-12-31.
#'   Not needed for columns that are already of class Date.
#' @param cumulative Count data only: `TRUE` if `cases_total`, `deaths_total` (and
#'   `recoveries_total`) are already cumulative totals, `FALSE` if they are new cases,
#'   deaths and recoveries per day, which are then converted to cumulative totals.
#' @param correct_decreases Count data with `cumulative = TRUE` only. If `FALSE` (the
#'   default), cumulative counts that go down are an error. If `TRUE`, each downward
#'   revision is corrected by scaling all earlier values in that column by
#'   `current / previous` (the new value over the value just before it) and rounding to
#'   the nearest whole number (halves to even, as numpy's `rint`). Rows are processed
#'   in date order and each column separately, and later revisions act on the already
#'   corrected earlier values. The result is a series that never goes down.
#' @param remove_rows Rows of `data` to leave out, as row numbers (row 1 is the first row of
#'   your data frame, below the column names). Use it for rows that are not data, such as
#'   a second header row of column codes or notes, or for a few early rows you do not
#'   want to use. Done first, before anything else, so these rows can contain anything.
#'   `NULL` (the default) removes nothing.
#' @param fill_blanks Count data only. `FALSE` (the default) stops with an error if a count
#'   is blank (`NA`). `TRUE` fills blanks in the following way: for cumulative
#'   counts the previous value is carried forward (0 before the first value); for per-day
#'   counts a blank is taken to be 0. A message says how many were filled. Use with care:
#'   a column that is mostly blank (e.g. recoveries reported only occasionally) becomes
#'   a flat series, which can make the "resolved" CFR meaningless.
#' @param long_format Count data only. Use if your counts are in "long" format: one row
#'   per measurement (a date, a place, what was measured and a value) rather than one
#'   row per date. Give a list saying how to read it:
#'   * `measure_column` (default `"measure"`) and `value_column` (default `"value"`): the
#'     columns holding what was measured and the number;
#'   * `cases`, `deaths` and (optional) `recoveries`: the entries of `measure_column`
#'     that are the cases, deaths and recoveries;
#'   * `keep` (optional): a named list of columns and the values to keep, e.g.
#'     `list(case_classification = "confirmed")`, to use only some rows.
#'
#'   Rows are kept as asked, then the values are added up for each date to give one row
#'   per date; `date` names the date column. For example, if the file has one row per
#'   place per date, the places are added together. Dates where a measure has no row
#'   are blank (see `fill_blanks`). `cases_total`, `deaths_total` and `recoveries_total`
#'   are ignored. `NULL` (the default) means your data are already one row per date.
#' @param drop_no_start,drop_no_outcome Linelists only. `drop_no_start = TRUE` (the
#'   default) leaves out, with a warning, cases with no start date; `FALSE` stops with an
#'   error instead, since `estimate_cfr()` cannot use a case without a start date.
#'   `drop_no_outcome = FALSE` (the default) keeps cases with no outcome date as
#'   "no outcome yet"; `TRUE` leaves them out (with a message), so only cases with a
#'   known death or recovery remain.
#' @param date,cases_total,deaths_total,recoveries_total Count data only: the names of
#'   the columns in `data` holding the date and the cases, deaths and recoveries.
#'   `recoveries_total` is optional (only the "resolved" method needs it): leave it
#'   out if your data have no recoveries.
#' @param start_date,outcome_date,event Linelist only: the names of the columns in
#'   `data` holding the date the case started (onset or first report), the date of its
#'   outcome, and what the outcome was.
#' @param death_date,recovery_date Linelist only: use these instead of `outcome_date`
#'   and `event` if your data have one date column for deaths and another for
#'   recoveries. Give the name of either or both columns. A case with a death date is a
#'   death, one with only a recovery date is a recovery, and one with neither has no
#'   outcome yet. A case with both dates is an error.
#'   `outcome_date`, `event`, `death_label` and `recovery_label` are then not used.
#' @param death_label,recovery_label Linelist only: the values in the `event` column
#'   that mean death and recovery respectively. Can be vectors, e.g. `c("died", "dead")`. Matching
#'   ignores case and surrounding spaces.
#' @param case_type,case_types Linelist only. `case_type` is the name of a column holding
#'   the type of each case, e.g. "confirmed", "probable" or "suspected".
#'   `case_types` is which types to keep, as one value or several, e.g.
#'   `c("confirmed", "probable")`; the kept cases are analysed together as one dataset.
#'   Matching ignores case and surrounding spaces, and the values in the output use
#'   your spelling from `case_types`. Cases of any other type, or with no type, are
#'   left out, with a message saying how many. If you give `case_type` but not
#'   `case_types`, all cases are kept and the type is just carried into the output. The
#'   default `NULL` ignores case type altogether. Not available for count data
#'   (prepare one dataset per case type instead).
#' @return A data frame ready for [estimate_cfr()]. For count data: columns `date`,
#'   `cases_total`, `deaths_total` and, if given, `recoveries_total`. For a linelist:
#'   `start_date`, `outcome_date` and `event`, and `case_type` if you gave `case_type`.
#' @export
#' @examples
#' # per-day counts with day/month/year dates and different column names
#' daily <- data.frame(
#'   day = c("01/06/2014", "02/06/2014", "03/06/2014"),
#'   new_cases = c(5, 4, 11),
#'   new_deaths = c(1, 2, 5)
#' )
#' prepare_dataset(daily, dataset_type = "count", date_format = "%d/%m/%Y",
#'                 cumulative = FALSE, date = "day", cases_total = "new_cases",
#'                 deaths_total = "new_deaths", recoveries_total = NULL)
#'
#' # linelist
#' cases <- data.frame(
#'   onset = c("2014-06-01", "2014-06-02", "2014-06-02"),
#'   outcome_on = c("2014-06-08", "2014-06-12", NA),
#'   status = c("Died", "Recovered", "Unknown")
#' )
#' prepare_dataset(cases, dataset_type = "linelist", date_format = "%Y-%m-%d",
#'                 start_date = "onset", outcome_date = "outcome_on", event = "status",
#'                 death_label = "died", recovery_label = "recovered")
prepare_dataset <- function(data,
                            dataset_type,
                            date_format = NULL,
                            cumulative,
                            correct_decreases = FALSE,
                            date = "date",
                            cases_total = "cases_total",
                            deaths_total = "deaths_total",
                            recoveries_total = "recoveries_total",
                            start_date = "start_date",
                            outcome_date = "outcome_date",
                            event = "event",
                            death_date = NULL,
                            recovery_date = NULL,
                            death_label = "death",
                            recovery_label = "recovery",
                            case_type = NULL,
                            case_types = NULL,
                            remove_rows = NULL,
                            drop_no_start = TRUE,
                            drop_no_outcome = FALSE,
                            fill_blanks = FALSE,
                            long_format = NULL
                            ){
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  if (nrow(data) == 0) stop("`data` has no rows.", call. = FALSE)
  if (missing(dataset_type) || !is.character(dataset_type) || length(dataset_type) != 1 ||
      !dataset_type %in% c("count", "linelist")) {
    stop('`dataset_type` must be given, as either "count" or "linelist".', call. = FALSE)
  }
  if (!is.null(date_format) && (!is.character(date_format) || length(date_format) != 1)) {
    stop('`date_format` must be a single text string such as "%d/%m/%Y".', call. = FALSE)
  }
  data <- drop_rows(data, remove_rows)
  if (!is.null(long_format) && dataset_type == "linelist") {
    stop("`long_format` is only for count data.", call. = FALSE)
  }

  if (dataset_type == "count") {
    if (missing(cumulative) || !is.logical(cumulative) || length(cumulative) != 1 ||
        is.na(cumulative)) {
      stop("For count data, `cumulative` must be given as TRUE (counts are already ",
           "cumulative totals) or FALSE (counts are per day).", call. = FALSE)
    }
    if (!is.logical(correct_decreases) || length(correct_decreases) != 1 ||
        is.na(correct_decreases)) {
      stop("`correct_decreases` must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.null(case_type) || !is.null(case_types)) {
      stop("`case_type` and `case_types` are only for linelists. For count data, prepare ",
           "one dataset per case type.", call. = FALSE)
    }
    recoveries_given <- !missing(recoveries_total)
    if (!is.null(long_format)) {
      data <- long_to_wide(data, long_format, date, date_format)
      date <- "date"; cases_total <- "cases_total"; deaths_total <- "deaths_total"
      recoveries_total <- "recoveries_total"; recoveries_given <- !is.null(long_format$recoveries)
    }
    out <- prepare_counts(data, date_format, cumulative, correct_decreases, date, cases_total, deaths_total,
                          recoveries_total, recoveries_given = recoveries_given,
                          fill_blanks = fill_blanks)
  } else {
    if ((!is.null(death_date) || !is.null(recovery_date)) &&
        (!missing(outcome_date) || !missing(event))) {
      stop("Give either `death_date` and/or `recovery_date`, or `outcome_date` and `event`, ",
           "not both.", call. = FALSE)
    }
    chosen <- select_case_types(data, case_type, case_types)
    out <- prepare_linelist(chosen$data, date_format, start_date, outcome_date, event,
                            death_date, recovery_date, death_label, recovery_label,
                            chosen$case_type, drop_no_start, drop_no_outcome)
  }

  # safety net: what we return must pass the checks estimate_cfr() will run
  tryCatch(check_dataset(out, dataset_type),
           error = function(e) stop("prepare_dataset() could not produce a valid dataset: ",
                                    conditionMessage(e), call. = FALSE))
  out
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# Leave out the rows numbered in `remove_rows`.
drop_rows <- function(data, remove_rows) {
  if (is.null(remove_rows)) return(data)
  if (!is.numeric(remove_rows) || length(remove_rows) == 0 || anyNA(remove_rows) ||
      any(remove_rows != round(remove_rows)) || any(remove_rows < 1)) {
    stop("`remove_rows` must be row numbers: whole numbers of 1 or more, e.g. 1:10.",
         call. = FALSE)
  }
  remove_rows <- unique(remove_rows)
  too_big <- remove_rows[remove_rows > nrow(data)]
  if (length(too_big) > 0) {
    stop("`remove_rows` has row number(s) beyond the end of `data` (", nrow(data), " rows): ",
         paste(utils::head(too_big, 3), collapse = ", "), ".", call. = FALSE)
  }
  if (length(remove_rows) == nrow(data)) {
    stop("`remove_rows` would remove every row of `data`.", call. = FALSE)
  }
  message("Removed ", length(remove_rows), " row(s) as asked (`remove_rows`).")
  data[-remove_rows, , drop = FALSE]
}

# Pull one column out of `data` by name.
get_column <- function(data, col, arg) {
  if (!is.character(col) || length(col) != 1 || is.na(col)) {
    stop("`", arg, "` must be the name of a column in `data`, as a single text string.",
         call. = FALSE)
  }
  if (!col %in% names(data)) {
    stop("Column \"", col, "\" (given as `", arg, "`) is not in `data`. Columns found: ",
         paste0('"', names(data), '"', collapse = ", "), ".", call. = FALSE)
  }
  data[[col]]
}

# Convert a column to class Date. Text dates are read with `date_format`.
parse_dates <- function(x, date_format, arg) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.logical(x) && all(is.na(x))) return(as.Date(rep(NA_real_, length(x))))  # an empty column
  if (is.factor(x)) x <- as.character(x)
  if (!is.character(x)) {
    stop("Column given as `", arg, "` must hold dates, or dates written as text.",
         call. = FALSE)
  }
  if (is.null(date_format)) {
    stop("Column given as `", arg, "` holds dates as text, so `date_format` is needed, ",
         'e.g. "%d/%m/%Y" for 31/12/2014 or "%Y-%m-%d" for 2014-12-31.', call. = FALSE)
  }
  x <- trimws(x)
  x[x == ""] <- NA
  out <- as.Date(x, format = date_format)
  bad <- is.na(out) & !is.na(x)
  if (any(bad)) {
    examples <- unique(x[bad])
    stop(sum(bad), " value(s) in the column given as `", arg, "` do not match ",
         'date_format "', date_format, '", e.g. ',
         paste0('"', examples[seq_len(min(3, length(examples)))], '"', collapse = ", "), ".",
         call. = FALSE)
  }
  out
}

# Convert a count column to numeric, refusing text that is not a number.
parse_counts <- function(x, arg) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    num <- suppressWarnings(as.numeric(trimws(x)))
    bad <- is.na(num) & !is.na(x) & trimws(x) != ""
    if (any(bad)) {
      stop("Column given as `", arg, "` has values that are not numbers, e.g. \"",
           x[bad][1], '".', call. = FALSE)
    }
    return(num)
  }
  if (!is.numeric(x)) stop("Column given as `", arg, "` must be numeric.", call. = FALSE)
  as.numeric(x)
}

# Scale earlier values back in time at each downward revision: when
# x[i] < x[i-1], all of x[1..i-1] become round(x[1..i-1] * x[i] / x[i-1]).
# R's round() and numpy's rint both round halves to even.
correct_downward_revisions <- function(x) {
  for (i in seq_along(x)[-1]) {
    if (x[i] < x[i - 1]) {
      x[seq_len(i - 1)] <- round(x[seq_len(i - 1)] * (x[i] / x[i - 1]))
    }
  }
  x
}

# Turn long-format counts into one row per date (see `long_format` in prepare_dataset()).
long_to_wide <- function(data, long, date, date_format) {
  if (!is.list(long) || is.data.frame(long) || is.null(names(long))) {
    stop("`long_format` must be a named list, e.g. list(cases = \"cases\", deaths = ",
         "\"deaths\"). See ?prepare_dataset.", call. = FALSE)
  }
  allowed <- c("measure_column", "value_column", "cases", "deaths", "recoveries", "keep")
  extra <- setdiff(names(long), allowed)
  if (length(extra) > 0) {
    stop("Unknown entry in `long_format`: ", paste(extra, collapse = ", "), ". Allowed: ",
         paste(allowed, collapse = ", "), ".", call. = FALSE)
  }
  for (need in c("cases", "deaths")) {
    if (is.null(long[[need]])) stop("`long_format` needs `", need, "`.", call. = FALSE)
  }
  mcol <- if (is.null(long$measure_column)) "measure" else long$measure_column
  vcol <- if (is.null(long$value_column)) "value" else long$value_column
  measure <- as.character(get_column(data, mcol, "long_format$measure_column"))
  value <- parse_counts(get_column(data, vcol, "long_format$value_column"), "long_format$value_column")
  dates <- parse_dates(get_column(data, date, "date"), date_format, "date")

  keep <- rep(TRUE, nrow(data))
  if (!is.null(long$keep)) {
    if (!is.list(long$keep) || is.null(names(long$keep))) {
      stop("`long_format$keep` must be a named list, e.g. list(case_classification = ",
           "\"confirmed\").", call. = FALSE)
    }
    for (nm in names(long$keep)) {
      keep <- keep & as.character(get_column(data, nm, "long_format$keep")) %in% long$keep[[nm]]
    }
  }
  if (anyNA(dates[keep])) {
    stop(sum(is.na(dates[keep])), " row(s) have a missing date; every row needs a date.",
         call. = FALSE)
  }

  wide <- NULL
  parts <- c(cases_total = "cases", deaths_total = "deaths", recoveries_total = "recoveries")
  for (col in names(parts)) {
    label <- long[[parts[[col]]]]
    if (is.null(label)) next
    rows <- keep & measure %in% label
    if (!any(rows)) {
      stop("No rows have `", mcol, "` = ", paste0('"', label, '"', collapse = "/"),
           " (after `keep`) for ", parts[[col]], ".", call. = FALSE)
    }
    # NA values are ignored when adding up; a date with only NAs stays blank
    tot <- tapply(value[rows], format(dates[rows]), function(v) if (all(is.na(v))) NA_real_ else sum(v, na.rm = TRUE))
    one <- data.frame(date = as.Date(names(tot)), v = as.numeric(tot))
    names(one)[2] <- col
    wide <- if (is.null(wide)) one else merge(wide, one, by = "date", all = TRUE)
  }
  wide
}

prepare_counts <- function(data, date_format, cumulative, correct_decreases, date, cases_total, deaths_total,
                           recoveries_total, recoveries_given, fill_blanks = FALSE) {
  # recoveries are optional: if the argument was left alone and the default column is
  # not there, there simply are none
  if (is.null(recoveries_total) ||
      (!recoveries_given && !recoveries_total %in% names(data))) {
    recoveries_total <- NULL
  }

  out <- data.frame(date = parse_dates(get_column(data, date, "date"), date_format, "date"),
                    cases_total = parse_counts(get_column(data, cases_total, "cases_total"),
                                               "cases_total"),
                    deaths_total = parse_counts(get_column(data, deaths_total, "deaths_total"),
                                                "deaths_total"))
  if (!is.null(recoveries_total)) {
    out$recoveries_total <- parse_counts(get_column(data, recoveries_total, "recoveries_total"),
                                         "recoveries_total")
  }
  count_cols <- setdiff(names(out), "date")

  if (anyNA(out$date)) {
    stop(sum(is.na(out$date)), " row(s) have a missing date; every row needs a date.",
         call. = FALSE)
  }
  if (anyDuplicated(out$date)) {
    dup <- unique(out$date[duplicated(out$date)])
    stop("Dates must be unique (one row per date). Duplicated: ",
         paste(format(dup[seq_len(min(3, length(dup)))]), collapse = ", "), ".", call. = FALSE)
  }
  out <- out[order(out$date), , drop = FALSE]
  rownames(out) <- NULL
  if (!is.logical(fill_blanks) || length(fill_blanks) != 1 || is.na(fill_blanks)) {
    stop("`fill_blanks` must be TRUE or FALSE.", call. = FALSE)
  }
  if (fill_blanks) {
    n_blank <- sum(vapply(out[count_cols], function(v) sum(is.na(v)), numeric(1)))
    if (n_blank > 0) {
      out[count_cols] <- lapply(out[count_cols], function(v) {
        if (cumulative) {
          # as in the Python: carry the last value forward, 0 before the first value
          last <- cumsum(!is.na(v))
          v <- c(0, v[!is.na(v)])[last + 1]
        } else {
          v[is.na(v)] <- 0   # no count reported = 0 new
        }
        v
      })
      message("Filled ", n_blank, " blank count(s) (`fill_blanks = TRUE`): ",
              if (cumulative) "carried the previous value forward (0 before the first value)."
              else "set to 0.")
    }
  }
  for (col in count_cols) {
    if (anyNA(out[[col]])) {
      stop("Column `", col, "` has ", sum(is.na(out[[col]])), " missing value(s). Fill them ",
           "in before calling prepare_dataset(), or use `fill_blanks = TRUE`.",
           call. = FALSE)
    }
    if (any(out[[col]] < 0)) {
      stop("Column `", col, "` has negative values.", call. = FALSE)
    }
  }

  if (!cumulative) {
    out[count_cols] <- lapply(out[count_cols], cumsum)
  } else if (correct_decreases) {
    too_many <- function(d) {
      bad <- d$deaths_total > d$cases_total
      if (!is.null(d$recoveries_total)) bad <- bad | d$deaths_total + d$recoveries_total > d$cases_total
      bad
    }
    already_bad <- any(too_many(out))
    out[count_cols] <- lapply(out[count_cols], correct_downward_revisions)
    if (!already_bad && any(too_many(out))) {
      stop("Correcting the downward revisions (`correct_decreases = TRUE`) made deaths",
           if (!is.null(out$recoveries_total)) " (or deaths + recoveries)" else "",
           " exceed cases on ", format(out$date[which(too_many(out))[1]]),
           ", which was not the case in your original data. Each column is scaled and ",
           "rounded separately, so the corrected series can become inconsistent. Check the ",
           "revisions in your data around that date or apply a different correction.", call. = FALSE)
    }
  } else {
    for (col in count_cols) {
      drop_at <- which(diff(out[[col]]) < 0)
      if (length(drop_at) > 0) {
        stop("`", col, "` is not cumulative: it goes down on ", format(out$date[drop_at[1] + 1]),
             ". If these are per-day counts, use cumulative = FALSE; to correct downward ",
           "revisions instead, use correct_decreases = TRUE.", call. = FALSE)
      }
    }
  }

  if (any(out$deaths_total > out$cases_total)) {
    stop("`deaths_total` exceeds `cases_total` on ",
         format(out$date[which(out$deaths_total > out$cases_total)[1]]), ".", call. = FALSE)
  }
  if (!is.null(recoveries_total) &&
      any(out$deaths_total + out$recoveries_total > out$cases_total)) {
    stop("`deaths_total` + `recoveries_total` exceeds `cases_total` on ",
         format(out$date[which(out$deaths_total + out$recoveries_total > out$cases_total)[1]]),
         ".", call. = FALSE)
  }
  out
}

# Keep only the cases of the types asked for. Returns the (possibly smaller) data and the
# case type of each of its rows (NULL if case types are not used).
select_case_types <- function(data, case_type, case_types) {
  if (is.null(case_type)) {
    if (!is.null(case_types)) {
      stop("`case_types` needs `case_type`, the name of the column that holds the case type.",
           call. = FALSE)
    }
    return(list(data = data, case_type = NULL))
  }
  raw <- get_column(data, case_type, "case_type")
  type <- trimws(as.character(raw))
  type[type == ""] <- NA
  if (is.null(case_types)) return(list(data = data, case_type = type))

  if (!is.character(case_types) || length(case_types) == 0 || anyNA(case_types)) {
    stop("`case_types` must be one or more case types, as text, e.g. ",
         'c("confirmed", "probable").', call. = FALSE)
  }
  wanted <- tolower(trimws(case_types))
  if (anyDuplicated(wanted)) stop("`case_types` has the same type more than once.", call. = FALSE)
  matched <- match(tolower(type), wanted)
  keep <- !is.na(matched)
  if (!any(keep)) {
    found <- unique(type[!is.na(type)])
    stop("No cases have the case type(s) ", paste0('"', case_types, '"', collapse = ", "),
         ". Types found in `", case_type, "`: ",
         if (length(found) > 0) paste0('"', found, '"', collapse = ", ") else "none", ".",
         call. = FALSE)
  }
  if (any(!keep)) {
    other <- unique(type[!keep & !is.na(type)])
    message("Left out ", sum(!keep), " case(s) whose case type is not ",
            paste0('"', case_types, '"', collapse = "/"),
            if (anyNA(type[!keep])) " (including cases with no case type)" else "",
            if (length(other) > 0) paste0(": ", paste0('"', other[seq_len(min(5, length(other)))], '"',
                                                       collapse = ", "),
                                          if (length(other) > 5) ", ..." else "") else "", ".")
  }
  list(data = data[keep, , drop = FALSE], case_type = case_types[matched[keep]])
}

prepare_linelist <- function(data, date_format, start_date, outcome_date, event,
                             death_date, recovery_date, death_label, recovery_label,
                             case_type = NULL, drop_no_start = TRUE, drop_no_outcome = FALSE) {
  for (nm in c("drop_no_start", "drop_no_outcome")) {
    v <- get(nm)
    if (!is.logical(v) || length(v) != 1 || is.na(v)) {
      stop("`", nm, "` must be TRUE or FALSE.", call. = FALSE)
    }
  }
  by_dates <- !is.null(death_date) || !is.null(recovery_date)
  start <- parse_dates(get_column(data, start_date, "start_date"), date_format, "start_date")

  if (by_dates) {
    # one date column per outcome: the event is whichever date is present
    blank <- rep(as.Date(NA), nrow(data))
    died <- if (is.null(death_date)) blank else
      parse_dates(get_column(data, death_date, "death_date"), date_format, "death_date")
    recovered <- if (is.null(recovery_date)) blank else
      parse_dates(get_column(data, recovery_date, "recovery_date"), date_format, "recovery_date")
    both <- !is.na(died) & !is.na(recovered)
    if (any(both)) {
      stop(sum(both), " case(s) have both a death date and a recovery date (e.g. row ",
           which(both)[1], "). A case can only have one outcome: fix or remove one of the dates.",
           call. = FALSE)
    }
    out <- data.frame(start_date = start,
                      outcome_date = ifelse(!is.na(died), died, recovered),
                      event = ifelse(!is.na(died), "death",
                                     ifelse(!is.na(recovered), "recovery", NA_character_)),
                      stringsAsFactors = FALSE)
    out$outcome_date <- as.Date(out$outcome_date, origin = "1970-01-01")
  } else {
    out <- data.frame(
      start_date = start,
      outcome_date = parse_dates(get_column(data, outcome_date, "outcome_date"), date_format,
                                 "outcome_date"),
      event = NA_character_,
      stringsAsFactors = FALSE
    )

    # recode outcomes
    if (!is.character(death_label) || !is.character(recovery_label) ||
        length(death_label) == 0 || length(recovery_label) == 0) {
      stop("`death_label` and `recovery_label` must be text values (or vectors of them).",
           call. = FALSE)
    }
    clean <- function(v) tolower(trimws(as.character(v)))
    if (length(intersect(clean(death_label), clean(recovery_label))) > 0) {
      stop("`death_label` and `recovery_label` must not share any values.", call. = FALSE)
    }
    raw <- get_column(data, event, "event")
    lc <- clean(raw)
    out$event <- ifelse(lc %in% clean(death_label), "death",
                        ifelse(lc %in% clean(recovery_label), "recovery", NA_character_))
    unrecognised <- unique(as.character(raw)[is.na(out$event) & !is.na(raw) & trimws(lc) != ""])
    if (length(unrecognised) > 0) {
      message("Treated as 'no outcome yet': ",
              paste0('"', unrecognised[seq_len(min(5, length(unrecognised)))], '"', collapse = ", "),
              if (length(unrecognised) > 5) ", ..." else "",
              ". (Recognised: death = ", paste0('"', death_label, '"', collapse = "/"),
              ", recovery = ", paste0('"', recovery_label, '"', collapse = "/"), ".)")
    }

    # an outcome needs both its type and its date
    no_date <- !is.na(out$event) & is.na(out$outcome_date)
    if (any(no_date)) {
      warning(sum(no_date), " case(s) have an outcome but no outcome date; treated as no ",
              "outcome yet.", call. = FALSE)
      out$event[no_date] <- NA_character_
    }
    no_event <- is.na(out$event) & !is.na(out$outcome_date)
    if (any(no_event)) {
      warning(sum(no_event), " case(s) have an outcome date but no recognised death or ",
              "recovery; the outcome date was ignored.", call. = FALSE)
      out$outcome_date[no_event] <- as.Date(NA)
    }
  }

  if (!is.null(case_type)) out$case_type <- case_type

  # impossible records
  no_start <- is.na(out$start_date)
  if (any(no_start) && !drop_no_start) {
    stop(sum(no_start), " case(s) have no start date (e.g. row ", which(no_start)[1], "). ",
         "estimate_cfr() needs a start date for every case: set `drop_no_start = TRUE` to ",
         "leave them out, or fill in the dates.", call. = FALSE)
  }
  if (any(no_start)) {
    warning("Dropped ", sum(no_start), " case(s) with a missing start date.", call. = FALSE)
  }
  before <- !no_start & !is.na(out$outcome_date) & out$outcome_date < out$start_date
  if (any(before)) {
    warning("Dropped ", sum(before), " case(s) whose outcome date is before the start date.",
            call. = FALSE)
  }
  out <- out[!(no_start | before), , drop = FALSE]

  # cases with no outcome (no outcome date) are kept as 'no outcome yet' unless asked
  if (drop_no_outcome) {
    none <- is.na(out$event)
    if (any(none)) {
      message("Left out ", sum(none), " case(s) with no outcome date (`drop_no_outcome = TRUE`).")
      out <- out[!none, , drop = FALSE]
    }
  }
  rownames(out) <- NULL

  if (!any(out$event %in% c("death", "recovery"))) {
    if (by_dates) {
      stop("No deaths or recoveries found: the death and recovery date columns have no ",
           "dates.", call. = FALSE)
    }
    stop("No deaths or recoveries found in the `event` column (using death = ",
         paste0('"', death_label, '"', collapse = "/"), ", recovery = ",
         paste0('"', recovery_label, '"', collapse = "/"), "). Check `death_label` and ",
         "`recovery_label`.", call. = FALSE)
  }
  out
}
