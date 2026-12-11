#' Plot CFR estimates
#'
#' Plots the results of [estimate_cfr()], for one or several methods, using base
#' graphics.
#'
#' Two types of plot are available:
#' * `"by_date"`: how the estimates change over time. One line per method, with the
#'   confidence interval as a shaded band. Needs estimates at more than one time point,
#'   for example from `estimate_cfr(..., time_points = "all")`.
#' * `"once"`: a single time point, with the methods along the x axis. Each method is a
#'   point with its confidence interval as a vertical bar. Axis labels are either method,
#'   or names given in the list cfr_estimates inputted.
#'
#' For `"by_date"` there are two optional extras. Give your dataset as `data` to add a
#' cumulative outbreak curve underneath (cumulative cases, deaths and, if there are
#' any, recoveries, on the same dates axis). Set `separate = TRUE` to draw each method
#' in its own panel, stacked above the curve, instead of all together.
#'
#' To compare methods, run [estimate_cfr()] once per method and give the results as a
#' list (see the examples). If the list is named, the names are used in place of the
#' method names, so you can also compare different settings of one method (for example
#' two `CI_method`s), which would otherwise look identical.
#'
#' @param cfr_estimates Results from [estimate_cfr()]: either one data frame, or a list of them
#'   (named or not). Each has columns `time_point`, `method`, `cfr`, `ci_lower` and
#'   `ci_upper`. A single data frame made by stacking results with `rbind()` also works.
#' @param plot_ci If `TRUE` (the default), show the confidence intervals.
#' @param type Either `"by_date"` (the default) or `"once"`; see Details. `"once"`
#'   needs a single time point in `cfr`.
#' @param colours Colours for the methods. `NULL` (the default) gives each method its
#'   own fixed colour. Otherwise either a vector named by method, e.g.
#'   `c(naive = "grey40", resolved = "blue")`, which must cover every method in `cfr`,
#'   or an unnamed vector, used for the methods in the order they first appear in `cfr`.
#' @param ylim Range of the y axis, as `c(lower, upper)`. The default `c(0, 1)` shows
#'   the whole possible range of the CFR so plots are comparable. Values outside it are cut off.
#' @param dashed_ci `"by_date"` only. If `FALSE` (the default), the confidence interval
#'   is a shaded band. If `TRUE`, the band is made lighter and its edges are drawn as
#'   dashed lines in the method's colour, which makes overlapping intervals easier to
#'   tell apart. Ignored if `plot_ci = FALSE`.
#' @param data `"by_date"` only. The dataset the estimates came from, in the form made by
#'   [prepare_dataset()] (count or linelist, found from its columns). If given, a
#'   cumulative outbreak curve is drawn underneath, using all of the data, not just
#'   what was known at each time point. For a linelist, cases are counted on their start
#'   date and deaths and recoveries on their outcome date; for count data the
#'   cumulative counts are drawn as they are. Recoveries are drawn only if there are
#'   any. The default `NULL` draws no curve.
#' @param separate `"by_date"` only. If `TRUE`, each method (or each name, if you named
#'   the list) is drawn in its own panel, one above another on a shared dates axis. The
#'   default `FALSE` draws all methods in one panel.
#' @param date_range `"by_date"` only. Optionally limit the dates a method is drawn over,
#'   e.g. where it is not meaningful. A named list with one entry per method (named as in
#'   the results, or by your list names), each `c(from, to)`; use `NA` for no limit at one
#'   end, e.g. `list(resolved = as.Date(c("2018-09-01", NA)))`. Methods not listed are drawn
#'   over all their dates. Only the plot is affected, not the estimates. The default
#'   `NULL` limits nothing.
#' @param main A title for the plot, e.g. `"Kikwit, 1995, Zaire ebolavirus"`. The default
#'   `NULL` draws no title for `"by_date"` plots, and the date for `"once"` plots.
#' @return `NULL`, invisibly. The plot is drawn as a side effect.
#' @importFrom graphics plot axis axis.Date polygon lines points segments arrows legend par
#' @importFrom graphics layout mtext
#' @importFrom grDevices adjustcolor hcl.colors
#' @export
#' @examples
#' set.seed(1)
#' n <- 200
#' start <- as.Date("2014-03-01") + sample(0:60, n, replace = TRUE)
#' dies <- rbinom(n, 1, 0.6) == 1
#' cases <- data.frame(start_date = start,
#'                     outcome_date = start + round(rgamma(n, 4, scale = 2)),
#'                     event = ifelse(dies, "death", "recovery"))
#'
#' # one method over time
#' over_time <- estimate_cfr(cases, "naive", dataset_type = "linelist", time_points = "all")
#' plot_cfr(over_time)
#'
#' # with the outbreak curve underneath, and each method in its own panel
#' several <- estimate_cfr(cases, c("naive", "resolved"), dataset_type = "linelist",
#'                         time_points = "all")
#' plot_cfr(several, data = cases)
#' plot_cfr(several, data = cases, separate = TRUE)
#'
#' # several methods at the final time point
#' both <- list(estimate_cfr(cases, "naive", dataset_type = "linelist"),
#'              estimate_cfr(cases, "resolved", dataset_type = "linelist"),
#'              estimate_cfr(cases, "competing_risks", dataset_type = "linelist"))
#' plot_cfr(both, type = "once")
#'
#' # the same method with two kinds of interval: name the list
#' plot_cfr(list(`Clopper-Pearson` = estimate_cfr(cases, "naive", "linelist"),
#'               Jeffreys = estimate_cfr(cases, "naive", "linelist", CI_method = "jeffreys")),
#'          type = "once")
plot_cfr <- function(cfr_estimates, plot_ci = TRUE, type = "by_date", colours = NULL,
                     ylim = c(0, 1), dashed_ci = FALSE, data = NULL, separate = FALSE,
                     date_range = NULL, main = NULL) {
  cfr <- combine_results(cfr_estimates)
  if (!is.null(main) && (!is.character(main) || length(main) != 1 || is.na(main))) {
    stop("`main` must be a single piece of text, or NULL.", call. = FALSE)
  }
  if (!is.logical(plot_ci) || length(plot_ci) != 1 || is.na(plot_ci)) {
    stop("`plot_ci` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(dashed_ci) || length(dashed_ci) != 1 || is.na(dashed_ci)) {
    stop("`dashed_ci` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.character(type) || length(type) != 1 || !type %in% c("by_date", "once")) {
    stop('`type` must be "by_date" or "once".', call. = FALSE)
  }
  if (!is.logical(separate) || length(separate) != 1 || is.na(separate)) {
    stop("`separate` must be TRUE or FALSE.", call. = FALSE)
  }
  if (type == "once" && (!is.null(data) || separate)) {
    stop('`data` (the outbreak curve) and `separate` are only for `type = "by_date"`.',
         call. = FALSE)
  }
  curve <- if (is.null(data)) NULL else outbreak_curve(data)
  if (!is.null(date_range)) {
    if (type == "once") stop("`date_range` is only for `type = \"by_date\"`.", call. = FALSE)
    cfr <- restrict_dates(cfr, date_range)
  }

  if (!is.numeric(ylim) || length(ylim) != 2 || anyNA(ylim) || ylim[1] >= ylim[2]) {
    stop("`ylim` must be two numbers, c(lower, upper), with lower < upper.", call. = FALSE)
  }

  methods <- unique(as.character(cfr$method))
  cols <- method_colours(methods, colours)
  n_times <- length(unique(cfr$time_point))

  if (type == "by_date") {
    if (n_times < 2) {
      stop('`type = "by_date"` needs estimates at more than one time point. Use ',
           '`time_points = "all"` (or several dates) in estimate_cfr(), or `type = "once"`.',
           call. = FALSE)
    }
    plot_cfr_by_date(cfr, methods, cols, plot_ci, ylim, dashed_ci, curve, separate, main)
  } else {
    if (n_times > 1) {
      stop('`type = "once"` needs a single time point, but `cfr` has ', n_times,
           ". Select one time point first, e.g. cfr[cfr$time_point == max(cfr$time_point), ].",
           call. = FALSE)
    }
    plot_cfr_once(cfr, methods, cols, plot_ci, ylim, main)
  }
  invisible(NULL)
}


# Keep, for each method named in `date_range`, only its time points inside the range.
restrict_dates <- function(cfr, date_range) {
  ok_list <- is.list(date_range) && !is.data.frame(date_range) && length(date_range) > 0 &&
    !is.null(names(date_range)) && all(names(date_range) != "")
  if (!ok_list) {
    stop("`date_range` must be a named list with one entry per method, e.g. ",
         "list(resolved = as.Date(c(\"2018-08-01\", \"2018-10-01\"))).", call. = FALSE)
  }
  unknown <- setdiff(names(date_range), unique(as.character(cfr$method)))
  if (length(unknown) > 0) {
    stop("`date_range` names not found in the results: ", paste(unknown, collapse = ", "),
         ". Methods are: ", paste(unique(as.character(cfr$method)), collapse = ", "), ".",
         call. = FALSE)
  }
  keep <- rep(TRUE, nrow(cfr))
  for (m in names(date_range)) {
    r <- date_range[[m]]
    r <- tryCatch(as.Date(r), error = function(e) NULL)
    if (is.null(r) || length(r) != 2 || (!is.na(r[1]) && !is.na(r[2]) && r[1] > r[2])) {
      stop("`date_range$", m, "` must be two dates, c(from, to), with from <= to (use NA ",
           "for no limit).", call. = FALSE)
    }
    rows <- as.character(cfr$method) == m
    tp <- as.Date(cfr$time_point)
    out <- (!is.na(r[1]) & tp < r[1]) | (!is.na(r[2]) & tp > r[2])
    if (all(out[rows])) {
      stop("No time points of `", m, "` fall inside its `date_range`.", call. = FALSE)
    }
    keep <- keep & !(rows & out)
  }
  cfr[keep, , drop = FALSE]
}

# Turn the `cfr` argument (a data frame or a list of them) into one data frame.
combine_results <- function(cfr) {
  needed <- c("time_point", "method", "cfr", "ci_lower", "ci_upper")
  describe <- paste0("The output of estimate_cfr(), or a list of them: data frames with columns ",
                     paste0("`", needed, "`", collapse = ", "), ".")
  parts <- if (is.data.frame(cfr)) list(cfr) else cfr
  if (!is.list(parts) || length(parts) == 0 ||
      !all(vapply(parts, is.data.frame, logical(1)))) {
    stop("`cfr` is not in the right form. ", describe, call. = FALSE)
  }
  for (i in seq_along(parts)) {
    if (!all(needed %in% names(parts[[i]])) || nrow(parts[[i]]) == 0) {
      stop("`cfr` is not in the right form (", if (length(parts) > 1) paste0("element ", i, ": "),
           "missing columns or no rows). ", describe, call. = FALSE)
    }
    if (!inherits(parts[[i]]$time_point, "Date")) {
      stop("`time_point` must be of class Date.", call. = FALSE)
    }
  }
  labels <- names(parts)
  if (!is.null(labels) && all(nzchar(labels))) {
    parts <- Map(function(d, lab) { d$method <- lab; d }, parts, labels)
  } else if (!is.null(labels)) {
    stop("Either name every element of the list `cfr` or none of them.", call. = FALSE)
  }
  out <- do.call(rbind, lapply(parts, function(d) d[needed]))
  out$method <- as.character(out$method)
  if (anyDuplicated(out[c("method", "time_point")])) {
    stop("Some results share the same method and time point, so they cannot be told ",
         "apart. If you are comparing different settings of one method, give the list `cfr` ",
         "names to label them.", call. = FALSE)
  }
  rownames(out) <- NULL
  out
}

# Fixed colour for each method (the Okabe-Ito colour-blind-safe palette).
default_method_colours <- c(
  naive = "#E69F00",
  resolved = "#56B4E9",
  delay_adjusted = "#009E73",
  competing_risks = "#D55E00",
  adapted_kaplan_meier = "#0072B2",
  parametric_mixture = "#CC79A7"
)

# Colours for the methods present, as a vector named by method.
method_colours <- function(methods, colours) {
  if (is.null(colours)) {
    out <- default_method_colours[methods]
    extra <- is.na(out)               # methods the package does not know about
    if (any(extra)) out[extra] <- hcl.colors(sum(extra), "Dark 3")
    names(out) <- methods
    return(out)
  }
  if (!is.character(colours) || length(colours) == 0) {
    stop("`colours` must be NULL or a vector of colours.", call. = FALSE)
  }
  if (!is.null(names(colours))) {
    absent <- setdiff(methods, names(colours))
    if (length(absent) > 0) {
      stop("`colours` has names but no colour for method(s): ",
           paste0('"', absent, '"', collapse = ", "), ".", call. = FALSE)
    }
    return(colours[methods])
  }
  if (length(colours) < length(methods)) {
    stop("`colours` has ", length(colours), " colour(s) but there are ", length(methods),
         " methods to plot.", call. = FALSE)
  }
  out <- colours[seq_along(methods)]
  names(out) <- methods
  out
}

method_label <- function(x) gsub("_", " ", x)

# Cumulative cases, deaths and recoveries by date, from a prepared dataset.
outbreak_curve <- function(data) {
  type <- if (is.data.frame(data) && all(c("start_date", "outcome_date", "event") %in% names(data))) {
    "linelist"
  } else if (is.data.frame(data) && all(c("date", "cases_total", "deaths_total") %in% names(data))) {
    "count"
  } else {
    stop("`data` must be a dataset in the form made by prepare_dataset(): a count table ",
         "(`date`, `cases_total`, `deaths_total`) or a linelist (`start_date`, ",
         "`outcome_date`, `event`).", call. = FALSE)
  }
  check_dataset(data, type)

  if (type == "count") {
    rec <- if ("recoveries_total" %in% names(data)) data$recoveries_total else rep(NA_real_, nrow(data))
    return(data.frame(date = data$date, cases = data$cases_total, deaths = data$deaths_total,
                      recoveries = rec))
  }
  dates <- c(data$start_date, data$outcome_date)
  days <- seq(min(dates, na.rm = TRUE), max(dates, na.rm = TRUE), by = "day")
  daily <- function(x) cumsum(tabulate(match(x, days), length(days)))
  died <- !is.na(data$event) & data$event == "death" & !is.na(data$outcome_date)
  recovered <- !is.na(data$event) & data$event == "recovery" & !is.na(data$outcome_date)
  data.frame(date = days, cases = daily(data$start_date),
             deaths = daily(data$outcome_date[died]),
             recoveries = daily(data$outcome_date[recovered]))
}

curve_colours <- c(cases = "#444444", deaths = "#d62728", recoveries = "#2ca02c")

plot_cfr_by_date <- function(cfr, methods, cols, plot_ci, ylim, dashed_ci,
                             curve = NULL, separate = FALSE, main = NULL) {
  groups <- if (separate) as.list(methods) else list(methods)
  has_curve <- !is.null(curve)
  xlim <- range(c(cfr$time_point, curve$date))

  # CFR panels (3 units high each) with the curve (1.4 units, or 1.8 under several panels)
  heights <- c(rep(3, length(groups)), if (has_curve) if (separate) 1.8 else 1.4)
  layout(matrix(seq_along(heights), ncol = 1), heights = heights)
  old_mar <- par("mar")
  on.exit({ layout(1); par(mar = old_mar) })

  for (i in seq_along(groups)) {
    last <- i == length(groups) && !has_curve
    top <- (if (i == 1 && !separate) 4.5 else 1.5) + (if (i == 1 && !is.null(main)) 1.5 else 0)
    par(mar = c(if (last) 4 else 0.5, 4, top, 1))
    draw_cfr_panel(cfr, groups[[i]], cols, plot_ci, ylim, dashed_ci, xlim,
                   show_dates = last, legend_above = !separate, label = separate)
    if (i == 1 && !is.null(main)) mtext(main, side = 3, line = top - 1.7, font = 2, cex = 1.1)
  }
  if (has_curve) {
    par(mar = c(4, 4, 2.5, 1))
    draw_curve_panel(curve, xlim)
  }
}

# The dates axis shared by the panels: the same ticks in every panel, and labels that always
# include the year ("14 Mar 1995", or "Mar 1995" when the dates span more than 4 months).
# The plot's box serves as the axis line.
date_axis <- function(xlim, labels = TRUE) {
  xlim <- as.Date(xlim, origin = "1970-01-01")
  at <- pretty(xlim, n = 6)
  at <- at[at >= xlim[1] & at <= xlim[2]]
  fmt <- if (as.numeric(diff(xlim)) > 120) "%b %Y" else "%d %b %Y"
  axis.Date(1, at = at, labels = if (labels) format(at, fmt) else FALSE, lwd = 0, lwd.ticks = 1)
}

# One panel of CFR estimates for the given methods.
draw_cfr_panel <- function(cfr, methods, cols, plot_ci, ylim, dashed_ci, xlim,
                           show_dates, legend_above, label) {
  plot(NA, xlim = xlim, ylim = ylim, xaxt = "n", xlab = if (show_dates) "Date" else "",
       ylab = "CFR")
  date_axis(xlim, labels = show_dates)

  for (m in methods) {
    d <- cfr[cfr$method == m, , drop = FALSE]
    d <- d[order(d$time_point), , drop = FALSE]
    if (plot_ci) {
      # shade each unbroken stretch of dates that has an interval
      ok <- !is.na(d$ci_lower) & !is.na(d$ci_upper)
      stretch <- cumsum(!ok)
      for (g in unique(stretch[ok])) {
        i <- which(ok & stretch == g)
        if (length(i) >= 2) {
          polygon(c(d$time_point[i], rev(d$time_point[i])),
                  c(d$ci_lower[i], rev(d$ci_upper[i])),
                  col = adjustcolor(cols[[m]], alpha.f = if (dashed_ci) 0.1 else 0.2), border = NA)
        } else {
          segments(d$time_point[i], d$ci_lower[i], d$time_point[i], d$ci_upper[i],
                   col = cols[[m]])
        }
      }
    }
    if (plot_ci && dashed_ci) {
      lines(d$time_point, d$ci_lower, col = cols[[m]], lty = 2)
      lines(d$time_point, d$ci_upper, col = cols[[m]], lty = 2)
    }
    lines(d$time_point, d$cfr, col = cols[[m]], lwd = 2)
  }
  if (legend_above) {
    # centred above the panel, a fixed number of text lines up (so tall plots do not push it out)
    usr <- par("usr")
    legend(x = mean(usr[1:2]), y = usr[4] + 3.2 * par("cxy")[2], xjust = 0.5, yjust = 1,
           legend = method_label(methods), col = cols[methods], lwd = 2,
           ncol = min(3, length(methods)), bty = "n", xpd = NA)
  } else if (label) {
    legend("topleft", legend = method_label(methods), col = cols[methods], lwd = 2, bty = "n")
  }
}

# The cumulative outbreak curve panel.
draw_curve_panel <- function(curve, xlim) {
  show <- c("cases", "deaths", if (any(curve$recoveries > 0, na.rm = TRUE)) "recoveries")
  top <- max(unlist(curve[show]), na.rm = TRUE)
  plot(NA, xlim = xlim, ylim = c(0, top), xaxt = "n", xlab = "Date", ylab = "Cumulative count")
  date_axis(xlim, labels = TRUE)
  for (k in show) lines(curve$date, curve[[k]], col = curve_colours[[k]], lwd = 2)
  # legend above the panel, to the left, so it never covers the lines
  usr <- par("usr")
  legend(x = usr[1], y = usr[4] + 2.2 * par("cxy")[2], xjust = 0, yjust = 1,
         legend = show, col = curve_colours[show], lwd = 2, ncol = length(show),
         bty = "n", xpd = NA)
  mtext("Cumulative epidemic curve", side = 3, adj = 1, cex = 0.8, line = 0.2)
}

plot_cfr_once <- function(cfr, methods, cols, plot_ci, ylim, main = NULL) {
  op <- par(mar = c(min(12, max(4, 1 + 0.6 * max(nchar(method_label(methods))))), 4, 3, 1))
  on.exit(par(op))
  d <- cfr[!duplicated(cfr$method), , drop = FALSE]
  d <- d[match(methods, d$method), , drop = FALSE]
  x <- seq_along(methods)
  plot(NA, xlim = c(0.5, length(methods) + 0.5), ylim = ylim, xaxt = "n",
       xlab = "", ylab = "CFR",
       main = if (is.null(main)) format(cfr$time_point[1]) else main)
  axis(1, at = x, labels = method_label(methods), las = 2)
  if (plot_ci) {
    ok <- !is.na(d$ci_lower) & !is.na(d$ci_upper)
    # an interval of zero width (e.g. a CFR of exactly 1 with nothing censored) is just the point
    wide <- ok & d$ci_upper > d$ci_lower
    arrows(x[wide], d$ci_lower[wide], x[wide], d$ci_upper[wide], angle = 90, code = 3,
           length = 0.06, col = cols[methods][wide], lwd = 2)
  }
  points(x, d$cfr, pch = 19, col = cols[methods], cex = 1.4)
}
