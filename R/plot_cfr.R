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
#'   the whole possible range of the CFR, so plots are comparable; use something
#'   narrower, e.g. `c(0.4, 0.8)`, to zoom in. Values outside it are cut off.
#' @param dashed_ci `"by_date"` only. If `FALSE` (the default), the confidence interval
#'   is a shaded band. If `TRUE`, the band is made lighter and its edges are drawn as
#'   dashed lines in the method's colour, which makes overlapping intervals easier to
#'   tell apart. Ignored if `plot_ci = FALSE`.
#' @return `NULL`, invisibly. The plot is drawn as a side effect.
#' @importFrom graphics plot axis axis.Date polygon lines points segments arrows legend par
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
                     ylim = c(0, 1), dashed_ci = FALSE) {
  cfr <- combine_results(cfr_estimates)
  if (!is.logical(plot_ci) || length(plot_ci) != 1 || is.na(plot_ci)) {
    stop("`plot_ci` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(dashed_ci) || length(dashed_ci) != 1 || is.na(dashed_ci)) {
    stop("`dashed_ci` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.character(type) || length(type) != 1 || !type %in% c("by_date", "once")) {
    stop('`type` must be "by_date" or "once".', call. = FALSE)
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
    plot_cfr_by_date(cfr, methods, cols, plot_ci, ylim, dashed_ci)
  } else {
    if (n_times > 1) {
      stop('`type = "once"` needs a single time point, but `cfr` has ', n_times,
           ". Select one time point first, e.g. cfr[cfr$time_point == max(cfr$time_point), ].",
           call. = FALSE)
    }
    plot_cfr_once(cfr, methods, cols, plot_ci, ylim)
  }
  invisible(NULL)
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

plot_cfr_by_date <- function(cfr, methods, cols, plot_ci, ylim, dashed_ci) {
  op <- par(mar = c(4, 4, 4.5, 1))
  on.exit(par(op))
  plot(NA, xlim = range(cfr$time_point), ylim = ylim, xaxt = "n",
       xlab = "Date", ylab = "CFR")
  axis.Date(1, cfr$time_point)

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
  legend("top", legend = method_label(methods), col = cols[methods], lwd = 2,
         ncol = min(3, length(methods)), bty = "n", inset = c(0, -0.2), xpd = TRUE)
}

plot_cfr_once <- function(cfr, methods, cols, plot_ci, ylim) {
  op <- par(mar = c(min(12, max(4, 1 + 0.6 * max(nchar(method_label(methods))))), 4, 3, 1))
  on.exit(par(op))
  d <- cfr[!duplicated(cfr$method), , drop = FALSE]
  d <- d[match(methods, d$method), , drop = FALSE]
  x <- seq_along(methods)
  plot(NA, xlim = c(0.5, length(methods) + 0.5), ylim = ylim, xaxt = "n",
       xlab = "", ylab = "CFR", main = format(cfr$time_point[1]))
  axis(1, at = x, labels = method_label(methods), las = 2)
  if (plot_ci) {
    ok <- !is.na(d$ci_lower) & !is.na(d$ci_upper)
    arrows(x[ok], d$ci_lower[ok], x[ok], d$ci_upper[ok], angle = 90, code = 3,
           length = 0.06, col = cols[methods][ok], lwd = 2)
  }
  points(x, d$cfr, pch = 19, col = cols[methods], cex = 1.4)
}
