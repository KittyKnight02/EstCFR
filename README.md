# EstCFR

Estimate the case fatality rate (CFR) of an outbreak, with confidence intervals, using
six methods: `naive`, `resolved`, `delay_adjusted`, `competing_risks`,
`adapted_kaplan_meier` and `parametric_mixture`.

The package has three main functions:

* `prepare_dataset()` puts your data into the format `estimate_cfr()` needs;
* `estimate_cfr()` estimates the CFR (one or several methods, at one or many time points);
* `plot_cfr()` plots the results.

```r
# install.packages("devtools")
devtools::install_github("KittyKnight02/EstCFR")
library(EstCFR)
```

The historical outbreak data used below are installed with the package, in
`system.file("extdata", package = "EstCFR")`.

## Example 1: a linelist (Uganda 2022)

The file `uganda_2022_sudan.csv` has one row per case. We use the confirmed
cases only, take the start date to be symptom onset (or the confirmation date when onset
is missing), and use the separate death and recovery date columns.

```r
raw <- read.csv(system.file("extdata", "uganda_2022_sudan.csv", package = "EstCFR"), stringsAsFactors = FALSE)

# start date: onset, else confirmation (blank text counts as missing)
raw$start <- ifelse(raw$Date_onset != "", raw$Date_onset, raw$Date_confirmation)

uganda <- prepare_dataset(
  raw,
  dataset_type  = "linelist",
  date_format   = "%Y-%m-%d",
  start_date    = "start",
  death_date    = "Date_Death",
  recovery_date = "Date_Recovered",
  case_type     = "Case_status",     # column holding the case type
  case_types    = "Confirmed"        # keep confirmed cases only
)

# all six methods at the final time point
estimate_cfr(
  uganda,
  method = c("naive", "resolved", "delay_adjusted", "competing_risks",
             "adapted_kaplan_meier", "parametric_mixture"),
  dataset_type = "linelist"
)
```

For a linelist the delay distribution is estimated from the data (`delay_dist = NULL`).
Each row of the result has the method, the CFR and its lower and upper confidence limits.

To see how the estimates changed over the outbreak, estimate at every date and plot,
with the outbreak curve underneath:

```r
over_time <- estimate_cfr(uganda, c("naive", "competing_risks"),
                          dataset_type = "linelist", time_points = "all")
title <- "Uganda, 2022, Sudan ebolavirus"
plot_cfr(over_time, data = uganda, main = title)                    # all methods together
plot_cfr(over_time, data = uganda, main = title, separate = TRUE)   # one panel per method
```

Early dates, before any case has an outcome, give warnings that the CFR is undefined
and an `NA` estimate; these are expected.

## Example 2: count data (Guinea 2021)

The file `guinea_2021_zaire.csv` has one row per date, with cumulative cases, deaths
and recoveries. Cumulative counts sometimes go down when figures are revised, so we ask
for those downward revisions to be corrected (each earlier value is scaled back in
proportion, as in the original Python code).

```r
raw <- read.csv(system.file("extdata", "guinea_2021_zaire.csv", package = "EstCFR"),
                stringsAsFactors = FALSE)

guinea <- prepare_dataset(
  raw,
  dataset_type      = "count",
  cumulative        = TRUE,
  date              = "Date_case",
  date_format       = "%Y-%m-%d",
  cases_total       = "Cases",
  deaths_total      = "Deaths",
  recoveries_total  = "Recoveries",
  correct_decreases = TRUE
)

# count data have no individual delays, so a delay distribution must be given
# (a function returning the probability that a death happens within x days)
delay <- function(x) pgamma(x, shape = 2.4, scale = 1 / 0.3)

estimate_cfr(guinea, c("naive", "resolved", "delay_adjusted"),
             dataset_type = "count", delay_dist = delay)

# over time, with the outbreak curve underneath
res <- estimate_cfr(guinea, methods_for(guinea), dataset_type = "count",
                    delay_dist = delay, time_points = "all")
plot_cfr(res, data = guinea, dashed_ci = TRUE,
         main = "Guinea, 2021, Zaire ebolavirus")
```

## Reproducing all the historical outbreaks

The data files are named by outbreak, year and virus species. The Rosello et al. file
(`rosello2015_supplementary1.csv`) holds several outbreaks, so keeps its own name.

The calls below are the ones used for every historical outbreak in `inst/extdata/`
(Tandala, a single case, cannot be analysed). They are run exactly as written.

```r
library(EstCFR)
file <- function(f) system.file("extdata", f, package = "EstCFR")
blank <- function(x) is.na(x) | trimws(x) == ""

# a delay distribution for the count outbreaks (gamma: shape 2.4, mean delay 8 days)
delay <- function(x) pgamma(x, shape = 2.4, scale = 1 / 0.3)


# the estimates at the last time point, one row per method
final_estimates <- function(res) {
  out <- res[res$time_point == max(res$time_point), ]
  rownames(out) <- NULL
  out
}

# which methods to run, following the flow chart in the paper:
#   linelist, recoveries recorded      -> all six methods
#   linelist, no recoveries            -> naive, delay-adjusted
#   cumulative counts, recoveries      -> naive, resolved, delay-adjusted (*)
#   cumulative counts, no recoveries   -> naive, delay-adjusted (*)
# (*) needs an outside estimate of the onset-to-death delay (`delay` above)
methods_for <- function(d) {
  if ("event" %in% names(d)) {                                   # linelist
    if (any(d$event == "recovery", na.rm = TRUE)) {
      c("naive", "resolved", "delay_adjusted", "competing_risks",
        "adapted_kaplan_meier", "parametric_mixture")
    } else {
      c("naive", "delay_adjusted")
    }
  } else {                                                       # counts
    if ("recoveries_total" %in% names(d) && any(d$recoveries_total > 0)) {
      c("naive", "resolved", "delay_adjusted")
    } else {
      c("naive", "delay_adjusted")
    }
  }
}
```

### Count data

```r
# Guinea 2021: cumulative counts; downward revisions corrected
guinea <- prepare_dataset(
  read.csv(file("guinea_2021_zaire.csv"), stringsAsFactors = FALSE),
  dataset_type = "count", cumulative = TRUE, date = "Date_case", date_format = "%Y-%m-%d",
  cases_total = "Cases", deaths_total = "Deaths", recoveries_total = "Recoveries",
  correct_decreases = TRUE)
res <- estimate_cfr(guinea, methods_for(guinea), dataset_type = "count",
                    delay_dist = delay, time_points = "all")
print(final_estimates(res))
plot_cfr(res, data = guinea, dashed_ci = TRUE,
         main = "Guinea, 2021, Zaire ebolavirus")

# DRC 2018: the first 10 rows are a header code row and early rows; recoveries are mostly
# blank so are not used; one blank count is filled
drc2018 <- prepare_dataset(
  read.csv(file("drc_2018_zaire.csv"), stringsAsFactors = FALSE),
  dataset_type = "count", cumulative = TRUE, remove_rows = 1:10,
  date = "report_date", date_format = "%Y-%m-%d",
  cases_total = "total_cases", deaths_total = "total_deaths", recoveries_total = NULL,
  correct_decreases = TRUE, fill_blanks = TRUE)
res <- estimate_cfr(drc2018, methods_for(drc2018), dataset_type = "count",
                    delay_dist = delay, time_points = "all")
print(final_estimates(res))
plot_cfr(res, data = drc2018, dashed_ci = TRUE,
         main = "DRC, 2018, Zaire ebolavirus")

# DRC 2026: long format (one row per place, date and measure); confirmed cases and
# deaths are summed over places for each date
drc2026 <- prepare_dataset(
  read.csv(file("drc_2026_bundibugyo.csv"), stringsAsFactors = FALSE),
  dataset_type = "count", cumulative = TRUE, date = "reference_date", date_format = "%Y-%m-%d",
  long_format = list(cases = "cases", deaths = "deaths",
                     keep = list(case_classification = "confirmed")),
  correct_decreases = TRUE, fill_blanks = TRUE)
res <- estimate_cfr(drc2026, methods_for(drc2026), dataset_type = "count",
                    delay_dist = delay, time_points = "all")
print(final_estimates(res))
plot_cfr(res, data = drc2026, dashed_ci = TRUE,
         main = "Ituri (DRC), 2026, Bundibugyo ebolavirus")
```

### Linelists

```r
# Uganda 2022: confirmed cases; start = onset, else confirmation
raw <- read.csv(file("uganda_2022_sudan.csv"), stringsAsFactors = FALSE)
raw$start <- ifelse(raw$Date_onset != "", raw$Date_onset, raw$Date_confirmation)
uganda <- prepare_dataset(raw, dataset_type = "linelist", date_format = "%Y-%m-%d",
  start_date = "start", death_date = "Date_Death", recovery_date = "Date_Recovered",
  case_type = "Case_status", case_types = "Confirmed")
res <- estimate_cfr(uganda, methods_for(uganda), dataset_type = "linelist", time_points = "all")
print(final_estimates(res))
plot_cfr(res, data = uganda, dashed_ci = TRUE,
         main = "Uganda, 2022, Sudan ebolavirus")

# Kenema 2014: start = date of admission; outcome date = date of discharge
raw <- read.csv(file("kenema_2014_zaire.csv"), stringsAsFactors = FALSE,
                check.names = FALSE)
kenema <- prepare_dataset(raw, dataset_type = "linelist", date_format = "%Y-%m-%d",
  start_date = "Date of admission", outcome_date = "Date of discharge", event = "Outcome",
  death_label = "Died", recovery_label = "Discharged")
res <- estimate_cfr(kenema, methods_for(kenema), dataset_type = "linelist", time_points = "all")
print(final_estimates(res))
plot_cfr(res, data = kenema, dashed_ci = TRUE,
         main = "Kenema (Sierra Leone), 2014, Zaire ebolavirus")

# Rosello et al. outbreaks (one file, several outbreaks, day/month/year dates):
# start = onset of symptoms (Mweka 2007: notification date, confirmed cases only);
# outcome date = date of death, else hospital discharge, else date disease ended
rosello <- read.csv(file("rosello2015_supplementary1.csv"), stringsAsFactors = FALSE)
prepare_rosello <- function(outbreak) {
  x <- rosello[rosello$Outbreak == outbreak, ]
  if (outbreak == "Mweka2007") {
    x <- x[x$Case_definition == "Confirmed", ]
    x$start <- x$Date_of_notification
  } else {
    x$start <- x$Date_of_onset_symp
  }
  x$outcome <- ifelse(!blank(x$Date_of_Death), x$Date_of_Death,
               ifelse(!blank(x$Date_hospital_discharge), x$Date_hospital_discharge,
                      x$Date_disease_ended))
  prepare_dataset(x, dataset_type = "linelist", date_format = "%d/%m/%Y",
    start_date = "start", outcome_date = "outcome", event = "Outcome",
    death_label = "Dead", recovery_label = "Alive")
}

titles <- c(Yambuku  = "Yambuku (DRC), 1976, Zaire ebolavirus",
            Kikwit   = "Kikwit (DRC), 1995, Zaire ebolavirus",
            Isiro    = "Isiro (DRC), 2012, Bundibugyo ebolavirus",
            Boende   = "Boende (DRC), 2014, Zaire ebolavirus",
            Mweka2007 = "Mweka (DRC), 2007, Zaire ebolavirus",
            Mweka2008 = "Mweka (DRC), 2008, Zaire ebolavirus")
for (outbreak in names(titles)) {
  d <- prepare_rosello(outbreak)
  # Boende and both Mweka outbreaks have no dated recoveries, so methods_for() gives only
  # "naive" and "delay_adjusted" there
  res <- estimate_cfr(d, methods_for(d), dataset_type = "linelist", time_points = "all")
  cat("\n", outbreak, "\n"); print(final_estimates(res))
  plot_cfr(res, data = d, dashed_ci = TRUE, main = titles[[outbreak]])
}
```

Other useful options in `prepare_dataset()`: `remove_rows` (drop header or note rows),
`fill_blanks` (fill blank counts), `long_format` (counts with one row per place and measure),
`drop_no_outcome` (leave out cases with no outcome date), and `case_types` for
probable/confirmed/suspected. See `?prepare_dataset`, `?estimate_cfr` and `?plot_cfr`.
