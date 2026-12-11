# Small deterministic datasets (no random numbers) used across the tests.

# A linelist of n cases, all of whom die. Starts spread over 30 days, delays 2-10 days.
linelist_all_deaths <- function(n = 60) {
  start <- as.Date("2014-03-01") + (seq_len(n) - 1) %% 30
  delay <- 2 + (seq_len(n) * 7) %% 9
  data.frame(start_date = start, outcome_date = start + delay, event = "death",
             stringsAsFactors = FALSE)
}

# A linelist with deaths and recoveries (every third case recovers), all resolved.
linelist_mixed <- function(n = 60) {
  d <- linelist_all_deaths(n)
  d$event[seq(1, n, by = 3)] <- "recovery"
  d
}

# Make the first `k` cases unresolved (no outcome yet).
make_unresolved <- function(d, k = 15) {
  d$event[seq_len(k)] <- NA_character_
  d$outcome_date[seq_len(k)] <- as.Date(NA)
  d
}

# Cumulative count data.
counts_cumulative <- function() {
  data.frame(date = as.Date("2014-06-01") + 0:9,
             cases_total = cumsum(c(5, 8, 12, 15, 20, 22, 25, 30, 28, 30)),
             deaths_total = cumsum(c(0, 1, 2, 4, 6, 8, 10, 11, 12, 13)),
             recoveries_total = cumsum(c(0, 0, 1, 2, 3, 4, 6, 8, 9, 10)))
}

# A short delay CDF for count data (mean 1 day), so most outcomes are known by the end.
gamma_delay <- function(x) pgamma(x, shape = 2, scale = 0.5)

# Run plotting code on a throwaway device.
with_null_device <- function(code) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  force(code)
}
