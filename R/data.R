# Market data acquisition with a documented simulation fallback.
#
# Primary source: Yahoo Finance chart API (adjusted close). The original
# project used SPXL and JPM daily prices; Stooq was also attempted during
# reconstruction but its download endpoint presented a JavaScript browser
# check, so Yahoo Finance is the working source. Downloaded prices are
# cached under data/raw/ (git-ignored). If the download fails, a bivariate
# GARCH-copula simulation with documented parameters is used instead and
# every downstream result is labelled as simulated.

#' Download adjusted prices for one symbol from Yahoo Finance
#'
#' @return data.frame(date, adj_close) or NULL on failure.
download_yahoo_prices <- function(symbol, range = "10y", interval = "1d") {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    message("jsonlite not available; cannot parse Yahoo Finance response")
    return(NULL)
  }
  url <- sprintf(
    "https://query1.finance.yahoo.com/v8/finance/chart/%s?range=%s&interval=%s&events=div,splits",
    symbol, range, interval)
  tmp <- tempfile(fileext = ".json")
  ok <- tryCatch({
    download.file(url, tmp, quiet = TRUE, method = "libcurl",
                  headers = c("User-Agent" = "Mozilla/5.0"))
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok || !file.exists(tmp) || file.info(tmp)$size < 100) return(NULL)
  parsed <- tryCatch(jsonlite::fromJSON(tmp), error = function(e) NULL)
  if (is.null(parsed)) return(NULL)
  result <- parsed$chart$result
  if (is.null(result) || length(result) == 0L) return(NULL)
  ts <- result$timestamp[[1L]]
  adj <- result$indicators$adjclose[[1L]]$adjclose[[1L]]
  if (is.null(ts) || is.null(adj)) return(NULL)
  out <- data.frame(
    date = as.Date(as.POSIXct(ts, origin = "1970-01-01", tz = "UTC")),
    adj_close = as.numeric(adj)
  )
  out <- out[is.finite(out$adj_close) & out$adj_close > 0, ]
  out <- out[!duplicated(out$date), ]
  out[order(out$date), ]
}

#' Load daily prices for two symbols, from cache or download
#'
#' @return list(prices = data.frame(date, asset1, asset2), source = string)
#'   or NULL if either download fails.
load_daily_prices <- function(symbols = c("SPXL", "JPM"),
                              cache_dir = file.path("data", "raw")) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  series <- lapply(symbols, function(sym) {
    cache <- file.path(cache_dir, paste0(sym, "_daily.csv"))
    if (file.exists(cache)) {
      d <- read.csv(cache, stringsAsFactors = FALSE)
      d$date <- as.Date(d$date)
      return(d)
    }
    d <- download_yahoo_prices(sym, range = "10y", interval = "1d")
    if (!is.null(d)) write.csv(d, cache, row.names = FALSE)
    d
  })
  if (any(vapply(series, is.null, logical(1)))) return(NULL)
  merged <- merge(series[[1L]], series[[2L]], by = "date",
                  suffixes = c("_1", "_2"))
  names(merged) <- c("date", "asset1", "asset2")
  list(prices = merged[order(merged$date), ],
       source = sprintf("Yahoo Finance adjusted close, %s and %s, daily",
                        symbols[1L], symbols[2L]))
}

#' Percentage log returns from a price data.frame
log_returns_pct <- function(prices) {
  data.frame(
    date = prices$date[-1L],
    asset1 = 100 * diff(log(prices$asset1)),
    asset2 = 100 * diff(log(prices$asset2))
  )
}

#' Documented simulation fallback: bivariate AR(1)-GARCH(1,1)-t returns
#' joined by a Student-t copula. Parameters are illustrative magnitudes for
#' a leveraged equity ETF (asset 1) and a large bank stock (asset 2); they
#' are NOT estimates from the original project.
simulate_fallback_returns <- function(n = 2500L, seed = 20261214L) {
  set.seed(seed)
  # Copula uniforms -> standardised t innovations (unit variance).
  u <- simulate_copula(n + 500L, "student_t", rho = 0.55, nu = 7)
  nu <- 7
  z <- cbind(qt(u[, 1L], nu), qt(u[, 2L], nu)) / sqrt(nu / (nu - 2))
  # Asset parameters: intercept, AR(1), omega, alpha, beta (returns in %).
  pars <- list(
    c(mu = 0.05, ar = 0.03, omega = 0.25, alpha = 0.10, beta = 0.86),
    c(mu = 0.04, ar = 0.02, omega = 0.03, alpha = 0.07, beta = 0.90)
  )
  out <- matrix(NA_real_, n + 500L, 2L)
  for (j in 1:2) {
    p <- pars[[j]]
    sigma2 <- p[["omega"]] / (1 - p[["alpha"]] - p[["beta"]])
    prev <- p[["mu"]]
    for (t in seq_len(n + 500L)) {
      eps <- sqrt(sigma2) * z[t, j]
      out[t, j] <- p[["mu"]] + p[["ar"]] * (prev - p[["mu"]]) + eps
      prev <- out[t, j]
      sigma2 <- p[["omega"]] + p[["alpha"]] * eps^2 + p[["beta"]] * sigma2
    }
  }
  out <- out[501L:(n + 500L), ]
  data.frame(date = seq.Date(as.Date("2016-01-04"), by = "day",
                             length.out = n),
             asset1 = out[, 1L], asset2 = out[, 2L])
}
