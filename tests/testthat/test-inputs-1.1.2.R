mk <- function(n = 120, seed = 11) {
  set.seed(seed)
  x <- exp(2 + cumsum(rnorm(n, 0, 0.1)))
  z <- cumsum(rnorm(n))
  y <- exp(0.5 * log(x) + cumsum(rnorm(n, 0, 0.05)))
  data.frame(y, x, z, ly = log(y), lx = log(x))
}
fq <- function(f, d, ...) fqardl(f, d, tau = 0.5, max_p = 2, max_q = 2,
                                 max_k = 2, verbose = FALSE, seed = 1, ...)
fn <- function(f, d, ...) fnardl(f, d, max_p = 2, max_q = 2, max_k = 2,
                                 verbose = FALSE, ...)
mt <- function(f, d, ...) suppressWarnings(
  mtnardl(f, d, max_p = 2, max_q = 2, verbose = FALSE, ...))

test_that("transformed terms stop and are never read as raw variables", {
  d <- mk()
  for (fun in list(fq, fn, mt)) {
    expect_error(fun(log(y) ~ log(x), d), "not supported in the formula")
    expect_error(fun(y ~ log(x), d), "not supported in the formula")
    expect_error(fun(y ~ I(x^2), d), "not supported in the formula")
    expect_error(fun(y ~ x:z, d), "not supported in the formula")
    expect_error(fun(y ~ x + offset(z), d), "not supported in the formula")
    expect_error(fun(y ~ nothere, d), "not found in data: nothere")
    expect_error(fun(~x, d), "two-sided")
  }
  expect_false(isTRUE(all.equal(fn(ly ~ lx, d)$bounds_test$F_stat,
                                fn(y ~ x, d)$bounds_test$F_stat)))
})

test_that("plain formulas: dot, quoted names, row names and intercept", {
  d <- mk()
  a <- fn(y ~ x + z, d)
  expect_equal(fn(y ~ ., d[c("y", "x", "z")])$nardl_result$coefficients,
               a$nardl_result$coefficients)
  e <- d; names(e)[2] <- "oil price"
  expect_equal(unname(fn(y ~ `oil price` + z, e)$nardl_result$coefficients),
               unname(a$nardl_result$coefficients))
  expect_warning(b <- fn(y ~ x + z - 1, d), "always contains an intercept")
  expect_equal(b$nardl_result$coefficients, a$nardl_result$coefficients)
})

test_that("a missing or infinite value inside the sample is an error", {
  d <- mk()
  for (v in c("y", "x")) {
    e <- d; e[[v]][60] <- NA
    for (fun in list(fq, fn, mt))
      expect_error(fun(y ~ x, e), "missing values inside the sample.*row 60")
  }
  e <- d; e$x[60] <- -Inf
  for (fun in list(fq, fn, mt)) expect_error(fun(y ~ x, e), "infinite")
  # a variable outside the model does not matter
  e <- d; e$z[60] <- NA
  expect_equal(fn(y ~ x, e)$bounds_test$F_stat, fn(y ~ x, d)$bounds_test$F_stat)
})

test_that("missing values at the ends equal the shorter sample", {
  d <- mk()
  e <- d; e$x[1:3] <- NA; e$y[119:120] <- NA
  s <- d[4:118, ]
  for (fun in list(fq, fn)) {
    expect_warning(a <- fun(y ~ x, e), "5 row\\(s\\).*115 observations")
    b <- fun(y ~ x, s)
    expect_equal(a$n, 115L)
    expect_equal(a$bounds_test$F_stat, b$bounds_test$F_stat)
  }
})

test_that("a regressor that never falls gives a clear error", {
  d <- mk(); d$up <- cumsum(abs(d$z) + 0.1); d$down <- -d$up
  expect_error(fn(y ~ up, d), "'up' cannot be decomposed: it has no decreases")
  expect_error(mt(y ~ down, d), "'down' cannot be decomposed: it has no increases")
  expect_s3_class(fn(y ~ x + up, d, decompose = "x"), "fnardl")
})

test_that("unit root tests stop on missing values inside the series", {
  y <- mk()$z
  e <- y; e[50] <- NA
  expect_error(fourier_adf_test(e, verbose = FALSE), "inside the sample")
  expect_error(fourier_kpss_test(e, verbose = FALSE), "inside the sample")
  e <- c(NA, y)
  expect_warning(a <- fourier_adf_test(e, verbose = FALSE), "1 row")
  expect_equal(a$statistic, fourier_adf_test(y, verbose = FALSE)$statistic)
})

test_that("the note on Fourier terms follows the F test", {
  seen <- c(reject = 0, not = 0)
  for (s in 1:25) {
    set.seed(s)
    y <- cumsum(rnorm(100))
    if (s %% 5 == 0) y <- rnorm(100) + 8 * sin(2 * pi * (1:100) / 100)
    txt <- paste(capture.output(r <- fourier_unit_root_analysis(y),
                                type = "message"), collapse = "\n")
    expect_identical(grepl("Note: the F test rejects", txt), unname(r$adf$f_test$reject))
    expect_false(grepl("Structural breaks present", txt))
    if (r$adf$f_test$reject) seen["reject"] <- seen["reject"] + 1
    else if (r$kpss$optimal_frequency > 1) seen["not"] <- seen["not"] + 1
  }
  expect_true(all(seen > 0))
})
