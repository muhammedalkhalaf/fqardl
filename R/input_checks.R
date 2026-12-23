# Input checks shared by fqardl(), fnardl(), mtnardl() and the Fourier unit
# root tests. Up to 1.1.1 the formula was read with all.vars(), which turned
# log(y) ~ log(x) into y ~ x without a message, and missing values inside the
# sample were dropped or passed on, which joined observations that are not
# consecutive.

.fq_model_data <- function(formula, data) {
  if (!inherits(formula, "formula") || length(formula) != 3)
    stop("'formula' must be a two-sided formula such as y ~ x1 + x2",
         call. = FALSE)
  if (!is.data.frame(data)) stop("'data' must be a data frame", call. = FALSE)
  lhs <- formula[[2]]
  if (!is.name(lhs))
    stop("transformed terms such as log(y) are not supported in the formula; ",
         "create the transformed variable in 'data' and use its name",
         call. = FALSE)
  y_name <- as.character(lhs)
  tt <- stats::terms(formula, data = data)
  terms_x <- lapply(attr(tt, "term.labels"), str2lang)
  if (!length(terms_x))
    stop("the formula needs at least one regressor", call. = FALSE)
  if (!all(vapply(terms_x, is.name, logical(1))) || !is.null(attr(tt, "offset")))
    stop("transformed terms, interactions and offsets such as log(x), I(x^2), ",
         "x:z or offset(x) are not supported in the formula; create the ",
         "variables in 'data' and use their names", call. = FALSE)
  if (attr(tt, "intercept") == 0)
    warning("the model always contains an intercept (case 3); the request to ",
            "remove it in the formula is ignored", call. = FALSE)
  x_names <- vapply(terms_x, as.character, character(1))
  vars <- c(y_name, x_names)
  miss <- setdiff(vars, names(data))
  if (length(miss))
    stop("Variables not found in data: ", paste(miss, collapse = ", "),
         call. = FALSE)
  data <- as.data.frame(data)[vars]
  for (v in vars) {
    if (is.logical(data[[v]])) data[[v]] <- as.numeric(data[[v]])
    if (!is.numeric(data[[v]]))
      stop("variable '", v, "' must be numeric", call. = FALSE)
    if (any(is.infinite(data[[v]])))
      stop("variable '", v, "' has infinite values", call. = FALSE)
  }
  keep <- .fq_complete_span(rowSums(is.na(data)) > 0, "the model variables")
  list(y_name = y_name, x_names = x_names, data = data[keep, , drop = FALSE])
}

# Rows from the first to the last complete one. Missing values at the two ends
# shorten the sample; missing values inside it are an error, because lags,
# differences and partial sums need consecutive observations.
.fq_complete_span <- function(missing_row, what) {
  if (all(missing_row)) stop("no complete observations in ", what, call. = FALSE)
  ok <- which(!missing_row)
  span <- seq.int(ok[1], ok[length(ok)])
  inside <- span[missing_row[span]]
  if (length(inside))
    stop("missing values inside the sample in ", what, " (row ",
         paste(utils::head(inside, 5), collapse = ", "),
         if (length(inside) > 5) ", ..." else "", "). Lags, differences and ",
         "partial sums need consecutive observations: use a period without ",
         "missing values, or fill them before the call", call. = FALSE)
  dropped <- length(missing_row) - length(span)
  if (dropped > 0)
    warning(dropped, " row(s) with missing values at the start or end of the ",
            "sample dropped; ", length(span), " observations used",
            call. = FALSE)
  span
}

.fq_series <- function(y) {
  if (is.data.frame(y) || NCOL(y) != 1 || !is.numeric(y))
    stop("'y' must be a numeric vector", call. = FALSE)
  y <- as.numeric(y)
  if (any(is.infinite(y))) stop("'y' has infinite values", call. = FALSE)
  y[.fq_complete_span(is.na(y), "'y'")]
}

# A regressor that only rises or only falls has a partial sum equal to zero
# in every period, so its coefficient does not exist.
.fq_check_both_signs <- function(data, decompose) {
  for (v in decompose) {
    dx <- diff(data[[v]])
    if (!any(dx > 0) || !any(dx < 0))
      stop("'", v, "' cannot be decomposed: it has no ",
           if (!any(dx > 0)) "increases" else "decreases",
           " in the sample, so one of its partial sums is zero in every ",
           "period. Leave it out of 'decompose', or use fqardl() if no other ",
           "regressor is decomposed", call. = FALSE)
  }
  invisible(TRUE)
}
