#' Freeze specimen-local preprocessing for counts, Ct or log-scale measurements
#'
#' @description
#' Records the ordered features and the constants needed to convert a specimen's
#' measurements. For log-scale measurements, it estimates a single fill value
#' from the retained training features.
#'
#' @param X_raw Raw specimens-by-features matrix or data frame, with unique,
#'   non-empty column names. Counts must be numeric, finite and non-negative.
#'   Ct input may include character markers, which are converted to NA.
#'   Log-scale input must be numeric. Use \code{NA}, \code{NaN} or
#'   \code{-Inf} for non-detects. Logical columns may contain only missing
#'   values in a data frame of any measurement type.
#' @param type Measurement type: \code{"counts"}, \code{"ct"} or \code{"log"}.
#' @param ct_limit Positive finite Ct detection limit (default 40).
#' @param ct_base Finite exponential base greater than 1 (default 2).
#' @param scale For counts, \code{"cpm"} divides each row by its own total
#'   over available frozen features and multiplies by one million;
#'   \code{"none"} leaves counts unchanged. Used only for counts.
#' @param features Ordered character vector of unique feature names present
#'   in \code{X_raw}. Defaults to all training columns.
#' @param log_base Finite log base greater than 1 (default 2). Used only for
#'   \code{type = "log"}.
#' @param fill_offset Finite non-negative number subtracted from the smallest
#'   detected training value (default 1). Used only for \code{type = "log"}.
#'
#' @details
#' Counts of zero are non-detects. An all-zero row remains zero.
#' Ct values that are missing, non-finite, non-numeric, or at or above
#' \code{ct_limit} are non-detects. Their Ct is replaced by \code{ct_limit}
#' before computing \code{ct_base^(ct_limit - Ct)}, so they map to abundance 1.
#' Negative finite Ct values below the limit are converted by the same formula.
#' For log-scale input, the preprocessor fills non-detects with the smallest
#' finite training value across \code{features} minus \code{fill_offset}. It
#' then converts each value \eqn{x}{x} to abundance by \code{log_base^x - 1}.
#' The detection mask records which values were finite before filling.
#' A positive infinity in a retained feature is rejected as saturation.
#' Converted abundances, including the training fill value, must exceed -1.
#'
#' Columns outside the frozen universe are dropped. Missing frozen columns
#' remain absent, without imputation. For CPM, only available frozen columns
#' contribute to that specimen's total; missing columns can therefore change
#' its conversion. Scorer input guards determine whether support is sufficient.
#'
#' Invalid inputs raise \code{singlesample_input_error}. Codes include
#' \code{INVALID_INPUT}, \code{EMPTY_INPUT}, \code{INVALID_FEATURE_NAMES},
#' \code{INVALID_PREPROCESSOR}, \code{INVALID_COUNT_VALUE} (negative counts),
#' \code{NONFINITE_REQUIRED_VALUE} (non-finite frozen count values),
#' \code{NONFINITE_ABUNDANCE} (conversion or count-total overflow),
#' \code{LOG_SATURATION} (positive infinity in log-scale input),
#' \code{LOG_UNDERFLOW} (converted log-scale values at or below -1), and
#' \code{ALL_NONDETECT} (no finite log-scale value among the training features).
#' Conversion errors report affected row positions. If the training fill is
#' too low, the error reports rows that supplied the minimum or needed the fill.
#'
#' @return An S3 \code{singlesample_preprocessor} holding \code{type},
#'   \code{features} and the conversion constants. For log-scale input these
#'   are \code{log_base} and \code{fill_value} on the input log scale.
#' @seealso \code{\link{apply_singlesample_preprocessor}},
#'   \code{\link{deploy_singlesample}}
#' @examples
#' counts <- rbind(c(a = 10, b = 30), c(a = 6, b = 2))
#' prep <- fit_singlesample_preprocessor(counts, type = "counts")
#' apply_singlesample_preprocessor(prep, counts[1, ])
#'
#' log2_signals <- rbind(c(a = 4, b = NA), c(a = 3, b = 5))
#' prep <- fit_singlesample_preprocessor(log2_signals, type = "log")
#' apply_singlesample_preprocessor(prep, log2_signals[1, ])
#' @export
fit_singlesample_preprocessor <- function(X_raw, type = c("counts", "ct", "log"),
                                          ct_limit = 40, ct_base = 2,
                                          scale = c("cpm", "none"),
                                          features = colnames(X_raw),
                                          log_base = 2, fill_offset = 1) {
  type <- match.arg(type)
  caller <- "fit_singlesample_preprocessor"
  if (identical(type, "log")) {
    if (!is.numeric(fill_offset) || length(fill_offset) != 1L ||
        !is.finite(fill_offset) || fill_offset < 0) {
      .ss_input_reject("INVALID_PREPROCESSOR",
                       "fill_offset must be one finite non-negative number", caller)
    }
    constants <- list(log_base = log_base, fill_value = 0)
  } else {
    constants <- list(ct_limit = ct_limit, ct_base = ct_base, scale = match.arg(scale))
  }
  preprocessor <- structure(c(list(type = type, features = features), constants),
                            class = "singlesample_preprocessor")
  .ss_check_preprocessor(preprocessor, caller)
  X <- .ss_preprocessor_matrix(X_raw, type, caller)
  if (length(setdiff(features, colnames(X)))) {
    .ss_input_reject("INVALID_FEATURE_NAMES",
                     "features must be present in X_raw at fitting", caller)
  }
  if (identical(type, "log")) {
    retained <- X[, features, drop = FALSE]
    detected <- .ss_log_detected(retained, caller)
    if (!any(detected)) {
      .ss_input_reject("ALL_NONDETECT", "no finite log-scale measurements in the training features",
                       caller, seq_len(nrow(X)))
    }
    minimum <- min(retained[detected])
    preprocessor$fill_value <- minimum - fill_offset
    if (log_base^preprocessor$fill_value - 1 <= -1) {
      bad <- which(rowSums(!detected | retained == minimum) > 0L)
      .ss_input_reject("LOG_UNDERFLOW", "the log-scale fill must convert to an abundance greater than -1",
                       caller, bad)
    }
  }
  apply_singlesample_preprocessor(preprocessor, X)
  preprocessor
}

#' Apply a frozen specimen-local preprocessor
#'
#' @param preprocessor A \code{singlesample_preprocessor} returned by
#'   \code{\link{fit_singlesample_preprocessor}}.
#' @param X_raw Raw specimens-by-features matrix/data frame or a single named
#'   vector. See \code{\link{fit_singlesample_preprocessor}} for conversion
#'   rules and error codes.
#' @return A list with numeric matrix \code{abundance} and logical matrix
#'   \code{detected}, with matching dimensions and names. Columns follow the
#'   frozen order, restricted to supplied features. If no frozen columns are
#'   supplied, both matrices have zero columns.
#' @export
apply_singlesample_preprocessor <- function(preprocessor, X_raw) {
  caller <- "apply_singlesample_preprocessor"
  .ss_check_preprocessor(preprocessor, caller)
  X <- .ss_preprocessor_matrix(X_raw, preprocessor$type, caller)
  present <- preprocessor$features[preprocessor$features %in% colnames(X)]
  X <- X[, present, drop = FALSE]
  if (identical(preprocessor$type, "counts")) {
    bad <- which(rowSums(!is.finite(X)) > 0L)
    if (length(bad)) {
      .ss_input_reject("NONFINITE_REQUIRED_VALUE",
                       "frozen count features must contain finite values", caller, bad)
    }
    bad <- which(rowSums(X < 0) > 0L)
    if (length(bad)) {
      .ss_input_reject("INVALID_COUNT_VALUE", "counts must be non-negative", caller, bad)
    }
    detected <- X > 0
    if (identical(preprocessor$scale, "cpm")) {
      totals <- rowSums(X)
      bad <- which(!is.finite(totals))
      if (length(bad)) {
        .ss_input_reject("NONFINITE_ABUNDANCE", "count total overflow", caller, bad)
      }
      for (i in seq_len(nrow(X))) {
        if (totals[i] > 0) X[i, ] <- (X[i, ] / totals[i]) * 1e6
      }
    }
  } else if (identical(preprocessor$type, "log")) {
    detected <- .ss_log_detected(X, caller)
    X[!detected] <- preprocessor$fill_value
    X <- preprocessor$log_base^X - 1
    bad <- which(rowSums(!is.finite(X)) > 0L)
    if (length(bad)) {
      .ss_input_reject("NONFINITE_ABUNDANCE", "log-scale conversion overflow", caller, bad)
    }
    bad <- which(rowSums(X <= -1) > 0L)
    if (length(bad)) {
      .ss_input_reject("LOG_UNDERFLOW", "log-scale conversion must yield abundances greater than -1",
                       caller, bad)
    }
  } else {
    detected <- is.finite(X) & X < preprocessor$ct_limit
    X[!detected] <- preprocessor$ct_limit
    X <- preprocessor$ct_base^(preprocessor$ct_limit - X)
    bad <- which(rowSums(!is.finite(X)) > 0L)
    if (length(bad)) {
      .ss_input_reject("NONFINITE_ABUNDANCE", "Ct conversion overflow", caller, bad)
    }
  }
  list(abundance = X, detected = detected)
}

#' Print a frozen single-sample preprocessor
#'
#' @param x A \code{singlesample_preprocessor} object.
#' @param ... Unused.
#' @return Invisibly, \code{x}.
#' @export
print.singlesample_preprocessor <- function(x, ...) {
  .ss_check_preprocessor(x, "print.singlesample_preprocessor")
  cat("OmicSelector frozen single-sample preprocessor\n")
  cat("  type: ", x$type, "\n", sep = "")
  cat("  features: ", length(x$features), "\n", sep = "")
  if (identical(x$type, "counts")) {
    cat("  scale: ", x$scale, "\n", sep = "")
  } else if (identical(x$type, "log")) {
    cat("  log base: ", x$log_base, "; fill value: ", x$fill_value, "\n", sep = "")
  } else {
    cat("  Ct limit: ", x$ct_limit, "; base: ", x$ct_base, "\n", sep = "")
  }
  invisible(x)
}

.ss_check_preprocessor <- function(x, caller) {
  valid <- inherits(x, "singlesample_preprocessor") && is.list(x) &&
    is.character(x$type) && length(x$type) == 1L && !is.na(x$type)
  if (valid && identical(x$type, "log")) {
    valid <- identical(sort(names(x)), c("features", "fill_value", "log_base", "type")) &&
      is.numeric(x$log_base) && length(x$log_base) == 1L &&
      is.finite(x$log_base) && x$log_base > 1 &&
      is.numeric(x$fill_value) && length(x$fill_value) == 1L &&
      is.finite(x$fill_value)
  } else if (valid) {
    valid <- x$type %in% c("counts", "ct") &&
      identical(sort(names(x)), c("ct_base", "ct_limit", "features", "scale", "type")) &&
      is.character(x$scale) && length(x$scale) == 1L && x$scale %in% c("cpm", "none") &&
      is.numeric(x$ct_limit) && length(x$ct_limit) == 1L &&
      is.finite(x$ct_limit) && x$ct_limit > 0 &&
      is.numeric(x$ct_base) && length(x$ct_base) == 1L &&
      is.finite(x$ct_base) && x$ct_base > 1
  }
  if (!valid) {
    .ss_input_reject("INVALID_PREPROCESSOR",
                     "requires a frozen counts, Ct or log preprocessor with valid constants", caller)
  }
  if (!is.character(x$features) || !length(x$features) || anyNA(x$features) ||
      any(!nzchar(x$features)) || anyDuplicated(x$features)) {
    .ss_input_reject("INVALID_FEATURE_NAMES",
                     "frozen features must be unique, non-empty names", caller)
  }
  invisible(TRUE)
}

.ss_log_detected <- function(X, caller) {
  bad <- which(rowSums(X == Inf, na.rm = TRUE) > 0L)
  if (length(bad)) {
    .ss_input_reject("LOG_SATURATION", "positive infinity in log-scale measurements", caller, bad)
  }
  is.finite(X)
}

.ss_preprocessor_matrix <- function(X, type, caller) {
  if (is.atomic(X) && is.null(dim(X))) {
    X <- matrix(X, nrow = 1L, dimnames = list(NULL, names(X)))
  }
  if (is.data.frame(X)) {
    logical_values <- vapply(X, function(column) is.logical(column) && any(!is.na(column)),
                            logical(1L))
    if (any(logical_values)) {
      .ss_input_reject("INVALID_INPUT", paste("logical values in raw measurement columns:",
                                             paste(names(X)[logical_values], collapse = ", ")), caller)
    }
    X <- as.matrix(X)
  }
  if (!is.matrix(X) || !(is.numeric(X) ||
      (identical(type, "ct") && (is.character(X) || is.logical(X))) ||
      (identical(type, "log") && is.logical(X) && all(is.na(X))))) {
    .ss_input_reject("INVALID_INPUT",
                     "requires a named vector or specimens-by-features matrix of raw measurements",
                     caller)
  }
  if (!nrow(X) || !ncol(X)) {
    .ss_input_reject("EMPTY_INPUT", "requires at least one row and one feature", caller)
  }
  features <- colnames(X)
  if (is.null(features) || anyNA(features) || any(!nzchar(features)) ||
      anyDuplicated(features)) {
    .ss_input_reject("INVALID_FEATURE_NAMES", "requires unique, non-empty feature names", caller)
  }
  # Numeric Ct strings and non-numeric markers are handled before verification;
  # this preserves the raw Ct scale without carrying character data into probes.
  suppressWarnings(storage.mode(X) <- "double")
  X
}

.ss_preprocessor_extreme_transform <- function(preprocessor) {
  if (is.null(preprocessor) || identical(preprocessor$type, "counts")) return(NULL)
  if (identical(preprocessor$type, "log")) {
    shift <- log(1e6, preprocessor$log_base)
    # Large signals can be shifted down to keep the inverse conversion finite.
    upper <- log(.Machine$double.xmax, preprocessor$log_base) - 2 * shift
    return(function(X) {
      detected <- is.finite(X)
      values <- X[detected]
      X[detected] <- values + ifelse(values <= upper, shift, -shift)
      X
    })
  }
  ct_limit <- preprocessor$ct_limit
  shift <- log(1e6) / log(preprocessor$ct_base)
  function(X) {
    detected <- is.finite(X) & X < ct_limit
    X[detected] <- X[detected] - shift
    X
  }
}
