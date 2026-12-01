#' Fit lasso logistic regression with stored standardization
#'
#' The `lasso-std` deployment method applies `log2(X_train + 1)`, drops
#' constant features, then standardizes each retained feature using its training
#' mean and sample standard deviation. Five outcome-stratified folds select
#' `lambda.1se`, the largest penalty within one standard error of the minimum
#' cross-validated binomial deviance. The backend uses these standardized
#' values directly. The stored fit contains the retained features, means,
#' standard deviations, coefficients (including the intercept) and penalty.
#'
#' @param X_train Numeric matrix or data frame of specimens by named features
#'   on the abundance scale, with finite values greater than -1. At least two
#'   nonconstant features must remain. This function fits directly to those
#'   abundances. See [deploy_singlesample()] for deployment detection thresholds
#'   and raw log-scale inputs.
#' @param y_train Numeric or integer 0/1 outcomes, with 1 for the positive class.
#' @param group_train Optional group identifiers aligned to rows of
#'   `X_train`. A group has one outcome and stays in one fold. With
#'   `NULL`, each row forms its own group.
#' @param hp List with an optional integer `seed` (default `20261116L`).
#'   The seed sets the fold assignment and the RNG state before the backend fit.
#' @return A fitted `lasso_std_model`. Fitting requires the suggested
#'   package `glmnet`.
#' @seealso [deploy_singlesample()], [score_lasso_std()], [fix_specimen_cutoff()]
#' @md
#' @export
fit_lasso_std <- function(X_train, y_train, hp = list(), group_train = NULL) {
  caller <- "fit_lasso_std"
  if (!.method_r_available("glmnet")) {
    stop("fit_lasso_std: package 'glmnet' is required. Run ",
         'install_method_dependencies(methods = "lasso-std").', call. = FALSE)
  }
  X_train <- .singlesample_deploy_as_score_matrix(X_train)
  .ss_guard_input(X_train, colnames(X_train), caller, nondetect_limit = -Inf)
  y <- .reo_check_labels(y_train, nrow(X_train), caller)
  groups <- .ss_validate_groups(group_train, nrow(X_train), caller)
  if (any(!nzchar(groups))) {
    .ss_input_reject("INVALID_GROUPS", "group_train identifiers must be non-empty", caller)
  }
  if (!is.list(hp) || (length(hp) && !identical(names(hp), "seed"))) {
    stop("fit_lasso_std: hp accepts only a named seed.", call. = FALSE)
  }
  seed <- hp[["seed"]] %||% 20261116L
  checkmate::assert_int(seed, .var.name = "hp$seed")

  log_x <- .lasso_std_log(X_train, caller)
  spread <- apply(log_x, 2L, stats::sd)
  keep <- is.finite(spread) & spread > 0
  if (sum(keep) < 2L) {
    stop("fit_lasso_std: at least two nonconstant training features are required.",
         call. = FALSE)
  }
  log_x <- log_x[, keep, drop = FALSE]
  center <- colMeans(log_x)
  spread <- spread[keep]
  z <- scale(log_x, center, spread)

  folds <- tryCatch(
    os_make_grouped_stratified_folds(y, group_id = groups, n_folds = 5L, seed = seed),
    error = function(e) .ss_input_reject("INVALID_GROUPS", conditionMessage(e), caller)
  )
  if (any(lengths(folds) == 0L) || any(vapply(folds, function(i) {
    any(tabulate(y[-i] + 1L, nbins = 2L) < 2L)
  }, logical(1L)))) {
    .ss_input_reject("INVALID_GROUPS", paste(
      "requires five non-empty folds with at least two rows of each outcome",
      "in each fold's training partition"
    ), caller)
  }
  foldid <- integer(length(y))
  foldid[unlist(folds, use.names = FALSE)] <- rep(seq_along(folds), lengths(folds))
  set.seed(seed)
  # glmnet moved iteration limits to control in newer releases.
  iterations <- if ("control" %in% names(formals(glmnet::cv.glmnet))) {
    list(control = list(maxit = 1000000L))
  } else {
    list(maxit = 1000000L)
  }
  cv <- do.call(glmnet::cv.glmnet, c(list(
    x = z, y = y, family = "binomial", alpha = 1, standardize = FALSE,
    foldid = foldid, type.measure = "deviance", parallel = FALSE
  ), iterations))
  coefficients <- as.matrix(stats::coef(cv, s = "lambda.1se"))[, 1L]
  structure(list(features = colnames(log_x), center = center, spread = spread,
                 coefficients = coefficients, lambda = cv$lambda.1se,
                 n_selected = sum(coefficients[-1L] != 0)),
            class = "lasso_std_model")
}

#' Score specimens with a stored-standardization lasso fit
#'
#' @param model A fit from [fit_lasso_std()].
#' @param X Named abundance vector or specimens-by-features matrix or data
#'   frame. Supply the retained nonconstant training features.
#' @param meta Optional specimen metadata. This scorer does not use it.
#' @return Numeric vector of linear predictors for outcome 1. Scoring uses the
#'   stored means, standard deviations and coefficients.
#' @seealso [score_specimen()], [classify_specimen()]
#' @md
#' @export
score_lasso_std <- function(model, X, meta = NULL) {
  caller <- "score_lasso_std"
  X <- .singlesample_deploy_as_score_matrix(X)
  .ss_guard_required(model$features, colnames(X), caller)
  .ss_guard_finite_required(X, model$features, caller)
  log_x <- .lasso_std_log(X[, model$features, drop = FALSE], caller)
  z <- scale(log_x, model$center, model$spread)
  as.numeric(model$coefficients[1L] + rowSums(sweep(z, 2L, model$coefficients[-1L], "*")))
}

.lasso_std_log <- function(X, caller) {
  bad <- which(rowSums(X <= -1) > 0L)
  if (length(bad)) {
    .ss_input_reject("INVALID_LASSO_ABUNDANCE", "lasso features must be greater than -1",
                     caller, bad)
  }
  log2(X + 1)
}
