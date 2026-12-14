test_that("lasso retains the reference grouped binomial fit and scores one row at a time", {
  skip_if_not_installed("glmnet")
  set.seed(915L)
  y <- rep(0:1, each = 60)
  group <- rep(paste0("g", seq_len(40)), each = 3)
  X <- matrix(rexp(120 * 8, rate = 0.2), 120, 8,
              dimnames = list(paste0("s", seq_along(y)), paste0("f", 1:8)))
  X[y == 1, 1:3] <- X[y == 1, 1:3] + 100
  X <- cbind(X, constant = 1)
  fit <- deploy_singlesample(X, y, "lasso-std", group_train = group)
  expect_true(fit$verified)
  expect_identical(fit$input_guard$required_features, colnames(X)[1:8])

  log_x <- log2(X[, 1:8] + 1)
  center <- colMeans(log_x)
  spread <- apply(log_x, 2, sd)
  folds <- os_make_grouped_stratified_folds(y, group, seed = 20261116L)
  foldid <- integer(length(y))
  for (i in seq_along(folds)) foldid[folds[[i]]] <- i
  set.seed(20261116L)
  # Use glmnet directly as the reference on the grouped folds.
  ref <- glmnet::cv.glmnet(scale(log_x, center, spread), y,
                           family = "binomial", alpha = 1, standardize = FALSE,
                           foldid = foldid, type.measure = "deviance")
  expect_identical(fit$model$center, center)
  expect_identical(fit$model$spread, spread)
  expect_equal(fit$model$lambda, ref$lambda.1se, tolerance = 1e-14)
  expect_equal(fit$model$coefficients, as.matrix(coef(ref, s = "lambda.1se"))[, 1],
               tolerance = 1e-14)
  active <- names(fit$model$coefficients)[-1L][fit$model$coefficients[-1L] != 0]
  expect_identical(fit$input_guard$active_features, active)
  expect_gt(length(active), 0L)
  expect_lt(length(active), length(fit$model$features))

  probe <- X[c(1L, 61:65), 8:1]
  reference_score <- drop(predict(ref, scale(log_x[c(1L, 61:65), ], center, spread),
                                  s = "lambda.1se", type = "link"))
  expect_equal(score_specimen(fit, probe), unname(reference_score), tolerance = 1e-14)
  expect_error(score_specimen(fit, probe[, -1, drop = FALSE]),
               "MISSING_REQUIRED_FEATURES")
  expect_error(score_specimen(fit, replace(probe, 1, -1)), "INVALID_LASSO_ABUNDANCE")
  fixed <- fix_specimen_cutoff(fit, X, y)
  fixed <- unserialize(serialize(fixed, NULL))
  before <- serialize(fixed, NULL)
  expect_true(is_singlesample_deployable(fixed, probe))
  one <- classify_specimen(fixed, probe[1, ])
  batch <- classify_specimen(fixed, probe)
  expect_identical(one, batch[1L, , drop = FALSE])
  expect_identical(serialize(fixed, NULL), before)
  expect_identical(score_specimen(fixed, probe), score_specimen(fit, probe))

  detected <- probe > 0
  detected[2L, active] <- FALSE
  x <- probe[2L, , drop = FALSE]
  no_active <- detected[2L, , drop = FALSE]
  err <- tryCatch(score_specimen(fixed, x, detected = no_active),
                  singlesample_input_error = identity)
  expect_s3_class(err, "singlesample_input_error")
  expect_identical(err$code, "NO_ACTIVE_FEATURE_DETECTED")
  expect_identical(err$rows, 1L)
  expect_identical(classify_specimen(fixed, x, detected = no_active),
                   data.frame(score = NA_real_, adjusted_score = NA_real_,
                              result = NA_character_, reason_code = err$code))
  expect_error(score_specimen(fixed, x[, -match(active[1L], colnames(x)), drop = FALSE]),
               "MISSING_REQUIRED_FEATURES")

  one_active <- no_active
  one_active[, active[1L]] <- TRUE
  expect_identical(score_specimen(fixed, x, detected = one_active),
                   score_lasso_std(fit$model, x))
  expect_identical(classify_specimen(fixed, x, detected = one_active),
                   classify_specimen(fixed, x))
  x[, active[1L]] <- fixed$input_guard$nondetect_limit
  expect_identical(classify_specimen(fixed, x, detected = one_active)$reason_code,
                   "NO_ACTIVE_FEATURE_DETECTED")
  x[, active] <- fixed$input_guard$nondetect_limit
  expect_identical(classify_specimen(fixed, x)$reason_code, "NO_ACTIVE_FEATURE_DETECTED")
  x[, active[1L]] <- NA_real_
  expect_error(classify_specimen(fixed, x, detected = no_active),
               "NONFINITE_REQUIRED_VALUE")

  blank <- probe[1L, , drop = FALSE] * 0
  expect_error(score_specimen(fixed, blank), "ALL_NONDETECT")
  expect_identical(classify_specimen(fixed, blank)$reason_code, "ALL_NONDETECT")

  for (api in list(score_specimen, classify_specimen)) {
    err <- tryCatch(api(fixed, probe, detected = detected), singlesample_input_error = identity)
    expect_s3_class(err, "singlesample_input_error")
    expect_identical(err$code, "NO_ACTIVE_FEATURE_DETECTED")
    expect_identical(err$rows, 2L)
  }

  old <- fixed
  old$input_guard$version <- 1L
  old$input_guard$active_features <- NULL
  expect_identical(classify_specimen(old, probe[2L, ], detected = no_active[1L, ])$reason_code,
                   "NO_ACTIVE_FEATURE_DETECTED")
  expect_identical(score_specimen(old, probe), score_specimen(fixed, probe))

  intercept_only <- old
  intercept_only$model$coefficients[-1L] <- 0
  expect_identical(classify_specimen(intercept_only, probe[2L, ])$reason_code,
                   "NO_ACTIVE_FEATURE_DETECTED")

  ungrouped <- fit_lasso_std(X, y, hp = list(seed = 100L))
  expect_identical(fit_lasso_std(X, y, hp = list(seed = 100L),
                                group_train = rownames(X)), ungrouped)
})

test_that("lasso deployment check keeps valid inputs between -1 and 0 in range", {
  skip_if_not_installed("glmnet")
  set.seed(20261201L)
  y <- rep(0:1, each = 40)
  X <- matrix(rexp(80 * 6, rate = 0.2), 80, 6,
              dimnames = list(paste0("s", seq_along(y)), paste0("f", 1:6)))
  X[y == 1, 1:2] <- X[y == 1, 1:2] * 3
  X[, "f5"] <- -0.5
  X[seq(1L, 80L, 2L), "f3"] <- -0.5
  fit <- deploy_singlesample(X, y, "lasso-std")
  expect_true(fit$verified)
  expect_true(is_singlesample_deployable(fit, X[1:12, ]))

  named <- deploy_singlesample(X, y, c(selected = "lasso-std"))
  expect_true(named$verified)
  expect_true(is_singlesample_deployable(named, X[1:12, ]))

  transform <- OmicSelector:::.ss_method_extreme_transform(c(selected = "lasso-std"))
  neighbours <- rbind(c(-0.5, 0, 2, NA), c(1e303, -0.999, -5e-7, 1))
  dimnames(neighbours) <- list(c("a", "b"), paste0("f", 1:4))
  out <- transform(neighbours)
  expect_identical(dimnames(out), dimnames(neighbours))
  expect_true(is.na(out["a", "f4"]))
  finite <- !is.na(neighbours)
  expect_true(all(is.finite(out[finite]) & out[finite] > -1))
  expect_true(all(out[finite] != neighbours[finite]))
  expect_equal(out["a", "f1"], 0.5 * 1e6 - 1)
  expect_equal(out["b", "f1"], 1e303 / 1e6)
  expect_null(OmicSelector:::.ss_method_extreme_transform("tsp"))
})

test_that("deployment refuses a lasso with only an intercept", {
  skip_if_not_installed("glmnet")
  set.seed(123L)
  X <- matrix(rexp(60L * 10L), 60L, 10L,
              dimnames = list(paste0("n", 1:60), paste0("f", 1:10)))
  y <- rep(0:1, each = 30L)
  expect_identical(fit_lasso_std(X, y)$n_selected, 0L)

  for (verify in c(TRUE, FALSE)) {
    err <- tryCatch(deploy_singlesample(X, y, "lasso-std", verify = verify),
                    singlesample_input_error = identity)
    expect_s3_class(err, "singlesample_input_error")
    expect_identical(err$code, "EMPTY_FITTED_SUPPORT")
  }
})

test_that("lasso reports missing glmnet with a method-specific install command", {
  local_mocked_bindings(.method_r_available = function(package) FALSE)
  X <- cbind(a = 1:20, b = 20:1)
  expect_error(deploy_singlesample(X, rep(0:1, each = 10), "lasso-std"),
               "package 'glmnet' is required.*install_method_dependencies")
})

test_that("lasso rejects insufficient variation, invalid seeds and infeasible groups", {
  skip_if_not_installed("glmnet")
  X <- cbind(a = 1:20, b = 20:1)
  y <- rep(0:1, each = 10)
  expect_error(deploy_singlesample(cbind(X[, 1, drop = FALSE], b = 1), y, "lasso-std"),
               "at least two nonconstant")
  expect_error(deploy_singlesample(X, y, "lasso-std", hp = list(seed = 2.5)),
               "hp\\$seed")
  expect_error(deploy_singlesample(X, y, "lasso-std", group_train = rep(1:2, each = 10)),
               "INVALID_GROUPS.*five non-empty folds")
  expect_error(deploy_singlesample(X, y, "lasso-std", group_train = rep(1:10, 2)),
               "INVALID_GROUPS.*both outcome classes")
  expect_error(deploy_singlesample(X, y, "lasso-std",
                                   group_train = c("", paste0("g", 2:20))),
               "INVALID_GROUPS.*non-empty")
})

.cutoff_test_deployable <- function() {
  structure(list(method_id = "cutoff-test", score_route = "direct_x", score_fn = rowSums),
            class = "singlesample_deployable")
}

test_that("a score change within tolerance can change the result at the cutoff", {
  X <- cbind(signal = 1:4)
  fit <- .cutoff_test_deployable()
  fit$score_fn <- function(X) X[, 1L] - 1 + if (nrow(X) > 1L) 5e-9 else 0
  expect_true(is_singlesample_deployable(fit, X))
  fixed <- fix_specimen_cutoff(fit, cutoff = 2.5e-9)
  expect_false(is_singlesample_deployable(fixed, X))
  expect_error(singlesample_assert_row_equivariant(
    function(model, X, meta) fit$score_fn(X), NULL, X, cutoff = fixed$cutoff
  ), "singleton .*result at the cutoff changed")
  expect_false(is_singlesample_deployable(fix_specimen_cutoff(fit, cutoff = 5e-9), X))
  expect_true(is_singlesample_deployable(fix_specimen_cutoff(fit, cutoff = 0), X))
})

test_that("Youden uses observed scores, handles tied observations and picks the lowest maximizer", {
  fit <- .cutoff_test_deployable()
  X <- cbind(signal = c(5, 4, 3, 2, 1, 1))
  y <- c(1L, 0L, 1L, 0L, 1L, 0L)
  fixed <- fix_specimen_cutoff(fit, X, y)
  expect_identical(fixed$cutoff, 3)
  expect_identical(fixed$cutoff_rule, "youden_lowest")
  expect_null(fit$cutoff)
  expect_identical(fix_specimen_cutoff(fit, X[c(6, 1:5), , drop = FALSE],
                                     y[c(6, 1:5)])$cutoff, 3)
  constant <- cbind(signal = rep(2, 6))
  expect_identical(fix_specimen_cutoff(fit, constant, y)$cutoff, 2)
  supplied <- fix_specimen_cutoff(fit, cutoff = 4)
  expect_identical(supplied$cutoff_rule, "user_supplied")
  expect_identical(supplied$cutoff, 4)
  expect_identical(classify_specimen(supplied, X)$result,
                   c(rep("positive", 2), rep("negative", 4)))
  expect_error(fix_specimen_cutoff(fit), "supply X_train and y_train")
  expect_error(fix_specimen_cutoff(fit, X, rep(0L, nrow(X))), "at least one case")
  expect_error(fix_specimen_cutoff(fit, X, y[-1]), "length.*must match")
  expect_error(fix_specimen_cutoff(fit, cutoff = Inf), "cutoff")
  expect_error(fix_specimen_cutoff(fit, cutoff = c(2, 3)), "cutoff")
  expect_error(classify_specimen(fit, X), "store a finite cutoff")
  expect_error(classify_specimen(supplied, X, run_offset = NA_real_), "run_offset")
  expect_error(classify_specimen(supplied, X, run_offset = c(0, 1)), "run_offset")
})

test_that("paired controls yield the median score change and the stored cutoff stays fixed", {
  fit <- fix_specimen_cutoff(.cutoff_test_deployable(), cutoff = 10)
  baseline <- matrix(c(8, 20, 40, 60, 80), ncol = 1,
                     dimnames = list(letters[1:5], "signal"))
  new <- baseline + c(2, 4, 100, -10, 3)
  new <- new[5:1, , drop = FALSE]
  before <- serialize(fit, NULL)
  offset <- estimate_calibrator_offset(fit, baseline, new)
  expect_identical(offset, 3)
  expect_identical(estimate_calibrator_offset(fit, as.data.frame(new), baseline), -3)
  X <- cbind(signal = c(12, 13))
  expect_identical(classify_specimen(fit, X)$result, rep("positive", 2))
  expect_identical(classify_specimen(fit, X, run_offset = offset),
                   data.frame(score = c(12, 13), adjusted_score = c(9, 10),
                              result = c("negative", "positive"),
                              reason_code = rep(NA_character_, 2)))
  expect_identical(classify_specimen(fit, X[1, ], run_offset = offset)$result,
                   "negative")
  expect_identical(serialize(fit, NULL), before)

  expect_error(estimate_calibrator_offset(fit, baseline[1:2, , drop = FALSE], new),
               "at least three controls")
  expect_error(estimate_calibrator_offset(fit, baseline, new[-1, , drop = FALSE]),
               "identifiers must match")
  rownames(new)[1] <- "unknown"
  expect_error(estimate_calibrator_offset(fit, baseline, new), "identifiers must match")
  rownames(new)[1] <- rownames(new)[2]
  expect_error(estimate_calibrator_offset(fit, baseline, new), "explicit, unique")
  rownames(new) <- NULL
  expect_error(estimate_calibrator_offset(fit, baseline, as.data.frame(new)),
               "explicit, unique")
  expect_error(estimate_calibrator_offset(fit, baseline, new), "explicit, unique")
})
