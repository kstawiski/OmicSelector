.frozen_fixture <- function() {
  set.seed(101)
  features <- OmicSelector:::.ws_balance_ilr_canonical_features(ws_default_sbp())[1:30]
  X <- matrix(round(stats::rgamma(40 * 30, shape = 20, rate = 2)), 40,
              dimnames = list(paste0("S", 1:40), features))
  y <- rep(0:1, each = 20)
  X[y == 1, 1:5] <- X[y == 1, 1:5] + 80
  X[y == 0, 6:10] <- X[y == 0, 6:10] + 80
  list(X = X, y = y)
}

.frozen_expect_code <- function(expr, code, rows = integer()) {
  err <- tryCatch(force(expr), error = identity)
  expect_s3_class(err, "singlesample_input_error")
  expect_identical(err$code, code)
  expect_identical(err$rows, rows)
}

test_that("count conversion uses only each row and the ordered frozen universe", {
  X <- rbind(s1 = c(a = 1, b = 3, extra = 100),
             s2 = c(a = 0, b = 0, extra = 200),
             s3 = c(a = 0, b = 2, extra = 300))
  prep <- fit_singlesample_preprocessor(X, features = c("b", "a"))
  expect_s3_class(prep, "singlesample_preprocessor")
  expect_identical(names(prep), c("type", "features", "ct_limit", "ct_base", "scale"))
  expect_identical(prep, fit_singlesample_preprocessor(X * 100,
                                                      features = c("b", "a")))
  state <- serialize(prep, NULL)
  out <- apply_singlesample_preprocessor(prep, X)
  expected <- X[, c("b", "a")]
  expected[1, ] <- c(750000, 250000)
  expected[3, ] <- c(1e6, 0)
  expect_identical(out$abundance, expected)
  expect_identical(out$detected, X[, c("b", "a")] > 0)
  for (i in 1:3) {
    expect_identical(apply_singlesample_preprocessor(prep, X[i, , drop = FALSE]),
                     lapply(out, function(m) m[i, , drop = FALSE]))
  }
  expect_identical(out, apply_singlesample_preprocessor(prep, as.data.frame(X)))
  expect_identical(out, apply_singlesample_preprocessor(prep, X[, 3:1]))
  partial <- apply_singlesample_preprocessor(prep, X[1, c("a", "extra")])
  expect_identical(colnames(partial$abundance), "a")
  expect_identical(as.numeric(partial$abundance), 1e6)
  absent <- apply_singlesample_preprocessor(prep, X[, "extra", drop = FALSE])
  expect_identical(dim(absent$abundance), c(3L, 0L))
  expect_identical(dim(absent$detected), c(3L, 0L))
  raw <- fit_singlesample_preprocessor(X, scale = "none")
  expect_identical(apply_singlesample_preprocessor(raw, X)$abundance, X)
  expect_identical(serialize(prep, NULL), state)
  expect_output(print(prep), "scale: cpm")
  expect_identical(withVisible(print(prep))$visible, FALSE)
})

test_that("Ct conversion handles markers, limits and non-finite measurements", {
  X <- rbind(s1 = c(a = "38", b = "40", c = "Undetermined", d = "Inf"),
             s2 = c(a = "NA", b = "-Inf", c = "NaN", d = "41"),
             s3 = c(a = "39", b = "37", c = NA, d = "36"))
  prep <- fit_singlesample_preprocessor(X, "ct")
  out <- apply_singlesample_preprocessor(prep, X)
  expected <- matrix(c(4, 1, 2, 1, 1, 8, 1, 1, 1, 1, 1, 16), 3,
                     dimnames = dimnames(X))
  expect_identical(out$abundance, expected)
  expect_identical(out$detected, expected > 1)
  for (i in 1:3) {
    expect_identical(apply_singlesample_preprocessor(prep, X[i, , drop = FALSE]),
                     lapply(out, function(m) m[i, , drop = FALSE]))
  }
  factors <- as.data.frame(X, stringsAsFactors = TRUE)
  expect_identical(apply_singlesample_preprocessor(prep, factors), out)
  changed <- fit_singlesample_preprocessor(X, "ct", ct_limit = 39, ct_base = 10,
                                           scale = "none")
  expect_identical(as.numeric(apply_singlesample_preprocessor(changed, X)$abundance[1, ]),
                   c(10, 1, 1, 1))
  expect_output(print(prep), "Ct limit: 40; base: 2")
})

test_that("invalid raw measurements and frozen parameters have coded errors", {
  X <- rbind(c(a = 1, b = 2), c(a = 3, b = 4))
  prep <- fit_singlesample_preprocessor(X)
  for (value in c(NA_real_, NaN, Inf, -Inf)) {
    bad <- X
    bad[2, 1] <- value
    .frozen_expect_code(apply_singlesample_preprocessor(prep, bad),
                        "NONFINITE_REQUIRED_VALUE", 2L)
  }
  bad <- X
  bad[2, 1] <- -1
  .frozen_expect_code(fit_singlesample_preprocessor(bad), "INVALID_COUNT_VALUE", 2L)
  .frozen_expect_code(apply_singlesample_preprocessor(prep, X * .Machine$double.xmax),
                      "NONFINITE_REQUIRED_VALUE", 1:2)
  bad <- X
  bad[2, ] <- .Machine$double.xmax
  .frozen_expect_code(apply_singlesample_preprocessor(prep, bad), "NONFINITE_ABUNDANCE", 2L)
  ct <- fit_singlesample_preprocessor(X, "ct")
  bad[2, 1] <- -10000
  .frozen_expect_code(apply_singlesample_preprocessor(ct, bad), "NONFINITE_ABUNDANCE", 2L)
  for (value in list(NA_real_, Inf, 0, -1, "40", c(30, 40))) {
    .frozen_expect_code(fit_singlesample_preprocessor(X, ct_limit = value),
                        "INVALID_PREPROCESSOR")
  }
  for (value in list(NA_real_, Inf, 0, 1, "2", c(2, 3))) {
    .frozen_expect_code(fit_singlesample_preprocessor(X, ct_base = value),
                        "INVALID_PREPROCESSOR")
  }
  for (features in list(NULL, c("a", "a"), c("a", ""), NA_character_, "missing")) {
    .frozen_expect_code(fit_singlesample_preprocessor(X, features = features),
                        "INVALID_FEATURE_NAMES")
  }
  .frozen_expect_code(apply_singlesample_preprocessor(list(), X), "INVALID_PREPROCESSOR")
  .frozen_expect_code(apply_singlesample_preprocessor(prep, unname(X)), "INVALID_FEATURE_NAMES")
  .frozen_expect_code(apply_singlesample_preprocessor(prep, X[, FALSE, drop = FALSE]), "EMPTY_INPUT")
  .frozen_expect_code(apply_singlesample_preprocessor(prep, X[FALSE, , drop = FALSE]), "EMPTY_INPUT")
  .frozen_expect_code(apply_singlesample_preprocessor(prep, matrix("bad", 1, 1)), "INVALID_INPUT")
})

for (.frozen_type in c("counts", "ct")) {
  for (.frozen_method in c("reo-ktsp", "reo-pairratio", "ws-rclr-trimmed")) {
    local({
      type <- .frozen_type
      method <- .frozen_method
      test_that(paste(type, method, "is raw-row equivariant and matches manual conversion"), {
        if (method == "reo-pairratio") skip_if_not_installed("glmnet")
        dat <- .frozen_fixture()
        raw <- if (type == "counts") dat$X else 40 - log2(dat$X)
        prep <- fit_singlesample_preprocessor(raw, type)
        dep <- deploy_singlesample(raw, dat$y, method, preprocessor = prep)
        expect_true(dep$verified)
        expect_identical(dep$preprocessor, prep)
        manual <- if (type == "counts") (raw / rowSums(raw)) * 1e6 else 2^(40 - raw)
        plain <- deploy_singlesample(manual, dat$y, method)
        explicit_null <- deploy_singlesample(manual, dat$y, method, preprocessor = NULL)
        expect_identical(score_specimen(dep, raw), score_specimen(plain, manual))
        expect_identical(score_specimen(explicit_null, manual), score_specimen(plain, manual))
        expect_identical(score_specimen(plain, manual), plain$score_fn(plain$model, manual))
        state <- serialize(dep, NULL)
        rng <- .Random.seed
        extreme <- if (type == "ct") function(X) X - log2(1e6) else NULL
        # Optimized BLAS libraries (for example OpenBLAS) may evaluate a matrix product for one row and for many
        # rows with different kernels, so batch and singleton scores can differ by rounding (about 1e-15).
        # Compare within 1e-12, far below the 1e-10 audit tolerance; reference BLAS gives exact equality.
        for (strict in c(FALSE, TRUE)) {
          score_fun <- function(model, X, meta = NULL) score_specimen(model, X, meta, strict = strict)
          expect_invisible(singlesample_assert_row_equivariant(
            score_fun, dep, raw, tol = 1e-12, n_singletons = nrow(raw),
            extreme_transform = extreme))
          batch <- score_specimen(dep, raw, strict = strict)
          singles <- vapply(seq_len(nrow(raw)), function(i)
            as.numeric(score_specimen(dep, raw[i, ], strict = strict)), numeric(1))
          expect_equal(as.numeric(batch), singles, tolerance = 1e-12)
          expect_identical(batch, score_specimen(dep, as.data.frame(raw), strict = strict))
          expect_identical(batch, score_specimen(dep, raw[, ncol(raw):1], strict = strict))
          expect_identical(batch, score_specimen(dep, cbind(raw, unknown = 1e9), strict = strict))
          absent <- matrix(100, 2, 1, dimnames = list(NULL, "unknown"))
          .frozen_expect_code(score_specimen(dep, absent, strict = strict), "ALL_REQUIRED_ABSENT")
          bad <- raw[1:3, , drop = FALSE]
          bad[2, ] <- if (type == "counts") 0 else NA_real_
          .frozen_expect_code(score_specimen(dep, bad, strict = strict), "ALL_NONDETECT", 2L)
        }
        expect_true(is_singlesample_deployable(dep, raw))
        expect_identical(serialize(dep, NULL), state)
        expect_identical(.Random.seed, rng)
      })
    })
  }
}

test_that("raw Ct NA values convert and detection masks combine by logical AND", {
  dat <- .frozen_fixture()
  ct <- 40 - log2(dat$X)
  prep <- fit_singlesample_preprocessor(ct, "ct")
  dep <- deploy_singlesample(ct, dat$y, "reo-ktsp", preprocessor = prep)
  x <- ct[1:3, , drop = FALSE]
  required <- dep$input_guard$required_features
  x[2, required[1]] <- NA
  for (strict in c(FALSE, TRUE)) {
    expect_true(all(is.finite(score_specimen(dep, x, strict = strict))))
    manual <- apply_singlesample_preprocessor(prep, x)
    plain <- dep
    plain$preprocessor <- NULL
    expect_identical(score_specimen(dep, x, strict = strict),
      score_specimen(plain, manual$abundance, detected = manual$detected, strict = strict))
    bad <- x
    bad[2, required] <- NA
    mask <- matrix(TRUE, nrow(bad), ncol(bad), dimnames = dimnames(bad))
    .frozen_expect_code(score_specimen(dep, bad, detected = mask, strict = strict), "ALL_NONDETECT", 2L)
    mask[3, required] <- FALSE
    .frozen_expect_code(score_specimen(dep, x, detected = mask, strict = strict), "ALL_NONDETECT", 3L)
    .frozen_expect_code(score_specimen(dep, x[3, ], detected = mask[3, ], strict = strict),
                        "ALL_NONDETECT", 1L)
  }
  chars <- as.data.frame(x)
  chars[[required[1]]][2] <- "Undetermined"
  expect_identical(score_specimen(dep, chars), score_specimen(dep, x))
  for (value in list(40, Inf, NaN, "Undetermined")) {
    bad <- x
    bad[2, ] <- value
    .frozen_expect_code(score_specimen(dep, bad), "ALL_NONDETECT", 2L)
  }
  bad_train <- ct
  bad_train[2, ] <- NA
  .frozen_expect_code(deploy_singlesample(bad_train, dat$y, "reo-ktsp", preprocessor = prep),
                      "ALL_NONDETECT", 2L)
  ct_train <- ct
  ct_train[2, 1] <- NA
  expect_true(deploy_singlesample(ct_train, dat$y, "reo-ktsp", preprocessor = prep)$verified)
  ct_train <- as.data.frame(ct_train)
  ct_train[2, 1] <- "Undetermined"
  expect_true(deploy_singlesample(ct_train, dat$y, "reo-ktsp", preprocessor = prep)$verified)
  with_extra <- cbind(x, unknown = 100)
  mask <- matrix(TRUE, nrow(with_extra), ncol(with_extra), dimnames = dimnames(with_extra))
  expect_identical(score_specimen(dep, with_extra, detected = mask), score_specimen(dep, x))
  .frozen_expect_code(score_specimen(dep, with_extra, detected = mask[, ncol(mask):1]),
                      "INVALID_DETECTION_MASK")
  mask[1, 1] <- NA
  .frozen_expect_code(score_specimen(dep, with_extra, detected = mask), "INVALID_DETECTION_MASK")
})

test_that("required non-finite abundance is rejected on every deployment route", {
  dat <- .frozen_fixture()
  methods <- c("reo-ktsp", "ws-rclr-trimmed", "ws-balance-ilr")
  if (requireNamespace("glmnet", quietly = TRUE)) methods <- c(methods, "reo-pairratio")
  for (method in methods) {
    dep <- deploy_singlesample(dat$X, dat$y, method, verify = FALSE)
    for (value in c(NA_real_, NaN, Inf, -Inf)) {
      bad <- dat$X[1:3, , drop = FALSE]
      bad[c(1, 3), dep$input_guard$required_features[1]] <- value
      for (strict in c(FALSE, TRUE)) {
        .frozen_expect_code(score_specimen(dep, bad, strict = strict), "NONFINITE_REQUIRED_VALUE", c(1L, 3L))
        .frozen_expect_code(dep$score_fn(dep$model, bad, strict = strict), "NONFINITE_REQUIRED_VALUE", c(1L, 3L))
        .frozen_expect_code(singlesample_score_call(method, dep$model, bad, strict = strict),
                            "NONFINITE_REQUIRED_VALUE", c(1L, 3L))
      }
    }
  }
  dep <- deploy_singlesample(dat$X, dat$y, "reo-ktsp", verify = FALSE)
  for (route in c("score_call", "direct_model", "direct_x")) {
    dep$score_route <- route
    dep$score_fn <- function(...) stop("scorer must not be called")
    bad <- dat$X[1:3, , drop = FALSE]
    bad[2, dep$input_guard$required_features[1]] <- NA_real_
    .frozen_expect_code(score_specimen(dep, bad), "NONFINITE_REQUIRED_VALUE", 2L)
  }
  model <- structure(list(panel = "a", weights = 1, feature_universe = c("a", "b")),
                     class = "ws_rclr_panel_model")
  bad <- rbind(c(a = 2, b = Inf), c(a = 1, b = 3))
  .frozen_expect_code(score_ws_rclr_panel(model, bad, strict = TRUE), "NONFINITE_REQUIRED_VALUE", 1L)
})

test_that("domain-specific extreme probes still detect batch coupling", {
  X <- matrix(seq(25, 35, length.out = 24), 6, dimnames = list(NULL, letters[1:4]))
  extreme <- function(X) X - log2(1e6)
  coupled <- function(model, X, meta = NULL) rowSums(X) - mean(X)
  expect_error(singlesample_assert_row_equivariant(coupled, NULL, X,
               extreme_transform = extreme), "row-equivariance violated")
  local_score <- function(model, X, meta = NULL) rowSums(X)
  expect_error(singlesample_assert_row_equivariant(local_score, NULL, X,
               extreme_transform = function(X) X[, 1, drop = FALSE]), "preserve numeric matrix")
  expect_error(singlesample_assert_row_equivariant(local_score, NULL, X,
               extreme_transform = 1), "NULL or a function")
})

test_that("log-scale preprocessing freezes the fill value and preserves detection", {
  X <- rbind(s1 = c(a = -1, b = NA, extra = -100),
             s2 = c(a = NaN, b = 0, extra = -200),
             s3 = c(a = NA, b = -Inf, extra = Inf))
  prep <- fit_singlesample_preprocessor(X, "log", features = c("b", "a"))
  expect_identical(prep$log_base, 2)
  expect_identical(prep$fill_value, -2)
  prep <- unserialize(serialize(prep, NULL))
  filled <- rbind(s1 = c(b = -2, a = -1), s2 = c(b = 0, a = -2),
                  s3 = c(b = -2, a = -2))
  expected <- list(abundance = 2^filled - 1,
                   detected = is.finite(X[, c("b", "a")]))
  expect_identical(apply_singlesample_preprocessor(prep, X), expected)
  expect_identical(apply_singlesample_preprocessor(prep, as.data.frame(X)), expected)
  expect_identical(apply_singlesample_preprocessor(prep, X[, 3:1]), expected)
  for (i in seq_len(nrow(X))) {
    expect_identical(apply_singlesample_preprocessor(prep, X[i, , drop = FALSE]),
                     lapply(expected, function(m) m[i, , drop = FALSE]))
  }
  partial <- apply_singlesample_preprocessor(prep, c(extra = -500, a = -3))
  expect_identical(colnames(partial$abundance), "a")
  expect_identical(as.numeric(partial$abundance), -0.875)
  expect_true(partial$detected[1, 1])
  blank <- apply_singlesample_preprocessor(prep, c(a = NA, b = NA))
  expect_identical(as.numeric(blank$abundance), rep(-0.75, 2))
  expect_false(any(blank$detected))
  other <- fit_singlesample_preprocessor(X, "log", features = c("b", "a"),
                                         log_base = 10, fill_offset = 0)
  expect_identical(other$fill_value, -1)
  expect_identical(as.numeric(apply_singlesample_preprocessor(other, X[1, ])$abundance),
                   rep(10^-1 - 1, 2))
  expect_output(print(prep), "log base: 2; fill value: -2")
})

test_that("log-scale preprocessing rejects invalid input with coded errors", {
  X <- rbind(c(a = 1, b = 2), c(a = 3, b = 4))
  prep <- fit_singlesample_preprocessor(X, "log")
  for (base in list(NA_real_, Inf, 1, -2, "2", c(2, 10))) {
    .frozen_expect_code(fit_singlesample_preprocessor(X, "log", log_base = base),
                        "INVALID_PREPROCESSOR")
  }
  for (offset in list(NA_real_, Inf, -1, "1", c(0, 1))) {
    .frozen_expect_code(fit_singlesample_preprocessor(X, "log", fill_offset = offset),
                        "INVALID_PREPROCESSOR")
  }
  .frozen_expect_code(fit_singlesample_preprocessor(cbind(X, none = NA_real_), "log",
                                                    features = "none"),
                      "ALL_NONDETECT", 1:2)
  .frozen_expect_code(fit_singlesample_preprocessor(X, "log", features = "unknown"),
                      "INVALID_FEATURE_NAMES")
  .frozen_expect_code(apply_singlesample_preprocessor(prep, c(a = "1", b = "ND")),
                      "INVALID_INPUT")
  .frozen_expect_code(apply_singlesample_preprocessor(prep, unname(X)),
                      "INVALID_FEATURE_NAMES")
  .frozen_expect_code(apply_singlesample_preprocessor(prep, replace(X, 2L, 1024)),
                      "NONFINITE_ABUNDANCE", 2L)
  prep$fill_value <- NA_real_
  .frozen_expect_code(apply_singlesample_preprocessor(prep, X), "INVALID_PREPROCESSOR")
})

test_that("log conversion rejects an unusable fill and names underflow rows", {
  X <- rbind(c(a = -53, b = 1), c(a = -51, b = NA), c(a = 1, b = 2))
  .frozen_expect_code(fit_singlesample_preprocessor(X, "log"), "LOG_UNDERFLOW", 1:2)
  .frozen_expect_code(fit_singlesample_preprocessor(X[-2, ], "log"),
                      "LOG_UNDERFLOW", 1L)
  .frozen_expect_code(fit_singlesample_preprocessor(X + 37, "log", log_base = 10),
                      "LOG_UNDERFLOW", 1:2)
  .frozen_expect_code(fit_singlesample_preprocessor(replace(X, 1L, -1e308), "log",
                                                    fill_offset = 1e308),
                      "LOG_UNDERFLOW", 1:2)

  prep <- fit_singlesample_preprocessor(X, "log", fill_offset = 0)
  expect_true(all(apply_singlesample_preprocessor(prep, X)$abundance > -1))
  X[1, "a"] <- -54
  X[3, "b"] <- -100
  .frozen_expect_code(apply_singlesample_preprocessor(prep, X),
                      "LOG_UNDERFLOW", c(1L, 3L))

  # Objects fitted under older code could store this fill.
  prep$fill_value <- -54
  X[1, "a"] <- X[3, "b"] <- 1
  .frozen_expect_code(apply_singlesample_preprocessor(prep, X), "LOG_UNDERFLOW", 2L)
  expect_true(all(apply_singlesample_preprocessor(prep, X[-2, ])$abundance > -1))
})

test_that("positive infinity in log input raises saturation before filling", {
  X <- rbind(c(a = 2, b = -Inf), c(a = NaN, b = 3), c(a = 4, b = NA))
  prep <- fit_singlesample_preprocessor(X, "log")
  X[c(1, 3), "a"] <- Inf
  .frozen_expect_code(fit_singlesample_preprocessor(X, "log"), "LOG_SATURATION", c(1L, 3L))
  .frozen_expect_code(apply_singlesample_preprocessor(prep, X), "LOG_SATURATION", c(1L, 3L))
  .frozen_expect_code(fit_singlesample_preprocessor(X[1, , drop = FALSE], "log"),
                      "LOG_SATURATION", 1L)
})

test_that("preprocessing rejects populated logical data-frame columns before coercion", {
  X <- data.frame(a = c(1, 2), b = c(3, 4))
  mixed <- transform(X, b = c(TRUE, NA))
  for (type in c("counts", "ct", "log")) {
    prep <- fit_singlesample_preprocessor(X, type)
    .frozen_expect_code(apply_singlesample_preprocessor(prep, mixed), "INVALID_INPUT")
    .frozen_expect_code(fit_singlesample_preprocessor(mixed, type), "INVALID_INPUT")
  }
  prep <- fit_singlesample_preprocessor(X, "log")
  .frozen_expect_code(
    apply_singlesample_preprocessor(prep, as.matrix(data.frame(a = TRUE, b = FALSE))),
    "INVALID_INPUT"
  )
  blank <- apply_singlesample_preprocessor(prep, transform(X, b = NA))
  expect_identical(unname(blank$detected[, "b"]), rep(FALSE, 2))
  expect_identical(unname(blank$abundance[, "b"]), rep(2^prep$fill_value - 1, 2))
})

test_that("direct lasso fitting and abundance deployment have distinct detection rules", {
  skip_if_not_installed("glmnet")
  dat <- .frozen_fixture()
  X <- dat$X / max(dat$X) - 1
  expect_true(all(X > -1 & X <= 0))
  expect_s3_class(fit_lasso_std(X, dat$y), "lasso_std_model")
  .frozen_expect_code(deploy_singlesample(X, dat$y, "lasso-std"),
                      "ALL_NONDETECT", seq_len(nrow(X)))
  .frozen_expect_code(deploy_singlesample(X, dat$y, "lasso-std", nondetect_limit = -1),
                      "INVALID_NONDETECT_LIMIT")
  count_prep <- fit_singlesample_preprocessor(dat$X, "counts")
  .frozen_expect_code(deploy_singlesample(dat$X, dat$y, "lasso-std", nondetect_limit = -1,
                                          preprocessor = count_prep),
                      "INVALID_NONDETECT_LIMIT")
})

test_that("deployment NULL selects the same threshold as omission", {
  skip_if_not_installed("glmnet")
  dat <- .frozen_fixture()
  explicit_default <- formals(deploy_singlesample)$nondetect_limit
  expect_null(explicit_default)
  counts <- deploy_singlesample(dat$X, dat$y, "lasso-std",
                               nondetect_limit = explicit_default, verify = FALSE)
  expect_identical(counts$input_guard$nondetect_limit, 0)

  raw <- log2(dat$X / max(dat$X)) - 1
  raw[1L, 1L] <- 0
  prep <- fit_singlesample_preprocessor(raw, "log")
  omitted <- deploy_singlesample(raw, dat$y, "lasso-std", preprocessor = prep, verify = FALSE)
  expect_identical(omitted$input_guard$nondetect_limit, -1)
  for (limit in list(explicit_default, -1)) {
    fit <- deploy_singlesample(raw, dat$y, "lasso-std", preprocessor = prep,
                              nondetect_limit = limit, verify = FALSE)
    expect_identical(fit$input_guard, omitted$input_guard)
    expect_identical(score_specimen(fit, raw), score_specimen(omitted, raw))
  }
  .frozen_expect_code(deploy_singlesample(raw, dat$y, "lasso-std", preprocessor = prep,
                                          nondetect_limit = 0),
                      "ALL_NONDETECT", seq_len(nrow(raw)))
})

test_that("a frozen log-scale lasso scores raw rows independently of their batch", {
  skip_if_not_installed("glmnet")
  dat <- .frozen_fixture()
  # Every detection is below log2(1), so the detection mask must carry through
  # training and scoring even when every converted abundance is negative.
  raw <- log2(dat$X) - 8
  raw[cbind(1:10, 11:20)] <- NA_real_
  prep <- fit_singlesample_preprocessor(raw, "log")
  fit <- deploy_singlesample(raw, dat$y, "lasso-std", preprocessor = prep)
  fit <- fix_specimen_cutoff(fit, raw, dat$y)
  fit <- unserialize(serialize(fit, NULL))
  expect_identical(fit$preprocessor, prep)
  expect_true(is_singlesample_deployable(fit, raw))
  batch <- score_specimen(fit, raw)
  singles <- vapply(seq_len(nrow(raw)), function(i) score_specimen(fit, raw[i, ]),
                    numeric(1))
  expect_identical(batch, singles)
  expect_identical(score_specimen(fit, raw[10:1, ]), batch[10:1])
  expect_identical(batch, score_lasso_std(fit$model,
                   apply_singlesample_preprocessor(prep, raw)$abundance))
  blank <- setNames(rep(NA, ncol(raw)), colnames(raw))
  expect_identical(classify_specimen(fit, blank)$reason_code, "ALL_NONDETECT")
  low <- raw[1, ]
  low[1L] <- -54
  .frozen_expect_code(score_specimen(fit, low), "LOG_UNDERFLOW", 1L)
  low[] <- -54
  .frozen_expect_code(classify_specimen(fit, low), "LOG_UNDERFLOW", 1L)
  saturated <- raw[1, ]
  saturated[1L] <- Inf
  .frozen_expect_code(classify_specimen(fit, saturated), "LOG_SATURATION", 1L)
  no_active <- raw[1, ]
  no_active[fit$input_guard$active_features] <- NA_real_
  expect_identical(classify_specimen(fit, no_active)$reason_code,
                   "NO_ACTIVE_FEATURE_DETECTED")
})
