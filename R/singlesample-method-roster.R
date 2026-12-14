#' Single-sample scoring method roster
#'
#' Returns the 74 built-in scoring methods and their routing metadata.
#' The roster includes the benchmark methods from Statistical Analysis Plan
#' Amendments #4-6 and the stored-standardization lasso added in version 2.6.11.
#' [singlesample_method_bank()] lists exported functions for selected methods
#' and auxiliary protocols.
#'
#' The roster is shipped as package data
#' (`inst/extdata/singlesample_method_manifest.csv`) so the R package and the
#' analysis instrument read one authoritative artifact. Each row carries:
#' \describe{
#'   \item{method_id}{Stable identifier (matches the analysis manifest).}
#'   \item{family}{Human-readable grouping letter (A-O, NC).}
#'   \item{estimand}{`within` or `transfer`; routes the SE/FDR family.}
#'   \item{role}{`baseline`, `discriminator`, `discriminator-conditional`, or
#'     `negative_control`.}
#'   \item{tier}{Execution substrate: `R1` (pure-R) or `R2` (reticulate).}
#'   \item{dep_route}{Dependency / implementation route.}
#'   \item{fit_fn, score_fn}{Package fit / score function names.}
#'   \item{pkg_status}{`present`, `primitive`, `new`, or `new-secondary`.}
#'   \item{row_source}{Instrument assembly path: `per_cohort_rows`,
#'     `stratum_pooled_upstream`, or `transfer_fold_rows`.}
#'   \item{lopbo_mechanism}{`within_cohort`, `transfer_fold`, `deferred`,
#'     `m4_decision` (placeholder resolved at benchmark time), or `na`.}
#' }
#' plus derived `single_sample_gate`, `is_discriminator`, and
#' `is_negative_control` columns.
#'
#' Session-registered routes from [register_singlesample_method()] are appended
#' with `row_source = "user"`. User
#' fit/score names are registry labels, not namespace exports; use
#' [deploy_singlesample()] to fit and [singlesample_score_call()] to score them.
#'
#' @return A data frame with one row per built-in or session-registered method.
#' @seealso [singlesample_method_bank()], [singlesample_score_call()],
#'   [singlesample_assert_row_equivariant()]
#' @export
singlesample_method_roster <- function() {
  m <- .singlesample_builtin_method_roster()
  ids <- ls(.singlesample_method_registry, all.names = TRUE)
  if (!length(ids)) return(m)
  rows <- lapply(ids, function(id) .ss_registered_method(id)$row)
  out <- do.call(rbind, c(list(m), rows))
  rownames(out) <- NULL
  out
}

.singlesample_builtin_method_roster <- function() {
  path <- system.file("extdata", "singlesample_method_manifest.csv",
                      package = "OmicSelector")
  if (!nzchar(path) || !file.exists(path)) {
    stop("singlesample_method_manifest.csv not found in package extdata.",
         call. = FALSE)
  }
  m <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                       na.strings = c("NA", ""))
  req_cols <- c("method_id", "family", "estimand", "role", "tier", "dep_route",
                "fit_fn", "score_fn", "pkg_status", "notes", "row_source",
                "lopbo_mechanism")
  miss <- setdiff(req_cols, names(m))
  if (length(miss) > 0L) {
    stop("singlesample method manifest is missing columns: ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  m <- m[, req_cols, drop = FALSE]
  .singlesample_validate_roster(m)
  m$single_sample_gate <- "required"
  m$is_discriminator <- m$role %in% c("discriminator", "discriminator-conditional")
  m$is_negative_control <- m$role == "negative_control"
  rownames(m) <- NULL
  m
}

#' Built-in method roster identifiers
#'
#' Independent enumeration of the 74 built-in method identifiers. A completeness
#' test compares this list with the shipped manifest.
#'
#' @return Character vector of 74 method identifiers.
#' @keywords internal
.singlesample_frozen_roster_ids <- function() {
  baseline <- "ws-rclr-trimmed"
  within_existing <- c(                                  # 6 existing within disc
    "ws-alr-pivot", "ws-mad-logratio", "ws-dominance",
    "frozen-ruv", "robust-pca-resid", "hemolysis-resid")
  transfer_existing <- c(                                # 17 existing transfer disc
    "kit-stratified-rclr", "kit-fe-adjusted-alr", "kit-orthogonal-ilr",
    "kit-residual-mad", "kit-stable-anchor-rclr", "hemolysis-kit-dual-anchor",
    "rin-weighted-score", "tech-stratified-rclr", "cross-tech-harmonized-rclr",
    "tech-residualized-alr", "biofluid-stratified-rclr", "biofluid-anchor-rclr",
    "biofluid-residualized-alr", "blood-cell-marker-excl-rclr",
    "dann", "cvae", "icp")
  within_new <- c(                                       # 37 new within disc
    "reo-ktsp", "reo-pairratio", "reo-singscore", "reo-ucell",
    "bal-selbal", "ws-balance-ilr", "lrt-bw", "lrt-nbkde", "lrt-copula",
    "lrt-tcopula", "conf-mondrian",
    "ai-scarf", "inv-scatter", "inv-olbp", "tda-ph", "sig-path", "frac-mfdfa",
    "img-gasfcnn", "ot-lot", "ot-slicedlrt", "kme-witness", "ig-fisherrao",
    "dre-ulsif", "gsp-gft", "man-nystrom", "unc-sngp", "ssl-vicreg",
    "coda-deepcoda", "tab-tabicl", "tab-tabdpt", "inv-glcm", "inv-fdaqf",
    "inv-css", "lrt-vinecopula", "proto-net", "lrt-deepmaha", "coda-codacore")
  within_conditional <- "ai-tabpfn"                      # +1 conditional within
  transfer_new <- c(                                     # 6 new transfer disc
    "reo-metaktsp", "dro-group", "dro-vrex", "moe-gated",
    "dg-fishr", "dg-ibirm")
  negative_controls <- c(                                # 5 negative controls
    "nc-mahalanobis", "nc-conformal-anom", "nc-isoforest",
    "nc-ecod-copod", "nc-sinkhorn-single")
  c(baseline, within_existing, transfer_existing, within_new,
    within_conditional, transfer_new, negative_controls, "lasso-std")
}

.singlesample_roster_enums <- list(
  estimand        = c("within", "transfer"),
  role            = c("baseline", "discriminator", "discriminator-conditional",
                      "negative_control"),
  tier            = c("R1", "R2"),
  pkg_status      = c("present", "primitive", "new", "new-secondary"),
  row_source      = c("per_cohort_rows", "stratum_pooled_upstream",
                      "transfer_fold_rows"),
  lopbo_mechanism = c("within_cohort", "transfer_fold", "deferred",
                      "m4_decision", "na")
)

.singlesample_validate_roster <- function(m) {
  if (anyNA(m$method_id) || any(!nzchar(m$method_id))) {
    stop("singlesample roster has missing method_id values.", call. = FALSE)
  }
  if (any(duplicated(m$method_id))) {
    stop("singlesample roster has duplicate method_id values: ",
         paste(unique(m$method_id[duplicated(m$method_id)]), collapse = ", "),
         call. = FALSE)
  }
  for (col in names(.singlesample_roster_enums)) {
    allowed <- .singlesample_roster_enums[[col]]
    bad <- setdiff(unique(m[[col]]), allowed)
    if (length(bad) > 0L) {
      stop(sprintf("singlesample roster column '%s' has disallowed values: %s",
                   col, paste(bad, collapse = ", ")), call. = FALSE)
    }
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Canonical single-sample score adapter
# ---------------------------------------------------------------------------

# Per-method adapter registry for non-canonical (legacy) score signatures.
# New methods follow the canonical convention score_*(model, X, meta = NULL)
# and need no adapter. Legacy/present methods whose signature differs register
# a shim via singlesample_register_score_adapter() in their own per-method gate.
#
# NOTE for downstream method files: register adapters from the package load hook
# (.onLoad in R/zzz.R), not at the top level of a source file, so registration
# does not depend on R's alphabetical source load order relative to this file.
.singlesample_score_adapter_registry <- new.env(parent = emptyenv())

#' Register a non-canonical score adapter for a roster method
#'
#' New roster methods follow the canonical convention
#' `score_*(model, X, meta = NULL)` and need no adapter. Legacy ("present")
#' methods whose score function uses a different argument order register a shim
#' mapping them onto the canonical `function(model, X, meta)` signature.
#'
#' @param method_id Roster method identifier.
#' @param fn A function `function(model, X, meta)` returning one numeric score
#'   per row of `X`.
#' @return Invisibly `TRUE`.
#' @seealso [singlesample_score_call()]
#' @export
singlesample_register_score_adapter <- function(method_id, fn) {
  if (!is.character(method_id) || length(method_id) != 1L || is.na(method_id)) {
    stop("method_id must be a single non-NA string.", call. = FALSE)
  }
  if (!is.function(fn)) stop("fn must be a function.", call. = FALSE)
  assign(method_id, fn, envir = .singlesample_score_adapter_registry)
  invisible(TRUE)
}

#' Score a roster method with the canonical single-sample interface
#'
#' Resolves a roster method to its score function and invokes it through the
#' canonical adapter `function(model, X_rows, meta_rows) -> numeric`. New methods
#' follow `score_*(model, X, meta = NULL)` directly; legacy ("present") methods
#' MUST be dispatched through a shim registered with
#' [singlesample_register_score_adapter()] (their argument order predates the canonical
#' convention, so calling them positionally would mis-bind). Methods whose score
#' function is not yet implemented raise an explicit not-yet-implemented error.
#'
#' @param method_id Roster method identifier.
#' @param model A fitted model object produced by the method's `fit_*` function.
#' @param X Numeric matrix (samples x features), or a data frame coercible to one.
#' @param meta Optional per-sample metadata (data frame with `nrow(X)` rows).
#' @param roster The roster to resolve against; defaults to
#'   [singlesample_method_roster()].
#' @param strict Logical scalar; defaults to \code{FALSE}. If \code{TRUE},
#'   pass strict checking to built-in k-TSP, pair-ratio, trimmed-rCLR or
#'   balance-ILR scoring. Other methods, replaced roster scorers, and registered
#'   custom adapters fail with \code{singlesample_input_error} code
#'   \code{STRICT_UNSUPPORTED}. Required NA or non-finite values raise
#'   \code{NONFINITE_REQUIRED_VALUE} before dispatch in both modes.
#'   See [score_specimen()] for required features.
#'   Session-registered methods declaring `strict_support = TRUE` receive
#'   the strict flag through their registered callback.
#' @return Numeric vector of one score per row of `X`, retaining any
#'   \code{support} attribute returned by the scorer.
#' @seealso [singlesample_method_roster()], [singlesample_assert_row_equivariant()]
#' @export
singlesample_score_call <- function(method_id, model, X, meta = NULL,
                              roster = singlesample_method_roster(),
                              strict = FALSE) {
  .ss_check_strict(strict, "singlesample_score_call")
  entry <- .ss_registered_method(method_id)
  if (!is.null(entry)) {
    row <- roster[roster$method_id == method_id, , drop = FALSE]
    if (nrow(row) != 1L) {
      stop(sprintf("method_id '%s' not found uniquely in roster.", method_id),
           call. = FALSE)
    }
    if (!identical(row$score_fn[[1L]], entry$row$score_fn[[1L]]) ||
        !identical(row$row_source[[1L]], "user")) {
      stop("custom method roster row does not match its registered route.", call. = FALSE)
    }
    return(.ss_registered_score(entry, model, X, meta, strict, method_id))
  }
  strict_fn <- if (strict) .ss_strict_scorer(method_id, "singlesample_score_call")
  row <- roster[roster$method_id == method_id, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop(sprintf("method_id '%s' not found uniquely in roster.", method_id),
         call. = FALSE)
  }
  if (strict && (!identical(row$score_fn[[1L]], strict_fn) ||
      exists(method_id, envir = .singlesample_score_adapter_registry,
             inherits = FALSE))) {
    .ss_input_reject("STRICT_UNSUPPORTED",
                     "strict checking requires the built-in canonical scorer",
                     "singlesample_score_call")
  }
  X <- .singlesample_as_score_matrix(X)
  .ss_guard_finite_required(X, .ss_required_features(model, colnames(X)),
                            "singlesample_score_call")
  if (!is.null(meta)) {
    meta <- as.data.frame(meta, stringsAsFactors = FALSE)
    if (nrow(meta) != nrow(X)) {
      stop("meta must have one row per row of X.", call. = FALSE)
    }
  }
  if (exists(method_id, envir = .singlesample_score_adapter_registry,
             inherits = FALSE)) {
    adapter <- get(method_id, envir = .singlesample_score_adapter_registry,
                   inherits = FALSE)
  } else if (identical(row$pkg_status[[1]], "present")) {
    stop(sprintf(paste0("method '%s' is a present/legacy-signature scorer: ",
                        "register a canonical adapter via ",
                        "singlesample_register_score_adapter('%s', ",
                        "function(model, X, meta) ...) before scoring it ",
                        "through singlesample_score_call()."),
                 method_id, method_id), call. = FALSE)
  } else {
    adapter <- .singlesample_canonical_adapter(method_id, row$score_fn[[1]], strict)
  }
  out <- adapter(model, X, meta)
  .singlesample_validate_score_output(out, nrow(X), method_id)
}

.singlesample_canonical_adapter <- function(method_id, score_fn_name, strict = FALSE) {
  if (is.na(score_fn_name) || !nzchar(score_fn_name)) {
    stop(sprintf("method '%s' has no score function declared.", method_id),
         call. = FALSE)
  }
  fn <- .singlesample_resolve_fn(score_fn_name)
  if (is.null(fn)) {
    stop(sprintf(paste0("method '%s' is not yet implemented: score function ",
                        "'%s' not found in the OmicSelector namespace. ",
                        "Implement fit_*/score_* and, if its signature is not ",
                        "the canonical score(model, X, meta), register an ",
                        "adapter via singlesample_register_score_adapter()."),
                 method_id, score_fn_name), call. = FALSE)
  }
  if (strict) return(function(model, X, meta) fn(model, X, meta, strict = TRUE))
  function(model, X, meta) fn(model, X, meta)
}

# Resolve a score function by name in the OmicSelector namespace ONLY
# (inherits = FALSE). A stray object on the global search path must NOT satisfy
# a not-yet-implemented roster method, so the base/global fallback is removed.
.singlesample_resolve_fn <- function(name) {
  ns <- tryCatch(asNamespace("OmicSelector"), error = function(e) NULL)
  if (!is.null(ns) &&
      exists(name, envir = ns, mode = "function", inherits = FALSE)) {
    return(get(name, envir = ns, mode = "function", inherits = FALSE))
  }
  NULL
}

.singlesample_as_score_matrix <- function(X) {
  if (is.data.frame(X)) X <- as.matrix(X)
  if (!is.matrix(X)) {
    stop("X must be a matrix or data frame of samples x features.", call. = FALSE)
  }
  if (!is.numeric(X)) storage.mode(X) <- "double"
  X
}

# Enforce the documented contract: a plain numeric vector of length n. An
# n-by-1 numeric matrix is normalized to a vector; a non-numeric result
# (character/factor/logical) or any other dimensioned output is rejected by type
# rather than blindly coerced (coercion would silently accept "1.5" or turn a
# non-numeric string into NA).
.singlesample_validate_score_output <- function(out, n, method_id) {
  d <- dim(out)
  if (!is.null(d) && !(length(d) == 2L && d[2] == 1L)) {
    stop(sprintf(paste0("method '%s' score_call must return a plain numeric ",
                        "vector, not an array with dim %s."),
                 method_id, paste(d, collapse = "x")), call. = FALSE)
  }
  if (!is.numeric(out)) {
    stop(sprintf(paste0("method '%s' score_call must return a numeric vector ",
                        "(got %s)."), method_id, class(out)[1]), call. = FALSE)
  }
  support <- attr(out, "support", exact = TRUE)
  out <- as.numeric(out)
  if (!is.null(support)) attr(out, "support") <- support
  if (length(out) != n) {
    stop(sprintf("method '%s' score_call must return %d numeric scores (got %d).",
                 method_id, n, length(out)), call. = FALSE)
  }
  out
}

# ---------------------------------------------------------------------------
# Generic row-equivariance (single-sample deployability) test harness
# ---------------------------------------------------------------------------

#' Assert that a scorer is row-equivariant (single-sample deployable)
#'
#' The decisive inclusion property for the single-sample method bank: at inference a
#' specimen's score must be computable from that specimen alone given a frozen
#' fitted model, with no dependence on which other specimens are scored alongside
#' it. This harness implements the strengthened single-sample-deployability unit
#' test prespecified in SAP Amendment #4 (section 2): for the same specimen, the
#' batch score must equal its standalone score across ALL of
#' \itemize{
#'   \item (a) the singleton \eqn{\{x_i\}} (the decisive single-sample case);
#'   \item (b) differently-composed batches (varied size/composition) and an
#'     adversarial batch (the specimen among extreme, scaled neighbours);
#'   \item (c) row-order permutations and batches with duplicated rows present;
#'   \item (d) no model-state mutation: the model's bytes are identical before
#'     and after scoring (catches BatchNorm running-stat updates / online
#'     recalibration).
#' }
#' Permutation alone cannot detect mean/quantile-centering coupling (column means
#' are permutation-invariant), which is why the singleton, subset, duplicate, and
#' adversarial cases always run.
#'
#' @param score_fun A function `function(model, X, meta)` returning one numeric
#'   score per row of `X`.
#' @param model A fitted model object.
#' @param X Numeric matrix (samples x features), at least 4 rows.
#' @param meta Optional per-sample metadata (data frame with `nrow(X)` rows).
#' @param n_perm Number of random row permutations to test.
#' @param tol Absolute tolerance for score agreement (default 1e-8).
#' @param n_singletons Number of distinct rows to test as singletons (always
#'   includes the first and last row). Pass `nrow(X)` for an exhaustive sweep.
#' @param model_digest Optional `function(model)` returning a comparable snapshot
#'   of the model's mutable state. Defaults to a serialization snapshot; supply a
#'   custom closure for torch / external-pointer models that do not serialize
#'   deterministically.
#' @param seed Random seed for reproducible permutations/subsets.
#' @param extreme_transform Optional function of a numeric matrix that creates
#'   extreme neighbours within the input domain, preserving dimensions and names.
#'   The default \code{NULL} multiplies values by one million. For raw Ct,
#'   shift detected values down by \code{log(1e6) / log(ct_base)} cycles and
#'   leave non-detects unchanged. Only neighbours are transformed; target rows
#'   retain their original measurements.
#' @param cutoff Optional finite numeric cutoff. Each compared row must give
#'   the same result (\code{score >= cutoff}) as in the full batch, even when
#'   the scores agree within \code{tol}. With \code{NULL}, results are not compared.
#' @return Invisibly `TRUE` on success; otherwise an error naming the failing
#'   case.
#' @seealso [singlesample_is_row_equivariant()]
#' @export
singlesample_assert_row_equivariant <- function(score_fun, model, X, meta = NULL,
                                          n_perm = 4L, tol = 1e-8,
                                          n_singletons = 4L,
                                          model_digest = NULL, seed = 1L,
                                          extreme_transform = NULL, cutoff = NULL) {
  if (!is.function(score_fun)) stop("score_fun must be a function.", call. = FALSE)
  if (!is.null(extreme_transform) && !is.function(extreme_transform)) {
    stop("extreme_transform must be NULL or a function.", call. = FALSE)
  }
  if (!is.null(cutoff)) checkmate::assert_number(cutoff, finite = TRUE)
  X <- .singlesample_as_score_matrix(X)
  n <- nrow(X)
  if (n < 4L) {
    stop("X must have at least 4 rows for the equivariance test.", call. = FALSE)
  }
  if (!is.null(meta)) {
    meta <- as.data.frame(meta, stringsAsFactors = FALSE)
    if (nrow(meta) != n) stop("meta must have one row per row of X.", call. = FALSE)
  }
  if (is.null(model_digest)) model_digest <- .singlesample_default_model_digest
  if (!is.function(model_digest)) stop("model_digest must be a function.", call. = FALSE)

  old_seed <- .singlesample_get_seed()
  on.exit(.singlesample_restore_seed(old_seed), add = TRUE)
  set.seed(seed)

  before <- model_digest(model)
  base <- .singlesample_num_scores(score_fun(model, X, meta), n, "full batch")

  # (c) row-order permutations
  for (i in seq_len(n_perm)) {
    .singlesample_assert_batch(score_fun, model, X, meta, base,
                         src = sample.int(n), extreme = logical(n),
                         tol = tol, cutoff = cutoff,
                         where = sprintf("permutation %d", i))
  }

  # (a) singletons (always incl. first and last) - the decisive single-sample case
  n_s <- max(2L, min(as.integer(n_singletons), n))
  singles <- unique(c(1L, n, sample.int(n, n_s)))
  for (i in singles) {
    .singlesample_assert_batch(score_fun, model, X, meta, base,
                         src = i, extreme = FALSE,
                         tol = tol, cutoff = cutoff,
                         where = sprintf("singleton {%d}", i))
  }

  # (b) differently-composed batches (varied size) - also breaks mean/quantile
  #     centering coupling that permutations cannot detect
  sizes <- unique(c(2L, max(1L, n %/% 3L), n - 1L))
  sizes <- sizes[sizes >= 1L & sizes <= n]
  for (sz in sizes) {
    src <- sort(sample.int(n, sz))
    .singlesample_assert_batch(score_fun, model, X, meta, base,
                         src = src, extreme = logical(length(src)),
                         tol = tol, cutoff = cutoff,
                         where = sprintf("subset size %d", sz))
  }

  # (c) duplicated rows present - each occurrence must score identically
  d <- sample.int(n, 1L)
  src_dup <- c(seq_len(n), d, d)
  .singlesample_assert_batch(score_fun, model, X, meta, base,
                       src = src_dup, extreme = logical(length(src_dup)),
                       tol = tol, cutoff = cutoff,
                       where = sprintf("duplicated row {%d}", d))

  # (b) adversarial batch: target specimen among extreme (scaled) neighbours
  t <- sample.int(n, 1L)
  others <- sample.int(n, min(n, 3L))
  src_adv <- c(t, t, t, others)
  extreme_adv <- c(FALSE, TRUE, TRUE, rep(FALSE, length(others)))
  .singlesample_assert_batch(score_fun, model, X, meta, base,
                       src = src_adv, extreme = extreme_adv,
                       tol = tol, cutoff = cutoff,
                       where = sprintf("adversarial batch (target %d)", t),
                       extreme_transform = extreme_transform)

  # (d) no model-state mutation across scoring
  after <- model_digest(model)
  if (!identical(before, after)) {
    stop(paste0("single-sample gate violated: model state changed during ",
                "scoring (e.g. BatchNorm running-stat update or online ",
                "recalibration)."), call. = FALSE)
  }
  invisible(TRUE)
}

#' Test whether a scorer is row-equivariant (non-throwing)
#'
#' Convenience wrapper around [singlesample_assert_row_equivariant()] returning a
#' logical instead of erroring. Used both for affirmative checks and for the
#' negative test that a deliberately batch-coupled scorer (e.g. the batchwise
#' Sinkhorn plan) is *not* row-equivariant.
#'
#' @inheritParams singlesample_assert_row_equivariant
#' @return `TRUE` if row-equivariant, `FALSE` otherwise.
#' @seealso [singlesample_assert_row_equivariant()]
#' @export
singlesample_is_row_equivariant <- function(score_fun, model, X, meta = NULL,
                                      n_perm = 4L, tol = 1e-8,
                                      n_singletons = 4L, model_digest = NULL,
                                      seed = 1L, extreme_transform = NULL, cutoff = NULL) {
  ok <- tryCatch({
    singlesample_assert_row_equivariant(score_fun, model, X, meta, n_perm, tol,
                                  n_singletons, model_digest, seed, extreme_transform, cutoff)
    TRUE
  }, error = function(e) FALSE)
  isTRUE(ok)
}

# Score the batch X[src, ] (extreme positions scaled to stress-test the target)
# and assert every NON-extreme ("anchored") position equals its full-batch reference
# score. Extreme positions are noise neighbours whose own scores are not checked.
.singlesample_assert_batch <- function(score_fun, model, X, meta, base, src, extreme,
                                 tol, where, extreme_transform = NULL, cutoff = NULL) {
  if (length(extreme) == 1L) extreme <- rep(extreme, length(src))
  Xb <- X[src, , drop = FALSE]
  if (any(extreme)) {
    neighbours <- Xb[extreme, , drop = FALSE]
    transformed <- if (is.null(extreme_transform)) neighbours * 1e6 else
      extreme_transform(neighbours)
    if (!is.matrix(transformed) || !is.numeric(transformed) ||
        !identical(dim(transformed), dim(neighbours)) ||
        !identical(dimnames(transformed), dimnames(neighbours))) {
      stop("extreme_transform must preserve numeric matrix dimensions and names.",
           call. = FALSE)
    }
    Xb[extreme, ] <- transformed
  }
  mb <- .singlesample_subset_meta(meta, src)
  sb <- .singlesample_num_scores(score_fun(model, Xb, mb), length(src), where)
  anchored <- !extreme
  observed <- sb[anchored]
  reference <- base[src[anchored]]
  if (!is.null(cutoff) && any((observed >= cutoff) != (reference >= cutoff), na.rm = TRUE)) {
    stop(sprintf("row-equivariance violated at %s: a result at the cutoff changed.",
                 where), call. = FALSE)
  }
  .singlesample_check_close(observed, reference, tol, where)
}

.singlesample_default_model_digest <- function(model) {
  model <- .ss_python_snapshot(model)
  # serialize() is blind to external-pointer (torch/reticulate) state: it writes
  # a placeholder for an externalptr, so two models differing only in their
  # libtorch C++ buffer (e.g. a BatchNorm running-stat update) would produce
  # identical bytes and silently pass clause (d). Refuse loudly instead, so each
  # external-pointer method must supply a real mutable-state model_digest.
  if (.singlesample_contains_externalptr(model)) {
    stop(paste0("default model_digest cannot snapshot external-pointer state ",
                "(torch/reticulate model): pass a custom model_digest closure ",
                "capturing the model's mutable parameters as R objects (e.g. ",
                "the torch state_dict as numeric vectors)."), call. = FALSE)
  }
  tryCatch(serialize(model, connection = NULL),
           error = function(e)
             stop(paste0("default model_digest could not serialize the model (",
                         conditionMessage(e), "); pass a custom model_digest ",
                         "closure capturing the model's mutable state (e.g. ",
                         "torch parameters as R vectors)."), call. = FALSE))
}

# Recursively detect an external pointer anywhere in `model` (the pointee that
# serialize() cannot capture). Lists/pairlists, attributes, and closure/object
# environments are scanned; named system environments (global, base, package,
# namespace) are skipped, and visited environments are tracked to break cycles.
.singlesample_contains_externalptr <- function(x, seen = list(), depth = 0L) {
  if (depth > 64L) return(FALSE)
  tx <- typeof(x)
  if (tx == "externalptr") return(TRUE)
  if (tx == "environment") {
    if (identical(x, emptyenv()) || identical(x, globalenv()) ||
        identical(x, baseenv()) || nzchar(environmentName(x))) {
      return(FALSE)
    }
    for (e in seen) if (identical(e, x)) return(FALSE)
    seen <- c(seen, list(x))
    for (nm in ls(x, all.names = TRUE)) {
      val <- tryCatch(get(nm, envir = x, inherits = FALSE),
                      error = function(e) NULL)
      if (.singlesample_contains_externalptr(val, seen, depth + 1L)) return(TRUE)
    }
    return(FALSE)
  }
  if (tx == "closure") {
    return(.singlesample_contains_externalptr(environment(x), seen, depth + 1L))
  }
  if (is.list(x) || tx == "pairlist") {
    for (el in x) {
      if (.singlesample_contains_externalptr(el, seen, depth + 1L)) return(TRUE)
    }
  }
  at <- attributes(x)
  if (!is.null(at)) {
    for (a in at) {
      if (.singlesample_contains_externalptr(a, seen, depth + 1L)) return(TRUE)
    }
  }
  FALSE
}

.singlesample_num_scores <- function(out, n, where) {
  d <- dim(out)
  if (!is.null(d) && !(length(d) == 2L && d[2] == 1L)) {
    stop(sprintf(paste0("scorer returned an array with dim %s at %s ",
                        "(expected a numeric vector of length %d)."),
                 paste(d, collapse = "x"), where, n), call. = FALSE)
  }
  if (!is.numeric(out)) {
    stop(sprintf("scorer returned a non-numeric result (%s) at %s.",
                 class(out)[1], where), call. = FALSE)
  }
  out <- as.numeric(out)
  if (length(out) != n) {
    stop(sprintf("scorer returned length %d at %s (expected %d).",
                 length(out), where, n), call. = FALSE)
  }
  out
}

.singlesample_check_close <- function(a, b, tol, where) {
  d <- max(abs(a - b))
  if (!is.finite(d) || d > tol) {
    stop(sprintf("row-equivariance violated at %s: max |delta| = %.3g > tol %.3g.",
                 where, d, tol), call. = FALSE)
  }
  invisible(TRUE)
}

.singlesample_subset_meta <- function(meta, idx) {
  if (is.null(meta)) return(NULL)
  meta[idx, , drop = FALSE]
}

.singlesample_get_seed <- function() {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else {
    NULL
  }
}

.singlesample_restore_seed <- function(old) {
  if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", old, envir = globalenv())
  }
  invisible(NULL)
}
