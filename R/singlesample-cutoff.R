#' Fix the classification cutoff for a deployed scorer
#'
#' @description
#' Stores a cutoff on the scale returned by [score_specimen()]. By default, it
#' scores the supplied training specimens and maximizes the Youden index
#' (sensitivity plus specificity minus one) over the observed scores. When
#' several cutoffs maximize the index, it uses the lowest score.
#'
#' @param deployable A deployment object from [deploy_singlesample()].
#' @param X_train Training measurements in the format accepted by
#'   [score_specimen()].
#' @param y_train Numeric or integer 0/1 outcomes, with 1 for the positive
#'   class. Supply both classes in the same row order as `X_train`.
#' @param cutoff Optional finite numeric cutoff supplied by the user. Training
#'   measurements and outcomes are only used when `cutoff` is `NULL`.
#' @param meta_train,detected_train Optional metadata and detection mask for
#'   training specimens, passed to [score_specimen()].
#' @param strict Passed to [score_specimen()].
#' @return A deployment object with numeric `cutoff` and `cutoff_rule`
#'   equal to `"youden_lowest"` or `"user_supplied"`. Save or use this
#'   returned object to classify new specimens.
#' @seealso [classify_specimen()], [estimate_calibrator_offset()]
#' @md
#' @export
fix_specimen_cutoff <- function(deployable, X_train = NULL, y_train = NULL,
                                cutoff = NULL, meta_train = NULL,
                                detected_train = NULL, strict = FALSE) {
  .singlesample_deploy_assert_object(deployable)
  if (is.null(cutoff)) {
    if (is.null(X_train) || is.null(y_train)) {
      stop("fix_specimen_cutoff: supply X_train and y_train to estimate the cutoff.",
           call. = FALSE)
    }
    scores <- score_specimen(deployable, X_train, meta_train, detected_train, strict)
    y <- .reo_check_labels(y_train, length(scores), "fix_specimen_cutoff")
    cutoff <- .specimen_youden_cutoff(scores, y)
    rule <- "youden_lowest"
  } else {
    checkmate::assert_number(cutoff, finite = TRUE)
    rule <- "user_supplied"
  }
  deployable$cutoff <- as.numeric(cutoff)
  deployable$cutoff_rule <- rule
  deployable
}

.specimen_youden_cutoff <- function(scores, y) {
  order_desc <- order(scores, decreasing = TRUE)
  desc_scores <- scores[order_desc]
  positive <- cumsum(y[order_desc] == 1L)
  negative <- seq_along(y) - positive
  ends <- which(!duplicated(desc_scores, fromLast = TRUE))
  # Compare the numerators over the common denominator n_pos * n_neg.
  # This preserves exact ties between different sensitivities and specificities.
  youden <- positive[ends] * as.double(sum(y == 0L)) -
    negative[ends] * as.double(sum(y == 1L))
  desc_scores[ends[max(which(youden == max(youden)))]]
}

#' Classify specimens at the stored cutoff
#'
#' @inheritParams score_specimen
#' @param run_offset One finite number on the score scale, usually from
#'   [estimate_calibrator_offset()]. Subtracted from each score before
#'   classification. The default is zero.
#' @return A data frame in input order with `score` from [score_specimen()],
#'   `adjusted_score` after subtraction, and character `result` equal to
#'   `"positive"` when the adjusted score is at least the cutoff and
#'   `"negative"` otherwise. The character column `reason_code` is `NA` for
#'   scored specimens. For a single specimen declined with `ALL_NONDETECT`
#'   or `NO_ACTIVE_FEATURE_DETECTED`, the score, adjusted score and result are
#'   `NA` and `reason_code` gives the code. Other input errors and the
#'   rejection of a batch containing a declined row follow [score_specimen()].
#' @seealso [fix_specimen_cutoff()], [estimate_calibrator_offset()]
#' @md
#' @export
classify_specimen <- function(deployable, x_new, meta = NULL, detected = NULL,
                              strict = FALSE, run_offset = 0) {
  .singlesample_deploy_assert_object(deployable)
  cutoff <- deployable[["cutoff"]]
  if (!checkmate::test_number(cutoff, finite = TRUE)) {
    stop("classify_specimen: use fix_specimen_cutoff() to store a finite cutoff.",
         call. = FALSE)
  }
  checkmate::assert_number(run_offset, finite = TRUE)
  scored <- tryCatch(
    score_specimen(deployable, x_new, meta, detected, strict),
    singlesample_input_error = function(e) {
      single <- is.null(dim(x_new)) || nrow(x_new) == 1L
      if (single && isTRUE(e$code %in% c("ALL_NONDETECT", "NO_ACTIVE_FEATURE_DETECTED"))) {
        return(e)
      }
      stop(e)
    }
  )
  if (inherits(scored, "singlesample_input_error")) {
    return(data.frame(score = NA_real_, adjusted_score = NA_real_,
                      result = NA_character_, reason_code = scored$code))
  }
  score <- as.numeric(scored)
  adjusted_score <- score - run_offset
  if (any(!is.finite(adjusted_score))) {
    stop("classify_specimen: subtracting run_offset produced a non-finite score.",
         call. = FALSE)
  }
  data.frame(score = score, adjusted_score = adjusted_score,
             result = ifelse(adjusted_score >= cutoff, "positive", "negative"),
             reason_code = NA_character_)
}

#' Estimate a score offset from paired controls
#'
#' Score the same controls in a baseline run and a new run. Match the rows by
#' control identifier and take the median of the paired score changes (new
#' minus baseline). Pass the offset to [classify_specimen()] to shift new-run
#' scores onto the baseline score scale before applying the stored cutoff.
#'
#' @param deployable A deployment object from [deploy_singlesample()].
#' @param baseline,new Control measurements with at least three rows per run.
#'   Use matrices or data frames in the format accepted by [score_specimen()].
#'   Supply unique, non-missing and non-empty control identifiers as explicit
#'   row names. Both runs must have the same identifiers. Row order may differ.
#' @param meta_baseline,meta_new Optional metadata aligned to each run's rows.
#' @param detected_baseline,detected_new Optional detection masks aligned to
#'   each run's measurements.
#' @param strict Passed to [score_specimen()].
#' @return One numeric offset on the score scale.
#' @seealso [fix_specimen_cutoff()], [classify_specimen()]
#' @md
#' @export
estimate_calibrator_offset <- function(deployable, baseline, new,
                                       meta_baseline = NULL, meta_new = NULL,
                                       detected_baseline = NULL, detected_new = NULL,
                                       strict = FALSE) {
  .singlesample_deploy_assert_object(deployable)
  baseline_ids <- .calibrator_ids(baseline, "baseline")
  new_ids <- .calibrator_ids(new, "new")
  if (!setequal(baseline_ids, new_ids)) {
    stop("estimate_calibrator_offset: baseline and new control identifiers must match.",
         call. = FALSE)
  }
  baseline_score <- score_specimen(deployable, baseline, meta_baseline,
                                    detected_baseline, strict)
  new_score <- score_specimen(deployable, new, meta_new, detected_new, strict)
  change <- new_score[match(baseline_ids, new_ids)] - baseline_score
  if (any(!is.finite(change))) {
    stop("estimate_calibrator_offset: paired score changes must be finite.",
         call. = FALSE)
  }
  stats::median(change)
}

.calibrator_ids <- function(x, arg) {
  if (!is.matrix(x) && !is.data.frame(x)) {
    stop("estimate_calibrator_offset: ", arg, " must be a matrix or data frame.",
         call. = FALSE)
  }
  if (nrow(x) < 3L) {
    stop("estimate_calibrator_offset: at least three controls are required in each run.",
         call. = FALSE)
  }
  ids <- rownames(x)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids) ||
      (is.data.frame(x) && .row_names_info(x, type = 1L) < 0L)) {
    stop("estimate_calibrator_offset: ", arg,
         " requires explicit, unique, non-missing and non-empty control identifiers.",
         call. = FALSE)
  }
  ids
}
