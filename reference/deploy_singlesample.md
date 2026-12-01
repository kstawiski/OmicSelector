# Build a frozen single-sample deployment scorer

Fits one rostered single-sample method and returns a frozen deployment
object that can score one incoming specimen without a scored batch,
co-resident reference cohort, or batch-correction step. This is a
deployability API, not a benchmark-ranking claim: the default
`"ws-balance-ilr"` is a reasonable compositional default, not a
certified winner. It does not assert that any single-sample method
out-discriminates a batch-corrected pipeline; validate the method choice
on your own data.

Tier R2 methods require an importable Python backend; an unavailable
backend raises \`PYTHON_BACKEND_UNAVAILABLE\`. Exported R weights remain
frozen. Live Python models run in evaluation mode without gradients,
using a fixed seed and one query specimen per forward pass against the
frozen training context. State verification includes Python parameters,
buffers and context.

Legacy matrix transforms use a training-selected signed panel (up to 20
features), ranked by absolute standardized mean difference and signed by
training medians. Scalar scorers use the benchmark's training-median
direction. Hemolysis anchor log-ratios use the benchmark pseudocount of
0.5. Metadata routes require kit, biofluid, technology or rin, as
applicable. Missing values and unseen levels raise \`MISSING_METADATA\`
and \`UNSEEN_METADATA_LEVEL\`; invalid numeric metadata raises
\`INVALID_METADATA\`. Hemolysis residual scoring accepts
\`meta\$hemo_score\` or derives the log-ratio from the frozen miR-451a
and miR-23a-3p anchors. Absent anchors with no supplied score raise
\`MISSING_HEMOLYSIS_ANCHORS\`. All legacy deployment adapters require
the complete training feature universe, preserving frozen feature order.

The `lasso-std` method returns the fitted log-odds for outcome 1. It
applies `log2(x + 1)` to finite abundances greater than -1, as in a
direct call to
[`fit_lasso_std`](https://kstawiski.github.io/OmicSelector/reference/fit_lasso_std.md).
Without a preprocessor, only abundances above the detection threshold (0
by default) count as detected. With a log-scale preprocessor, supply raw
log-scale measurements. Finite signals that convert to abundances
greater than -1 count as detected at the default threshold, including
converted zeros and negative abundances. Deployment raises
`EMPTY_FITTED_SUPPORT` if the fitted lasso selects no features.

Python-held estimators are copied for each query against the frozen
training context. Prediction caches in that private copy are discarded
after scoring. The retained fitted estimator is fingerprinted in full.

## Usage

``` r
deploy_singlesample(
  X_train,
  y_train,
  method = "ws-balance-ilr",
  meta_train = NULL,
  annotation = NULL,
  verify = TRUE,
  nondetect_limit = NULL,
  preprocessor = NULL,
  group_train = NULL,
  hp = list()
)
```

## Arguments

- X_train:

  Numeric matrix or data frame of training specimens (samples x
  features). With a preprocessor, supply raw measurements.

- y_train:

  Numeric/integer 0/1 labels aligned to `X_train`.

- method:

  Method identifier from
  [`singlesample_method_roster`](https://kstawiski.github.io/OmicSelector/reference/singlesample_method_roster.md).
  Custom routes can be added with \[register_singlesample_method()\].

- meta_train:

  Optional training metadata, one row per training specimen.

- annotation:

  Optional feature annotation passed only to methods whose fit signature
  includes an `annotation` argument.

- verify:

  Logical; if `TRUE`, run
  [`singlesample_assert_row_equivariant`](https://kstawiski.github.io/OmicSelector/reference/singlesample_assert_row_equivariant.md)
  on the training rows (or a deterministic subset for large inputs) so
  construction fails loudly when the fitted scorer is not single-sample
  deployable.

- nondetect_limit:

  Finite abundance threshold, frozen at deployment. `NULL` uses the
  minimum permitted threshold of -1 with a log-scale preprocessor and 0
  otherwise. An explicit -1 requires a log-scale preprocessor. Values
  must exceed the threshold to count as detected. For an assay mapping
  undetected Ct 40 to abundance 1, use 1. The threshold applies after
  preprocessing, along with the preprocessor's detection mask when
  supplied.

- preprocessor:

  Optional frozen `singlesample_preprocessor` from
  [`fit_singlesample_preprocessor`](https://kstawiski.github.io/OmicSelector/reference/fit_singlesample_preprocessor.md).
  The default `NULL` uses the existing abundance-input path. When
  supplied, training, scoring and behavioural verification all accept
  raw measurements.

- group_train:

  Optional biological-group identifiers, one per training row, without
  missing values. Whole groups stay together in inner resampling.
  \`NULL\` preserves the original row-based fit. Invalid or infeasible
  groups raise \`singlesample_input_error\` with code
  \`INVALID_GROUPS\`.

- hp:

  Optional named hyperparameters passed to canonical fit functions.
  Defaults are unchanged. Legacy adapters reject non-empty lists.

## Value

An S3 object of class `singlesample_deployable` containing the frozen
`model`, `method_id`, resolved `score_fn`, `n_train`, `fit_time`, roster
`meta`, and the `preprocessor` when supplied. The `input_guard` records
the required features, the detection limit and any named active feature
set. Its value is deployability: scoring an incoming specimen from that
specimen plus frozen fit-time parameters only.

## See also

[`score_specimen`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md),
[`is_singlesample_deployable`](https://kstawiski.github.io/OmicSelector/reference/is_singlesample_deployable.md),
[`singlesample_method_roster`](https://kstawiski.github.io/OmicSelector/reference/singlesample_method_roster.md)
