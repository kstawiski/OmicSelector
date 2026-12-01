# Fix the classification cutoff for a deployed scorer

Stores a cutoff on the scale returned by
[`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md).
By default, it scores the supplied training specimens and maximizes the
Youden index (sensitivity plus specificity minus one) over the observed
scores. When several cutoffs maximize the index, it uses the lowest
score.

## Usage

``` r
fix_specimen_cutoff(
  deployable,
  X_train = NULL,
  y_train = NULL,
  cutoff = NULL,
  meta_train = NULL,
  detected_train = NULL,
  strict = FALSE
)
```

## Arguments

- deployable:

  A deployment object from
  [`deploy_singlesample()`](https://kstawiski.github.io/OmicSelector/reference/deploy_singlesample.md).

- X_train:

  Training measurements in the format accepted by
  [`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md).

- y_train:

  Numeric or integer 0/1 outcomes, with 1 for the positive class. Supply
  both classes in the same row order as `X_train`.

- cutoff:

  Optional finite numeric cutoff supplied by the user. Training
  measurements and outcomes are only used when `cutoff` is `NULL`.

- meta_train, detected_train:

  Optional metadata and detection mask for training specimens, passed to
  [`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md).

- strict:

  Passed to
  [`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md).

## Value

A deployment object with numeric `cutoff` and `cutoff_rule` equal to
`"youden_lowest"` or `"user_supplied"`. Save or use this returned object
to classify new specimens.

## See also

[`classify_specimen()`](https://kstawiski.github.io/OmicSelector/reference/classify_specimen.md),
[`estimate_calibrator_offset()`](https://kstawiski.github.io/OmicSelector/reference/estimate_calibrator_offset.md)
