# Estimate a score offset from paired controls

Score the same controls in a baseline run and a new run. Match the rows
by control identifier and take the median of the paired score changes
(new minus baseline). Pass the offset to
[`classify_specimen()`](https://kstawiski.github.io/OmicSelector/reference/classify_specimen.md)
to shift new-run scores onto the baseline score scale before applying
the stored cutoff.

## Usage

``` r
estimate_calibrator_offset(
  deployable,
  baseline,
  new,
  meta_baseline = NULL,
  meta_new = NULL,
  detected_baseline = NULL,
  detected_new = NULL,
  strict = FALSE
)
```

## Arguments

- deployable:

  A deployment object from
  [`deploy_singlesample()`](https://kstawiski.github.io/OmicSelector/reference/deploy_singlesample.md).

- baseline, new:

  Control measurements with at least three rows per run. Use matrices or
  data frames in the format accepted by
  [`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md).
  Supply unique, non-missing and non-empty control identifiers as
  explicit row names. Both runs must have the same identifiers. Row
  order may differ.

- meta_baseline, meta_new:

  Optional metadata aligned to each run's rows.

- detected_baseline, detected_new:

  Optional detection masks aligned to each run's measurements.

- strict:

  Passed to
  [`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md).

## Value

One numeric offset on the score scale.

## See also

[`fix_specimen_cutoff()`](https://kstawiski.github.io/OmicSelector/reference/fix_specimen_cutoff.md),
[`classify_specimen()`](https://kstawiski.github.io/OmicSelector/reference/classify_specimen.md)
