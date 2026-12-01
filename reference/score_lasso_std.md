# Score specimens with a stored-standardization lasso fit

Score specimens with a stored-standardization lasso fit

## Usage

``` r
score_lasso_std(model, X, meta = NULL)
```

## Arguments

- model:

  A fit from
  [`fit_lasso_std()`](https://kstawiski.github.io/OmicSelector/reference/fit_lasso_std.md).

- X:

  Named abundance vector or specimens-by-features matrix or data frame.
  Supply the retained nonconstant training features.

- meta:

  Optional specimen metadata. This scorer does not use it.

## Value

Numeric vector of linear predictors for outcome 1. Scoring uses the
stored means, standard deviations and coefficients.

## See also

[`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md),
[`classify_specimen()`](https://kstawiski.github.io/OmicSelector/reference/classify_specimen.md)
