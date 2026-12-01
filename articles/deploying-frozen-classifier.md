# Deploying a frozen single-sample classifier

Fit a classifier on training data, fix its cutoff and save it with the
constants needed to score one sample at a time. The check compares
scores with and without other samples and checks that scoring leaves the
fitted model unchanged.

[`fit_lasso_std()`](https://kstawiski.github.io/OmicSelector/reference/fit_lasso_std.md)
accepts finite abundances above −1 and applies `log2(x + 1)`. Without a
preprocessor,
[`deploy_singlesample()`](https://kstawiski.github.io/OmicSelector/reference/deploy_singlesample.md)
takes abundances and counts only values above 0 as detected by default.
For raw log2 signals, fit a `type = "log"` preprocessor on the training
rows. It fills undetected values with the smallest detected training
value minus one before converting to abundance. Use `NA` for undetected
measurements. At the default threshold, the preprocessor’s mask
preserves detections whose converted abundances are zero or negative.

``` r

library(OmicSelector)
```

    ## OmicSelector 2.6.11 - Leakage-Resistant Biomarker Discovery
    ## Use OmicPipeline$new() to start. Run ?OmicSelector for help.

``` r

set.seed(2610)
X <- matrix(rexp(49 * 30), 49, 30,
            dimnames = list(NULL, paste0("marker", 1:30)))
y <- rep(0:1, each = 20)
X[21:40, 1:5] <- X[21:40, 1:5] * 3
has_glmnet <- requireNamespace("glmnet", quietly = TRUE)
if (has_glmnet) {
  X <- log2(X + 1)
  X[c(1, 41, 49), 30] <- NA_real_
}
X_train <- X[1:40, , drop = FALSE]
X_probe <- X[41:48, , drop = FALSE]
x_new <- X[49, , drop = FALSE]

if (has_glmnet) {
  prep <- fit_singlesample_preprocessor(X_train, type = "log")
  frozen <- deploy_singlesample(X_train, y, "lasso-std", preprocessor = prep)
} else {
  frozen <- deploy_singlesample(X_train, y, "ws-rclr-trimmed")
}
frozen <- fix_specimen_cutoff(frozen, X_train, y)
model_file <- tempfile(fileext = ".rds")
saveRDS(frozen, model_file)
frozen <- readRDS(model_file)
unlink(model_file)

passed <- is_singlesample_deployable(frozen, X_probe)
print(passed)
```

    ## [1] TRUE

``` r

stopifnot(passed)
print(classify_specimen(frozen, x_new))
```

    ##      score adjusted_score   result reason_code
    ## 1 -5.67979       -5.67979 negative        <NA>

`lasso-std` needs the suggested package glmnet. The `ws-rclr-trimmed`
method needs only the core installation. Use the same feature names and
measurement units as in training. If you fill in undetected values
outside the frozen preprocessor, pass the original detection mask as
`detected`.

Pass one sample (one row) to
[`classify_specimen()`](https://kstawiski.github.io/OmicSelector/reference/classify_specimen.md).
It gives a reason when no classifier feature is detected. Use
[`score_specimen()`](https://kstawiski.github.io/OmicSelector/reference/score_specimen.md)
to score several rows.

``` r

method_requirements("ws-rclr-trimmed")
```

    ##         method_id family tier dep_route                           family_name
    ## 1 ws-rclr-trimmed      A   R1    base-R Compositional within-sample baselines
    ##   r_packages optional_r_packages python_modules model_weights      gpu
    ## 1                                                             not used
    ##                      requirements_source requirements_known fit_seconds
    ## 1 OmicSelector v2.6.9 method definitions               TRUE   0.3648827
    ##   score_seconds_per_specimen peak_memory_bytes frozen_model_bytes
    ## 1                 0.02434671         178630656              72429
    ##                                                                               measuring_node
    ## 1 Intel(R) Xeon(R) Platinum 8380 CPU @ 2.30GHz: Intel(R) Xeon(R) Platinum 8380 CPU @ 2.30GHz
    ##                                                      cost_status
    ## 1 median of measured CPU timings; see the measurements attribute

``` r

available_methods("ws-rclr-trimmed", python = FALSE)
```

    ##         method_id family tier dep_route                           family_name
    ## 1 ws-rclr-trimmed      A   R1    base-R Compositional within-sample baselines
    ##   r_packages optional_r_packages python_modules model_weights      gpu
    ## 1                                                             not used
    ##                      requirements_source requirements_known fit_seconds
    ## 1 OmicSelector v2.6.9 method definitions               TRUE   0.3648827
    ##   score_seconds_per_specimen peak_memory_bytes frozen_model_bytes
    ## 1                 0.02434671         178630656              72429
    ##                                                                               measuring_node
    ## 1 Intel(R) Xeon(R) Platinum 8380 CPU @ 2.30GHz: Intel(R) Xeon(R) Platinum 8380 CPU @ 2.30GHz
    ##                                                      cost_status available
    ## 1 median of measured CPU timings; see the measurements attribute      TRUE
    ##   missing_r missing_python missing_weights               reason
    ## 1                                          dependencies present
    ##                                            install_command
    ## 1 install_method_dependencies(methods = "ws-rclr-trimmed")

``` r

print(install_method_dependencies(c("ai-tabpfn", "tab-tabicl"), dry_run = TRUE))
```

    ## $methods
    ## [1] "ai-tabpfn"  "tab-tabicl"
    ## 
    ## $r_packages
    ## [1] "reticulate"
    ## 
    ## $missing_r
    ## [1] "reticulate"
    ## 
    ## $python_packages
    ## [1] "numpy"           "torch"           "tabpfn==8.0.8"   "huggingface-hub"
    ## [5] "tabicl==2.1.1"  
    ## 
    ## $weights
    ## [1] "tabpfn-v2-classifier-finetuned-zk73skhh.ckpt"
    ## [2] "tabicl-classifier-v2-20260212.ckpt"          
    ## 
    ## $envname
    ## [1] "omicselector"
    ## 
    ## $lib
    ## [1] "/home/runner/.cache/R/renv/library/OmicSelector-db2f40ba/linux-ubuntu-resolute/R-4.6/x86_64-pc-linux-gnu"
    ## 
    ## $dry_run
    ## [1] TRUE

Run the installer in a fresh R session with OmicSelector loaded. In
later sessions, set `RETICULATE_PYTHON` to the virtual environment’s
interpreter before loading OmicSelector.
