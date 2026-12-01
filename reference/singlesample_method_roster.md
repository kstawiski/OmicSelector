# Single-sample scoring method roster

Returns the 74 built-in scoring methods and their routing metadata. The
roster includes the benchmark methods from Statistical Analysis Plan
Amendments \#4-6 and the stored-standardization lasso added in version
2.6.11. \[singlesample_method_bank()\] lists exported functions for
selected methods and auxiliary protocols.

## Usage

``` r
singlesample_method_roster()
```

## Value

A data frame with one row per built-in or session-registered method.

## Details

The roster is shipped as package data
(\`inst/extdata/singlesample_method_manifest.csv\`) so the R package and
the analysis instrument read one authoritative artifact. Each row
carries:

- method_id:

  Stable identifier (matches the analysis manifest).

- family:

  Human-readable grouping letter (A-O, NC).

- estimand:

  \`within\` or \`transfer\`; routes the SE/FDR family.

- role:

  \`baseline\`, \`discriminator\`, \`discriminator-conditional\`, or
  \`negative_control\`.

- tier:

  Execution substrate: \`R1\` (pure-R) or \`R2\` (reticulate).

- dep_route:

  Dependency / implementation route.

- fit_fn, score_fn:

  Package fit / score function names.

- pkg_status:

  \`present\`, \`primitive\`, \`new\`, or \`new-secondary\`.

- row_source:

  Instrument assembly path: \`per_cohort_rows\`,
  \`stratum_pooled_upstream\`, or \`transfer_fold_rows\`.

- lopbo_mechanism:

  \`within_cohort\`, \`transfer_fold\`, \`deferred\`, \`m4_decision\`
  (placeholder resolved at benchmark time), or \`na\`.

plus derived \`single_sample_gate\`, \`is_discriminator\`, and
\`is_negative_control\` columns.

Session-registered routes from \[register_singlesample_method()\] are
appended with \`row_source = "user"\`. User fit/score names are registry
labels, not namespace exports; use \[deploy_singlesample()\] to fit and
\[singlesample_score_call()\] to score them.

## See also

\[singlesample_method_bank()\], \[singlesample_score_call()\],
\[singlesample_assert_row_equivariant()\]
