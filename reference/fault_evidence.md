# Accessor for the raw fault-localization evidence

Accessor for the raw fault-localization evidence

## Usage

``` r
fault_evidence(x)
```

## Arguments

- x:

  A `corr_psd_fault` object.

## Value

The `evidence` list: `sole_culprit_cells` (component A),
`inconsistent_triples` (B), `lofo_restoring` (C), `sparse_support` (D),
and `rsquared` (per-variable R^2 localizer).

## Examples

``` r
R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
fault_evidence(localize_psd_fault(R, decimals = 2))
#> $sole_culprit_cells
#> $sole_culprit_cells[[1]]
#> $sole_culprit_cells[[1]]$i
#> row 
#>   1 
#> 
#> $sole_culprit_cells[[1]]$j
#> col 
#>   2 
#> 
#> $sole_culprit_cells[[1]]$empty
#> [1] FALSE
#> 
#> $sole_culprit_cells[[1]]$sole
#> [1] TRUE
#> 
#> $sole_culprit_cells[[1]]$lo
#> [1] -1
#> 
#> $sole_culprit_cells[[1]]$hi
#> [1] -0.6020501
#> 
#> $sole_culprit_cells[[1]]$required_edit
#> [1] -1.49705
#> 
#> $sole_culprit_cells[[1]]$implied
#> [1] -0.6020501
#> 
#> $sole_culprit_cells[[1]]$reported
#> [1] 0.9
#> 
#> $sole_culprit_cells[[1]]$witness_matrix
#>            [,1]       [,2]       [,3]
#> [1,]  1.0000000 -0.8783828  0.8998958
#> [2,] -0.8783828  1.0000000 -0.8998958
#> [3,]  0.8998958 -0.8998958  1.0000000
#> 
#> $sole_culprit_cells[[1]]$certified
#> [1] TRUE
#> 
#> 
#> $sole_culprit_cells[[2]]
#> $sole_culprit_cells[[2]]$i
#> row 
#>   1 
#> 
#> $sole_culprit_cells[[2]]$j
#> col 
#>   3 
#> 
#> $sole_culprit_cells[[2]]$empty
#> [1] FALSE
#> 
#> $sole_culprit_cells[[2]]$sole
#> [1] TRUE
#> 
#> $sole_culprit_cells[[2]]$lo
#> [1] -1
#> 
#> $sole_culprit_cells[[2]]$hi
#> [1] -0.6020501
#> 
#> $sole_culprit_cells[[2]]$required_edit
#> [1] -1.49705
#> 
#> $sole_culprit_cells[[2]]$implied
#> [1] -0.6020501
#> 
#> $sole_culprit_cells[[2]]$reported
#> [1] 0.9
#> 
#> $sole_culprit_cells[[2]]$witness_matrix
#>            [,1]       [,2]       [,3]
#> [1,]  1.0000000  0.8998958 -0.8783828
#> [2,]  0.8998958  1.0000000 -0.8998958
#> [3,] -0.8783828 -0.8998958  1.0000000
#> 
#> $sole_culprit_cells[[2]]$certified
#> [1] TRUE
#> 
#> 
#> $sole_culprit_cells[[3]]
#> $sole_culprit_cells[[3]]$i
#> row 
#>   2 
#> 
#> $sole_culprit_cells[[3]]$j
#> col 
#>   3 
#> 
#> $sole_culprit_cells[[3]]$empty
#> [1] FALSE
#> 
#> $sole_culprit_cells[[3]]$sole
#> [1] TRUE
#> 
#> $sole_culprit_cells[[3]]$lo
#> [1] 0.6020501
#> 
#> $sole_culprit_cells[[3]]$hi
#> [1] 1
#> 
#> $sole_culprit_cells[[3]]$required_edit
#> [1] 1.49705
#> 
#> $sole_culprit_cells[[3]]$implied
#> [1] 0.6020501
#> 
#> $sole_culprit_cells[[3]]$reported
#> [1] -0.9
#> 
#> $sole_culprit_cells[[3]]$witness_matrix
#>           [,1]      [,2]      [,3]
#> [1,] 1.0000000 0.8998958 0.8998958
#> [2,] 0.8998958 1.0000000 0.8783828
#> [3,] 0.8998958 0.8783828 1.0000000
#> 
#> $sole_culprit_cells[[3]]$certified
#> [1] TRUE
#> 
#> 
#> 
#> $inconsistent_triples
#> $inconsistent_triples[[1]]
#> $inconsistent_triples[[1]]$vars
#> [1] 1 2 3
#> 
#> $inconsistent_triples[[1]]$cells
#>      [,1] [,2]
#> [1,]    1    2
#> [2,]    1    3
#> [3,]    2    3
#> 
#> $inconsistent_triples[[1]]$box_max_det
#> [1] -2.83691
#> 
#> 
#> 
#> $lofo_restoring
#> $lofo_restoring$restoring
#> [1] 1 2 3
#> 
#> $lofo_restoring$verdicts
#> [1] "consistent" "consistent" "consistent"
#> 
#> 
#> $sparse_support
#> $sparse_support$cells
#>      row col
#> [1,]   1   2
#> 
#> $sparse_support$magnitudes
#> [1] 1.49705
#> 
#> $sparse_support$cardinality
#> [1] 1
#> 
#> $sparse_support$minimal
#> [1] TRUE
#> 
#> 
#> $rsquared
#> $rsquared[[1]]
#> $rsquared[[1]]$variable
#> [1] 1
#> 
#> $rsquared[[1]]$r2
#> [1] 16.2
#> 
#> $rsquared[[1]]$vif
#> [1] -0.06578947
#> 
#> $rsquared[[1]]$complement_pd
#> [1] TRUE
#> 
#> $rsquared[[1]]$box_inconsistent
#> [1] TRUE
#> 
#> $rsquared[[1]]$b_upper
#> [1] -0.08717791
#> 
#> 
#> $rsquared[[2]]
#> $rsquared[[2]]$variable
#> [1] 2
#> 
#> $rsquared[[2]]$r2
#> [1] 16.2
#> 
#> $rsquared[[2]]$vif
#> [1] -0.06578947
#> 
#> $rsquared[[2]]$complement_pd
#> [1] TRUE
#> 
#> $rsquared[[2]]$box_inconsistent
#> [1] TRUE
#> 
#> $rsquared[[2]]$b_upper
#> [1] -0.08717791
#> 
#> 
#> $rsquared[[3]]
#> $rsquared[[3]]$variable
#> [1] 3
#> 
#> $rsquared[[3]]$r2
#> [1] 16.2
#> 
#> $rsquared[[3]]$vif
#> [1] -0.06578947
#> 
#> $rsquared[[3]]$complement_pd
#> [1] TRUE
#> 
#> $rsquared[[3]]$box_inconsistent
#> [1] TRUE
#> 
#> $rsquared[[3]]$b_upper
#> [1] -0.08717791
#> 
#> 
#> 
```
