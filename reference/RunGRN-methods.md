# Run a named gene regulatory network method

Each function fixes the method in
[`RunGRN()`](https://mengxu98.github.io/scop/reference/RunGRN.md). Pass
other options through `...`.

## Usage

``` r
RunLEAP(object, pseudotime, ...)

RunLinger(object, ...)

RunPIDC(object, ...)

RunPPCOR(object, ...)

RunPando(object, ...)

RunSCODE(object, pseudotime, ...)

RunSCORPION(object, ...)

RunSINCERITIES(object, pseudotime, ...)
```

## Arguments

- object:

  A Seurat object or expression matrix. Pando and LINGER require a
  Seurat object with paired RNA and ATAC assays.

- pseudotime:

  Metadata column, cell-named numeric vector, or cell-by-trajectory
  matrix.

- ...:

  Additional parameters to other functions.

## Value

A Seurat object with the network in `tools`, an edge table (`TF`,
`target`, `importance`), or a `GRNResult`. Multiple groups require
`"seurat"` or `"result"`.

## Details

See [`RunGRN()`](https://mengxu98.github.io/scop/reference/RunGRN.md)
for backend resources and output defaults. For SCODE or SINCERITIES,
select one of several trajectories with `method_args$trajectory`.
SINCERITIES requires five or more time points and two variable
predictors per fitted target. Use `method_args$max_time_points` to bin
time, `method` for ridge (1), elastic net (2), or lasso (3), and
`SIGN = 1L` for signed edges.

## References

<https://github.com/CABSEL/SINCERITIES>

## See also

[`RunGRN()`](https://mengxu98.github.io/scop/reference/RunGRN.md),
[`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md),
[`GetGRN()`](https://mengxu98.github.io/scop/reference/GetGRN.md),
[`GRNPlot()`](https://mengxu98.github.io/scop/reference/GRNPlot.md)

## Examples

``` r
set.seed(41)
cells <- paste0("c", seq_len(80))
expression <- matrix(stats::runif(640), 8, dimnames = list(letters[1:8], cells))
pseudotime <- stats::setNames(rep(seq_len(8), each = 10), cells)
head(RunSINCERITIES(expression, pseudotime, verbose = FALSE))
#>   TF target importance
#> 1  b      e  1.0000000
#> 2  d      a  0.5950122
#> 3  e      g  0.5865375
#> 4  a      e  0.4686016
#> 5  g      a  0.4535889
#> 6  c      e  0.3236560
```
