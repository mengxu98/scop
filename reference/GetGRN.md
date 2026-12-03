# Read a gene regulatory network

Read a gene regulatory network

## Usage

``` r
GetGRN(
  object,
  group = NULL,
  layer = "tf_gene",
  what = "edges",
  tool_name = NULL,
  all_groups = FALSE
)
```

## Arguments

- object:

  A `GRNResult` or a Seurat object containing one.

- group:

  Network group. Required when several groups are stored.

- layer:

  Evidence layer, such as `"tf_gene"`, `"tf_region"`, or
  `"region_gene"`.

- what:

  `"edges"`, `"layers"`, `"chains"`, `"gene_sets"`, `"native"`,
  `"parameters"`, or `"result"`. If native gene sets are absent,
  `"gene_sets"` groups directed TF-to-gene edges by regulator and sign.

- tool_name:

  Seurat tools entry. Omit when only one GRN is stored.

- all_groups:

  Return results for every group instead of selecting `group`.

## Value

The selected result, or a named list with `all_groups = TRUE`. Edge
tables preserve the native score and direction, with `NA` for unknown
signs.

## See also

[`RunGRN()`](https://mengxu98.github.io/scop/reference/RunGRN.md),
[`GRNPlot()`](https://mengxu98.github.io/scop/reference/GRNPlot.md),
[`CellScoring()`](https://mengxu98.github.io/scop/reference/CellScoring.md)
