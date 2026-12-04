# Perform the enrichment analysis (over-representation) on the genes

Perform the enrichment analysis (over-representation) on the genes

## Usage

``` r
RunEnrichment(
  object = NULL,
  group.by = NULL,
  test.use = "wilcox",
  DE_threshold = "avg_log2FC > 0 & p_val_adj < 0.05",
  geneID = NULL,
  geneID_groups = NULL,
  geneID_exclude = NULL,
  IDtype = "symbol",
  result_IDtype = "symbol",
  backend = c("cpp", "r"),
  species = "Homo_sapiens",
  db = "GO_BP",
  db_update = FALSE,
  db_version = "latest",
  db_combine = FALSE,
  convert_species = TRUE,
  Ensembl_version = NULL,
  mirror = NULL,
  features = NULL,
  TERM2GENE = NULL,
  TERM2NAME = NULL,
  minGSSize = 10,
  maxGSSize = 500,
  unlimited_db = c("Chromosome", "GeneType", "TF", "Enzyme", "CSPA"),
  GO_simplify = FALSE,
  GO_simplify_cutoff = "p.adjust < 0.05",
  simplify_method = "Wang",
  simplify_similarityCutoff = 0.7,
  verbose = TRUE,
  srt = NULL,
  universe = NULL,
  ...
)
```

## Arguments

- object:

  A `Seurat` object or `SummarizedExperiment` object containing the
  results of differential expression analysis
  ([`RunDEtest()`](https://mengxu98.github.io/scop/reference/RunDEtest.md)).
  If specified, the genes and groups will be extracted from the object
  automatically. If not specified, the `geneID` and `geneID_groups`
  arguments must be provided.

- group.by:

  Metadata column(s) used to color cells.

- test.use:

  Test to be used in differential expression analysis. This argument is
  only used if `object` is specified.

- DE_threshold:

  Filter condition for differential expression analysis. This argument
  is only used if `object` is specified.

- geneID:

  Gene IDs.

- geneID_groups:

  A factor vector specifying the group labels for each gene.

- geneID_exclude:

  Gene IDs to remove from the query only. The background universe is
  unchanged.

- universe:

  A character vector of background gene IDs shared by all groups, or a
  named list of character vectors with one entry per `geneID_groups`
  level. When extracting genes from an object, `NULL` uses the stored
  differential-expression rows for each comparison before applying
  `DE_threshold`. These rows may already have been filtered by
  [`RunDEtest()`](https://mengxu98.github.io/scop/reference/RunDEtest.md).
  Supply the eligible gene set explicitly to use a background defined
  before marker selection. With explicit `geneID`, `NULL` uses the genes
  represented in the selected `TERM2GENE` mapping. The effective
  universe is restricted to genes annotated in that mapping.

- IDtype:

  Type of gene IDs in the `object` object or `geneID` argument. This
  argument is used to convert the gene IDs to a different type if
  `IDtype` is different from `result_IDtype`.

- result_IDtype:

  Desired type of gene ID to be used in the output. This argument is
  used to convert the gene IDs from `IDtype` to `result_IDtype`.

- backend:

  Enrichment backend. `"cpp"` is the default and uses a fast
  hypergeometric ORA implementation and returns the enrichment table
  without `enrichResult` objects. `"r"` uses
  [`clusterProfiler::enricher()`](https://rdrr.io/pkg/clusterProfiler/man/enricher.html)
  and returns `enrichResult` objects in `results`. `GO_simplify = TRUE`
  currently uses the R backend.

- species:

  `"Homo_sapiens"` or `"Mus_musculus"`.

- db:

  Character vector of database or resource selectors: `"GO"`, `"GO_BP"`,
  `"GO_CC"`, `"GO_MF"`, `"KEGG"`, `"WikiPathway"`, `"Reactome"`,
  `"CORUM"`, `"MP"`, `"DO"`, `"HPO"`, `"PFAM"`, `"Chromosome"`,
  `"GeneType"`, `"Enzyme"`, `"TF"`, `"CSPA"`, `"Surfaceome"`,
  `"SPRomeDB"`, `"VerSeDa"`, `"TFLink"`, `"hTFtarget"`, `"TRRUST"`,
  `"JASPAR"`, `"ENCODE"`, `"MSigDB"`, `"CellTalk"`, `"CellChat"`,
  `"CytoTRACE2"` or `"MSigDB_<collection>"`. A vector may combine
  sources. See the corresponding preparation function for
  source-specific settings.

- db_update:

  Force a refresh. `FALSE` loads the cache when available.

- db_version:

  Database version to retrieve.

- db_combine:

  Whether to combine multiple databases into one. If `TRUE`, all
  database specified by `db` will be combined as one named "Combined".

- convert_species:

  Use a species-converted database when the annotation is missing for
  `species`.

- Ensembl_version:

  Ensembl version. `NULL` uses the latest.

- mirror:

  Specify an Ensembl mirror to connect to. The valid options here are
  `"www"`, `"uswest"`, `"useast"`, `"asia"`.

- features:

  A named list of feature lists for custom enrichment gene sets. If
  provided, it takes precedence over `TERM2GENE` and `db`.

- TERM2GENE:

  A data frame specifying the gene-term mapping for a custom database.
  The first column should contain the term IDs, and the second column
  should contain the gene IDs.

- TERM2NAME:

  A data frame specifying the term-name mapping for a custom database.
  The first column should contain the term IDs, and the second column
  should contain the corresponding term names.

- minGSSize:

  The minimum size of a gene set to be considered in the enrichment
  analysis.

- maxGSSize:

  The maximum size of a gene set to be considered in the enrichment
  analysis.

- unlimited_db:

  Names of databases that do not have size restrictions.

- GO_simplify:

  Whether to simplify the GO terms. If `TRUE`, additional results with
  simplified GO terms will be returned.

- GO_simplify_cutoff:

  Filter condition for simplification of GO terms. This argument is only
  used if `GO_simplify` is `TRUE`.

- simplify_method:

  Method to be used for simplification of GO terms. This argument is
  only used if `GO_simplify` is `TRUE`.

- simplify_similarityCutoff:

  The similarity cutoff for simplification of GO terms. This argument is
  only used if `GO_simplify` is `TRUE`.

- verbose:

  Whether to print the message. Default is `TRUE`.

- srt:

  Deprecated alias for `object`; supply exactly one of the two. It will
  be removed in scop 1.0.0.

- ...:

  Arguments passed to other functions.

## Value

For a Seurat object, returns the modified object with enrichment in the
tools slot. A successful rerun replaces results for the current
comparisons and databases, including their simplified GO results, even
if no terms are returned. Other comparisons and databases are preserved.

If input is a geneID vector with or without geneID_groups, return the
enrichment result directly.

Enrichment result is a list with the following component:

- `enrichment`: A data.frame containing all enrichment results,
  including the effective background size in `UniverseSize`.

- `results`: A list of `enrichResult` objects from the DOSE package.

- `geneMap`: A data.frame containing the ID mapping table for input gene
  IDs.

- `input`: A data.frame containing the input gene IDs and gene ID
  groups.

- `DE_threshold`: A specific threshold for differential expression
  analysis (only returned if input is a Seurat object).

## See also

[PrepareDB](https://mengxu98.github.io/scop/reference/PrepareDB.md),
[ListDB](https://mengxu98.github.io/scop/reference/ListDB.md),
[EnrichmentPlot](https://mengxu98.github.io/scop/reference/EnrichmentPlot.md),
[RunGSEA](https://mengxu98.github.io/scop/reference/RunGSEA.md),
[GSEAPlot](https://mengxu98.github.io/scop/reference/GSEAPlot.md)

## Examples

``` r
term2gene <- data.frame(
  Term = c(
    rep("Endocrine markers", 5),
    rep("Exocrine markers", 5),
    rep("Ductal markers", 5)
  ),
  symbol = c(
    "INS", "GCG", "SST", "IAPP", "PCSK1",
    "PRSS1", "CPA1", "CELA3A", "REG1A", "CTRB1",
    "KRT19", "SOX9", "MUC1", "CFTR", "KRT7"
  )
)
gene_groups <- rep(c("Cluster1", "Cluster2"), each = 6)
enrich_out <- RunEnrichment(
  geneID = c(
    "INS", "GCG", "SST", "IAPP", "PRSS1", "CPA1",
    "KRT19", "SOX9", "MUC1", "CFTR", "KRT7", "REG1A"
  ),
  geneID_groups = gene_groups,
  TERM2GENE = term2gene,
  minGSSize = 2
)
#> ℹ [2026-12-04 08:13:20] Start Enrichment analysis
EnrichmentPlot(
  res = enrich_out,
  db = "custom",
  plot_type = "comparison"
)
```
