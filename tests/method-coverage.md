# Benchmark method coverage

The example tests use 18 designs across ten tasks, with 41 default fits and
nine tuning runs. Run them with the local source cache in
`SCOP_TEST_DATA_CACHE`. They cover 19 task and method combinations.
Additional checks covered 69 combinations through the framework and 13 via
native outputs. Four have interface checks only. Ten methods are available
for analysis only. These counts describe the recorded checks.

## Example comparisons

The cell-line classifier uses a separate validation platform. Each of four
pancreas studies uses disjoint training, validation and test cells. Compare
methods within their declared evidence type and check coverage before
interpreting any rank.

| Task | Example methods | What to inspect |
|---|---|---|
| Annotation | Majority, SciBet, KNNPredict | Held-out labels, rejected calls and matched feature-count grids for SciBet and KNNPredict |
| Integration | Uncorrected, Harmony | Mixing and preservation of cell types in each embedding |
| Spatial domain | KMeans, SmoothClust | Label agreement and spatial boundaries |
| Deconvolution | Mean, NNLS | Composition errors for physical and simulated mixtures separately |
| GRN | Correlation, PPCOR | Ranking against the specified candidate edges and evidence |
| Cell communication | ExpressionSupport | Labelled expression support, without a causal interpretation |
| CNV | ReferenceState, fastCNV | Cell classification against the glioma proxy |
| Metabolism | MeanExpression, AUCell | Recovery of reference response genes or pathways |
| ATAC | StreamingLSI | Neighborhood purity in the chromatin representation |
| Multiome | Cosine, Pearson | Retrieval of the matching nucleus across modalities |

## Additional execution checks

These checks used installed implementations, including the indicated small
or constructed inputs. They test the path from an input to an output. They
do not estimate full-scale performance or establish a biological ranking.
A result scored against itself checks preservation and replay only.
Methods with several backends appear once per task.

| Task | Additional methods | Scope of the run |
|---|---|---|
| Annotation | SingleR, Scmap, CellTypist | Fit on a reference, transfer labels to held-out cells and re-evaluate predictions |
| Spatial domain | BayesSpace, BANKSY | Visium data, including R and C++ BANKSY paths |
| Integration | Seurat, CCA, RPCA, MNN, fastMNN, fastMNN5, Harmony5, CSS, LIGER, Coralysis, Conos, ComBat | Expression matrices from different batches, checking row identities and reuse of the fitted representation |
| Integration | BBKNN, Scanorama, scVI, scVI5 | Neighbor graphs, embeddings or corrected layers as appropriate, including both BBKNN implementations and CPU and Apple GPU runs of scVI |
| Integration | PeakVI, PoissonVI | Paired nuclear counts with constructed batches, checking dimensions and retained scores |
| Integration | WNN, MultiMAP, GLUE | Direct joint fits on paired RNA and chromatin measurements, also exercised through the multiome comparison |
| Deconvolution | CIBERSORT, MuSiC, BisqueRNA, BayesPrism | Bulk mixtures, native fractions and re-evaluation, including a donor-held-out design |
| Deconvolution | RCTD, CARD, SPOTlight, Cell2location | Spatial subsets and reference counts. Zero-mass predictions in the SPOTlight example reduced coverage. Cell2location used short CPU fits with a fixed seed. |
| GRN | GENIE3, GRNBoost2, RegDiffusion, GNIPLR, SCORPION, scSGL | Small regulator and target panels, network extraction and re-evaluation |
| GRN | LEAP, SCODE, SINCERITIES, PIDC | Native edge results. Time-series checks used a constructed order on observed expression, including realignment of the named time vector. PIDC used a local source copy. |
| GRN | SCENIC, Pando | Mouse regulons and paired PBMC regulatory models. The Pando run checked distinct regulatory layers. |
| Cell communication | CellChat, CellphoneDB, LIANA, SpatialCellChat, MDIC3 | Inference or comparison with native outputs, interaction identities, and explicit handling of untested scores |
| Cell communication | NicheNet, MultiNicheNet, SpaTalk, COMMOT | Inference and extraction. Missing independent reference units or no overlap with the measured candidate panel left scores unavailable in these examples. |
| CNV | copykat, scevan, infercnv, numbat | Comparisons with native implementations on their supported inputs. These checks do not supply independent tumor or breakpoint truth. |
| Metabolism | GSVA, ssGSEA, VISION, scFEA | Activity scoring and a short scFEA run. Flux and balance were replayed separately. |
| ATAC | MACS2, Recount, LSI, GeneActivity, edgeR, MotifEnrichment, Footprint, Cicero, PeakSupport | Peak coordinates, counts, embeddings, gene activity, differential accessibility, motif and co-accessibility outputs on small panels and fragment fixtures |
| Multiome | WNN, MultiMAP, GLUE, RNAOnly, ATACOnly | Joint representations and single-modality controls. Short GLUE fits test the interface. |
| Multiome | Euclidean, KNN, Mean | Paired retrieval and prediction on held-out groups, with separate quantitative and binary end points |
| Multiome | LinkPeaks, Pando | Native links on a constructed locus and regulatory layers from paired PBMC data with matching genome resources |

### Repeating SCEVAN runs

SCEVAN 1.0.3 uses the C library's `rand()` in its VegaMC permutation
step. Setting the R seed alone does not fix that random stream. On the
302-cell breast cancer example, four runs agreed on every cell label and
all 138 segment boundaries. One segment's loss P value ranged from 0.006
to 0.013, crossing the 0.01 cutoff and changing the resulting CNV matrix.
Recomputing the matrix with each run's own segment decisions reproduced
all 2,793,500 values in that run. Keep the original predictions and the
segment files when comparing scores for a fixed fit. Use distinct output
directories for independent fits.

## Analysis-only outputs

The following methods have native analysis outputs. Their outputs lack a
comparable supervised endpoint in this framework. Retrieve them with
`ListResults()` and `GetResult()`. They are excluded from
`ListMethods(benchmark_only = TRUE)`.

| Task | Methods | Outputs checked |
|---|---|---|
| Deconvolution | STdeconvolve | Reference-free topics without a cell-type mapping |
| GRN | Dorothea, scTenifoldKnk, scTenifoldNet | Activity and gene-level differences on expression subsets |
| GRN | CellOracle | Cell shifts and gene effects in 200 inDrop cells with a constructed prior. Checked against the separate Python runner, including saving and reloading the model. |
| Cell communication | SpatialDM, MistyR, StatialKontextual | Spatial interaction maps, view improvements and neighborhood association tables |
| Estimate and GWAS | ESTIMATE, scPagwas | Sample summaries and cell-aligned scores on example inputs |

## External training resources

LINGER and official SCENIC+ each have GRN and multiome interfaces. Four
task and method combinations therefore have **interface checks only**.
The checks cover resource requirements, input identities, requests and
result handling. They do not count as completed training runs. LINGER
requires a matching bulk model and a suitable pseudobulk design. SCENIC+
requires aligned cisTopic and expression inputs, region sets and motif
databases. Imported output and the separate C++ implementation do not
establish execution of the official workflow. See the
[paired data and resource guide](../vignettes/grn-multiome.Rmd).

## Verify the scope in R

```r
library(scop)
methods_all <- ListMethods()
eligible <- ListMethods(benchmark_only = TRUE)
stopifnot(
  nrow(methods_all) == 115L,
  nrow(eligible) == 105L,
  !anyDuplicated(methods_all[c("task", "method")])
)
with(methods_all, table(task, benchmark))
```

The ten evaluation tasks also accept external predictions with
`EvaluateBenchmark()`. For reproducible comparisons, keep the exact inputs,
method arguments, fitted outputs, splits and environment versions. Inspect
`execution_status`, `evaluation_status`, `reason` and coverage together.
The [walkthrough](../vignettes/benchmark-workflow.Rmd) covers replay,
controls, split selection and paired comparisons.
