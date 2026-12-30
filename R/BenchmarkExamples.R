benchmark_package_data <- function(name) {
  env <- new.env(parent = emptyenv())
  utils::data(list = name, package = "scop", envir = env)
  get(name, envir = env, inherits = FALSE)
}

benchmark_mixture_data <- function(seed, dots) {
  source <- benchmark_package_data("pancreas_sub")
  sim <- do.call(
    benchmark_simulate_mixtures,
    c(list(object = source, group.by = "CellType", seed = seed), dots)
  )
  samples <- rbind(
    benchmark_sample_table(
      sim$reference_cells,
      sample_id = "reference",
      role = "train"
    ),
    benchmark_sample_table(colnames(sim$object), batch = "simulated")
  )
  metadata <- list(
    species = "Mus_musculus",
    tissue = "Developing pancreas",
    technology = "Single-cell profiles aggregated in silico",
    modality = if (is.null(sim$coordinates)) {
      "pseudo-bulk"
    } else {
      "simulated spatial RNA"
    },
    reference_genome = "Gene symbols, no coordinates used",
    input_description = "pancreas_sub integer counts from 1000 mouse pancreatic cells.",
    ground_truth = "Realized cell-type counts divided by the number of sampled cells per mixture.",
    split_definition = "Disjoint reference and source cells. Sample source cells with replacement.",
    evaluation_scope = "Recovery of simulated cell fractions.",
    source = "https://scvelo.readthedocs.io/en/stable/scvelo.datasets.pancreas.html",
    license = "scop example distributed under package terms. Cite the original study.",
    citation = "Bastidas-Ponce et al. (2019), doi:10.1242/dev.173849",
    evidence = "simulated",
    independence = "Mixtures use a common source pool. The source pool excludes the reference.",
    limitations = "Synthetic mixtures and locations. Repeated samples are not biological replicates."
  )
  args <- sim[c("reference", "reference_label", "gold_standard")]
  benchmark_dataset(
    sim$object,
    c("Mean", "NNLS"),
    args,
    samples,
    metadata,
    simulation = sim[c(
      "parameters",
      "target",
      "allocation",
      "source_cells",
      "reference_cells",
      "coordinates"
    )],
    qc = list(
      source_cells = length(sim$source_cells),
      reference_overlap = length(intersect(
        sim$reference_cells,
        sim$source_cells
      ))
    )
  )
}

benchmark_visium_data <- function() {
  s <- benchmark_package_data("visium_human_pancreas_sub")
  obs <- s[[]]
  y <- stats::setNames(as.character(obs$coda_label), rownames(obs))
  xy <- as.matrix(obs[, c("x", "y")])
  for (name in grep("^coda_|^panin_grade$", names(obs), value = TRUE)) {
    s[[name]] <- NULL
  }
  SeuratObject::Idents(s) <- rep("section", ncol(s))
  samples <- benchmark_sample_table(
    colnames(s),
    sample_id = as.character(obs$sample_id),
    batch = as.character(obs$geo_accession)
  )
  metadata <- list(
    species = "Homo_sapiens",
    tissue = "Pancreas, PanIN-LG2",
    technology = "10x Visium",
    modality = "Spatial RNA",
    reference_genome = "Gene symbols and section coordinates",
    input_description = "GSM8058244 section with 1986 spots and 5000 genes.",
    ground_truth = "Dominant CODA histological label supplied for each spot.",
    split_definition = "One complete tissue section for segmentation. Labels excluded from fitting.",
    evaluation_scope = "Domain agreement, spatial boundary recovery and contiguity.",
    source = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254829",
    license = "GEO submitter terms. Use original study attribution.",
    citation = "GSE254829, GSM8058244 and GSE254829_codatable_may202024.csv.gz",
    evidence = "morphology_proxy",
    independence = "Image-derived labels on the same physical section.",
    limitations = "One section, imbalanced classes and mixed spots. The default known K comes from the reference."
  )
  args <- list(
    gold_standard = y,
    spatial = list(coordinates = xy, k = 6L),
    method_params = list(
      SmoothClust = list(
        layer = "counts",
        min_spots = 5L,
        nfeatures = 150L,
        n_pcs = 10L,
        coord.cols = c("x", "y")
      )
    )
  )
  benchmark_dataset(s, c("KMeans", "SmoothClust"), args, samples, metadata)
}

benchmark_pbmc_data <- function(task) {
  check_r("Signac", install = FALSE, strict = TRUE, verbose = FALSE)
  source <- benchmark_package_data("pbmcmultiome_sub")
  peaks <- source[["peaks"]]
  m <- GetAssayData5(source, assay = "peaks", layer = "counts")
  object <- ReadATACData(
    m,
    ranges = Signac::granges(peaks),
    annotation = Signac::Annotation(peaks),
    genome = "hg38",
    verbose = FALSE
  )
  ids <- colnames(object)
  samples <- benchmark_sample_table(ids, sample_id = "PBMC", batch = "PBMC")
  joint <- task == "multiome"
  metadata <- list(
    species = "Homo_sapiens",
    tissue = "Peripheral blood",
    technology = "10x Chromium Multiome",
    modality = if (joint) "Paired RNA and ATAC" else "ATAC",
    reference_genome = "hg38",
    input_description = "pbmcmultiome_sub, 500 nuclei with 12000 peaks aligned to ranges by identifier.",
    ground_truth = if (joint) {
      "Same-nucleus RNA and ATAC pairs by original barcode."
    } else {
      "SeuratData major cell-type annotations."
    },
    split_definition = if (joint) {
      "Match all nuclei after blinding modality identifiers."
    } else {
      "Hold labels out of the reduction."
    },
    evaluation_scope = if (joint) {
      "Cross-modal matching distances and ranks."
    } else {
      "Label conservation in accessibility embeddings."
    },
    source = "https://github.com/satijalab/seurat-data",
    license = "SeuratData and 10x Genomics source terms. Cite original dataset.",
    citation = "10x Genomics PBMC multiome via pbmcMultiome.SeuratData 0.1.4",
    evidence = if (joint) "physical_pairing" else "source_annotation",
    independence = if (joint) {
      "Barcode pairing is measured independently of the matching distance."
    } else {
      "Labels may use the same biological signals."
    },
    limitations = "Balanced teaching subset from a single source. No cross-donor evidence."
  )
  if (joint) {
    object[["RNA"]] <- SeuratObject::CreateAssayObject(
      counts = GetAssayData5(source, assay = "RNA", layer = "counts")[,
        ids,
        drop = FALSE
      ]
    )
    SeuratObject::DefaultAssay(object) <- "RNA"
    args <- list(scenario = "matching", pairing = "same_nucleus", top_k = 10L)
    methods <- c("Cosine", "Pearson")
  } else {
    y <- stats::setNames(as.character(source$CellType[ids]), ids)
    args <- list(
      scenario = "reduction",
      assay = "peaks",
      gold_standard = y,
      n = 20L
    )
    methods <- "StreamingLSI"
  }
  benchmark_dataset(
    object,
    methods,
    args,
    samples,
    metadata,
    qc = list(n_peaks = nrow(m), n_nuclei = length(ids))
  )
}

benchmark_islet_data <- function() {
  source <- benchmark_package_data("islet_bulk")
  x <- SummarizedExperiment::assay(source, "counts")
  obs <- as.data.frame(SummarizedExperiment::colData(source))
  groups <- list(
    Glycolysis = c("HK1", "GPI", "PFKP", "ALDOA", "GAPDH"),
    Respiration = c("NDUFA1", "NDUFA2", "NDUFS1", "NDUFS2", "SDHA"),
    ER_protein_folding = c("HSPA5", "HSP90B1", "CALR", "CANX", "PDIA3")
  )
  withheld <- list(
    Glycolysis = c("PGK1", "PGAM1", "ENO1", "PKM", "LDHA"),
    Respiration = c("SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A"),
    ER_protein_folding = c("PDIA4", "PDIA6", "P4HB", "ERO1A", "DNAJB9")
  )
  test <- unlist(withheld, use.names = FALSE)
  observed <- x[!rownames(x) %in% test, , drop = FALSE]
  original <- rownames(observed)
  mapped <- gsub("[_|]", "-", original)
  if (anyDuplicated(mapped)) {
    stop(
      "Islet identifiers collide after Seurat feature normalization.",
      call. = FALSE
    )
  }
  renamed <- data.frame(
    original = original[original != mapped],
    model = mapped[original != mapped]
  )
  rownames(observed) <- mapped
  depth <- colSums(observed)
  if (any(depth <= 0)) {
    stop("Empty library after withholding genes.", call. = FALSE)
  }
  log_cpm <- function(m) log1p(sweep(m, 2, depth / 1e6, "/"))
  truth <- t(vapply(
    withheld,
    function(genes) colMeans(log_cpm(x[genes, , drop = FALSE])),
    numeric(ncol(x))
  ))
  colnames(truth) <- colnames(x)
  object <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(observed, sparse = TRUE),
    project = "Islets"
  )
  SeuratObject::LayerData(object, layer = "data") <- Matrix::Matrix(
    log_cpm(observed),
    sparse = TRUE
  )
  ids <- colnames(x)
  donor <- as.character(obs$donor)
  samples <- benchmark_sample_table(
    ids,
    donor_id = donor,
    batch = "GSE152615",
    treatment = obs$treatment
  )
  cases <- which(obs$treatment == "BFA")
  controls <- which(obs$treatment == "DMSO")
  controls <- controls[match(donor[cases], donor[controls])]
  if (anyNA(controls) || anyDuplicated(donor[cases])) {
    stop("Expected paired controls for each islet donor.", call. = FALSE)
  }
  metadata <- list(
    species = "Homo_sapiens",
    tissue = "Pancreatic islets",
    technology = "Bulk RNA-seq",
    modality = "RNA",
    reference_genome = "Gene symbols, no coordinates used",
    input_description = "Rounded GSE152615 counts. Log CPM uses library sizes excluding the withheld genes.",
    ground_truth = "Mean log CPM of a disjoint set of five genes per module. Three fixed illustrative gene panels.",
    split_definition = "Hold out the reference genes before normalization. Pair BFA with DMSO by donor.",
    evaluation_scope = "Concordance with held-out expression and paired changes.",
    source = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152615",
    license = "GEO submitter terms. Use original study attribution.",
    citation = "GSE152615 human pancreatic islet arm",
    evidence = "held_out_expression",
    independence = "Disjoint genes from the same eight samples and four donors.",
    limitations = "Illustrative correlated expression panels, not independently measured pathway activity or metabolic flux."
  )
  args <- list(
    gold_standard = truth,
    gene_sets = groups,
    layer = "data",
    minGSSize = 5L,
    contrasts = data.frame(case = ids[cases], control = ids[controls]),
    top_k = 2L
  )
  benchmark_dataset(
    object,
    c("MeanExpression", "AUCell"),
    args,
    samples,
    metadata,
    qc = list(withheld_genes = withheld, renamed_features = renamed)
  )
}

benchmark_pancreas_data <- function(task, paths, study = NULL) {
  source <- benchmark_package_data("panc8_sub")
  obs <- source[[]]
  m <- GetAssayData5(source, assay = "RNA", layer = "counts")
  ids <- colnames(m)
  y <- stats::setNames(as.character(obs$celltype), ids)
  batch <- as.character(obs$tech)
  samples <- benchmark_sample_table(
    ids,
    sample_id = as.character(obs$dataset),
    batch = batch
  )
  object <- SeuratObject::CreateSeuratObject(
    counts = m,
    project = "Pancreas",
    names.delim = ":"
  )
  metadata <- list(
    species = "Homo_sapiens",
    tissue = "Pancreas",
    technology = "CEL-Seq, CEL-Seq2, Fluidigm C1, inDrop, Smart-seq2",
    modality = "scRNA",
    reference_genome = "Gene symbols, no common genome build assumed",
    input_description = "panc8_sub non-negative expression across eight datasets, including non-integer values.",
    ground_truth = "Published cell type assignments supplied by panc8.SeuratData.",
    split_definition = "Hold out Smart-seq2 for testing and Fluidigm C1 for validation. Train on the other technologies.",
    evaluation_scope = "Transfer of annotated cell labels across platforms.",
    source = "https://github.com/satijalab/seurat-data",
    license = "Use SeuratData source terms and cite the contributing studies.",
    citation = "panc8.SeuratData 3.0.2 including E-MTAB-5061, GSE81076, GSE85241, GSE86469 and GSE84133",
    evidence = "source_annotation",
    independence = "Technologies are disjoint. Donor overlap is not established.",
    limitations = "Small downsampled expression datasets. Cell type labels can be inferred from gene expression."
  )
  if (!is.null(study)) {
    accession <- switch(
      study,
      celseq = "GSE81076",
      celseq2 = "GSE85241",
      fluidigmc1 = "GSE86469",
      smartseq2 = "E-MTAB-5061"
    )
    types <- c("acinar", "alpha", "beta", "delta", "ductal")
    keep <- obs$dataset == study & y %in% types
    samples <- samples[keep, , drop = FALSE]
    y <- y[keep]
    for (type in types) {
      i <- which(y == type)
      if (length(i) < 5L) {
        stop("Insufficient cells in the source class.", call. = FALSE)
      }
      cuts <- floor(length(i) * c(0, .6, .8, 1))
      samples$role[sample(i)] <- rep(
        c("train", "validation", "test"),
        diff(cuts)
      )
    }
    object <- SeuratObject::CreateSeuratObject(
      counts = m[, keep, drop = FALSE],
      project = "Pancreas",
      names.delim = ":"
    )
    metadata$technology <- study
    metadata$source <- if (startsWith(accession, "GSE")) {
      paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", accession)
    } else {
      paste0(
        "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/",
        accession
      )
    }
    metadata$citation <- paste(
      "panc8.SeuratData 3.0.2, source study",
      accession
    )
    metadata$split_definition <- "Stratify five published classes within each source at 60/20/20 percent for training, validation and test."
    metadata$evaluation_scope <- "Agreement with held-out published acinar, alpha, beta, delta and ductal labels within each study."
    metadata$evidence <- "held_out_annotation_agreement"
    metadata$independence <- "Disjoint study accessions and disjoint cell splits within each study. Donors may overlap across splits."
    metadata$limitations <- "The endpoint is agreement with published annotations derived from expression. It cannot establish independent biological accuracy or transfer across donors."
    metadata$public_comparison <- TRUE
    return(benchmark_annotation_data(object, y, samples, metadata))
  }
  if (task == "annotation") {
    samples$role <- ifelse(
      batch == "smartseq2",
      "test",
      ifelse(batch == "fluidigmc1", "validation", "train")
    )
    return(benchmark_annotation_data(object, y, samples, metadata))
  }
  if (task == "integration") {
    return(benchmark_integration_data(object, y, samples, metadata))
  }
  if (task == "ccc") {
    groups <- c("alpha", "beta", "delta", "ductal", "acinar")
    pairs <- data.frame(
      ligand = c(
        "GCG",
        rep("SST", 4),
        "IGF1",
        "IGF2",
        "EGF",
        "FGF7",
        "CXCL12",
        "NRG1",
        "NRG1"
      ),
      receptor = c(
        "GCGR",
        "SSTR1",
        "SSTR2",
        "SSTR3",
        "SSTR5",
        "IGF1R",
        "IGF1R",
        "EGFR",
        "FGFR2",
        "CXCR4",
        "ERBB3",
        "ERBB4"
      )
    )
    use <- y %in% groups
    test <- use & batch != "indrop"
    evidence <- use & batch == "indrop"
    heldout <- m[
      unique(c(pairs$ligand, pairs$receptor)),
      evidence,
      drop = FALSE
    ]
    support <- as.matrix(grouped_column_means(heldout > 0, y[evidence]))
    grid <- expand.grid(
      sender = groups,
      receiver = groups,
      pair = seq_len(nrow(pairs)),
      stringsAsFactors = FALSE
    )
    grid$ligand <- pairs$ligand[grid$pair]
    grid$receptor <- pairs$receptor[grid$pair]
    positive <- support[cbind(grid$ligand, grid$sender)] >= .1 &
      support[cbind(grid$receptor, grid$receiver)] >= .1
    truth <- grid[positive, c("sender", "receiver", "ligand", "receptor")]
    samples$role[evidence] <- "evidence"
    object <- benchmark_normalize_cells(object[, ids[test]])
    object$group <- y[test]
    metadata$preprocessing <- "Keep counts. Log-normalize each model cell at scale 10000. Use only held-out counts for detection."
    metadata$ground_truth <- "At least 10% ligand and receptor detection in their respective annotated inDrop groups for twelve specified pairs."
    metadata$split_definition <- "Use four technologies for prediction. Reserve inDrop solely for scoring."
    metadata$evaluation_scope <- "Replication of expression support among 300 directed candidates from five cell groups and twelve ligand-receptor pairs."
    metadata$evidence <- "held_out_expression"
    metadata$limitations <- "The same detection rule is used across platforms. Expression support does not demonstrate signaling."
    args <- list(
      gold_standard = truth,
      group.by = "group",
      retain_predictions = TRUE,
      candidate_edges = grid[, names(truth)],
      granularity = "lr_pair",
      method_params = list(
        ExpressionSupport = list(lr_pairs = pairs, min_fraction = .1)
      )
    )
    return(benchmark_dataset(
      object,
      "ExpressionSupport",
      args,
      samples[use, ],
      metadata,
      qc = list(
        candidate_count = nrow(grid),
        retained = nrow(truth),
        excluded_cells = sum(!use)
      )
    ))
  }
  regulators <- intersect(
    c(
      "MYC",
      "TP53",
      "NFKB1",
      "RELA",
      "JUN",
      "FOS",
      "STAT1",
      "STAT3",
      "HIF1A",
      "SP1",
      "EGR1",
      "CEBPB",
      "CREB1",
      "EP300",
      "CTNNB1",
      "GATA6",
      "FOXA2",
      "PDX1",
      "MAFA",
      "NEUROD1",
      "PAX6",
      "HNF1A",
      "HNF4A"
    ),
    rownames(m)
  )
  detection <- disk_row_nnz(m)
  regulators <- regulators[detection[regulators] >= 10]
  targets <- utils::head(
    setdiff(
      names(detection)[order(-detection, names(detection), method = "radix")],
      regulators
    ),
    300L
  )
  edges <- utils::read.delim(
    paths[["trrust_rawdata.human.tsv"]],
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    col.names = c("source", "target", "effect", "pmid"),
    fill = TRUE
  )
  truth <- unique(edges[
    edges$source %in% regulators & edges$target %in% targets,
    c("source", "target")
  ])
  if (!nrow(truth)) {
    stop(
      "No supported TRRUST relationships in the selected feature space.",
      call. = FALSE
    )
  }
  object <- object[c(regulators, targets), ]
  metadata$source <- "https://www.grnpedia.org/trrust/"
  metadata$license <- "TRRUST v2 network CC BY-SA 4.0. Expression under SeuratData source terms."
  metadata$citation <- paste(
    metadata$citation,
    "and Han et al. (2018), doi:10.1093/nar/gkx1013"
  )
  metadata$ground_truth <- "Literature-curated TRRUST v2 human relationships within a fixed candidate space."
  metadata$split_definition <- "Select assayed regulators and 300 prevalent target genes without looking at the reference. Use TRRUST only for evaluation."
  metadata$evaluation_scope <- "Unsigned, undirected recovery of curated regulator-target pairs."
  metadata$evidence <- "curated_positive"
  metadata$independence <- "The reference is curated externally and is not passed to the methods."
  metadata$limitations <- "Literature bias, incomplete labels and tissue mismatch. Unannotated edges are not experimentally confirmed negatives."
  benchmark_dataset(
    object,
    c("Correlation", "PPCOR"),
    list(
      gold_standard = truth,
      directed = FALSE,
      top_k = 50L,
      candidate_edges = list(regulators = regulators, targets = targets),
      retain_predictions = TRUE
    ),
    samples,
    metadata,
    qc = list(
      reference_edges = nrow(truth),
      candidate_count = length(regulators) * length(targets)
    )
  )
}
