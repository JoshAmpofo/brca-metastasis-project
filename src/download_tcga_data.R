# ADVANCED-BUILDER / LEGACY PATH B REFERENCE.
#
# The tested, interoperable acquisition route is:
#   python src/utils/gdc_client.py --fetch
#
# This implementation is retained for advanced-builders who need Bioconductor objects. Its
# output layout differs from the Python fetcher's per-file manifests, so it is not called
# by run_full_pipeline.sh.

required <- c("TCGAbiolinks", "SummarizedExperiment")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop(
    "Missing R packages: ", paste(missing, collapse = ", "),
    ". Install with BiocManager::install(c('TCGAbiolinks','SummarizedExperiment'))."
  )
}

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
})

announce_next <- function() {
  cat("\n============================================================\n")
  cat("DONE  Raw TCGA-BRCA reference data written under data/raw/r_reference/\n")
  cat("NEXT  For the interoperable pipeline route, run:\n")
  cat("      python src/utils/gdc_client.py --fetch\n")
  cat("============================================================\n")
}

main <- function() {
  on.exit(announce_next(), add = TRUE)
  root <- file.path("data", "raw", "r_reference")
  dir.create(root, recursive = TRUE, showWarnings = FALSE)

  message("[R fetch] Primary Tumor CNV segments")
  cnv_query <- GDCquery(
    project = "TCGA-BRCA",
    data.category = "Copy Number Variation",
    data.type = "Masked Copy Number Segment",
    workflow.type = "DNAcopy",
    sample.type = "Primary Tumor"
  )
  GDCdownload(cnv_query, directory = file.path(root, "gdc"))
  cnv <- GDCprepare(cnv_query, directory = file.path(root, "gdc"))
  write.table(
    as.data.frame(cnv), file.path(root, "cnv_segments.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  message("[R fetch] Primary Tumor RNA-Seq STAR counts")
  rna_query <- GDCquery(
    project = "TCGA-BRCA",
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    sample.type = "Primary Tumor"
  )
  GDCdownload(rna_query, directory = file.path(root, "gdc"))
  rna <- GDCprepare(rna_query, directory = file.path(root, "gdc"))
  saveRDS(rna, file.path(root, "rnaseq_star_counts.rds"))

  message("[R fetch] GDC clinical and BRCA subtype tables")
  clinical <- GDCquery_clinic(project = "TCGA-BRCA", type = "clinical")
  subtype <- TCGAquery_subtype(tumor = "BRCA")
  write.csv(clinical, file.path(root, "gdc_clinical.csv"), row.names = FALSE)
  write.csv(subtype, file.path(root, "brca_subtype.csv"), row.names = FALSE)

  message(
    "[R fetch] complete: CNV rows=", nrow(as.data.frame(cnv)),
    ", RNA samples=", ncol(rna), ", clinical patients=", nrow(clinical)
  )
}

main()
