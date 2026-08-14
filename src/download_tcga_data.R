# INSTRUCTOR / PATH B ONLY.
#
# Purpose: Download raw TCGA-BRCA CNV, RNA-Seq, clinical, and subtype data via
# TCGAbiolinks. Outputs land in data/raw/{cnv,rnaseq,clinical}/.
#
# Must implement:
#   - GDCquery + GDCdownload for CNV (Masked Copy Number Segment, DNAcopy workflow)
#   - GDCquery + GDCdownload for RNA-Seq (Gene Expression Quantification, STAR - Counts)
#   - GDCquery_clinic('TCGA-BRCA', 'clinical')
#   - TCGAquery_subtype(tumor = 'BRCA')  # ER/PR/HER2/PAM50
#
# Acceptance check: row counts near CNV ~1080, RNA-seq/clinical ~1100.
#
# See BRCA_Pipeline_Build_Spec.md, Section 4 (Phase 1), for full detail.
# This is the only script in the pipeline not using pipeline_nav.py (a single
# instructor-only R script isn't worth a cross-language dependency) -- print the
# equivalent message directly as the final action instead:
#
#   cat("\n============================================================\n")
#   cat("DONE: Raw TCGA-BRCA data downloaded to data/raw/\n")
#   cat("NEXT  python src/preprocess_cnv.py  -- Process CNV segments\n")
#   cat("============================================================\n")

stop("Not yet implemented")
