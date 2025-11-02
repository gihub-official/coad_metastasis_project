#!/usr/bin/env Rscript

# =============================================================================
# TCGA-COAD Data Download WITH Patient ID Mapping
# Creates proper mapping from file UUIDs to TCGA patient IDs
# =============================================================================

library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)

# Set working directory
setwd("~/coad_metastasis_project")

# Create output directories
dir.create("data/raw/cnv", recursive = TRUE, showWarnings = FALSE)
dir.create("data/raw/rnaseq", recursive = TRUE, showWarnings = FALSE)
dir.create("data/raw/clinical", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)

cat("=============================================================================\n")
cat("TCGA-COAD Data Download WITH Patient ID Mapping\n")
cat("=============================================================================\n\n")

# =============================================================================
# 1. CLINICAL DATA
# =============================================================================
cat("1. Clinical Data...\n")
tryCatch({
  clinical <- GDCquery_clinic("TCGA-COAD", "clinical")
  
  # Remove list columns
  list_cols <- sapply(clinical, is.list)
  clinical_clean <- clinical[, !list_cols]
  
  write.csv(clinical_clean, "data/raw/clinical/tcga_coad_clinical.csv", row.names = FALSE)
  cat("   ✓ Downloaded:", nrow(clinical), "patients\n\n")
}, error = function(e) {
  cat("   ✗ Failed:", conditionMessage(e), "\n\n")
})

# =============================================================================
# 2. CNV DATA WITH PROPER MAPPING
# =============================================================================
cat("2. CNV Data with Patient ID Mapping...\n")

tryCatch({
  # Query CNV data
  query_cnv <- GDCquery(
    project = "TCGA-COAD",
    data.category = "Copy Number Variation",
    data.type = "Masked Copy Number Segment",
    access = "open"
  )
  
  # Get query results - THIS CONTAINS THE MAPPING!
  cnv_results <- getResults(query_cnv)
  
  cat("   Found", nrow(cnv_results), "CNV files\n")
  
  # *** CRITICAL: CREATE MAPPING FILE ***
  # The query results contain the file UUID -> sample barcode mapping
  cnv_mapping <- cnv_results %>%
    select(
      file_id,           # UUID of the file
      file_name,         # Actual filename
      cases,             # TCGA sample barcode (full)
      sample_type        # Sample type (e.g., "Primary Tumor")
    ) %>%
    mutate(
      patient_id = substr(cases, 1, 12),  # Extract patient ID (TCGA-XX-XXXX)
      sample_id = substr(cases, 1, 15)     # Extract sample ID (TCGA-XX-XXXX-01A)
    )
  
  # Save the mapping IMMEDIATELY
  write.csv(cnv_mapping, "data/processed/cnv/cnv_file_to_patient_mapping.csv", row.names = FALSE)
  cat("   ✓ Created CNV mapping file with", nrow(cnv_mapping), "entries\n")
  
  # Show sample mapping
  cat("\n   Sample CNV mapping:\n")
  print(head(cnv_mapping[, c("file_name", "patient_id", "sample_type")], 5))
  
  # Download the files
  cat("\n   Downloading CNV files...\n")
  GDCdownload(query_cnv, directory = "data/raw/cnv", method = "api", files.per.chunk = 10)
  cat("   ✓ CNV files downloaded\n\n")
  
}, error = function(e) {
  cat("   ✗ Error:", conditionMessage(e), "\n\n")
})

# =============================================================================
# 3. RNA-SEQ DATA WITH MAPPING
# =============================================================================
cat("3. RNA-Seq Data with Patient ID Mapping...\n")

tryCatch({
  # Query RNA-Seq data
  query_rnaseq <- GDCquery(
    project = "TCGA-COAD",
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    access = "open"
  )
  
  # Get query results for mapping
  rnaseq_results <- getResults(query_rnaseq)
  
  cat("   Found", nrow(rnaseq_results), "RNA-Seq files\n")
  
  # Create RNA-Seq mapping
  rnaseq_mapping <- rnaseq_results %>%
    select(
      file_id,
      file_name,
      cases,
      sample_type
    ) %>%
    mutate(
      patient_id = substr(cases, 1, 12),
      sample_id = substr(cases, 1, 15)
    )
  
  # Save RNA-Seq mapping
  write.csv(rnaseq_mapping, "data/processed/rnaseq/rnaseq_file_to_patient_mapping.csv", row.names = FALSE)
  cat("   ✓ Created RNA-Seq mapping file with", nrow(rnaseq_mapping), "entries\n")
  
  # Check if already downloaded
  existing_files <- list.files("data/raw/rnaseq", pattern = "\\.gz$", recursive = TRUE)
  
  if (length(existing_files) < nrow(rnaseq_results) * 0.8) {
    cat("\n   Downloading RNA-Seq files (this takes time)...\n")
    GDCdownload(query_rnaseq, directory = "data/raw/rnaseq", method = "api", files.per.chunk = 5)
  } else {
    cat("   ✓ Most files already downloaded\n")
  }
  
  # Prepare the data
  cat("   Preparing RNA-Seq data matrix...\n")
  rnaseq_data <- GDCprepare(query_rnaseq, directory = "data/raw/rnaseq")
  
  # Save as RDS
  saveRDS(rnaseq_data, "data/raw/rnaseq/rnaseq_data.rds")
  
  # Extract count matrix
  counts <- assay(rnaseq_data, "unstranded")
  count_df <- as.data.frame(counts)
  count_df$gene_id <- rownames(count_df)
  
  # Reorder columns: gene_id first, then samples
  count_df <- count_df[, c("gene_id", setdiff(names(count_df), "gene_id"))]
  
  write.csv(count_df, "data/raw/rnaseq/gene_expression_counts.csv", row.names = FALSE)
  
  # Save gene annotations
  gene_info <- as.data.frame(rowData(rnaseq_data))
  write.csv(gene_info, "data/raw/rnaseq/gene_annotations.csv", row.names = FALSE)
  
  cat("   ✓ RNA-Seq data prepared:", nrow(counts), "genes x", ncol(counts), "samples\n\n")
  
}, error = function(e) {
  cat("   ✗ Error:", conditionMessage(e), "\n\n")
})

# =============================================================================
# 4. CREATE MASTER SAMPLE MAPPING FILE
# =============================================================================
cat("4. Creating Master Sample Mapping...\n")

tryCatch({
  master_mapping <- data.frame()
  
  # Load clinical data
  if (file.exists("data/raw/clinical/tcga_coad_clinical.csv")) {
    clinical <- read.csv("data/raw/clinical/tcga_coad_clinical.csv")
    
    clinical_map <- data.frame(
      patient_id = clinical$bcr_patient_barcode,
      sample_id = clinical$bcr_patient_barcode,  # Patient-level
      data_type = "clinical",
      has_metastasis = ifelse(grepl("M1", clinical$ajcc_pathologic_m, ignore.case = TRUE), 1, 0),
      file_id = NA,
      file_name = NA,
      stringsAsFactors = FALSE
    )
    
    master_mapping <- rbind(master_mapping, clinical_map)
  }
  
  # Load CNV mapping
  if (file.exists("data/processed/cnv/cnv_file_to_patient_mapping.csv")) {
    cnv_map <- read.csv("data/processed/cnv/cnv_file_to_patient_mapping.csv")
    
    cnv_master <- data.frame(
      patient_id = cnv_map$patient_id,
      sample_id = cnv_map$sample_id,
      data_type = "cnv",
      has_metastasis = NA,
      file_id = cnv_map$file_id,
      file_name = cnv_map$file_name,
      stringsAsFactors = FALSE
    )
    
    master_mapping <- rbind(master_mapping, cnv_master)
  }
  
  # Load RNA-Seq mapping
  if (file.exists("data/processed/rnaseq/rnaseq_file_to_patient_mapping.csv")) {
    rnaseq_map <- read.csv("data/processed/rnaseq/rnaseq_file_to_patient_mapping.csv")
    
    rnaseq_master <- data.frame(
      patient_id = rnaseq_map$patient_id,
      sample_id = rnaseq_map$sample_id,
      data_type = "rnaseq",
      has_metastasis = NA,
      file_id = rnaseq_map$file_id,
      file_name = rnaseq_map$file_name,
      stringsAsFactors = FALSE
    )
    
    master_mapping <- rbind(master_mapping, rnaseq_master)
  }
  
  # Save master mapping
  write.csv(master_mapping, "data/processed/master_sample_mapping.csv", row.names = FALSE)
  cat("   ✓ Master mapping created:", nrow(master_mapping), "entries\n")
  
  # Create summary by patient
  patient_summary <- master_mapping %>%
    group_by(patient_id) %>%
    summarise(
      has_clinical = any(data_type == "clinical"),
      has_cnv = any(data_type == "cnv"),
      has_rnaseq = any(data_type == "rnaseq"),
      has_all_three = has_clinical & has_cnv & has_rnaseq,
      .groups = 'drop'
    )
  
  write.csv(patient_summary, "data/processed/patient_data_availability.csv", row.names = FALSE)
  cat("   ✓ Patient data availability summary created\n")
  
  # Count patients with all data types
  complete_patients <- sum(patient_summary$has_all_three)
  cat("\n   Patients with ALL data types:", complete_patients, "\n\n")
  
}, error = function(e) {
  cat("   ✗ Error creating master mapping:", conditionMessage(e), "\n\n")
})

# =============================================================================
# 5. SUMMARY
# =============================================================================
cat("=============================================================================\n")
cat("DOWNLOAD COMPLETE WITH PATIENT ID MAPPING\n")
cat("=============================================================================\n\n")

cat("Mapping files created:\n")
cat("  1. data/processed/cnv/cnv_file_to_patient_mapping.csv\n")
cat("  2. data/processed/rnaseq/rnaseq_file_to_patient_mapping.csv\n")
cat("  3. data/processed/master_sample_mapping.csv\n")
cat("  4. data/processed/patient_data_availability.csv\n\n")

cat("Data files:\n")
cat("  1. data/raw/clinical/tcga_coad_clinical.csv\n")
cat("  2. data/raw/cnv/ (individual segment files)\n")
cat("  3. data/raw/rnaseq/gene_expression_counts.csv\n\n")

cat("NEXT STEPS:\n")
cat("1. Run Python preprocessing: python src/preprocess_with_mapping.py\n")
cat("2. The mapping files will ensure proper patient ID matching\n")
cat("=============================================================================\n")
