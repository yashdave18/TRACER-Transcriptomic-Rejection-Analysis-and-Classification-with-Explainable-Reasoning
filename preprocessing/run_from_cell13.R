# ============================================================
# LOAD CHECKPOINT — SKIP CELLS 1–12
# ============================================================

checkpoint_path <- "data/corrected/cell12_checkpoint.rds"

if (!file.exists(checkpoint_path)) {
  stop("Checkpoint not found. Run the main script through Cell 12 first.")
}

checkpoint <- readRDS(checkpoint_path)
list2env(checkpoint, envir = .GlobalEnv)

cat("CHECKPOINT LOADED SUCCESSFULLY\n")


# ============================================================
# CELL 13 — INSPECT AND ALIGN GENE MATRICES
# ============================================================

prepare_gene_matrix <- function(df, dataset_name, expected_samples) {

  cat("\n==========", dataset_name, "==========\n")

  cat("Original dimensions:\n")
  print(dim(df))

  cat("Last 10 column names:\n")
  print(tail(colnames(df), 10))

  if (!"Entrez.Gene" %in% colnames(df)) {
    stop("Entrez.Gene column not found.")
  }

  gene_ids <- trimws(as.character(df[["Entrez.Gene"]]))

  valid <- !is.na(gene_ids) &
    nzchar(gene_ids) &
    toupper(gene_ids) != "NA" &
    gene_ids != "---"

  if (!all(valid)) {
    cat("Removing", sum(!valid), "invalid gene ID rows:\n")
    print(df[!valid, 1:min(4, ncol(df)), drop = FALSE])

    df <- df[valid, , drop = FALSE]
    gene_ids <- gene_ids[valid]
  }

  if (anyDuplicated(gene_ids)) {
    stop(dataset_name, ": duplicate Entrez gene IDs found.")
  }

  # Select only genuine GEO sample columns
  sample_columns <- grep(
    "^GSM[0-9]+$",
    colnames(df),
    value = TRUE
  )

  cat("GEO sample columns found:", length(sample_columns), "\n")

  non_sample_columns <- setdiff(
    colnames(df),
    c("Entrez.Gene", sample_columns)
  )

  cat("Other columns:\n")
  print(non_sample_columns)

  if (length(sample_columns) != expected_samples) {
    stop(
      dataset_name,
      ": expected ", expected_samples,
      " samples, found ", length(sample_columns),
      ". Check the sample selection before proceeding."
    )
  }

  expression_df <- df[, sample_columns, drop = FALSE]

  if (!all(vapply(expression_df, is.numeric, logical(1)))) {
    stop(dataset_name, ": non-numeric expression columns found.")
  }

  mat <- as.matrix(expression_df)
  rownames(mat) <- gene_ids

  cat("Corrected dimensions:", dim(mat), "\n")

  return(mat)
}


train_genes <- prepare_gene_matrix(
  GSE98320_aggre,
  "GSE98320",
  1181
)

test_genes <- prepare_gene_matrix(
  GSE129166_biopsies_aggre,
  "GSE129166",
  77
)


# ============================================================
# ALIGN SHARED ENTREZ GENES
# ============================================================

common_genes <- intersect(
  rownames(train_genes),
  rownames(test_genes)
)

cat("\nShared Entrez genes:", length(common_genes), "\n")

if (length(common_genes) == 0) {
  stop("No shared genes found.")
}

train_matrix <- t(train_genes[common_genes, , drop = FALSE])
test_matrix <- t(test_genes[common_genes, , drop = FALSE])

stopifnot(
  identical(colnames(train_matrix), colnames(test_matrix)),
  !anyDuplicated(rownames(train_matrix)),
  !anyDuplicated(rownames(test_matrix)),
  !anyDuplicated(colnames(train_matrix))
)

cat("\n========== FINAL DIMENSIONS ==========\n")
cat("Training:", nrow(train_matrix), "samples x",
    ncol(train_matrix), "genes\n")

cat("External:", nrow(test_matrix), "samples x",
    ncol(test_matrix), "genes\n")

cat("\nCELL 13 COMPLETED SUCCESSFULLY\n")

# ============================================================
# CELL 14 — SELECT ORIGINAL B-HOT+ FEATURE PANEL
# ============================================================

original_data <- read.csv(
  "data/GSE98320.csv",
  nrows = 1,
  check.names = FALSE
)

panel_genes <- setdiff(
  colnames(original_data),
  c("sample_id", "Sample_id", "diagnosis", "Diagnosis")
)

# Remove an R-generated X prefix only when it maps to a gene ID
panel_genes <- ifelse(
  grepl("^X[0-9]+$", panel_genes),
  sub("^X", "", panel_genes),
  panel_genes
)

panel_genes <- unique(panel_genes)

cat("Original panel genes:", length(panel_genes), "\n")

missing_genes <- setdiff(panel_genes, colnames(train_matrix))

cat("Panel genes missing from aligned matrices:",
    length(missing_genes), "\n")

if (length(missing_genes) > 0) {
  print(head(missing_genes, 20))
  stop("Some predefined panel genes are missing. Inspect before proceeding.")
}

train_final <- train_matrix[, panel_genes, drop = FALSE]
test_final <- test_matrix[, panel_genes, drop = FALSE]

stopifnot(
  identical(colnames(train_final), colnames(test_final))
)

cat("Training final dimensions:", dim(train_final), "\n")
cat("External final dimensions:", dim(test_final), "\n")

cat("CELL 14 COMPLETED SUCCESSFULLY\n")

# ============================================================
# CELL 15 — ALIGN LABELS AND EXPORT LEAKAGE-FREE DATA
# ============================================================

cat("\n========== CELL 15 ==========\n")

cat("Training phenotype columns:\n")
print(colnames(GSE98320_pheno))

cat("External phenotype columns:\n")
print(colnames(GSE129166_pheno))

# Identify the sample ID and diagnosis columns
prepare_labels <- function(pheno, matrix_samples, dataset_name) {

  sample_col <- intersect(
    c("Sample_id", "sample_id", "Sample_ID"),
    colnames(pheno)
  )

  diagnosis_col <- intersect(
  c("Label", "diagnosis", "Diagnosis", "diagnosis_group"),
  colnames(pheno)
)

  if (length(sample_col) != 1 || length(diagnosis_col) != 1) {
    stop(
      dataset_name,
      ": Cannot identify sample ID or diagnosis column. ",
      "Inspect phenotype column names printed above."
    )
  }

  ids <- as.character(pheno[[sample_col]])
  labels <- as.character(pheno[[diagnosis_col]])

  if (anyDuplicated(ids)) {
    stop(dataset_name, ": duplicate phenotype sample IDs.")
  }

  indices <- match(matrix_samples, ids)

  if (anyNA(indices)) {
    stop(
      dataset_name,
      ": ", sum(is.na(indices)),
      " expression samples have no phenotype match."
    )
  }

  aligned_labels <- labels[indices]

  if (anyNA(aligned_labels) || any(!nzchar(trimws(aligned_labels)))) {
    stop(dataset_name, ": missing diagnosis labels.")
  }

  return(aligned_labels)
}

train_labels <- prepare_labels(
  GSE98320_pheno,
  rownames(train_final),
  "GSE98320"
)

test_labels <- prepare_labels(
  GSE129166_pheno,
  rownames(test_final),
  "GSE129166"
)

cat("\nTraining class distribution:\n")
print(table(train_labels))

cat("\nExternal class distribution:\n")
print(table(test_labels))

# Export raw, aligned expression values without joint ComBat
train_export <- data.frame(
  sample_id = rownames(train_final),
  train_final,
  diagnosis = train_labels,
  check.names = FALSE
)

test_export <- data.frame(
  sample_id = rownames(test_final),
  test_final,
  diagnosis = test_labels,
  check.names = FALSE
)

dir.create("data/corrected", recursive = TRUE, showWarnings = FALSE)

write.csv(
  train_export,
  "data/corrected/GSE98320_no_combat.csv",
  row.names = FALSE
)

write.csv(
  test_export,
  "data/corrected/GSE129166_no_combat.csv",
  row.names = FALSE
)

cat("\nCELL 15 COMPLETED SUCCESSFULLY\n")
cat("Leakage-free input CSV files exported.\n")