# -*- coding: utf-8 -*-


# ============================================================
# CELL 1 — Basic setup
# ============================================================
# Use a writable personal package library on Windows
# Allow up to 30 minutes for large GEO downloads
options(timeout = 1800)

# Use Windows-compatible binary downloads
options(download.file.method = "libcurl")
user_lib <- file.path(
  Sys.getenv("USERPROFILE"),
  "R", "win-library", "4.6"
)

dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(user_lib, .libPaths()))

cat("R package library:", .libPaths()[1], "\n")

options(stringsAsFactors = FALSE)

# Run this script from the local TRACER repository root.
data_dir <- file.path(getwd(), "data")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

cat("Working directory:", getwd(), "\n")
cat("R version:", R.version.string, "\n")

# ============================================================
# CELL 2 — Install/load packages
# ============================================================
# IMPORTANT:
# The authors' original script contains:
#     library(quantable)
#
# quantable is no longer available for this modern R environment.
# We therefore DO NOT install it. Instead, below we reproduce the
# robustscale implementation used by quantable.

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages(
    "BiocManager",
    repos = "https://cloud.r-project.org",
    lib = user_lib
  )
}
}

cran_pkgs <- c("tidyverse", "ggplot2")
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, repos = "https://cloud.r-project.org")
  }
}

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  BiocManager::install("GEOquery", ask = FALSE, update = FALSE)
}

if (!requireNamespace("sva", quietly = TRUE)) {
  BiocManager::install("sva", ask = FALSE, update = FALSE)
}

library(GEOquery)
library(tidyverse)
library(ggplot2)
library(sva)

cat("Packages loaded successfully.\n")

# ============================================================
# CELL 3 — Compatibility implementation of quantable::robustscale
# ============================================================

# This is a local compatibility implementation of the quantable
# robustscale behavior needed by preprocessing.R.
#
# Defaults are retained:
#   dim = 2
#   center = TRUE
#   scale = FALSE
#   preserveScale = TRUE
#
# The authors call robustscale(dataset, dim = 1), so rows/features
# are centered using their row medians.

robustscale <- function(data, dim = 2, center = TRUE, scale = FALSE,
                        preserveScale = TRUE) {

  data <- as.matrix(data)

  if (!dim %in% c(1, 2)) {
    stop("dim must be 1 or 2")
  }

  medians <- NULL

  if (center) {
    if (dim == 1) {
      medians <- apply(data, 1, median, na.rm = TRUE)
      data <- sweep(data, 1, medians, "-")
    } else {
      medians <- apply(data, 2, median, na.rm = TRUE)
      data <- sweep(data, 2, medians, "-")
    }
  }

  mads <- NULL

  if (scale) {
    if (dim == 1) {
      mads <- apply(data, 1, mad, na.rm = TRUE)
      if (preserveScale) {
        mads <- mads / mean(mads, na.rm = TRUE)
      }
      data <- sweep(data, 1, mads, "/")
    } else {
      mads <- apply(data, 2, mad, na.rm = TRUE)
      if (preserveScale) {
        mads <- mads / mean(mads, na.rm = TRUE)
      }
      data <- sweep(data, 2, mads, "/")
    }
  }

  list(
    data = data,
    medians = medians,
    mads = mads
  )
}

# Sanity check that the compatibility function exists.
stopifnot(is.function(robustscale))
cat("Local robustscale() compatibility function is ready.\n")

# ============================================================
# CELL 4 — Download GEO series-matrix files
# ============================================================

download_if_missing <- function(url, dest) {
  if (!file.exists(dest)) {
    message("Downloading: ", url)
    download.file(url, destfile = dest, mode = "wb", quiet = FALSE)
  }
  if (!file.exists(dest)) {
    stop("Download failed: ", dest)
  }
}

geo1 <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98320/matrix/GSE98320_series_matrix.txt.gz"
geo2 <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129166/matrix/GSE129166_series_matrix.txt.gz"

download_if_missing(geo1, file.path(data_dir, "GSE98320_series_matrix.txt.gz"))
download_if_missing(geo2, file.path(data_dir, "GSE129166_series_matrix.txt.gz"))

# The authors' script expects uncompressed .txt files.
gunzip_if_needed <- function(gzfile, txtfile) {
  if (!file.exists(txtfile)) {
    con_in <- gzfile(gzfile, "rb")
    con_out <- file(txtfile, "wb")
    repeat {
      buf <- readBin(con_in, what = "raw", n = 1024^2)
      if (length(buf) == 0) break
      writeBin(buf, con_out)
    }
    close(con_in)
    close(con_out)
  }
  stopifnot(file.exists(txtfile))
}

gunzip_if_needed(file.path(data_dir, "GSE98320_series_matrix.txt.gz"),
                 file.path(data_dir, "GSE98320_series_matrix.txt"))

gunzip_if_needed(file.path(data_dir, "GSE129166_series_matrix.txt.gz"),
                 file.path(data_dir, "GSE129166_series_matrix.txt"))

cat("GEO series-matrix files are ready.\n")

# ============================================================
# CELL 5 — Install / verify the exact Affymetrix NA36 annotation files
# ============================================================

primeview_file <- file.path(
  data_dir,
  "PrimeView.na36.annot.csv"
)

u133_file <- file.path(
  data_dir,
  "HG-U133_Plus_2.na36.annot.csv"
)

cat("\n")
cat("======================================================================\n")
cat("AFFYMETRIX NA36 ANNOTATION FILES\n")
cat("======================================================================\n")


# ------------------------------------------------------------
# 1. Check PrimeView annotation
# ------------------------------------------------------------

cat("\n[1/2] PrimeView.na36.annot.csv\n")

if (file.exists(primeview_file) &&
    file.info(primeview_file)$size > 1000) {

  cat("✓ Already exists\n")
  cat("  ", primeview_file, "\n", sep = "")

} else {

  stop(
    "PrimeView.na36.annot.csv is missing from:\n",
    data_dir
  )
}


# ------------------------------------------------------------
# 2. Check U133 Plus 2 annotation
# ------------------------------------------------------------

cat("\n[2/2] HG-U133_Plus_2.na36.annot.csv\n")

if (file.exists(u133_file) &&
    file.info(u133_file)$size > 1000) {

  cat("✓ Already exists\n")
  cat("  ", u133_file, "\n", sep = "")

} else {

  # Look for a locally supplied ZIP in the project's data folder.
  zip_candidates <- file.path(data_dir, c(
    "TFS-Assets_LSG_Support-Files_HG-U133_Plus_2-na36-annot-csv.zip",
    "HG-U133_Plus_2-na36-annot-csv.zip",
    "HG-U133_Plus_2.na36.annot.csv.zip"
  ))

  zip_candidates <- zip_candidates[file.exists(zip_candidates)]

  if (length(zip_candidates) == 0) {

    stop(
      "\nHG-U133_Plus_2.na36.annot.csv was not found.\n\n",
      "Place the annotation CSV or ZIP file in:\n",
      data_dir, "\n\n",
      "Expected file:\n",
      "TFS-Assets_LSG_Support-Files_HG-U133_Plus_2-na36-annot-csv.zip\n"
    )
  }

  u133_zip <- zip_candidates[1]

  cat("✓ ZIP found:\n")
  cat("  ", u133_zip, "\n", sep = "")

  cat("\nExtracting...\n")

  # Extract into a temporary directory first
  extract_dir <- file.path(
    tempdir(),
    "HG_U133_NA36"
  )

  dir.create(
    extract_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  unzip(
    u133_zip,
    exdir = extract_dir
  )

  # Find the exact CSV inside the extracted files
  extracted_csv <- list.files(
    extract_dir,
    pattern = "^HG-U133_Plus_2\\.na36\\.annot\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(extracted_csv) == 0) {

    stop(
      "\nThe ZIP was found, but HG-U133_Plus_2.na36.annot.csv\n",
      "was not found inside it.\n\n",
      "Files extracted were:\n",
      paste(
        list.files(
          extract_dir,
          recursive = TRUE,
          full.names = FALSE
        ),
        collapse = "\n"
      )
    )
  }

  # Copy the exact annotation file into the repository data folder
  file.copy(
    from = extracted_csv[1],
    to = u133_file,
    overwrite = TRUE
  )

  cat("\n✓ HG-U133_Plus_2.na36.annot.csv extracted successfully\n")
  cat("  ", u133_file, "\n", sep = "")
}


# ------------------------------------------------------------
# 3. Final verification
# ------------------------------------------------------------

cat("\n")
cat("======================================================================\n")
cat("FINAL VERIFICATION\n")
cat("======================================================================\n")

if (!file.exists(primeview_file)) {
  stop("PrimeView annotation verification failed.")
}

if (!file.exists(u133_file)) {
  stop("HG-U133_Plus_2 annotation verification failed.")
}

primeview_size <- file.info(primeview_file)$size
u133_size <- file.info(u133_file)$size

cat("\n✓ PrimeView.na36.annot.csv\n")
cat("  Size:", primeview_size, "bytes\n")

cat("\n✓ HG-U133_Plus_2.na36.annot.csv\n")
cat("  Size:", u133_size, "bytes\n")

cat("\n")
cat("======================================================================\n")
cat("PASS — BOTH NA36 ANNOTATION FILES ARE READY\n")
cat("======================================================================\n")

# ============================================================
# CELL 6 — Functions from authors' preprocessing.R
# ============================================================

library(GEOquery)
library(tidyverse)
library(ggplot2)
library(sva)

# ------------------------------------------------------------
# 1. Load expression data
# ------------------------------------------------------------

loadExpressionData <- function(filename) {

  start_pattern <- "!series_matrix_table_begin"
  end_pattern   <- "!series_matrix_table_end"

  GEO_lines <- readLines(filename, warn = FALSE)

  GEO_start <- grep(start_pattern, GEO_lines)
  GEO_end   <- grep(end_pattern, GEO_lines)

  if (length(GEO_start) != 1) {
    stop("Could not uniquely locate !series_matrix_table_begin")
  }

  if (length(GEO_end) != 1) {
    stop("Could not uniquely locate !series_matrix_table_end")
  }

  GEO_nrows <- GEO_end - GEO_start - 2

  GEO <- read.table(
    filename,
    header = TRUE,
    sep = "",
    skip = GEO_start,
    nrows = GEO_nrows,
    quote = "\"",
    comment.char = "",
    check.names = TRUE,
    stringsAsFactors = FALSE
  )

  GEO$ID_REF <- gsub('"', '', GEO$ID_REF)

  return(GEO)
}


# ------------------------------------------------------------
# 2. Load GEO sample metadata
#
# This follows the authors' intended structure:
#   - sample metadata are read from !Sample_title
#     through the line before !series_matrix_table_begin
#   - first field = metadata variable name
#   - remaining fields = sample values
#   - transpose so samples are rows
#
# The explicit parsing avoids the zero-row problem encountered
# with the original nrows-based implementation on GSE98320.
# ------------------------------------------------------------

loadMetaData <- function(filename) {

  GEO_lines <- readLines(filename, warn = FALSE)

  # Locate metadata block
  start_pattern <- "^!Sample_title"
  end_pattern   <- "^!series_matrix_table_begin"

  meta_start <- grep(start_pattern, GEO_lines)
  meta_end   <- grep(end_pattern, GEO_lines)

  if (length(meta_start) != 1) {
    stop(
      paste0(
        "Could not uniquely locate !Sample_title. ",
        "Found ", length(meta_start), " matches."
      )
    )
  }

  if (length(meta_end) != 1) {
    stop(
      paste0(
        "Could not uniquely locate !series_matrix_table_begin. ",
        "Found ", length(meta_end), " matches."
      )
    )
  }

  if (meta_end <= meta_start) {
    stop("Metadata block boundaries are invalid.")
  }

  # Extract all !Sample_* lines
  meta_lines <- GEO_lines[meta_start:(meta_end - 1)]

  if (length(meta_lines) == 0) {
    stop("No GEO sample metadata lines were found.")
  }

  # ----------------------------------------------------------
  # Parse GEO metadata.
  #
  # sep="" is intentional:
  # GEO values are quoted, so spaces inside quoted values are
  # preserved while whitespace separates fields.
  # ----------------------------------------------------------

  meta_df <- read.table(
    text = meta_lines,
    header = FALSE,
    sep = "",
    quote = "\"",
    fill = TRUE,
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (nrow(meta_df) == 0 || ncol(meta_df) < 2) {
    stop(
      paste0(
        "Metadata parsing failed: ",
        nrow(meta_df), " rows x ",
        ncol(meta_df), " columns."
      )
    )
  }

  # ----------------------------------------------------------
  # First column = metadata field names
  # Remaining columns = samples
  # ----------------------------------------------------------

  field_names <- meta_df[[1]]

  values <- meta_df[, -1, drop = FALSE]

  # Make field names syntactically valid and unique,
  # matching the behavior of the authors' code.
  field_names <- make.names(
    field_names,
    unique = TRUE
  )

  rownames(values) <- field_names

  # ----------------------------------------------------------
  # Transpose:
  #
  # before:
  #   metadata fields x samples
  #
  # after:
  #   samples x metadata fields
  # ----------------------------------------------------------

  meta_df <- as.data.frame(
    t(values),
    stringsAsFactors = FALSE,
    check.names = TRUE
  )

  # ----------------------------------------------------------
  # Confirm sample accession field exists
  # ----------------------------------------------------------

  if (!"X.Sample_geo_accession" %in% colnames(meta_df)) {

    cat("\nERROR: X.Sample_geo_accession was not found.\n\n")

    cat("Parsed metadata columns:\n")
    print(colnames(meta_df))

    cat("\nFirst metadata field names:\n")
    print(head(field_names, 20))

    stop("X.Sample_geo_accession was not found.")
  }

  # ----------------------------------------------------------
  # Use GEO accession as row names
  # This reproduces the authors' original behavior:
  #
  # rownames(meta_df) =
  #     make.names(meta_df$X.Sample_geo_accession, unique=TRUE)
  # ----------------------------------------------------------

  rownames(meta_df) <- make.names(
    meta_df$X.Sample_geo_accession,
    unique = TRUE
  )

  return(meta_df)
}


# ------------------------------------------------------------
# 3. Probe -> gene mapping and median aggregation
# ------------------------------------------------------------

matchAggregate <- function(expression, mapping, id_type) {

  expression$Probe.Set.ID <- expression$ID_REF

  expression_mapped <- left_join(
    expression,
    mapping,
    by = "Probe.Set.ID"
  )

  expression_aggre <- aggregate(
    subset(
      expression_mapped,
      select = -c(ID_REF, Probe.Set.ID)
    ),
    by = list(expression_mapped[[id_type]]),
    FUN = function(x) median(x)
  )

  names(expression_aggre)[
    names(expression_aggre) == "Group.1"
  ] <- id_type

  return(expression_aggre)
}


# ------------------------------------------------------------
# 4. Load probe annotation mapping
# ------------------------------------------------------------

getProbeMapping <- function(
  probe_annotation_file,
  identifier_type
) {

  probe_annot <- read.table(
    probe_annotation_file,
    header = TRUE,
    sep = ",",
    skip = 25,
    quote = "\"",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  probe_mapping <- probe_annot[
    ,
    c("Probe.Set.ID", identifier_type)
  ]

  probe_mapping <- separate_rows(
    probe_mapping,
    identifier_type,
    sep = " /// "
  )

  return(probe_mapping)
}


# ------------------------------------------------------------
# 5. Combine datasets using shared Entrez genes
# ------------------------------------------------------------

combineDataSets <- function(dataset1, dataset2) {

  shared.genes <- intersect(
    dataset1[["Entrez.Gene"]],
    dataset2[["Entrez.Gene"]]
  )

  dataset1 <- dataset1[
    dataset1[["Entrez.Gene"]] %in% shared.genes,
    ,
    drop = FALSE
  ]

  dataset2 <- dataset2[
    dataset2[["Entrez.Gene"]] %in% shared.genes,
    ,
    drop = FALSE
  ]

  rownames(dataset1) <- dataset1[["Entrez.Gene"]]
  rownames(dataset2) <- dataset2[["Entrez.Gene"]]

  combined.dataset <- cbind(
    dataset1,
    dataset2
  )

  combined.dataset <- combined.dataset[
    ,
    -which(
      names(combined.dataset) %in%
        c(
          "X",
          "Entrez.Gene",
          "ID_REF",
          "Probe.Set.ID"
        )
    ),
    drop = FALSE
  ]

  return(combined.dataset)
}


# ------------------------------------------------------------
# 6. ComBat + robust scaling
#
# quantable::robustscale() is not installed here, so the
# compatibility implementation below reproduces the behavior
# required by the authors' call:
#
#   robustscale(dataset, dim = 1)$data
#
# with center = TRUE and scale = FALSE.
# ------------------------------------------------------------

robustscale <- function(
  data,
  dim = 2,
  center = TRUE,
  scale = FALSE,
  preserveScale = TRUE
) {

  data <- as.matrix(data)

  if (dim == 1) {

    # Scale each column using its median
    if (center) {
      centers <- apply(
        data,
        2,
        median,
        na.rm = TRUE
      )

      data <- sweep(
        data,
        2,
        centers,
        FUN = "-"
      )
    }

    if (scale) {

      scales <- apply(
        data,
        2,
        function(x) {
          mad(
            x,
            center = 0,
            constant = 1,
            na.rm = TRUE
          )
        }
      )

      scales[scales == 0 | is.na(scales)] <- 1

      data <- sweep(
        data,
        2,
        scales,
        FUN = "/"
      )
    }

  } else {

    # Scale each row
    if (center) {
      centers <- apply(
        data,
        1,
        median,
        na.rm = TRUE
      )

      data <- sweep(
        data,
        1,
        centers,
        FUN = "-"
      )
    }

    if (scale) {

      scales <- apply(
        data,
        1,
        function(x) {
          mad(
            x,
            center = 0,
            constant = 1,
            na.rm = TRUE
          )
        }
      )

      scales[scales == 0 | is.na(scales)] <- 1

      data <- sweep(
        data,
        1,
        scales,
        FUN = "/"
      )
    }
  }

  return(
    list(
      data = data
    )
  )
}


# ------------------------------------------------------------
# 7. ComBat + robust scaling of each dataset separately
# ------------------------------------------------------------

normalizeScaleDatasets <- function(
  combined.dataset,
  batch.indication
) {

  combat.combined <- ComBat(
    dat = combined.dataset,
    batch = batch.indication,
    mod = NULL,
    par.prior = TRUE,
    prior.plots = FALSE
  )

  dataset.names <- unique(batch.indication)

  n.datasets <- length(dataset.names)

  datasets <- list()

  for (i in seq_len(n.datasets)) {

    dataset <- combat.combined[
      ,
      which(
        batch.indication == dataset.names[[i]]
      ),
      drop = FALSE
    ]

    dataset.scaled <- robustscale(
      dataset,
      dim = 1
    )$data

    datasets[[i]] <- dataset.scaled
  }

  return(datasets)
}


# ------------------------------------------------------------
# Cell 6 sanity check
# ------------------------------------------------------------

cat("Cell 6 loaded successfully.\n")
cat("Functions available:\n")
cat("  loadExpressionData()\n")
cat("  loadMetaData()\n")
cat("  matchAggregate()\n")
cat("  getProbeMapping()\n")
cat("  combineDataSets()\n")
cat("  robustscale()\n")
cat("  normalizeScaleDatasets()\n")

# ============================================================
# CELL 7 — LOAD ANNOTATION MAPPINGS — CORRECTED
# ============================================================

cat("============================================\n")
cat("CELL 7 — LOAD ANNOTATION MAPPINGS\n")
cat("============================================\n\n")

primeview_file <- file.path(data_dir, "PrimeView.na36.annot.csv")
hgu133plus2_file <- file.path(data_dir, "HG-U133_Plus_2.na36.annot.csv")

stopifnot(file.exists(primeview_file))
stopifnot(file.exists(hgu133plus2_file))


# ------------------------------------------------------------
# 1. Load PrimeView
# ------------------------------------------------------------

primeview_annot <- read.csv(
  "data/PrimeView.na36.annot.csv",
  comment.char = "#",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Standardize the probe ID column name
if ("Probe Set ID" %in% names(primeview_annot)) {
  names(primeview_annot)[
    names(primeview_annot) == "Probe Set ID"
  ] <- "ID"
}

cat("PrimeView dimensions:\n")
print(dim(primeview_annot))

cat("PrimeView columns:\n")
print(names(primeview_annot))

stopifnot("ID" %in% names(primeview_annot))


# ------------------------------------------------------------
# 2. Load historical HG-U133 Plus 2 NA36
# ------------------------------------------------------------
# The actual header is line 26, hence skip = 25.

hgu133plus2_annot <- read.csv(
  hgu133plus2_file,
  header = TRUE,
  skip = 25,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("\nHG-U133 Plus 2 annotation dimensions:\n")
print(dim(hgu133plus2_annot))


# ------------------------------------------------------------
# 3. Create PrimeView mapping
# ------------------------------------------------------------
# PrimeView uses "ID" for the probe identifier.

stopifnot("ID" %in% names(primeview_annot))
stopifnot("Entrez Gene" %in% names(primeview_annot))

primeview_entrez_mapping <- primeview_annot[, c(
  "ID",
  "Entrez Gene"
)]

names(primeview_entrez_mapping) <- c(
  "Probe.Set.ID",
  "Entrez.Gene"
)


# ------------------------------------------------------------
# 4. Create HG-U133 Plus 2 mapping
# ------------------------------------------------------------

stopifnot("Probe Set ID" %in% names(hgu133plus2_annot))
stopifnot("Entrez Gene" %in% names(hgu133plus2_annot))

hgu133plus2_entrez_mapping <- hgu133plus2_annot[, c(
  "Probe Set ID",
  "Entrez Gene"
)]

names(hgu133plus2_entrez_mapping) <- c(
  "Probe.Set.ID",
  "Entrez.Gene"
)


# ------------------------------------------------------------
# 5. Reproduce authors' separate_rows() behavior
# ------------------------------------------------------------

primeview_entrez_mapping <- primeview_entrez_mapping %>%
  tidyr::separate_rows(
    Entrez.Gene,
    sep = " /// "
  )

hgu133plus2_entrez_mapping <- hgu133plus2_entrez_mapping %>%
  tidyr::separate_rows(
    Entrez.Gene,
    sep = " /// "
  )


# ------------------------------------------------------------
# 6. Convert empty mappings to NA
# ------------------------------------------------------------

primeview_entrez_mapping$Entrez.Gene[
  trimws(primeview_entrez_mapping$Entrez.Gene) == ""
] <- NA

hgu133plus2_entrez_mapping$Entrez.Gene[
  trimws(hgu133plus2_entrez_mapping$Entrez.Gene) == ""
] <- NA


# ------------------------------------------------------------
# 7. Final verification
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MAPPING OBJECT CHECK\n")
cat("============================================\n\n")

cat(
  "primeview_entrez_mapping exists:",
  exists("primeview_entrez_mapping"),
  "\n"
)

cat(
  "hgu133plus2_entrez_mapping exists:",
  exists("hgu133plus2_entrez_mapping"),
  "\n\n"
)

cat("PrimeView mapping dimensions:\n")
print(dim(primeview_entrez_mapping))

cat("\nHG-U133 Plus 2 mapping dimensions:\n")
print(dim(hgu133plus2_entrez_mapping))

cat("\nPrimeView mapping preview:\n")
print(head(primeview_entrez_mapping))

cat("\nHG-U133 Plus 2 mapping preview:\n")
print(head(hgu133plus2_entrez_mapping))

cat("\n============================================\n")
cat("✓ CELL 7 COMPLETED SUCCESSFULLY\n")
cat("============================================\n")

# ============================================================
# CELL 8 — Load expression and metadata
# ============================================================

GSE98320 <- loadExpressionData(
  file.path(data_dir, "GSE98320_series_matrix.txt")
)

GSE129166 <- loadExpressionData(
  file.path(data_dir, "GSE129166_series_matrix.txt")
)

GSE98320_meta <- loadMetaData(
  file.path(data_dir, "GSE98320_series_matrix.txt")
)

GSE129166_meta <- loadMetaData(
  file.path(data_dir, "GSE129166_series_matrix.txt")
)

cat("GSE98320 expression:", nrow(GSE98320), "probes x",
    ncol(GSE98320) - 1, "samples\n")

cat("GSE129166 expression:", nrow(GSE129166), "probes x",
    ncol(GSE129166) - 1, "samples\n")

cat("GSE98320 metadata dimensions:\n")
print(dim(GSE98320_meta))

cat("\nFirst metadata columns:\n")
print(colnames(GSE98320_meta)[1:10])

cat("\nSample accession examples:\n")
print(head(GSE98320_meta$X.Sample_geo_accession))

cat("\nCluster values:\n")
print(table(GSE98320_meta$X.Sample_characteristics_ch1.1, useNA = "ifany"))

# ============================================================
# CELL 9 — Reproduce the authors' sample labels exactly
#         SELF-CONTAINED VERSION
# ============================================================

cat("============================================\n")
cat("CELL 9 — AUTHOR LABELING\n")
cat("============================================\n")


# ------------------------------------------------------------
# SAFETY CHECK
# ------------------------------------------------------------
# Cell 8 should have created GSE98320_meta with 1208 rows.
# If it is empty/stale, reload it using loadMetaData().
# ------------------------------------------------------------

if (
  !exists("GSE98320_meta") ||
  nrow(GSE98320_meta) == 0
) {

  cat("\nGSE98320_meta is empty or does not exist.\n")
  cat("Reloading GSE98320 metadata...\n\n")

  GSE98320_meta <- loadMetaData(
    GSE98320_file
  )
}


if (
  !exists("GSE129166_meta") ||
  nrow(GSE129166_meta) == 0
) {

  cat("\nGSE129166_meta is empty or does not exist.\n")
  cat("Reloading GSE129166 metadata...\n\n")

  GSE129166_meta <- loadMetaData(
    GSE129166_file
  )
}


# ------------------------------------------------------------
# CHECK METADATA BEFORE LABELING
# ------------------------------------------------------------

cat("GSE98320 metadata dimensions:\n")
print(dim(GSE98320_meta))

cat("\nGSE129166 metadata dimensions:\n")
print(dim(GSE129166_meta))


# ------------------------------------------------------------
# IMPORTANT:
# Your GSE98320 metadata uses:
#
#   "archetype cluster: 1"
#   "archetype cluster: 2"
#   ...
#
# rather than the wording used in the paper/repository code.
#
# We therefore use the actual values in this GEO file while
# preserving the authors' cluster -> diagnosis mapping:
#
#   cluster 1 -> NR
#   cluster 2 -> TCMR
#   cluster 3 -> excluded
#   cluster 4 -> ABMR
#   cluster 5 -> ABMR
#   cluster 6 -> ABMR
# ------------------------------------------------------------


# Identify the actual cluster field
cluster_column <- "X.Sample_characteristics_ch1.1"

if (!cluster_column %in% colnames(GSE98320_meta)) {

  cat("\nAvailable GSE98320 metadata columns:\n")
  print(colnames(GSE98320_meta))

  stop(
    paste0(
      "Required cluster column not found: ",
      cluster_column
    )
  )
}


# ------------------------------------------------------------
# Inspect cluster values
# ------------------------------------------------------------

cat("\nGSE98320 cluster distribution BEFORE labeling:\n")

print(
  table(
    GSE98320_meta[[cluster_column]],
    useNA = "ifany"
  )
)


# ------------------------------------------------------------
# AUTHOR CLUSTER -> DIAGNOSIS MAPPING
# ------------------------------------------------------------

GSE98320_meta$Label <- with(
  GSE98320_meta,

  ifelse(
    X.Sample_characteristics_ch1.1 ==
      "archetype cluster: 1",

    "NR",

    ifelse(
      X.Sample_characteristics_ch1.1 ==
        "archetype cluster: 4" |

      X.Sample_characteristics_ch1.1 ==
        "archetype cluster: 5" |

      X.Sample_characteristics_ch1.1 ==
        "archetype cluster: 6",

      "ABMR",

      ifelse(
        X.Sample_characteristics_ch1.1 ==
          "archetype cluster: 2",

        "TCMR",

        ""
      )
    )
  )
)


# ------------------------------------------------------------
# CHECK LABELS BEFORE FILTERING
# ------------------------------------------------------------

cat("\nGSE98320 labels BEFORE filtering:\n")

print(
  table(
    GSE98320_meta$Label,
    useNA = "ifany"
  )
)


cat("\nGSE98320 samples BEFORE filtering:\n")
print(nrow(GSE98320_meta))


# ------------------------------------------------------------
# Remove cluster 3 / unclassified samples
# ------------------------------------------------------------

GSE98320_meta <- GSE98320_meta[
  GSE98320_meta$Label %in%
    c("NR", "ABMR", "TCMR"),
  ,
  drop = FALSE
]


# ------------------------------------------------------------
# GSE98320 FINAL CHECK
# ------------------------------------------------------------

cat("\nGSE98320 samples AFTER filtering:\n")
print(nrow(GSE98320_meta))

cat("\nGSE98320 FINAL CLASS DISTRIBUTION:\n")

print(
  table(
    GSE98320_meta$Label
  )
)


# ============================================================
# GSE129166
# ============================================================

# ------------------------------------------------------------
# Keep only kidney allograft biopsy samples
# ------------------------------------------------------------

GSE129166_meta <- GSE129166_meta[
  GSE129166_meta$X.Sample_characteristics_ch1 ==
    "tissue: kidney allograft biopsy",
  ,
  drop = FALSE
]


# ------------------------------------------------------------
# Authors' GSE129166 labeling
# ------------------------------------------------------------

GSE129166_meta$Label <- with(
  GSE129166_meta,

  ifelse(

    X.Sample_characteristics_ch1.1 ==
      "tcmr (no: 0_borderline:1_TCMR:2): 0" &

    X.Sample_characteristics_ch1.2 ==
      "abmr (no: 0_Yes:1): 0",

    "NR",

    ifelse(

      X.Sample_characteristics_ch1.1 ==
        "tcmr (no: 0_borderline:1_TCMR:2): 0" &

      X.Sample_characteristics_ch1.2 ==
        "abmr (no: 0_Yes:1): 1",

      "ABMR",

      ifelse(

        X.Sample_characteristics_ch1.1 ==
          "tcmr (no: 0_borderline:1_TCMR:2): 2" &

        X.Sample_characteristics_ch1.2 ==
          "abmr (no: 0_Yes:1): 0",

        "TCMR",

        ""
      )
    )
  )
)


# ------------------------------------------------------------
# Keep only valid diagnostic classes
# ------------------------------------------------------------

GSE129166_meta <- GSE129166_meta[
  GSE129166_meta$Label %in%
    c("NR", "ABMR", "TCMR"),
  ,
  drop = FALSE
]


# ============================================================
# FINAL OUTPUT
# ============================================================

cat("\n============================================\n")
cat("FINAL LABEL CHECK\n")
cat("============================================\n")


cat("\nGSE98320:\n")
cat(
  "Samples retained:",
  nrow(GSE98320_meta),
  "\n"
)

print(
  table(
    GSE98320_meta$Label
  )
)


cat("\nGSE129166:\n")
cat(
  "Samples retained:",
  nrow(GSE129166_meta),
  "\n"
)

print(
  table(
    GSE129166_meta$Label
  )
)


# ============================================================
# HARD REPRODUCTION CHECKS
# ============================================================

# Training cohort
stopifnot(
  nrow(GSE98320_meta) == 1181
)

stopifnot(
  identical(
    as.integer(
      table(GSE98320_meta$Label)[
        c("NR", "ABMR", "TCMR")
      ]
    ),
    c(774L, 326L, 81L)
  )
)


# External validation cohort
stopifnot(
  nrow(GSE129166_meta) == 77
)

stopifnot(
  identical(
    as.integer(
      table(GSE129166_meta$Label)[
        c("NR", "ABMR", "TCMR")
      ]
    ),
    c(60L, 15L, 2L)
  )
)


cat("\n============================================\n")
cat("✓ CELL 9 COMPLETED SUCCESSFULLY\n")
cat("============================================\n")

cat("GSE98320: 1181 samples\n")
cat("  NR   =", 774, "\n")
cat("  ABMR =", 326, "\n")
cat("  TCMR =", 81, "\n")

cat("\nGSE129166: 77 samples\n")
cat("  NR   =", 60, "\n")
cat("  ABMR =", 15, "\n")
cat("  TCMR =", 2, "\n")

# ============================================================
# CELL 10 — Save phenotype files exactly as authors do
# ============================================================

GSE98320_pheno <- data.frame(
  Sample_id = rownames(GSE98320_meta),
  Label = GSE98320_meta$Label
)

GSE129166_pheno <- data.frame(
  Sample_id = rownames(GSE129166_meta),
  Label = GSE129166_meta$Label
)

write.table(
  GSE98320_pheno,
  file = file.path(data_dir, "GSE98320.phenotype.csv"),
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE,
  sep = ","
)

write.table(
  GSE129166_pheno,
  file = file.path(data_dir, "GSE129166.phenotype.csv"),
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE,
  sep = ","
)

cat("Phenotype files written.\n")

# ============================================================
# CELL 11 — Filter expression to the selected phenotypes
# ============================================================

GSE129166_biopsies <- GSE129166[
  ,
  colnames(GSE129166) %in%
    c(GSE129166_pheno$Sample_id, "ID_REF")
]

GSE98320 <- GSE98320[
  ,
  colnames(GSE98320) %in%
    c(GSE98320_pheno$Sample_id, "ID_REF")
]

cat("Filtered GSE98320:", nrow(GSE98320), "probes x",
    ncol(GSE98320) - 1, "samples\n")

cat("Filtered GSE129166 biopsies:", nrow(GSE129166_biopsies),
    "probes x", ncol(GSE129166_biopsies) - 1, "samples\n")

cat("PrimeView mapping exists:", exists("primeview_entrez_mapping"), "\n")
cat("U133 mapping exists:", exists("u133_entrez_mapping"), "\n")

if (exists("primeview_entrez_mapping")) {
  cat("PrimeView mapping dimensions:", dim(primeview_entrez_mapping), "\n")
}

if (exists("u133_entrez_mapping")) {
  cat("U133 mapping dimensions:", dim(u133_entrez_mapping), "\n")
}

# ============================================================
# DIAGNOSTIC — Annotation files and mapping objects
# ============================================================

cat("Working directory:\n")
print(getwd())

cat("\nData directory exists:", dir.exists(data_dir), "\n")

cat("\nAnnotation files:\n")
print(list.files(
  data_dir,
  pattern = "annot\\.csv$",
  full.names = TRUE
))

cat("\nExpected files:\n")
cat(
  "PrimeView: ",
  file.exists(file.path(data_dir, "PrimeView.na36.annot.csv")),
  "\n"
)

cat(
  "HG-U133 Plus 2: ",
  file.exists(file.path(data_dir, "HG-U133_Plus_2.na36.annot.csv")),
  "\n"
)

cat("\nMapping objects:\n")
cat(
  "primeview_entrez_mapping: ",
  exists("primeview_entrez_mapping"),
  "\n"
)

cat(
  "hgu133plus2_entrez_mapping: ",
  exists("hgu133plus2_entrez_mapping"),
  "\n"
)

# ============================================================
# CELL 12 — Probe -> Entrez mapping and median aggregation
# ============================================================

GSE98320_aggre <- matchAggregate(
  GSE98320,
  primeview_entrez_mapping,
  "Entrez.Gene"
)

GSE129166_biopsies_aggre <- matchAggregate(
  GSE129166_biopsies,
  hgu133plus2_entrez_mapping,
  "Entrez.Gene"
)

cat("Aggregated GSE98320 genes:", nrow(GSE98320_aggre), "\n")
cat("Aggregated GSE129166 genes:", nrow(GSE129166_biopsies_aggre), "\n")

# ============================================================
# CELL 12 CHECKPOINT — SAVE AGGREGATED DATA
# ============================================================

dir.create("data/corrected", recursive = TRUE, showWarnings = FALSE)

saveRDS(
  list(
    GSE98320_aggre = GSE98320_aggre,
    GSE129166_biopsies_aggre = GSE129166_biopsies_aggre,
    GSE98320_pheno = GSE98320_pheno,
    GSE129166_pheno = GSE129166_pheno
  ),
  file = "data/corrected/cell12_checkpoint.rds",
  compress = TRUE
)

cat("\nCHECKPOINT SAVED SUCCESSFULLY\n")

cat("\n========== AGGREGATION DIMENSIONS ==========\n")
print(dim(GSE98320_aggre))
print(dim(GSE129166_biopsies_aggre))

cat("\nFirst training row names:\n")
print(head(rownames(GSE98320_aggre)))

cat("\nFirst training column names:\n")
print(head(colnames(GSE98320_aggre)))



# ============================================================
# CELL 13 — CORRECT GENE ALIGNMENT (NO COMBAT)
# ============================================================

dir.create("data/corrected", recursive = TRUE, showWarnings = FALSE)

# Convert matchAggregate output into a genes x samples matrix
prepare_gene_matrix <- function(df, dataset_name) {

  if (!"Entrez.Gene" %in% colnames(df)) {
    stop(dataset_name, ": Entrez.Gene column not found.")
  }

  gene_ids <- trimws(as.character(df[["Entrez.Gene"]]))

  # Check for invalid or duplicate gene IDs
  valid <- !is.na(gene_ids) &
    nzchar(gene_ids) &
    toupper(gene_ids) != "NA" &
    gene_ids != "---"

  if (!all(valid)) {
  cat(dataset_name, ": removing ", sum(!valid),
      " rows with invalid Entrez IDs\n", sep = "")

  print(df[!valid, 1:min(4, ncol(df)), drop = FALSE])

  df <- df[valid, , drop = FALSE]
  gene_ids <- gene_ids[valid]
}

  if (anyDuplicated(gene_ids)) {
    stop(
      dataset_name,
      ": duplicate Entrez IDs remain after aggregation. ",
      "Check matchAggregate() before continuing."
    )
  }
  cat("\n", dataset_name, " — non-gene columns:\n")
print(tail(colnames(df), 10))
  expression_columns <- setdiff(
    colnames(df),
    "Entrez.Gene"
  )

  expression_df <- df[, expression_columns, drop = FALSE]

  # Ensure expression columns contain numeric data
  if (!all(vapply(expression_df, is.numeric, logical(1)))) {
    stop(
      dataset_name,
      ": some expression columns are not numeric."
    )
  }

  expression_matrix <- as.matrix(expression_df)
  rownames(expression_matrix) <- gene_ids

  cat(
    dataset_name, ": ",
    nrow(expression_matrix), " genes x ",
    ncol(expression_matrix), " samples\n",
    sep = ""
  )

  return(expression_matrix)
}

train_genes <- prepare_gene_matrix(
  GSE98320_aggre,
  "GSE98320"
)

test_genes <- prepare_gene_matrix(
  GSE129166_biopsies_aggre,
  "GSE129166"
)

# Find actual shared Entrez IDs
common_genes <- intersect(
  rownames(train_genes),
  rownames(test_genes)
)

cat("Shared Entrez genes:", length(common_genes), "\n")

if (length(common_genes) == 0) {
  stop("No shared Entrez genes found.")
}

# Align gene order across datasets
train_genes <- train_genes[
  common_genes, , drop = FALSE
]

test_genes <- test_genes[
  common_genes, , drop = FALSE
]

# Transpose: samples x genes
train_matrix <- t(train_genes)
test_matrix <- t(test_genes)

stopifnot(
  identical(colnames(train_matrix), colnames(test_matrix)),
  !anyDuplicated(rownames(train_matrix)),
  !anyDuplicated(rownames(test_matrix)),
  !anyDuplicated(colnames(train_matrix))
)

cat("\n========== CELL 13 RESULTS ==========\n")
cat("Training:", dim(train_matrix), "\n")
cat("External:", dim(test_matrix), "\n")

cat("\nFirst gene IDs:\n")
print(head(colnames(train_matrix), 10))

cat("\nFirst training sample IDs:\n")
print(head(rownames(train_matrix), 10))

cat("\nFirst external sample IDs:\n")
print(head(rownames(test_matrix), 10))

cat("\nCELL 13 COMPLETED SUCCESSFULLY\n")


# ============================================================
# CELL 14 — Read predefined B-HOT+ gene mapping
# ============================================================

# This file was used by your original preprocessing script.
# It may need to be restored/downloaded if it is not present.
mapping_candidates <- c(
  file.path(data_dir, "BHOT_plus_entrez_mapping.csv")
)

mapping_found <- mapping_candidates[
  file.exists(mapping_candidates)
]

if (length(mapping_found) == 0) {
  stop(
    "B-HOT+ mapping file not found. ",
    "Restore BHOT_plus_entrez_mapping.csv from the ",
    "original preprocessing resources before continuing."
  )
}

mapping_path <- mapping_found[1]

bhot_map <- read.csv(
  mapping_path,
  header = TRUE,
  sep = ";",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!"Entrez Gene" %in% names(bhot_map)) {
  stop(
    "Missing 'Entrez Gene' column. Found: ",
    paste(names(bhot_map), collapse = ", ")
  )
}

bhot_ids <- trimws(as.character(
  bhot_map[["Entrez Gene"]]
))

bhot_ids <- unique(bhot_ids[
  !is.na(bhot_ids) &
  nzchar(bhot_ids) &
  toupper(bhot_ids) != "NA" &
  bhot_ids != "---"
])

cat("Mapped B-HOT+ gene IDs:", length(bhot_ids), "\n")


# ============================================================
# CELL 15 — Filter to common B-HOT+ genes
# ============================================================

# Match Entrez IDs without altering actual matrix column names.
# Numeric Entrez IDs can sometimes be prefixed with X by R.
normalize_entrez <- function(ids) {
  ids <- trimws(as.character(ids))
  sub("^X(?=[0-9]+$)", "", ids, perl = TRUE)
}

train_ids <- normalize_entrez(colnames(train_matrix))
test_ids <- normalize_entrez(colnames(test_matrix))

stopifnot(
  identical(train_ids, test_ids),
  !anyDuplicated(train_ids)
)

selected_ids <- bhot_ids[
  bhot_ids %in% train_ids
]

cat("Common B-HOT+ genes:", length(selected_ids), "\n")

missing_ids <- setdiff(bhot_ids, train_ids)

cat("Missing B-HOT+ genes:", length(missing_ids), "\n")

if (length(missing_ids) > 0) {
  print(missing_ids)
}

if (length(selected_ids) != 767) {
  stop(
    "Expected 767 B-HOT+ genes from the original experiment, ",
    "but found ", length(selected_ids),
    ". Check the mapping and aggregation before proceeding."
  )
}

feature_positions <- match(selected_ids, train_ids)

train_bhot <- train_matrix[
  , feature_positions, drop = FALSE
]

test_bhot <- test_matrix[
  , feature_positions, drop = FALSE
]

colnames(train_bhot) <- selected_ids
colnames(test_bhot) <- selected_ids

stopifnot(
  identical(colnames(train_bhot), colnames(test_bhot))
)


# ============================================================
# CELL 16 — Align samples and attach diagnosis labels
# ============================================================

stopifnot(
  all(c("Sample_id", "Label") %in% names(GSE98320_pheno)),
  all(c("Sample_id", "Label") %in% names(GSE129166_pheno))
)

train_sample_ids <- as.character(GSE98320_pheno$Sample_id)
test_sample_ids <- as.character(GSE129166_pheno$Sample_id)

stopifnot(
  !anyDuplicated(train_sample_ids),
  !anyDuplicated(test_sample_ids),
  all(train_sample_ids %in% rownames(train_bhot)),
  all(test_sample_ids %in% rownames(test_bhot))
)

# Match sample order to phenotype metadata.
train_bhot <- train_bhot[
  train_sample_ids, , drop = FALSE
]

test_bhot <- test_bhot[
  test_sample_ids, , drop = FALSE
]

train_labels <- as.character(GSE98320_pheno$Label)
test_labels <- as.character(GSE129166_pheno$Label)

stopifnot(
  !anyNA(train_labels),
  !anyNA(test_labels),
  all(train_labels %in% c("NR", "ABMR", "TCMR")),
  all(test_labels %in% c("NR", "ABMR", "TCMR"))
)

train_out <- data.frame(
  sample_id = train_sample_ids,
  diagnosis = train_labels,
  train_bhot,
  check.names = FALSE
)

test_out <- data.frame(
  sample_id = test_sample_ids,
  diagnosis = test_labels,
  test_bhot,
  check.names = FALSE
)


# ============================================================
# CELL 17 — Save leakage-free, pre-ComBat datasets
# ============================================================

write.csv(
  train_out,
  "data/corrected/GSE98320_precombat.csv",
  row.names = FALSE
)

write.csv(
  test_out,
  "data/corrected/GSE129166_precombat.csv",
  row.names = FALSE
)

cat("\nFiles saved successfully.\n")


# ============================================================
# CELL 18 — Final validation
# ============================================================

cat("\n========== DATA VALIDATION ==========\n")

cat("Training dimensions:", dim(train_out), "\n")
cat("External dimensions:", dim(test_out), "\n")

cat("\nTraining class distribution:\n")
print(table(train_out$diagnosis))

cat("\nExternal class distribution:\n")
print(table(test_out$diagnosis))

cat("\nMissing expression values:\n")
cat(
  "Training:",
  sum(is.na(train_bhot)),
  "\n"
)
cat(
  "External:",
  sum(is.na(test_bhot)),
  "\n"
)

stopifnot(
  nrow(train_out) == 1181,
  nrow(test_out) == 77,
  ncol(train_out) == 769,
  ncol(test_out) == 769,
  identical(names(train_out), names(test_out))
)

cat("\nPASS: Pre-ComBat datasets generated.\n")
cat("No joint ComBat or scaling was applied.\n")
cat("Next: leakage-free model evaluation.\n")
