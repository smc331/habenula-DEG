suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# ---- Paths (edit if needed) ----
gene_counts_rdata <- "R_analysis/RData_files/gene_counts.RData"
metadata_csv      <- "metadata.csv"

# Optional: exclude known outlier (set FALSE to keep it)
exclude_outlier <- TRUE
outlier_id <- "BPD_REP5"

# ---- Load ----
stopifnot(file.exists(gene_counts_rdata))
load(gene_counts_rdata)   # expects object: gene_counts
stopifnot(exists("gene_counts"))

metadata <- read_csv(metadata_csv, show_col_types = FALSE)

stopifnot(all(c("sample_id","group","sex") %in% names(metadata)))
stopifnot(all(c("gene_id","gene_name") %in% names(gene_counts)))

# ---- Build counts matrix ----
counts <- gene_counts
rownames(counts) <- counts$gene_id
counts <- counts[, setdiff(names(counts), c("gene_id","gene_name")), drop = FALSE]

# Ensure sample order matches metadata
metadata <- metadata %>%
  mutate(
    sampleID = sample_id,
    group    = factor(group, levels = c("CON","MDD","BPD")),
    sex      = factor(sex, levels = c("F","M")),
    MoodGroup = factor(ifelse(group %in% c("MDD","BPD"), "Mood", "CON"),
                       levels = c("CON","Mood")),
    is_outlier = (sampleID == outlier_id)
  )

# Keep only shared samples (robust to partial overlap)
keep_samples <- intersect(colnames(counts), metadata$sampleID)
counts <- counts[, keep_samples, drop = FALSE]
metadata <- metadata %>% filter(sampleID %in% keep_samples)

# Reorder metadata to match count columns
metadata <- metadata[match(colnames(counts), metadata$sampleID), ]
stopifnot(all(metadata$sampleID == colnames(counts)))

# Drop outlier if requested
if (exclude_outlier) {
  keep <- !metadata$is_outlier
  metadata <- metadata[keep, , drop = FALSE]
  counts <- counts[, metadata$sampleID, drop = FALSE]
}

# DESeq2 needs integer counts
counts <- round(as.matrix(counts))
storage.mode(counts) <- "integer"

# Basic sanity
stopifnot(all(!is.na(counts)))
stopifnot(all(counts >= 0))

dir.create("derived", showWarnings = FALSE)
saveRDS(list(counts = counts, metadata = metadata), "derived/deg_inputs.rds")
message("Saved: derived/deg_inputs.rds")
