suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(readr)
})

inputs <- readRDS("derived/deg_inputs.rds")
counts <- inputs$counts
md     <- inputs$metadata

dir.create("results/DEG", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1) Diagnosis contrasts (design = ~ group)
# ------------------------------------------------------------
dds_group <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = md,
  design    = ~ group
)

# Filter: keep genes with >=10 total counts (as you specified)
keep <- rowSums(counts(dds_group)) >= 10
dds_group <- dds_group[keep, ]

# Set reference level for clear contrasts
dds_group$group <- relevel(dds_group$group, ref = "CON")

dds_group <- DESeq(dds_group)

# Helper to save results
save_res <- function(res, out_csv) {
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- res_df %>% relocate(gene_id)
  write_csv(res_df, out_csv)
}

# MDD vs CON
res_mdd_con <- results(dds_group, contrast = c("group","MDD","CON"))
save_res(res_mdd_con, "results/DEG/MDD_vs_CON_all_genes.csv")

# BPD vs CON
res_bpd_con <- results(dds_group, contrast = c("group","BPD","CON"))
save_res(res_bpd_con, "results/DEG/BPD_vs_CON_all_genes.csv")

# MDD vs BPD
res_mdd_bpd <- results(dds_group, contrast = c("group","MDD","BPD"))
save_res(res_mdd_bpd, "results/DEG/MDD_vs_BPD_all_genes.csv")

saveRDS(dds_group, "results/DEG/dds_group.rds")

# ------------------------------------------------------------
# 2) Mood vs CON (design = ~ MoodGroup)
# ------------------------------------------------------------
dds_mood <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = md,
  design    = ~ MoodGroup
)

keep2 <- rowSums(counts(dds_mood)) >= 10
dds_mood <- dds_mood[keep2, ]

dds_mood$MoodGroup <- relevel(dds_mood$MoodGroup, ref = "CON")
dds_mood <- DESeq(dds_mood)

res_mood_con <- results(dds_mood, contrast = c("MoodGroup","Mood","CON"))
save_res(res_mood_con, "results/DEG/Mood_vs_CON_all_genes.csv")

saveRDS(dds_mood, "results/DEG/dds_mood.rds")

# ------------------------------------------------------------
# 3) Sex contrast overall (design = ~ sex)
# ------------------------------------------------------------
dds_sex <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = md,
  design    = ~ sex
)

keep3 <- rowSums(counts(dds_sex)) >= 10
dds_sex <- dds_sex[keep3, ]

dds_sex$sex <- relevel(dds_sex$sex, ref = "F")
dds_sex <- DESeq(dds_sex)

res_male_female <- results(dds_sex, contrast = c("sex","M","F"))
save_res(res_male_female, "results/DEG/Male_vs_Female_all_genes.csv")

saveRDS(dds_sex, "results/DEG/dds_sex.rds")

# Session info for reproducibility
sink("results/DEG/sessionInfo.txt")
print(sessionInfo())
sink()

message("Done. Results in results/DEG/")
