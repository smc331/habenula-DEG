# Habenula DEG analysis (DESeq2)

Clean, reproducible DESeq2 pipeline for the *reported* differential gene expression (DEG) contrasts:
- MDD vs CON
- BPD vs CON
- MDD vs BPD
- Mood (MDD+BPD) vs CON
- Male vs Female (overall)

## Inputs expected
- `R_analysis/RData_files/gene_counts.RData` containing `gene_counts`
  (must include columns `gene_id`, `gene_name`, and sample columns)
- `metadata.csv` containing at least `sample_id`, `group`, `sex`

## How to run
1. `analysis/01_prepare_inputs.R`
2. `analysis/02_run_deseq2_deg.R`

Outputs are written to `results/DEG/`.
