# ===========================================================
# 24_threshold_sensitivity.R
# ===========================================================
# Thesis Methods section: 4.1.7 (threshold sensitivity)
#
# Requires: CD8_TumourOnly_scVI in the R session (script 09).
#           panels/Standardized_cellcycle_exclusion_union_Hallmark_Reactome_GOBP.txt
# Writes  : Threshold_sensitivity_outputs/ - per-cut-off group counts,
#           the full per-set enrichment table, and the compact summary
#           reported as Table 5.
#
# Repeats the Contrast B / Residual B chain of scripts 18 and 19 across a
# grid of percentile cut-offs. Scoring, pseudobulk aggregation, edgeR and
# residual filtering follow those scripts unchanged; only the cut-offs vary.
#
# Two differences from section 5.2, both unavoidable and both consistent
# across every cut-off in the grid, so the comparison between cut-offs is
# unaffected:
#   1. A seed is set here. Scripts 11, 15, 16 and 18 set none, so group
#      membership at the published cut-off shifts by a small number of
#      borderline cells between runs.
#   2. Enrichment is computed with fgsea in R. The thesis exported .rnk
#      files and ran GSEA externally; those parameters were not recorded.
#      Normalised enrichment scores are therefore comparable within this
#      table but not identical to those in section 5.2.
#
# Paths are relative to the working directory. See README.md.
# ===========================================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr)
  library(edgeR);  library(readr);  library(tibble); library(stringr)
  library(msigdbr); library(fgsea); library(BiocParallel)
})

outdir <- "Threshold_sensitivity_outputs"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

SEED        <- 123
MIN_CPM     <- 1
MIN_SAMPLES <- 3
FGSEA_MIN   <- 15
FGSEA_MAX   <- 500
CC_FILE     <- "panels/Standardized_cellcycle_exclusion_union_Hallmark_Reactome_GOBP.txt"

set.seed(SEED)
register(SerialParam())

## cut-off grid: exhaustion percentile, Prolif-Tex cut, NonProlif-Tex cut
GRID <- tibble::tribble(
  ~exh, ~hi, ~lo,
  75,   75,  25,      # as reported in section 5.2
  75,   70,  30,
  75,   80,  20,
  75,   85,  15,
  70,   75,  25,
  80,   75,  25,
  85,   75,  25
)

REPORTED <- c(
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION","HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_MTORC1_SIGNALING","HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_GLYCOLYSIS","HALLMARK_CHOLESTEROL_HOMEOSTASIS",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE","HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_TGF_BETA_SIGNALING"
)
EXPECTED <- setNames(c(rep(1, 6), rep(-1, 6)), REPORTED)   # +1 = higher in Prolif-Tex

# -----------------------------------------------------------
# 0) Input object and counts
# -----------------------------------------------------------
obj <- CD8_TumourOnly_scVI
DefaultAssay(obj) <- "RNA"
meta <- obj@meta.data
stopifnot(all(c("PatientID", "Dataset") %in% colnames(meta)))

cts <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(obj, assay = "RNA", slot = "counts"))
stopifnot(inherits(cts, "dgCMatrix"))
stopifnot(max(cts[, 1]) %% 1 == 0)        # counts, not normalised values

# -----------------------------------------------------------
# 1) Module scores, extended panels of Methods 4.1.10, scored once
# -----------------------------------------------------------
exhaustion_genes <- intersect(c(
  "PDCD1","LAYN","HAVCR2","CTLA4","TOX","TIGIT","LAG3","CXCL13","ENTPD1",
  "NR4A1","NR4A2","NR4A3","EOMES","BATF"), rownames(obj))
proliferation_genes <- intersect(c(
  "MKI67","TOP2A","PCNA","HMGB2","CDC20","UBE2C","BIRC5","AURKB","CCNB1",
  "MCM2","MCM5","TYMS"), rownames(obj))
stopifnot(length(exhaustion_genes) >= 5, length(proliferation_genes) >= 5)

obj <- AddModuleScore(obj, features = list(exhaustion_genes),
                      name = "TS_RAW_Exhaustion", assay = "RNA")
obj <- AddModuleScore(obj, features = list(proliferation_genes),
                      name = "TS_RAW_Proliferation", assay = "RNA")

z_within <- function(x, g) {
  sp <- split(x, g)
  as.numeric(unsplit(lapply(sp, function(v) {
    m <- mean(v, na.rm = TRUE); s <- stats::sd(v, na.rm = TRUE)
    if (is.na(s) || s == 0) rep(0, length(v)) else (v - m) / s
  }), g))
}

meta <- obj@meta.data
meta$Exh_z    <- z_within(meta$TS_RAW_Exhaustion1,    meta$Dataset)
meta$Prolif_z <- z_within(meta$TS_RAW_Proliferation1, meta$Dataset)
obj@meta.data <- meta

# -----------------------------------------------------------
# 2) Cell-cycle exclusion set: the deposited list, not rebuilt from MSigDB
# -----------------------------------------------------------
if (!file.exists(CC_FILE)) stop("Missing exclusion list: ", CC_FILE)
standard_cc_genes <- toupper(trimws(readLines(CC_FILE)))
standard_cc_genes <- standard_cc_genes[nzchar(standard_cc_genes)]
cat("Cell-cycle exclusion genes read from file:", length(standard_cc_genes), "\n")

## Hallmark sets, handling both msigdbr APIs
hall <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
                 error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
HALLMARK <- split(toupper(hall$gene_symbol), hall$gs_name)

# -----------------------------------------------------------
# 3) Pseudobulk helper, as in script 18
# -----------------------------------------------------------
make_pseudobulk <- function(md, counts, group_col, patient_col = "PatientID",
                            ref_level = NULL, min_cpm = MIN_CPM,
                            min_samples = MIN_SAMPLES) {
  ok <- !is.na(md[[group_col]]) & !is.na(md[[patient_col]])
  if (!any(ok)) stop("No cells available for ", group_col)
  
  g_all   <- droplevels(factor(md[[group_col]][ok]))
  pat_all <- droplevels(factor(md[[patient_col]][ok]))
  tab_pg   <- table(pat_all, g_all)
  keep_pat <- rownames(tab_pg)[rowSums(tab_pg > 0) == ncol(tab_pg)]
  
  keep <- ok
  keep[ok] <- md[[patient_col]][ok] %in% keep_pat
  if (!any(keep)) stop("No paired patients for ", group_col)
  
  g   <- droplevels(factor(md[[group_col]][keep]))
  pat <- droplevels(factor(md[[patient_col]][keep]))
  
  SAFE_SEP  <- "|||"
  sample_id <- factor(paste(pat, g, sep = SAFE_SEP))
  J <- Matrix::sparseMatrix(i = seq_along(sample_id), j = as.integer(sample_id),
                            x = 1, dims = c(length(sample_id), nlevels(sample_id)))
  counts_pb <- counts[, keep, drop = FALSE] %*% J
  colnames(counts_pb) <- levels(sample_id)
  
  parts <- do.call(rbind, strsplit(colnames(counts_pb), SAFE_SEP, fixed = TRUE))
  samp_df <- tibble(sample = colnames(counts_pb),
                    patient = factor(parts[, 1]), group = factor(parts[, 2]))
  if (nlevels(samp_df$group) != 2) stop(group_col, " requires exactly two groups.")
  if (!is.null(ref_level)) samp_df$group <- relevel(samp_df$group, ref = ref_level)
  
  dge <- DGEList(counts = counts_pb)
  keep_genes <- rowSums(cpm(dge) > min_cpm) >= min_samples
  dge <- dge[keep_genes, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  list(dge = dge, samp = samp_df)
}

mk_rank_table <- function(tt) {
  tt %>%
    transmute(gene  = toupper(str_replace(gene, "\\.\\d+$", "")),
              score = sign(logFC) * -log10(pmax(PValue, 1e-300))) %>%
    filter(!is.na(gene), is.finite(score)) %>%
    group_by(gene) %>% summarise(score = max(score), .groups = "drop") %>%
    arrange(desc(score))
}

# -----------------------------------------------------------
# 4) One cut-off pair
# -----------------------------------------------------------
run_cutoff <- function(exh_p, hi_p, lo_p) {
  md <- obj@meta.data
  q_exh <- quantile(md$Exh_z,    exh_p / 100, na.rm = TRUE)
  q_hi  <- quantile(md$Prolif_z, hi_p  / 100, na.rm = TRUE)
  q_lo  <- quantile(md$Prolif_z, lo_p  / 100, na.rm = TRUE)
  
  md$CMP_B <- NA_character_
  md$CMP_B[md$Exh_z >= q_exh & md$Prolif_z >= q_hi] <- "Prolif-Tex"
  md$CMP_B[md$Exh_z >= q_exh & md$Prolif_z <= q_lo] <- "NonProlif-Tex"
  
  n_hi <- sum(md$CMP_B == "Prolif-Tex",    na.rm = TRUE)
  n_lo <- sum(md$CMP_B == "NonProlif-Tex", na.rm = TRUE)
  
  pb <- make_pseudobulk(md, cts, group_col = "CMP_B", ref_level = "NonProlif-Tex")
  n_pat <- length(unique(pb$samp$patient))
  
  design <- model.matrix(~ patient + group, data = pb$samp)
  dge <- estimateDisp(pb$dge, design)
  fit <- glmQLFit(dge, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = ncol(design))
  tt  <- topTags(qlf, n = Inf)$table %>% rownames_to_column("gene")
  
  ## Residual B: standardised cycling programme removed
  tt_resid <- tt %>% filter(!toupper(gene) %in% standard_cc_genes)
  rk <- mk_rank_table(tt_resid)
  stats <- setNames(rk$score, rk$gene)
  
  gs <- HALLMARK[vapply(HALLMARK, function(g) sum(g %in% names(stats)), 1L) >= FGSEA_MIN]
  set.seed(SEED)
  res <- fgsea(pathways = gs, stats = sort(stats),
               minSize = FGSEA_MIN, maxSize = FGSEA_MAX, nPermSimple = 10000)
  
  out <- tibble(pathway = REPORTED) %>%
    left_join(res %>% as_tibble() %>% select(pathway, NES, padj), by = "pathway") %>%
    mutate(exh_pct = exh_p, prolif_hi = hi_p, prolif_lo = lo_p,
           n_prolif = n_hi, n_nonprolif = n_lo, n_patients = n_pat,
           evaluated = !is.na(NES),
           same_sign = evaluated & sign(NES) == EXPECTED[pathway])
  
  message(sprintf("exh %d / prolif %d-%d : %d cells vs %d, %d patients | %d/12 same sign, %d/12 at FDR<0.05",
                  exh_p, hi_p, lo_p, n_hi, n_lo, n_pat,
                  sum(out$same_sign, na.rm = TRUE),
                  sum(out$same_sign & out$padj < 0.05, na.rm = TRUE)))
  out
}

# -----------------------------------------------------------
# 5) Grid
# -----------------------------------------------------------
all_res <- bind_rows(lapply(seq_len(nrow(GRID)), function(i)
  run_cutoff(GRID$exh[i], GRID$hi[i], GRID$lo[i])))

write_csv(all_res, file.path(outdir, "threshold_sensitivity_per_set.csv"))

summary_tbl <- all_res %>%
  group_by(exh_pct, prolif_hi, prolif_lo, n_prolif, n_nonprolif, n_patients) %>%
  summarise(cutoffs        = sprintf("%d / %d / %d", first(exh_pct),
                                     first(prolif_hi), first(prolif_lo)),
            sets_evaluated = sum(evaluated),
            sets_same_sign = sum(same_sign, na.rm = TRUE),
            sets_fdr05     = sum(same_sign & padj < 0.05, na.rm = TRUE),
            .groups = "drop") %>%
  select(cutoffs, n_prolif, n_nonprolif, n_patients,
         sets_evaluated, sets_same_sign, sets_fdr05)

write_csv(summary_tbl, file.path(outdir, "threshold_sensitivity_summary.csv"))
cat("\nTable 5:\n"); print(as.data.frame(summary_tbl))

discordant <- all_res %>% filter(evaluated, !same_sign)
if (nrow(discordant)) {
  cat("\nSets changing direction - report these explicitly:\n")
  print(as.data.frame(discordant %>% select(pathway, exh_pct, prolif_hi, prolif_lo, NES, padj)))
} else cat("\nNo set changed direction at any cut-off tested.\n")

not_eval <- all_res %>% filter(!evaluated)
if (nrow(not_eval)) {
  cat("\nSets below the minimum size after exclusion - report as not evaluated:\n")
  print(as.data.frame(not_eval %>% select(pathway, exh_pct, prolif_hi, prolif_lo)))
}