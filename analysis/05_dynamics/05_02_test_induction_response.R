# =============================================================================
# 05_02_test_induction_response.R
# -----------------------------------------------------------------------------
# Purpose : Describe and test the transcriptional response to each induction
#           with donor-paired pseudobulk statistics: edgeR quasi-likelihood,
#           design ~ donor + condition (n = 4 donors per condition), contrasts
#           chondro vs. undiff, osteo vs. undiff, osteo vs. chondro. Genes are
#           then classified as shared (same direction in both inductions),
#           medium-specific or opposite, the per-donor consistency of each
#           response is recorded, and hallmark gene sets are tested by
#           pre-ranked GSEA (fgsea).
#           Limitation stated with every result: condition = library, so the
#           response includes any library effect.
# Inputs  : <objects>/01_qc/01_06_atlas_clean.rds   (SoupX-corrected counts)
# Outputs : <results>/05_dynamics/05_02_de_<contrast>.csv.gz
#           <results>/05_dynamics/05_02_response_classes.csv.gz
#           <results>/05_dynamics/05_02_response_summary.csv
#           <results>/05_dynamics/05_02_gsea_hallmark.csv
#           <results>/05_dynamics/05_02_pseudobulk_logcpm.csv.gz
# Feeds   : Fig 3c, d; input of 05_03 and stage 06
# Params  : params$dynamics
# Runtime : ~5 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(Seurat)
  library(edgeR)
  library(fgsea)
})

STAGE  <- "05_dynamics"
SCRIPT <- "05_02_test_induction_response"
res_dir <- out_dir("results", STAGE)
p <- params$dynamics

# --- 1. Pseudobulk -------------------------------------------------------------

atlas <- readRDS(file.path(paths$objects, "01_qc", "01_06_atlas_clean.rds"))
cnt <- LayerData(atlas, layer = "counts")
unit <- paste(atlas$donor, atlas$condition, sep = "|")
pb <- sapply(split(seq_len(ncol(atlas)), unit), function(ix) Matrix::rowSums(cnt[, ix, drop = FALSE]))
rm(atlas, cnt); invisible(gc())

info <- data.frame(unit = colnames(pb), do.call(rbind, strsplit(colnames(pb), "|", fixed = TRUE)))
names(info)[2:3] <- c("donor", "condition")
info$condition <- factor(info$condition, levels = names(PAL_CONDITION))
info$donor <- factor(info$donor)

y <- DGEList(pb, samples = info)
design <- model.matrix(~ donor + condition, data = info)
keep <- filterByExpr(y, design)
y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design, robust = TRUE)
message(sprintf("  %d pseudobulk samples, %s genes tested", ncol(y), fmt_n(nrow(y))))

contrasts <- list(chondro_vs_undiff = "conditionchondro", osteo_vs_undiff = "conditionosteo",
                  osteo_vs_chondro = c(conditionchondro = -1, conditionosteo = 1))
logcpm <- cpm(y, log = TRUE, prior.count = 2)

de <- list()
for (nm in names(contrasts)) {
  cc <- contrasts[[nm]]
  test <- if (is.character(cc)) glmQLFTest(fit, coef = cc) else {
    v <- stats::setNames(rep(0, ncol(design)), colnames(design)); v[names(cc)] <- cc
    glmQLFTest(fit, contrast = v) }
  tt <- topTags(test, n = Inf, sort.by = "none")$table
  tt$gene <- rownames(tt)
  # per-donor logFC (logCPM difference within the donor) and sign consistency
  num <- sub("_vs_.*$", "", nm); den <- sub("^.*_vs_", "", nm)
  dl <- sapply(levels(info$donor), function(dn)
    logcpm[, info$unit[info$donor == dn & info$condition == num]] -
    logcpm[, info$unit[info$donor == dn & info$condition == den]])
  colnames(dl) <- paste0("logFC_", colnames(dl))
  tt <- cbind(tt, dl[tt$gene, ])
  tt$n_donors_same_sign <- rowSums(sign(dl[tt$gene, ]) == sign(tt$logFC))
  tt$significant <- tt$FDR < p$de_fdr & abs(tt$logFC) >= p$de_min_abs_logfc
  de[[nm]] <- tt
  data.table::fwrite(tt, file.path(res_dir, sprintf("05_02_de_%s.csv.gz", nm)))
}

# --- 2. Shared vs. medium-specific response ---------------------------------------------

a <- de$chondro_vs_undiff; b <- de$osteo_vs_undiff
cls <- data.frame(gene = a$gene, logFC_chondro = a$logFC, logFC_osteo = b$logFC,
                  sig_chondro = a$significant, sig_osteo = b$significant)
cls$class <- with(cls, ifelse(sig_chondro & sig_osteo & sign(logFC_chondro) == sign(logFC_osteo),
                              ifelse(logFC_chondro > 0, "shared up", "shared down"),
                        ifelse(sig_chondro & sig_osteo, "opposite",
                        ifelse(sig_chondro, ifelse(logFC_chondro > 0, "chondro-specific up",
                                                   "chondro-specific down"),
                        ifelse(sig_osteo, ifelse(logFC_osteo > 0, "osteo-specific up",
                                                 "osteo-specific down"), "not responsive")))))
summ <- as.data.frame(table(class = cls$class))
summ$consistent_4_of_4 <- vapply(as.character(summ$class), function(k) {
  g <- cls$gene[cls$class == k]
  ok_c <- a$n_donors_same_sign[match(g, a$gene)] == nlevels(info$donor) | !cls$sig_chondro[match(g, cls$gene)]
  ok_o <- b$n_donors_same_sign[match(g, b$gene)] == nlevels(info$donor) | !cls$sig_osteo[match(g, cls$gene)]
  mean(ok_c & ok_o) }, 1)
print(summ, row.names = FALSE)

# --- 3. Hallmark GSEA -------------------------------------------------------------------

hm <- msigdbr::msigdbr(species = "Homo sapiens", collection = p$gsea_collection)
sets <- split(hm$gene_symbol, hm$gs_name)
gsea <- do.call(rbind, lapply(names(de), function(nm) {
  tt <- de[[nm]]
  stat <- sign(tt$logFC) * sqrt(pmax(tt$F, 0))     # F can be marginally negative numerically
  stat <- stats::setNames(stat, tt$gene)[!duplicated(tt$gene)]
  set.seed(params$seed)
  r <- fgsea(sets, sort(stat, decreasing = TRUE), minSize = p$gsea_min_size,
             maxSize = p$gsea_max_size)
  data.frame(contrast = nm, pathway = r$pathway, NES = r$NES, padj = r$padj, size = r$size,
             leading_edge = vapply(r$leadingEdge, function(x) paste(head(x, 12), collapse = " "), ""))
}))
gsea$msigdbr_version <- as.character(packageVersion("msigdbr"))

# --- 4. Write --------------------------------------------------------------------------------

data.table::fwrite(cls, file.path(res_dir, "05_02_response_classes.csv.gz"))
utils::write.csv(summ, file.path(res_dir, "05_02_response_summary.csv"), row.names = FALSE)
utils::write.csv(gsea, file.path(res_dir, "05_02_gsea_hallmark.csv"), row.names = FALSE)
data.table::fwrite(data.frame(gene = rownames(logcpm), logcpm, check.names = FALSE),
                   file.path(res_dir, "05_02_pseudobulk_logcpm.csv.gz"))
sessionInfo_to_log(STAGE, SCRIPT)
