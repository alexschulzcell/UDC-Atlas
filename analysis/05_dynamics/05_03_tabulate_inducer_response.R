# =============================================================================
# 05_03_tabulate_inducer_response.R
# -----------------------------------------------------------------------------
# Purpose : Per donor and induction medium, the log2 change versus expansion
#           medium (pseudobulk log CPM) of predefined response gene sets
#           (glucocorticoid, TGF-beta, BMP; config/gene_sets/inducer_response.yaml)
#           and of the fibrous-matrix proteoglycans (params.yaml), and per set how
#           many genes rise in all four donors. A response shows that a signal
#           was received, not that a fate was adopted.
# Inputs  : <results>/05_dynamics/05_02_pseudobulk_logcpm.csv.gz
#           config/gene_sets/inducer_response.yaml
# Outputs : <results>/05_dynamics/05_03_inducer_response_genes.csv
#           <results>/05_dynamics/05_03_inducer_response_summary.csv
#           <results>/05_dynamics/05_03_inducer_response_set_median.csv
# Feeds   : Fig 3c; Additional file 3, sheets B, C
# Runtime : < 1 min
# =============================================================================

source(here::here("R", "setup.R"))
STAGE   <- "05_dynamics"
res_dir <- out_dir("results", STAGE)

gs <- yaml::read_yaml(here::here("config", "gene_sets", "inducer_response.yaml"))
sets <- lapply(gs$signatures, `[[`, "genes")
# plus the fibrous-matrix proteoglycans of the induced response (params.yaml; not a cited signature)
sets$fibrous_matrix <- params$lineage_fidelity$lineages$chondro$response_markers
pb <- data.table::fread(file.path(paths$results, "05_dynamics", "05_02_pseudobulk_logcpm.csv.gz"), data.table = FALSE)
rownames(pb) <- pb[[1]]; pb <- pb[, -1]

DON <- paste0("D", 1:4)
res <- do.call(rbind, lapply(names(sets), function(s) {
  g <- intersect(sets[[s]], rownames(pb))
  do.call(rbind, lapply(DON, function(d) do.call(rbind, lapply(c("chondro", "osteo"), function(m)
    data.frame(set = s, gene = g, donor = d, medium = m,
               logcpm_expansion = pb[g, paste0(d, "|undiff")],
               log2fc = pb[g, paste0(d, "|", m)] - pb[g, paste0(d, "|undiff")])))))
}))
utils::write.csv(res, file.path(res_dir, "05_03_inducer_response_genes.csv"), row.names = FALSE)

up4 <- aggregate(log2fc ~ set + medium + gene, res, function(v) all(v > 0))
sm <- aggregate(log2fc ~ set + medium, up4, function(v) c(n_up_all4 = sum(v), n = length(v)))
sm <- data.frame(sm[, 1:2], sm$log2fc)
utils::write.csv(sm, file.path(res_dir, "05_03_inducer_response_summary.csv"), row.names = FALSE)
print(sm)

# median log2 change of each whole set per donor and medium (Fig 3c "Set median" column)
md <- aggregate(log2fc ~ set + donor + medium, res, function(v) stats::median(v))
md$n_genes <- aggregate(log2fc ~ set + donor + medium, res, length)$log2fc
utils::write.csv(md, file.path(res_dir, "05_03_inducer_response_set_median.csv"), row.names = FALSE)
print(md)

sessionInfo_to_log()
