# =============================================================================
# 01_07_confirm_donor_identity.R
# -----------------------------------------------------------------------------
# Purpose : Confirm sample-to-individual assignment with an expression
#           fingerprint, beyond sex and GSTM1 (D2 vs D4 and the patient
#           pairs rest on single weak genes). Within each library, genes that
#           are clearly on in some samples and absent in others ("on/off",
#           mostly deletion polymorphisms or strong eQTLs) are called per
#           sample. Within-library calls avoid any condition/library effect.
#           (1) Atlas: concordance of on/off calls between samples of
#               different libraries; each sample should match its own donor
#               best in both other libraries. With and without genotype genes
#               (chrY, XIST/TSIX, HLA), since sex separates only D1/D3 vs D2/D4.
#           (2) Genes that separate D2 from D4 in all three libraries.
#           (3) Patients (one library): support for each of the three ways to
#               pair the four samples; P1 = P1-IGF1 and P2 = P2-IGF1 should win.
# Inputs  : <objects>/01_qc/01_06_atlas_clean.rds, 01_06_col2a1_clean.rds
# Outputs : <results>/01_qc/01_07_identity_onoff_calls.csv.gz    (gene x sample calls)
#           <results>/01_qc/01_07_identity_concordance.csv       (atlas sample pairs)
#           <results>/01_qc/01_07_identity_best_match.csv        (atlas: best match per library)
#           <results>/01_qc/01_07_identity_d2_d4_genes.csv
#           <results>/01_qc/01_07_identity_patient_pairings.csv
# Feeds   : donor identity (Additional file 1), stage 02
# Params  : params$qc$identity
# Runtime : ~3 min
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages(library(Seurat))

STAGE  <- "01_qc"
SCRIPT <- "01_07_confirm_donor_identity"
res_dir <- out_dir("results", STAGE)
obj_dir <- out_dir("objects", STAGE)
pid <- params$qc$identity

# --- 1. Pseudobulk CPM per sample ------------------------------------------------

pseudobulk <- function(f) {
  o <- readRDS(file.path(obj_dir, f))
  cnt <- LayerData(o, layer = "counts"); s <- o$sample_id; lib <- o$library
  pb <- sapply(sort(unique(s)), function(x) Matrix::rowSums(cnt[, s == x, drop = FALSE]))
  list(cpm = t(t(pb) / colSums(pb)) * 1e6,
       library = tapply(as.character(lib), s, `[`, 1)[colnames(pb)])
}
a <- pseudobulk("01_06_atlas_clean.rds"); p <- pseudobulk("01_06_col2a1_clean.rds")
genes <- intersect(rownames(a$cpm), rownames(p$cpm))
cpm <- cbind(a$cpm[genes, ], p$cpm[genes, ])
library_of <- c(a$library, p$library)
donor_of <- setNames(sub("-.*$", "", colnames(cpm)), colnames(cpm))
geno <- genotype_genes(genes)

# --- 2. On/off calls within each library ------------------------------------------

calls <- matrix(NA_integer_, nrow(cpm), ncol(cpm), dimnames = dimnames(cpm))
onoff_in <- list()
for (lib in unique(library_of)) {
  s <- names(library_of)[library_of == lib]
  x <- cpm[, s, drop = FALSE]
  g <- rownames(x)[apply(x, 1, max) >= pid$onoff_high_cpm & apply(x, 1, min) < pid$onoff_low_cpm]
  onoff_in[[lib]] <- g
  calls[g, s] <- ifelse(x[g, ] >= pid$onoff_high_cpm, 1L, ifelse(x[g, ] < pid$onoff_low_cpm, 0L, NA))
}
message("on/off genes per library: ",
        paste(sprintf("%s %d", names(onoff_in), lengths(onoff_in)), collapse = ", "))

# --- 3. Atlas: concordance across libraries -----------------------------------------

atlas_s <- names(library_of)[startsWith(library_of, "atlas_")]
pairs <- subset(expand.grid(a = atlas_s, b = atlas_s, stringsAsFactors = FALSE),
                library_of[a] != library_of[b] & a < b)
conc <- do.call(rbind, lapply(c("all", "without_genotype_genes"), function(set) {
  do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    s <- pairs$a[i]; t <- pairs$b[i]
    g <- intersect(onoff_in[[library_of[s]]], onoff_in[[library_of[t]]])
    if (set != "all") g <- setdiff(g, geno)
    ok <- g[!is.na(calls[g, s]) & !is.na(calls[g, t])]
    data.frame(gene_set = set, sample_a = s, sample_b = t, donor_a = donor_of[s],
               donor_b = donor_of[t], same_donor = donor_of[s] == donor_of[t],
               n_genes = length(ok), concordance = mean(calls[ok, s] == calls[ok, t]))
  }))
}))

best <- do.call(rbind, lapply(split(conc, conc$gene_set), function(cs) {
  both <- rbind(cs, transform(cs, sample_a = sample_b, sample_b = sample_a,
                              donor_a = donor_b, donor_b = donor_a))
  do.call(rbind, lapply(split(both, list(both$sample_a, library_of[both$sample_b]), drop = TRUE),
                        function(d) {
    d <- d[order(-d$concordance), ]
    data.frame(gene_set = d$gene_set[1], sample = d$sample_a[1],
               other_library = library_of[d$sample_b[1]], best_match = d$sample_b[1],
               correct = d$donor_b[1] == d$donor_a[1], concordance_best = d$concordance[1],
               concordance_second = d$concordance[2], n_genes = d$n_genes[1])
  }))
}))
print(aggregate(correct ~ gene_set, best, function(x) sprintf("%d / %d", sum(x), length(x))))
print(aggregate(concordance ~ gene_set + same_donor, conc, function(x) round(range(x), 3)))

# --- 4. D2 vs D4 in every library ---------------------------------------------------

d24 <- do.call(rbind, lapply(genes, function(g) {
  v2 <- calls[g, grep("^D2-", colnames(calls))]; v4 <- calls[g, grep("^D4-", colnames(calls))]
  if (anyNA(v2) || anyNA(v4)) return(NULL)
  if (all(v2 == 1 & v4 == 0) || all(v2 == 0 & v4 == 1))
    data.frame(gene = g, on_in = if (all(v2 == 1)) "D2" else "D4",
               genotype_gene = g %in% geno,
               min_cpm_on = min(cpm[g, grep(if (all(v2 == 1)) "^D2-" else "^D4-", colnames(cpm))]))
}))
message(sprintf("genes separating D2 and D4 in all three libraries: %d", NROW(d24)))
if (NROW(d24)) print(head(d24[order(-d24$min_cpm_on), ], 15))

# --- 5. Patients: which pairing of the four samples is supported? --------------------

ps <- names(library_of)[library_of == "col2a1_run"]
g <- onoff_in[["col2a1_run"]]
pairings <- list(
  "P1+P1-IGF1 | P2+P2-IGF1" = c("P1-chondro", "P1-chondro-IGF1"),
  "P1+P2-IGF1 | P2+P1-IGF1" = c("P1-chondro", "P2-chondro-IGF1"),
  "P1+P2 | P1-IGF1+P2-IGF1" = c("P1-chondro", "P2-chondro"))
pat <- do.call(rbind, lapply(c("all", "without_genotype_genes"), function(set) {
  gg <- if (set == "all") g else setdiff(g, geno)
  x <- calls[gg, ps, drop = FALSE]; x <- x[stats::complete.cases(x), , drop = FALSE]
  do.call(rbind, lapply(names(pairings), function(nm) {
    grp <- ps %in% pairings[[nm]]
    split_ok <- apply(x, 1, function(v) (all(v[grp] == 1) && all(v[!grp] == 0)) ||
                                        (all(v[grp] == 0) && all(v[!grp] == 1)))
    data.frame(gene_set = set, pairing = nm, n_supporting_genes = sum(split_ok),
               n_genes_called = nrow(x))
  }))
}))
print(pat)

# --- 6. Write ---------------------------------------------------------------------

keep <- rowSums(!is.na(calls)) > 0
data.table::fwrite(data.frame(gene = rownames(calls)[keep], genotype_gene = rownames(calls)[keep] %in% geno,
                              calls[keep, , drop = FALSE], check.names = FALSE),
                   file.path(res_dir, "01_07_identity_onoff_calls.csv.gz"))
utils::write.csv(conc, file.path(res_dir, "01_07_identity_concordance.csv"), row.names = FALSE)
utils::write.csv(best, file.path(res_dir, "01_07_identity_best_match.csv"), row.names = FALSE)
utils::write.csv(if (NROW(d24)) d24 else data.frame(gene = character()),
                 file.path(res_dir, "01_07_identity_d2_d4_genes.csv"), row.names = FALSE)
utils::write.csv(pat, file.path(res_dir, "01_07_identity_patient_pairings.csv"), row.names = FALSE)
sessionInfo_to_log(STAGE, SCRIPT)
