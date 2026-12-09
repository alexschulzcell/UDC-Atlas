# =============================================================================
# 01_08_pileup_snps.R
# -----------------------------------------------------------------------------
# Purpose : SNP genotypes of every cell from the Cell Ranger BAMs, as the
#           genetic check of sample identity (replaces the sex, GSTM1 and
#           expression-fingerprint proxies). cellsnp-lite (mode 1a) counts ref/alt UMIs per cell at
#           common 1000 Genomes SNPs in exons; vireo then clusters the cells of
#           each library into as many genotypes as the library holds
#           individuals, blind to the OCM sample labels. 01_09 compares
#           genotypes and labels.
#           Sites: panel SNPs in the exons of highly expressed genes (median
#           CPM over all samples, skipping the extreme top; plus chrX genes).
#           The choice depends on expression only, not on any genotype, and
#           gives thousands of well-covered SNPs, which is ample for identity.
#           cellsnp-lite fetches only the reads at these sites (-R, BAM index),
#           minutes per BAM instead of an hour for streaming whole BAMs (a
#           full-exome streaming pass was CPU- and memory-bound; its complete
#           samples give identical calls at the shared sites).
#           Per sample every covered site is kept; the library-level site
#           filter (UMIs, minor allele fraction) is applied when the samples
#           of a library are merged for vireo. Nothing is written next to the
#           raw data (the patient BAMs are indexed into objects).
# Inputs  : sample sheet (Cell Ranger per-sample filtered barcodes)
#           <bams>/…/per_sample_outs/<sample>/sample_alignments.bam
#           paths$snp_panel (1000G phase 3, MAF > 5 %, hg38, no "chr")
# Outputs : <objects>/01_qc/01_08_snp_panel_exons.vcf, 01_08_snp_panel_focus.vcf
#           <objects>/01_qc/01_08_focus_genes.csv (selected genes, median CPM)
#           <objects>/01_qc/01_08_barcodes/<sample>.tsv
#           <objects>/01_qc/01_08_bam_index/<sample>.bam.bai (only for BAMs shipped without index;
#                                                  linked with the BAM in WSL_LINKS)
#           <objects>/01_qc/01_08_snp_counts/<sample>/     (cellSNP.base.vcf.gz, cellSNP.samples.tsv,
#                                                          cellSNP.tag.{AD,DP,OTH}.mtx)
#           <objects>/01_qc/01_08_library_snps/<library>/  (merged vireo input, same format)
#           <objects>/01_qc/01_08_vireo/<library>/         (donor_ids.tsv, GT_donors.vireo.vcf.gz, …)
# Feeds   : Fig S1a (via 01_09)
# Params  : params$qc$genotype
# Tools   : WSL Ubuntu, micromamba env "genotype" (cellsnp-lite 1.2.3,
#           vireoSNP 0.5.9, samtools 1.24), see WSL_ENV below
# Runtime : ~2 h (16 BAMs on the external disk, 3-12 min each), < 2 GB RAM
# =============================================================================

source(here::here("R", "setup.R"))
suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
})

STAGE  <- "01_qc"
SCRIPT <- "01_08_pileup_snps"
obj_dir <- out_dir("objects", STAGE)
pg <- params$qc$genotype

WSL_ENV   <- "~/mamba/envs/genotype/bin"   # tool location inside WSL
WSL_LINKS <- "~/usc_atlas_bam_links"       # BAM + index symlinks for BAMs shipped without index

to_wsl <- function(p) {
  p <- normalizePath(p, winslash = "/", mustWork = FALSE)
  sub("^([A-Za-z]):", "/mnt/\\L\\1", p, perl = TRUE)
}
sq <- function(x) paste0("'", x, "'")   # shell quoting (paths contain spaces)
write_lf <- function(x, f) { con <- file(f, "wb"); writeLines(x, con, useBytes = TRUE); close(con) }  # LF for WSL tools

run_wsl <- function(lines, name) {
  f <- file.path(tempdir(), paste0(SCRIPT, "_", name, ".sh"))   # not kept: holds raw-data paths
  write_lf(c("set -euo pipefail", lines), f)
  message(sprintf("[%s] %s", format(Sys.time(), "%H:%M"), name))
  st <- system2("wsl", c("-d", "Ubuntu", "--", "bash", "-l", sq(to_wsl(f))))
  if (st != 0) stop("WSL step failed: ", name)
}

# --- 1. Samples, BAMs, barcodes ---------------------------------------------------

ss <- read_sample_sheet()
rel <- sub(paste0("^", normalizePath(paths$data_raw, winslash = "/"), "/"), "",
           normalizePath(ss$h5_path, winslash = "/"))
ss$bam <- file.path(ifelse(ss$cohort == "atlas",
                           file.path(paths$bams, dirname(rel)),
                           file.path(paths$bams_col2a1, sub("^[^/]+/", "", dirname(rel)))),
                    "sample_alignments.bam")
stopifnot(all(file.exists(ss$bam)))

bc_dir  <- file.path(obj_dir, "01_08_barcodes")
snp_dir <- file.path(obj_dir, "01_08_snp_counts")
lib_dir <- file.path(obj_dir, "01_08_library_snps")
vir_dir <- file.path(obj_dir, "01_08_vireo")
idx_dir <- file.path(obj_dir, "01_08_bam_index")
for (d in c(bc_dir, snp_dir, lib_dir, vir_dir, idx_dir)) dir.create(d, showWarnings = FALSE)

for (i in seq_len(nrow(ss))) {
  b <- fread(file.path(dirname(ss$h5_path[i]), "sample_filtered_barcodes.csv"), header = FALSE)
  fwrite(b[, 2], file.path(bc_dir, paste0(ss$sample_id[i], ".tsv")), col.names = FALSE, eol = "\n")
}

# --- 2. Candidate SNPs in exons, in BAM order ----------------------------------------

chroms <- paste0("chr", c(1:22, "X"))
panel  <- file.path(obj_dir, "01_08_snp_panel_exons.vcf")
if (!file.exists(panel)) {
  hdr_f <- file.path(obj_dir, "01_08_bam_contigs.txt")
  run_wsl(sprintf("%s/samtools view -H %s | grep '^@SQ' | cut -f2,3 | sed 's/SN://; s/LN://' > %s",
                  WSL_ENV, sq(to_wsl(ss$bam[1])), sq(to_wsl(hdr_f))), "contigs")
  contigs <- fread(hdr_f, header = FALSE, col.names = c("id", "length"))
  contig_order <- contigs$id
  snp <- fread(paths$snp_panel, skip = "#CHROM", sep = "\t", colClasses = list(character = 1))
  setnames(snp, 1, "CHROM")
  snp[, CHROM := paste0("chr", CHROM)]
  snp <- snp[CHROM %in% chroms & nchar(REF) == 1 & nchar(ALT) == 1]
  ex <- GenomicRanges::reduce(GenomicFeatures::exons(
    TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene))
  ex <- GenomicRanges::resize(ex, width(ex) + 2 * pg$panel_flank_bp, fix = "center")
  n_all <- nrow(snp)
  snp <- snp[overlapsAny(GRanges(CHROM, IRanges(POS, width = 1)), ex)]
  snp <- snp[order(match(CHROM, contig_order), POS)]
  setnames(snp, "CHROM", "#CHROM")
  write_lf(c("##fileformat=VCFv4.2",
               sprintf("##source=%s, exons of TxDb.Hsapiens.UCSC.hg38.knownGene (flank %d bp)",
                       basename(paths$snp_panel), pg$panel_flank_bp),
               contigs[id %in% chroms, sprintf("##contig=<ID=%s,length=%d>", id, length)],
               "##INFO=<ID=AF,Number=A,Type=Float,Description=\"1000 Genomes allele frequency\">"),
             panel)
  fwrite(snp, panel, sep = "\t", append = TRUE, col.names = TRUE, quote = FALSE, eol = "\n")
  message(sprintf("SNP panel: %d of %d biallelic SNPs in exons", nrow(snp), n_all))
}

# --- 2b. Focus on the most highly expressed genes ------------------------------------

focus <- file.path(obj_dir, "01_08_snp_panel_focus.vcf")
if (!file.exists(focus)) {
  # gene UMIs per sample from the Cell Ranger filtered matrices
  gene_sums <- function(h5) {
    f <- hdf5r::H5File$new(h5, mode = "r"); on.exit(f$close_all())
    m <- data.table(i = f[["matrix/indices"]][], x = f[["matrix/data"]][])[, .(n = sum(x)), by = i]
    id <- f[["matrix/features/id"]][]; type <- f[["matrix/features/feature_type"]][]
    v <- numeric(length(id)); v[m$i + 1] <- m$n
    stats::setNames(v, id)[type == "Gene Expression"]
  }
  cpm <- sapply(ss$h5_path, function(h) { v <- gene_sums(h); 1e6 * v / sum(v) })
  med <- apply(cpm, 1, stats::median)
  txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
  ens2eg <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, names(med), "ENTREZID", "ENSEMBL")
  ens2eg <- ens2eg[!is.na(ens2eg$ENTREZID) & !duplicated(ens2eg$ENSEMBL), ]
  gr_g <- suppressMessages(GenomicFeatures::genes(txdb, single.strand.genes.only = TRUE))
  genes <- data.table(ensembl = ens2eg$ENSEMBL, entrez = ens2eg$ENTREZID, median_cpm = med[ens2eg$ENSEMBL])
  genes <- genes[entrez %in% names(gr_g)]
  genes[, chrom := as.character(seqnames(gr_g[entrez]))]
  par <- do.call(rbind, pg$par_x)
  in_par <- function(p) Reduce(`|`, lapply(seq_len(nrow(par)), function(k) p >= par[k, 1] & p <= par[k, 2]))
  genes[, par := chrom == "chrX" & (in_par(start(gr_g[entrez])) | in_par(end(gr_g[entrez])))]
  genes <- genes[chrom %in% chroms & !par][order(-median_cpm)]
  sel <- rbind(genes[chrom != "chrX"][pg$focus_skip_top_genes + seq_len(pg$focus_top_genes)],
               genes[chrom == "chrX"][seq_len(pg$focus_top_x_genes)])
  fwrite(sel, file.path(obj_dir, "01_08_focus_genes.csv"))
  ex_g <- unlist(GenomicFeatures::exonsBy(txdb, by = "gene")[sel$entrez])
  pan <- fread(panel, skip = "#CHROM", sep = "\t")
  keep <- overlapsAny(GRanges(pan$`#CHROM`, IRanges(pan$POS, width = 1)), ex_g)
  write_lf(c(grep("^##", readLines(panel, n = 40), value = TRUE),
             sprintf("##focus=exons of autosomal genes ranked %d-%d and the top %d chrX genes by median CPM",
            pg$focus_skip_top_genes + 1, pg$focus_skip_top_genes + pg$focus_top_genes,
            pg$focus_top_x_genes)), focus)
  fwrite(pan[keep], focus, sep = "\t", append = TRUE, col.names = TRUE, quote = FALSE, eol = "\n")
  message(sprintf("Focus panel: %d SNPs in %d genes", sum(keep), nrow(sel)))
}

# --- 3. cellsnp-lite per sample (reads at the focus sites only) -----------------------

done_ok <- function(s) {
  lg <- file.path(snp_dir, paste0(s, ".log"))
  file.exists(lg) && any(grepl("All Done", readLines(lg, warn = FALSE)))
}
todo <- ss[!vapply(ss$sample_id, done_ok, TRUE), ]

# the patient BAMs come without an index; build it here, not next to the raw data
todo$bam_arg <- if (nrow(todo)) sq(to_wsl(todo$bam)) else character(0)   # quoted: paths contain spaces
no_idx <- !file.exists(paste0(todo$bam, rep(".bai", nrow(todo))))   # length 0 if nothing to do
if (any(no_idx)) {
  idx <- file.path(idx_dir, paste0(todo$sample_id[no_idx], ".bam.bai"))
  run_wsl(sprintf("[ -s %2$s ] || %1$s/samtools index -@ %4$d -o %2$s %3$s", WSL_ENV,
                  sq(to_wsl(idx)), sq(to_wsl(todo$bam[no_idx])), pg$threads), "index")
  # cellsnp-lite checks the path literally, so link BAM + index side by side inside WSL
  lnk <- paste0(WSL_LINKS, "/", todo$sample_id[no_idx], ".bam")
  run_wsl(c(sprintf("mkdir -p %s", WSL_LINKS),
            sprintf("ln -sf %s %s && ln -sf %s %s.bai", sq(to_wsl(todo$bam[no_idx])), lnk,
                    sq(to_wsl(idx)), lnk)), "links")
  todo$bam_arg[no_idx] <- lnk                  # unquoted, so ~ expands
}

if (nrow(todo)) {
  cmds <- sprintf(paste(
    "%s/cellsnp-lite -s %s -b %s -R %s -O %s -p %d --chrom %s",
    "--minCOUNT %d --minMAF 0 --minMAPQ %d --maxDEPTH %d --cellTAG CB --UMItag UB --gzip > %s 2>&1"),
    WSL_ENV, todo$bam_arg, sq(to_wsl(file.path(bc_dir, paste0(todo$sample_id, ".tsv")))),
    sq(to_wsl(focus)), sq(to_wsl(file.path(snp_dir, todo$sample_id))),
    max(1, pg$threads %/% pg$bam_jobs), paste(chroms, collapse = ","),
    pg$sample_min_count, pg$min_mapq, pg$max_depth,
    sq(to_wsl(file.path(snp_dir, paste0(todo$sample_id, ".log")))))
  job_f <- file.path(tempdir(), paste0(SCRIPT, "_jobs.txt"))
  write_lf(cmds, job_f)
  # one command per line; xargs runs bam_jobs BAMs at a time
  run_wsl(sprintf("xargs -d '\\n' -P %d -I CMD bash -c CMD < %s", pg$bam_jobs, sq(to_wsl(job_f))),
          "cellsnp")
  stopifnot(all(vapply(ss$sample_id, done_ok, TRUE)))
}

# --- 4. Merge the samples of a library, filter sites, vireo ---------------------------

read_cellsnp <- function(d) {
  sites <- fread(file.path(d, "cellSNP.base.vcf.gz"), skip = "#CHROM", sep = "\t",
                 select = 1:5, colClasses = list(character = 1))
  setnames(sites, 1, "CHROM")
  mm <- function(tag) fread(Sys.glob(file.path(d, sprintf("cellSNP.tag.%s.mtx*", tag)))[1],
                            skip = 3, col.names = c("site", "cell", "n"))
  list(sites = sites, site_key = sites[, paste(CHROM, POS, REF, ALT, sep = ":")],
       cells = fread(Sys.glob(file.path(d, "cellSNP.samples.tsv*"))[1], header = FALSE)[[1]],
       ad = mm("AD"), dp = mm("DP"))
}

write_mtx <- function(x, nr, nc, f) {
  write_lf(c("%%MatrixMarket matrix coordinate integer general", "%",
             paste(nr, nc, nrow(x))), f)
  fwrite(x, f, sep = " ", append = TRUE, col.names = FALSE, eol = "\n")
}

for (lib in unique(ss$library)) {
  out <- file.path(vir_dir, lib)
  if (file.exists(file.path(out, "donor_ids.tsv"))) next
  ids <- ss$sample_id[ss$library == lib]
  per <- lapply(ids, function(s) read_cellsnp(file.path(snp_dir, s)))
  sites <- unique(rbindlist(lapply(per, `[[`, "sites")))
  sites[, site_key := paste(CHROM, POS, REF, ALT, sep = ":")]
  off <- cumsum(c(0L, vapply(per, function(p) length(p$cells), 1L)))
  trip <- function(tag) rbindlist(lapply(seq_along(per), function(k) {
    p <- per[[k]]; x <- p[[tag]]
    data.table(site_key = p$site_key[x$site], cell = x$cell + off[k], n = x$n)
  }))
  ad <- trip("ad"); dp <- trip("dp")
  tot <- merge(dp[, .(dp = sum(n)), by = site_key], ad[, .(ad = sum(n)), by = site_key],
               by = "site_key", all.x = TRUE)
  tot[is.na(ad), ad := 0]
  keep <- tot[dp >= pg$min_count & pmin(ad, dp - ad) / dp >= pg$min_maf, site_key]
  sites <- sites[site_key %in% keep][order(match(CHROM, chroms), POS)]
  sites[, idx := .I]
  ad <- ad[sites[, .(site_key, idx)], on = "site_key", nomatch = NULL][, .(idx, cell, n)]
  dp <- dp[sites[, .(site_key, idx)], on = "site_key", nomatch = NULL][, .(idx, cell, n)]

  ld <- file.path(lib_dir, lib); dir.create(ld, showWarnings = FALSE)
  vcf <- file.path(ld, "cellSNP.base.vcf")
  write_lf(c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"), vcf)
  fwrite(sites[, .(CHROM, POS, ID, REF, ALT, QUAL = ".", FILTER = "PASS", INFO = ".")],
         vcf, sep = "\t", append = TRUE, col.names = FALSE, eol = "\n")
  R.utils::gzip(vcf, overwrite = TRUE)          # vireo reads cellSNP.base.vcf.gz
  write_lf(unlist(lapply(per, `[[`, "cells")), file.path(ld, "cellSNP.samples.tsv"))
  write_mtx(ad, nrow(sites), max(off), file.path(ld, "cellSNP.tag.AD.mtx"))
  write_mtx(dp, nrow(sites), max(off), file.path(ld, "cellSNP.tag.DP.mtx"))
  message(sprintf("%s: %d cells, %d sites after the library filter", lib, max(off), nrow(sites)))

  n_ind <- length(unique(ss$donor[ss$library == lib]))
  run_wsl(sprintf("%s/vireo -c %s -N %d -o %s --randSeed %d -p %d > %s 2>&1",
                  WSL_ENV, sq(to_wsl(ld)), n_ind, sq(to_wsl(out)), params$seed, pg$threads,
                  sq(to_wsl(file.path(vir_dir, paste0(lib, ".log"))))), paste0("vireo_", lib))
}

sessionInfo_to_log(STAGE, SCRIPT)
