# Shared analysis helpers.

# Genotype-driven genes (chrY, XIST/TSIX, HLA), which separate individuals by
# genotype rather than by cell state. Chromosome from the UCSC hg38 knownGene
# TxDb (symbol -> Entrez via org.Hs.eg.db); a gene counts only if all its loci
# lie on the excluded chromosome(s), so pseudoautosomal genes (X and Y) stay in.
# Gives the same 23 chrY genes as the former org.Hs.eg.db "CHR" lookup
# (deprecated), checked 2026-09-24 on all atlas + patient genes.
genotype_genes <- function(genes, pn = params$normalisation) {
  eg <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = genes,
                                               keytype = "SYMBOL", column = "ENTREZID",
                                               multiVals = "first"))
  gr <- suppressMessages(GenomicFeatures::genes(
    TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene,
    single.strand.genes.only = FALSE))
  excl <- paste0("chr", unlist(pn$hvg_exclude_chr))
  only_excl <- vapply(as.list(GenomicRanges::seqnames(gr)), function(s)
    all(sub("_.*$", "", as.character(s)) %in% excl), TRUE)
  on_chr <- !is.na(eg) & eg %in% names(gr)[only_excl]
  unique(c(genes[on_chr],
           intersect(pn$hvg_exclude_genes, genes),
           grep(pn$hvg_exclude_pattern, genes, value = TRUE)))
}

# Highly variable genes without genotype-driven genes
select_hvg <- function(obj, pn = params$normalisation) {
  excluded <- genotype_genes(rownames(obj), pn)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = pn$n_hvg + 200, verbose = FALSE)
  setdiff(Seurat::VariableFeatures(obj), excluded)[seq_len(pn$n_hvg)]
}

# Normalised Shannon entropy of donor composition, each donor weighted by the
# inverse of its cell count in the condition (so a state is not "donor-biased"
# merely because one donor contributed more cells overall). 1 = even, 0 = one donor.
donor_entropy <- function(donor, donor_totals) {
  w <- table(donor) / donor_totals[names(table(donor))]
  p <- as.numeric(w / sum(w)); p <- p[p > 0]
  -sum(p * log(p)) / log(length(donor_totals))
}

# Cluster stability by subsampling: for every cluster of `labels`, the median
# over `n_boot` subsamples of the best Jaccard overlap with any cluster found
# when re-clustering the subsample in the same embedding.
cluster_stability <- function(emb, labels, resolution, n_boot = 10, frac = 0.8,
                              seed = 42, k = 20) {
  labels <- as.character(labels)
  cls <- sort(unique(labels))
  jac <- matrix(NA_real_, length(cls), n_boot, dimnames = list(cls, NULL))
  set.seed(seed)
  for (b in seq_len(n_boot)) {
    ix <- sort(sample(nrow(emb), floor(frac * nrow(emb))))
    g <- Seurat::FindNeighbors(emb[ix, , drop = FALSE], k.param = k, verbose = FALSE)$snn
    sub <- as.character(Seurat::FindClusters(g, resolution = resolution,
                                             random.seed = seed + b, verbose = FALSE)[, 1])
    orig <- labels[ix]
    for (c in cls) {
      a <- which(orig == c); if (!length(a)) next
      jac[c, b] <- max(vapply(unique(sub[a]), function(s) {
        bset <- which(sub == s); length(intersect(a, bset)) / length(union(a, bset))
      }, 1))
    }
  }
  apply(jac, 1, stats::median, na.rm = TRUE)
}

# Composition over a fixed set of fates: counts, fractions and log proportions
# with a pseudocount per fate (so absent fates stay finite).
log_composition <- function(labels, levels, pseudocount) {
  n <- as.vector(table(factor(labels, levels = levels)))
  data.frame(fate = levels, n = n, frac = n / sum(n),
             log_prop = log((n + pseudocount) / (sum(n) + pseudocount * length(levels))))
}

# Cosine similarity of two numeric vectors
cosine <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
