# Data sources

Every dataset the pipeline reads. None of it is stored in this repository. Local locations are set in `config/paths.yaml` (template: `config/paths.example.yaml`). Full citations with verified PMIDs are listed at the end.

## Data generated for this study

| Dataset | Design | Technology | Accession | Read by |
|---|---|---|---|---|
| UDC atlas | 4 healthy donors (D1–D4) × undifferentiated / chondrogenic / osteogenic, 14 days; one library per condition | 10x GEM-X Universal 3' v4, 4-plex On-chip Multiplexing | *to be deposited* | `01_qc/01_01_load_ocm_samples.R` (Cell Ranger `multi` output, raw matrices for SoupX, `molecule_info.h5` for the intronic fraction) |
| COL2A1 patients | P1, P2 × chondrogenic ± IGF1 (150 ng/mL), 14 days; one library | as above | ArrayExpress E-MTAB-17279 (as stated in the submitted manuscript of Schulz et al. 2026; check public release before citing) | same scripts; stage `07_col2a1_igf1` |

Sample IDs are public (`D1-undiff`, `P1-chondro-IGF1`, ...). Donor metadata (sex, age) are in the sample sheet read by `R/io.R::read_sample_sheet()`.

## Reference atlases

| Reference | Role | Source | Built by |
|---|---|---|---|
| Human Primary Cell Atlas (Mabbott et al. 2013), via the Bioconductor package *celldex* (snapshot 2024-02-26) | coarse cell-type labels (SingleR) | Bioconductor *celldex* | `00_references/00_01_prepare_hpca.R` |
| Human embryonic limb atlas (Zhang et al. 2024) | skeletal-mesenchymal author types, in vivo axis | authors' annotated h5ad (`221114LimbCellranger3annotated.minimal.h5ad`, 7.6 GB; placed under `external_references`) | `00_references/00_02_subset_limb_atlas.py`, `00_03_build_limb_reference.R` |
| KPMP kidney atlas (Lake et al. 2023) | origin of undifferentiated UDCs (PEC, tubule, podocyte) | CELLxGENE (KPMP collection), h5ad | `00_references/00_04_build_kidney_reference.R` |
| Bladder urothelium (Santo et al. 2025) | origin, alternative hypothesis | CELLxGENE, h5ad | `00_references/00_05_build_urothelium_reference.R` |
| Articular cartilage (Ji et al. 2019) | chondrocyte states | NCBI GEO GSE104782 (UMI count matrix + cluster table) | `00_references/00_06_build_cartilage_reference.R` |
| Bone-marrow stroma (Bandyopadhyay et al. 2024) | osteo / stromal states | NCBI GEO GSE253355 (MSC subset, Seurat object) | `00_references/00_07_build_bone_marrow_reference.R` |
| Mouse kidney ischaemia-reperfusion time course (Kirita et al. 2020) | injured vs. healthy proximal tubule, PEC, podocyte and urothelium states for undifferentiated UDCs | NCBI GEO GSE139107 (per-time-point DGE matrices + nucleus metadata; placed under `external_references/Kirita2020_GSE139107/`) | `00_references/00_08_pseudobulk_kidney_injury_reference.py`, `03_undiff_identity/03_04_compare_kidney_injury_states.R` |
| Human AKI urine sediment (Klocke et al. 2022) | marker genes of urinary kidney-cell clusters | `DEG_kidney_urine_cells.rds` from github.com/janklocke/Urine-single-cell-sequencing-AKI (placed under `external_references/Klocke2022_urine_AKI/`) | `03_undiff_identity/03_04_compare_kidney_injury_states.R` |

Downloads are expected under `reference_downloads` (`config/paths.yaml`), with file names as in `params$reference_builds`. Each build writes a SingleR reference (SingleCellExperiment) and a Seurat mapping reference with a stored UMAP model (shared recipe in `R/references.R`). CELLxGENE ships only log-normalised values, so the mapping references of kidney and urothelium run on approximate counts (round(expm1(X))). The builds reproduce the objects of an earlier pipeline exactly.

Licensing: GEO data follow the depositing studies' terms. CELLxGENE datasets carry a per-dataset licence, often CC-BY-4.0; check it on the collection page before any redistribution. Neither the atlases nor anything derived from them are redistributed here.

## Other resources

Mouse–human orthologs (1:1) for the Kirita comparison come from the R package *babelgene* (HGNC HCOP-based ortholog predictions).


| Resource | Used for | Read by |
|---|---|---|
| Curated gene-set YAMLs (`<references>/gene_sets/`, citations per signature) | module scores | `02_atlas/02_04_score_gene_modules.R`, `07_col2a1_igf1/07_03_*` |
| MSigDB hallmark gene sets (Liberzon et al. 2015), via *msigdbr* | GSEA of the induction response | `05_dynamics/05_02_test_induction_response.R` |
| Cell states of the COL2A1 short report per cell (Schulz et al. 2026, Fig 3; `<references>/annotations/col2a1_short_report_cell_states/cell_states.csv`) | relating the published states to the QC and fates of this study | `07_col2a1_igf1/07_06_compare_short_report_states.R` |
| 10x Genomics user guide CG000768 Rev A (multiplet rate per sample for OCM) | expected doublet rate | `01_qc/01_03_flag_doublets.R` (`params$qc$doublets`) |
| Cell Ranger BAMs of all 16 samples (`paths$bams`, `paths$bams_col2a1`; same layout as the raw data) | SNP counts per cell | `01_qc/01_08_pileup_snps.R` |
| Common SNPs of 1000 Genomes phase 3 (Auton et al. 2015), MAF > 5 %, hg38: `genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz` from the cellsnp-lite SNP lists (sourceforge.net/projects/cellsnp/files/SNPlist, `paths$snp_panel`) | candidate sites for genotyping | `01_qc/01_08_pileup_snps.R` |

## Citations

- Auton A et al. (1000 Genomes Project Consortium) 2015. *Nature* 526:68–74. PMID 26432245.
- Bandyopadhyay S et al. 2024. *Cell* 187:3120–3140.e29. PMID 38714197.
- Ji Q et al. 2019. *Ann Rheum Dis* 78:100–110. PMID 30026257.
- Kirita Y et al. 2020. *Proc Natl Acad Sci USA* 117:15874–15883. PMID 32571916.
- Klocke J et al. 2022. *Kidney Int* 102:1359–1370. PMID 36049643.
- Lake BB et al. 2023. *Nature* 619:585–594. PMID 37468583.
- Liberzon A et al. 2015. *Cell Syst* 1:417–425. PMID 26771021.
- Mabbott NA et al. 2013. *BMC Genomics* 14:632. PMID 24053356.
- Santo B et al. 2025. *iScience* 28:111628. PMID 39850354.
- Schulz A et al. 2026. *Front Cell Dev Biol* 14:1920598. PMID 42745831. doi:10.3389/fcell.2026.1920598.
- Zhang B et al. 2024. *Nature* 635:668–678 (online 2023). PMID 38057666. doi:10.1038/s41586-023-06806-x.
