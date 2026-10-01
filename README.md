# UDC-Atlas

**A single-cell atlas of urine-derived cells under skeletal induction**

Analysis code for *"A single-cell atlas of urine-derived cells reveals donor-specific stromal responses to skeletal induction"* (Schulz, Brockmann, Schubert, Ekici, Uebe and Thiel; manuscript submitted).

Urine-derived cells (UDCs), often termed urine-derived stem cells (USCs), are a non-invasive source of patient cells for skeletal disease models. This repository contains every step from Cell Ranger output to the published figures:

- a **single-cell atlas** of UDCs from four healthy donors, undifferentiated and after 14 days of chondrogenic or osteogenic induction (39,484 cells), with genetically confirmed sample identity;
- a **fate catalogue** of reproducible cell states per condition, named by the genes they express;
- a **label check** that tests every transferred reference label against the genes that define it in its own reference (`R/label_check.R`);
- the **application to patient cells**: projection of *COL2A1*-variant UDCs onto the atlas with a calibration on held-out healthy donors.

## Main findings

| | |
|---|---|
| Identity | Undifferentiated UDCs carry a renal HOX code and the programme of injured kidney epithelium (VCAM1+ tubular and parietal epithelial features; closest to injured tubular cells in AKI urine) and show few transcriptional progenitor features. |
| Induction | After 14 days in monolayer, chondrogenic medium induces TGF-β-responsive fibrous-matrix and contractile states and osteogenic medium reduces this programme; neither starts a chondrocyte or osteoblast programme. |
| Label check | Several confident skeletal reference labels (e.g. osteo-like bone-marrow stroma, interzone) do not hold up against their defining genes. |
| Donors | The donor explains more expression variance than the medium, and each donor keeps its pattern across conditions. |
| Patients | *COL2A1* patient cells fall within the healthy spectrum, at its matrix-rich end. |

## The label check in brief

Label transfer always returns the best match within a reference, even when the matching cell type is missing from it. The label check asks whether the query cells actually carry the genes that define a label:

```r
source("R/label_check.R")                        # needs Matrix and presto
cand <- label_marker_candidates(ref_logcounts, ref_labels)          # reference only
mk   <- select_label_markers(cand, drop = housekeeping_genes)       # top 30 per label
pct  <- detection_pct(query_logcounts[unique(mk$feature), ], query_units)
rec  <- label_recovery(pct, mk)                  # units x labels; 0 = as in other cells, 1 = as in the label
```

Values near 0 reject a label; intermediate values are compatible with it but do not prove it. The thresholds used in the paper are in `config/params.yaml` (`lineage_fidelity: label_check`), and `analysis/04_lineage_fidelity/04_02_check_label_markers.R` shows the full application, including the exclusion of housekeeping-like and genotype genes.

## Data

| Cohort | Design | Chemistry | Accession |
|---|---|---|---|
| Atlas | 4 healthy donors (D1–D4) × undifferentiated / chondrogenic / osteogenic, one library per condition | 10x GEM-X Universal 3′ v4, on-chip multiplexing | ArrayExpress, *accession upon publication* |
| COL2A1 | 2 patients (P1, P2) × chondrogenic ± IGF1 (150 ng/mL) | as above | ArrayExpress E-MTAB-17279 |

Public reference atlases (kidney, urothelium, articular cartilage, bone-marrow stroma, embryonic limb, Human Primary Cell Atlas) are listed with their sources in [`docs/DATA_SOURCES.md`](docs/DATA_SOURCES.md); they are not redistributed here.

## Repository layout

```
config/      params.yaml (every threshold and parameter) · labels.yaml (display names) ·
             state_names.yaml (fates, colours) · paths.example.yaml
R/           shared functions, including label_check.R
analysis/    numbered stages; each script reads only outputs of earlier stages
  00_references/         build reference objects from public atlases
  01_qc/                 loading, ambient RNA, doublets, cell filtering, sample identity (SNP genotypes)
  02_atlas/              normalisation, integration across donors, states and fates, reference mapping
  03_undiff_identity/    origin, kidney injury states and stem/progenitor-associated features of undifferentiated UDCs
  04_lineage_fidelity/   chondrogenic and osteogenic states vs. in vivo references; label check
  05_dynamics/           neighbourhoods between conditions, pseudobulk induction response
  06_donor_variation/    variance partitioning and persistent donor patterns
  07_col2a1_igf1/        projection of patient cells, off-atlas calibration, IGF1 criterion
figures/     one script per figure; reads result tables, computes nothing
tables/      one script per supplementary table (Excel); reads result tables, computes nothing
docs/        data sources
```

Scripts are named `<stage>_<step>_<verb>_<object>.R`. Every script starts with a header listing its purpose, inputs, outputs, the figure panels it feeds, the parameters it uses and its approximate runtime.

## Reproducing the analysis

1. Download the raw data (Cell Ranger `multi` output per library) and the reference atlases (see `docs/DATA_SOURCES.md`).
2. Copy `config/paths.example.yaml` to `config/paths.yaml` and point it at the data, the references and two output folders (results, objects).
3. Restore the R environment (R 4.4.3, Seurat 5.5): `renv::restore()`. The genotype step (`01_08`) additionally needs cellsnp-lite 1.2.3 and vireo 0.5.9 (run in WSL/Linux).
4. Run all stages in order: `Rscript run_all.R`, or single stages, e.g. `Rscript run_all.R 04_lineage_fidelity figures tables`.

All random steps use seed 42. A full run takes several hours on a 16 GB / 8-core machine; the longest steps are CytoTRACE 2 (~4 h) and the SNP pileup (~2 h).

## Citation

If you use this code or the label check, please cite the accompanying article (citation will be added upon publication) and this repository (see `CITATION.cff`).

## License

Code: MIT (see `LICENSE`).

## Contact

Christian T. Thiel (lead contact), Institute of Human Genetics, Universitätsklinikum Erlangen, Friedrich-Alexander-Universität Erlangen-Nürnberg — christian.thiel@uk-erlangen.de
