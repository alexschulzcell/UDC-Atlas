# UDC-Atlas

Code for the paper

> **Donor identity rivals culture medium in urine-derived cells: a single-cell reference**
> Alexander Zentgraf, Emily M. Brockmann, Michael Schubert, Arif B. Ekici, Steffen Uebe and Christian T. Thiel
> *Manuscript submitted.*

The repository goes from the Cell Ranger output to every figure and supplementary table of the paper. Data are not stored here (see [Data](#data)).

## What the paper shows

Urine-derived cells (UDCs) are a non-invasive source of patient cells for disease models. We profiled UDCs of four healthy donors (D1–D4) in expansion medium and after 14 days in widely used chondrogenic and osteogenic induction media (single-cell RNA-seq, 39,484 cells, sample identity confirmed by SNP genotypes).

| | | Figure |
|---|---|---|
| Donor or medium? | Without any batch correction, the donor explains as much expression variance as the medium: 61 % of the most variable genes are led by the donor (56–69 % with any one donor left out). | Fig. 1, Fig. S2 |
| Identity | Each donor contributes a kidney-like identity (renal HOX code, mapping to kidney rather than urothelium) with its own mix of cell states. | Fig. 2, Fig. S3a |
| Persistence | A donor's deviation from the others is kept in every medium (r = 0.71), while all four donors respond to both induction media with shared glucocorticoid, TGF-β and matrix programmes. | Fig. 3, Fig. S3b |
| Yardstick | Cells of two *COL2A1* patients, projected onto the atlas, are read against the range of all four healthy donors. Single healthy donors as controls give spurious calls or miss differences; a model of the measured donor variation estimates how many healthy controls are needed (about 15 for 5% false calls per cell state). | Fig. 4, Fig. S4, Fig. S5 |

Donor differences are described as associations; condition and library coincide by design, so medium effects are condition-associated.

## Repository layout

```
config/      params.yaml (every threshold and parameter, seed 42) · gene_sets/ (curated signatures with sources)
             labels.yaml · state_names.yaml (display names, colours) · paths.example.yaml
R/           shared functions (I/O, analysis helpers, label check, figure theme)
analysis/    numbered stages; each script reads only outputs of earlier stages
  00_references/         reference objects from public atlases
  01_qc/                 loading, ambient RNA, doublets, cell filtering, sample identity (SNP genotypes)
  02_atlas/              normalisation, embeddings (no correction across media), cell states, reference mapping
  03_undiff_identity/    origin and kidney-injury features of cells in expansion medium
  04_lineage_fidelity/   canonical lineage genes; label check of transferred reference labels
  05_dynamics/           pseudobulk response to the induction media
  06_donor_variation/    variance partition (donor vs medium), leave-one-donor-out, persistence, pseudobulk PCA, gene-level power
  07_col2a1_igf1/        projection of patient cells, off-atlas calibration, comparison with healthy donors, false alarms, simulated control numbers
figures/     one script per figure (fig_1 … fig_4, fig_s1 … fig_s5); reads result tables, computes nothing
tables/      Additional file 3 (supplementary tables); reads result tables, computes nothing
docs/        data sources and citations
```

Scripts are named `<stage>_<step>_<verb>_<object>`. Each starts with a header listing its purpose, inputs, outputs, the figure panels it feeds, the parameters it uses and its approximate runtime.

## Data

| Cohort | Design | Accession |
|---|---|---|
| Atlas | D1–D4 × expansion / chondrogenic / osteogenic medium, one library per medium (10x GEM-X Universal 3′ v4, on-chip multiplexing) | ArrayExpress [E-MTAB-17751](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-17751) |
| *COL2A1* patients | P1, P2 × chondrogenic medium ± IGF1, one library | ArrayExpress [E-MTAB-17280](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-17280) |

Public reference atlases and other resources are listed with their sources in [`docs/DATA_SOURCES.md`](docs/DATA_SOURCES.md); they are not redistributed here.

## Reproducing the analysis

1. Download the Cell Ranger `multi` output of both studies and the reference atlases (`docs/DATA_SOURCES.md`).
2. Copy `config/paths.example.yaml` to `config/paths.yaml` and point it at the data, the references and two output folders (results, objects).
3. Restore the R environment (R 4.4.3, Seurat 5.5): `renv::restore()`. Python 3.12 with anndata, pandas, scipy, openpyxl and PyYAML runs the `.py` steps. The genotype step (`01_08`) also needs cellsnp-lite 1.2.3 and vireo 0.5.9 (Linux or WSL).
4. Run everything in order with `Rscript run_all.R`, or single stages, e.g. `Rscript run_all.R 06_donor_variation figures tables`.

Figures are written to `<results>/figures/` (PDF, PNG and TIFF), Additional file 3 to `<results>/tables/`. A full run takes several hours on a 16 GB / 8-core machine; the longest steps are the SNP pileup and the off-atlas calibration.

## Citation

Please cite the paper (reference will be added on publication) and this repository (`CITATION.cff`).

## License

Code: MIT (`LICENSE`).

## Contact

Christian T. Thiel (corresponding author), Institute of Human Genetics, Universitätsklinikum Erlangen, Friedrich-Alexander-Universität Erlangen-Nürnberg (christian.thiel@uk-erlangen.de).
