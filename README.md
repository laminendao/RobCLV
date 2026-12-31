# Robust Clustering of Variables around Latent Components

Code, simulated data and results for the paper

> M. L. Ndao, T. Sarré, N. Niang, G. Saporta. *Robust Clustering of Variables around Latent Components*. Submitted to *Statistical Papers*.

The Supplementary Material of the paper (Online Resource 1) is `supplementary.pdf`.

CLV (Clustering of Variables around Latent Components, Vigneau & Qannari 2003) groups variables into clusters, each summarised by a latent component, the first principal component of its variables. Its criterion relies on Pearson correlations and is sensitive to outliers. This repository implements the robust versions of CLV studied in the paper:

| Method in the paper | Identifier in the code | Principle |
|---|---|---|
| CLV | `clv` | classical CLV (reference) |
| CLV-ROBPCA-local | `robclv` | observation weights from ROBPCA, recomputed within each cluster at each iteration |
| CLV-ROBPCA-global | `robclv_global` | one ROBPCA weight per observation, computed once on all variables |
| CLV-cellPCA-local | `cellpca_local` | cellwise robust component (cellPCA) within each cluster, pair-specific weights for the assignment |
| CLV-cellPCA-global | `cellpca_global` | cellPCA fitted once on all variables, classical CLV on the imputed data |
| CLV-bounded (Huber) | `clv_huber` | Huber transformation of each variable, then classical CLV |
| CLV-bounded (biweight) | `clv_biweight` | Tukey biweight transformation of each variable, then classical CLV |
| CLV-ranks | `clv_rangs` | ranks of each variable, assignment with the Spearman correlation |

## Installation

The code is loaded with `source("setup.R")` from the root of the repository; no package installation of the repository itself is needed.

```r
install.packages(c("rrcov", "robustbase", "ClustVarLV", "mclust", "aricode",
                   "cellWise", "ggplot2", "dplyr", "tidyr", "knitr", "rmarkdown"))

# For the application only (WGCNA depends on Bioconductor packages)
install.packages("BiocManager")
BiocManager::install(c("GO.db", "impute", "preprocessCore"))
install.packages("WGCNA")
```

## Quick start

From the root of the repository (in RStudio: *Session > Set Working Directory*):

```r
source("examples/demo.R")
```

The demo contaminates case 1 of the simulations and compares the methods with the true partition (ARI and NMI).

## Repository structure

```
R/                      robust CLV algorithms and methods
  CLV_kmeans.R            CLV algorithm with the robust options (ROBPCA, cellPCA)
  cellPCA.R               cellPCA (Centofanti, Hubert & Rousseeuw)
  robclv_methods.R        the methods of the paper (run_methode(), weights, transformations)
setup.R                 loads the code
examples/demo.R         short example
data/cas01-08.RData     the eight simulation designs (100 clean replications each)
simulations/
  simulation_functions.R           contamination schemes and evaluation
  moteurs/CLV_kmeans_cellpca_global.R  engine used by CLV-cellPCA-global
  campagne_unifiee.Rmd             runs the simulation study
  figures_tables_papier_v2.Rmd     figures and tables of the paper and of the Supplementary Material
  resultats/resultats_nouveaux.rds            results of the simulation study
  resultats/resultats_nouveaux_complement.rds results of the methods added afterwards
  resultats/images_papier_v2/      figures of the paper and of the Supplementary Material
application/
  foie_femelles_application_v7.Rmd  application to the mouse liver data (Section 5)
  foie_marginales_v8.Rmd            marginal methods on the same data (Table of ARI between partitions)
  resultats_foie_v7/partitions_genes.csv  gene partitions of WGCNA, CLV and the robust PCA-based methods
```

## Reproducing the results

All `.Rmd` files are knitted from the root of the repository (or from their own folder: they find the root by themselves).

**Simulations.** The simulation study is long. Its results are provided in `simulations/resultats/`, so the figures and tables can be rebuilt without running it again:

1. `simulations/figures_tables_papier_v2.Rmd` reads the results and writes the figures (`simulations/resultats/images_papier_v2/`) and the LaTeX tables (`simulations/resultats/tables_papier_v2/`).
2. `simulations/campagne_unifiee.Rmd` runs the study (`LANCER <- TRUE`, the default). Data sets already stored in `resultats_nouveaux.rds` are skipped, so to rerun everything from scratch, move this file out of `simulations/resultats/` first. With `LANCER <- FALSE`, the file only reads the stored results. The contamination is drawn with fixed seeds, so all methods see the same contaminated data.

**Application.** The data are the female mouse liver data of Ghazalpour et al. (2006), used in the WGCNA tutorials (Langfelder & Horvath, 2008). They are not included in this repository.

1. Download `FemaleLiver-Data.zip` from the WGCNA tutorials page (https://horvath.genetics.ucla.edu/html/CoexpressionNetwork/Rpackages/WGCNA/Tutorials/) and put `LiverFemale3600.csv` in `application/data_wgcna/`.
2. Knit `application/foie_femelles_application_v7.Rmd`: atypical mice, contributions, weights, stability of the partitions and gene partitions. CLV-cellPCA-local is the slowest method (several minutes).
3. Knit `application/foie_marginales_v8.Rmd`: runs the marginal methods and completes the matrix of ARI between partitions. It reads `application/resultats_foie_v7/partitions_genes.csv`.

## Main references

- Vigneau, E., Qannari, E. M. (2003). Clustering of variables around latent components. *Communications in Statistics – Simulation and Computation*, 32(4), 1131–1150.
- Hubert, M., Rousseeuw, P. J., Vanden Branden, K. (2005). ROBPCA: a new approach to robust principal component analysis. *Technometrics*, 47(1), 64–79.
- Centofanti, F., Hubert, M., Rousseeuw, P. J. (2026). Robust principal components by casewise and cellwise weighting. *Technometrics*, 68(3), 584–601.
- Langfelder, P., Horvath, S. (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*, 9, 559.
- Ghazalpour, A., et al. (2006). Integrating genetic and network analysis to characterize genes related to mouse weight. *PLoS Genetics*, 2(8), e130.

## Contact

Mouhamadou Lamine Ndao, CEDRIC, CNAM, Paris (mouhamadou.ndao@lecnam.net).
