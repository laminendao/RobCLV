# RobCLV — Clustering robuste de variables autour de composantes latentes

Code et données de l'article *RobCLV* (Ndao, Niang et Sarre, CEDRIC, CNAM Paris), soumis au *Journal of Multivariate Analysis*.

RobCLV est une extension robuste de la méthode CLV (Clustering of Variables around Latent Variables, Vigneau & Qannari 2003). Les observations reçoivent des poids ROBPCA (Hubert et al. 2005) calculés dans chaque groupe à partir des distances orthogonale (od) et de score (sd). Ces poids sont recalculés à chaque itération, et l'algorithme part d'une initialisation robuste.

## Démarrage rapide

```r
# Depuis la racine du dépôt (dans RStudio : Session > Set Working Directory)
install.packages(c("rrcov", "robustbase", "ClustVarLV", "mclust", "aricode",
                   "cellWise", "ggplot2", "dplyr", "tidyr", "knitr", "rmarkdown"))

source("examples/demo.R")
```

La démo contamine 10 % des lignes du cas 1 (casewise, direction `vmin`, γ = 6) et compare les méthodes à la vraie partition :

```
       methode   ARI   NMI
           CLV 0.173 0.350
     CLV-ranks 0.663 0.753
        RobCLV 1.000 1.000
 RobCLV-global 0.464 0.560
```

Ces valeurs ont été obtenues avec R 4.5.3 sur macOS (Apple Silicon), l'environnement des simulations du papier. CLV, CLV-ranks et RobCLV donnent les mêmes valeurs sur toutes les plateformes testées. RobCLV-global, lui, peut varier légèrement d'une machine à l'autre (par exemple 0.407 sous Linux avec R 4.3.3). Ses poids ROBPCA sont calculés une seule fois sur toutes les variables : une petite différence numérique dans `PcaHubert` suffit à changer la partition finale.

## Utiliser RobCLV sur ses propres données

```r
source("setup.R")     # charge le code de R/ (ou library(RobCLV), voir plus bas)

# X : matrice n x p (observations en lignes, variables en colonnes)
fit <- CLV_kmeans(X = X, K = 4, nstart = 1, robust = TRUE, alpha = 0.80,
                  init_robust = TRUE, method = 1, strategy = "none",
                  dist_poids = "both", robust_type = "robpca")
fit$clusters[2, ]   # groupe de chaque variable
```

Pour lancer n'importe laquelle des méthodes comparées avec une interface unique : `run_methode(id, X, K, params_defaut())` (identifiants dans le tableau ci-dessous).

## Contenu du dépôt

Le dépôt est structuré comme un package R. Ce qui est dans `R/` constitue le package, et le reste (exemples, simulations) est exclu du build via `.Rbuildignore`.

```
RobCLV/
├── DESCRIPTION, NAMESPACE           # métadonnées du package
├── setup.R                          # charge R/ sans installer (mode script)
├── R/                               # ── code du package ──
│   ├── CLV_kmeans.R                 # moteur v6.11 : CLV, RobCLV, CLV-cellPCA
│   ├── cellPCA.R                    # cellPCA (version patchée indnot/keep)
│   └── robclv_methods.R             # 9 méthodes (run_methode), contamination,
│                                    #   critères, métriques
├── data/
│   └── cas01.RData … cas08.RData    # les 8 jeux simulés de référence
├── examples/
│   └── demo.R                       # exemple minimal
└── simulations/                     # ── reproduction du papier (hors package) ──
    ├── campagne_unifiee.Rmd
    ├── simulation_functions.R       # plan, exécution, résumés, figures, tables
    ├── moteurs/
    │   └── CLV_kmeans_cellpca_global.R   # moteur v7.0 (CLV-cellPCA-global)
    └── resultats/
        └── resultats_papier.rds     # résultats bruts de la campagne (100 réplications)
```

Le moteur v7.0 reste hors du package parce qu'il redéfinit les mêmes fonctions que v6.11 (`CLV_kmeans`, `init_robust_partition`, …). `charger_moteurs()` le charge donc dans un environnement séparé.

## Méthodes comparées

| Identifiant | Nom | Principe |
| --- | --- | --- |
| `clv` | CLV | CLV classique (ClustVarLV, multistart) |
| `clv_rangs` | CLV-ranks | rangs par colonne, puis CLV classique |
| `clv_huber` | CLV-Huber | huberisation par colonne, puis CLV classique |
| `robclv` | **RobCLV** | poids ROBPCA locaux (od + sd), recalculés par groupe |
| `robclv_od` | RobCLV (od) | ablation : poids od seuls |
| `robclv_sd` | RobCLV (sd) | ablation : poids sd seuls |
| `robclv_global` | RobCLV-global | poids ROBPCA calculés une fois sur toutes les variables |
| `cellpca_local` | CLV-cellPCA | cellPCA par groupe |
| `cellpca_global` | CLV-cellPCA-global | cellPCA global avec imputation (moteur des simulations) |

Les méthodes robustes multivariées (RobCLV et ses variantes, cellPCA) partagent la même initialisation robuste.

## Données simulées

| Cas | K | Taille des groupes | n × p |
| --- | --- | --- | --- |
| 1–4 | 4 | 25, 25, 25, 25 | 100 × 100 |
| 5–6 | 5 | 10, 15, 30, 20, 25 | 120 × 100 |
| 7–8 | 6 | 5, 10, 15, 20, 25, 30 | 120 × 105 |

Chaque fichier contient un objet dont le champ `$Xs` est la liste des 100 réplications propres. La contamination est ajoutée à la volée par `contaminer()` :

- **casewise** : une fraction τ des lignes est remplacée par des observations décalées de γ le long du vecteur propre de plus petite (`vmin`) ou de plus grande (`vmax`) valeur propre ;
- **cellwise** : chaque cellule est remplacée par γ·σⱼ avec probabilité τ.

Les graines sont fixées par `graine_donnees()` et `graine_methode()`, donc tout est reproductible.

## Reproduire les simulations du papier

Ouvrir `simulations/campagne_unifiee.Rmd` et le knitter. Il charge le package via `setup.R`, puis `simulations/simulation_functions.R`. Les chemins sont relatifs à la racine du dépôt, et le Rmd s'y place tout seul.

- **Par défaut** (`LANCER <- FALSE`), le Rmd relit `resultats_papier.rds` et régénère toutes les figures et tables du papier en quelques minutes. Elles sont écrites dans `simulations/resultats/images/` et `simulations/resultats/tables/`.
- **Pour relancer la campagne**, mettre `LANCER <- TRUE`. La campagne complète (8 cas × 100 réplications × 9 méthodes) prend plusieurs heures : le Rmd affiche une estimation avant de démarrer, et le calcul est parallélisé sur `N_COEURS`. Pour un test rapide, mettre `CAS_RUN <- 1`, `N_REP <- 2` et `N_REP_VMAX <- 2` (environ 3 minutes). Les nouveaux résultats vont dans `resultats_nouveaux.rds`, sans écraser ceux du papier.

## Installer comme package

Le dépôt s'installe comme un package, y compris depuis un dépôt GitHub privé (avec un token d'accès) :

```r
remotes::install_github("<compte>/RobCLV", auth_token = "<token GitHub>")
# ou, depuis une copie locale :
install.packages("chemin/vers/RobCLV", repos = NULL, type = "source")

library(RobCLV)       # remplace source("setup.R")
```

Le mode script (`source("setup.R")`) et le mode package donnent exactement les mêmes résultats.

## Dépendances

R ≥ 4.1 et les packages `rrcov`, `robustbase`, `ClustVarLV`, `mclust`, `aricode`, `cellWise`, `ggplot2`, `dplyr`, `tidyr`, `knitr`, `rmarkdown`. Le package `parallel` fait partie de R de base.

Testé avec R 4.5.3 (macOS, Apple Silicon) et R 4.3.3 (Linux).

## Références

- Vigneau, E. & Qannari, E. M. (2003). Clustering of variables around latent components. *Communications in Statistics – Simulation and Computation*, 32(4).
- Hubert, M., Rousseeuw, P. J. & Vanden Branden, K. (2005). ROBPCA: a new approach to robust principal component analysis. *Technometrics*, 47(1).
- Centofanti, F., Hubert, M. & Rousseeuw, P. J. (2024). Robust principal components by casewise and cellwise weighting. Le fichier `R/cellPCA.R` reprend leur implémentation de cellPCA, légèrement modifiée.

## Contact

Mouhamadou Lamine Ndao, CEDRIC, Conservatoire National des Arts et Métiers, Paris.
