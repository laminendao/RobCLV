# ==============================================================================
# demo.R — RobCLV en quelques lignes
# ==============================================================================
# À lancer depuis la racine du dépôt RobCLV/ :
#   Rscript examples/demo.R      (ou source("examples/demo.R") dans RStudio,
#                                 avec la racine du dépôt comme répertoire de travail)
#
# Contenu : on prend le cas 1 (4 blocs de 25 variables), on contamine 10 % des
# lignes (casewise, direction vmin, gamma = 6), puis on compare CLV classique,
# CLV-ranks et RobCLV à la vraie partition (ARI, NMI).
# ==============================================================================

source("setup.R")                     # ou library(RobCLV) une fois le package installé

P <- params_defaut()

# --- 1. Données : réplication 1 du cas 1 ---------------------------------------
cas <- 1
e <- new.env(); load(sprintf("data/cas%02d.RData", cas), envir = e)
jeu  <- get(CAS_NAMES[cas], envir = e)
X    <- as.matrix(jeu$Xs[[1]])
vrai <- TRUE_PARTITIONS[[cas]]
K    <- K_CAS[cas]
cat(sprintf("Cas %d : n = %d observations, p = %d variables, K = %d groupes\n",
            cas, nrow(X), ncol(X), K))

# --- 2. Contamination ----------------------------------------------------------
set.seed(graine_donnees(cas, rep = 1, condition = "casewise vmin"))
cont <- contaminer(X, condition = "casewise vmin", frac = 0.10, gamma = 6)
cat(sprintf("Lignes contaminées : %d sur %d\n\n", sum(rowSums(cont$mask) > 0), nrow(X)))

# --- 3. Méthodes ---------------------------------------------------------------
# Identifiants disponibles : clv, clv_rangs, clv_huber, robclv, robclv_od,
# robclv_sd, robclv_global, cellpca_local
# (cellpca_global demande en plus le moteur v7.0 : voir simulations/)
methodes <- c("clv", "clv_rangs", "robclv", "robclv_global")

res <- do.call(rbind, lapply(methodes, function(m) {
  set.seed(123)
  duree <- system.time(r <- run_methode(m, cont$X, K, P))[["elapsed"]]
  data.frame(methode = METHODES_INFO$label[METHODES_INFO$id == m],
             ARI = round(safe_ari(r$part, vrai), 3),
             NMI = round(safe_nmi(r$part, vrai), 3),
             secondes = round(duree, 1))
}))
print(res, row.names = FALSE)

# --- 4. Utiliser RobCLV sur vos propres données --------------------------------
# X : matrice n x p (observations en lignes, variables en colonnes), K : nombre
# de groupes de variables.
#
#   fit <- CLV_kmeans(X = X, K = K, nstart = 1, robust = TRUE, alpha = 0.80,
#                     init_robust = TRUE, method = 1, strategy = "none",
#                     dist_poids = "both", robust_type = "robpca")
#   fit$clusters[2, ]     # groupe de chaque variable
