# ==============================================================================
# robclv_methods.R — RobCLV et méthodes comparées (code du package)
# ==============================================================================
# Structure des 8 cas simulés, contamination (casewise / cellwise), les 9
# méthodes comparées (run_methode), critères et métriques (ARI, NMI, poids).
#
# Moteurs appelés : CLV_kmeans() (R/CLV_kmeans.R, v6.11) et cellPCA()
# (R/cellPCA.R). CLV-cellPCA-global (v7.0) n'est PAS dans le package : il vit
# dans simulations/moteurs/ et est chargé dans un environnement séparé
# (charger_moteurs(), simulations/simulation_functions.R), passé ici via env_v70.
#
# Identifiants des méthodes -> étiquettes des figures :
#   clv             CLV                 CLV classique (ClustVarLV, multistart)
#   clv_rangs       CLV-ranks           rangs par colonne, réaffectation par Spearman
#   clv_huber       CLV-Huber           huberisation par colonne, puis CLV classique
#   robclv          RobCLV local            poids ROBPCA locaux (od+sd), propagés
#   robclv_od       RobCLV local (od)        ablation, poids od seule
#   robclv_sd       RobCLV local (sd)        ablation, poids sd seule
#   robclv_global   RobCLV global      poids ROBPCA globaux (od+sd), figés
#   cellpca_local   CLV-cellPCA local       cellPCA par cluster (v6.11)
#   cellpca_global  CLV-cellPCA global  cellPCA global, imputation (v7.0)
#   clv_zscore      CLV-zscore          z-score robuste tronqué à 2.5 (Huber c = 2.5)
#   clv_zk_global   CLV-Zk global       poids par observation du Z.k de WGCNA (global)
#   clv_biweight    CLV-biweight        transformation biweight de Tukey (bicor), puis CLV classique
#
# Variantes v2 (corrections octane, voir OPTIONS_V2.md), hors METHODES_INFO
# pour ne pas modifier la campagne existante ; elles sont dans METHODES_INFO_V2 :
#   robclv_v2         RobCLV v2           init seuil n, poids^2, k local 3, hybride
#   robclv_global_v2  RobCLV-global v2    init seuil n, poids^2
#
# Dépendances : rrcov, robustbase, ClustVarLV, mclust, aricode, cellWise.
# ==============================================================================


# ==============================================================================
# 1. STRUCTURE DES CAS ET CHARGEMENT DES DONNÉES
# ==============================================================================

K_CAS <- c(4, 4, 4, 4, 5, 5, 6, 6)
TAILLES_CAS <- list(
  rep(25, 4), rep(25, 4), rep(25, 4), rep(25, 4),     # cas 1 à 4
  c(10, 15, 30, 20, 25), c(10, 15, 30, 20, 25),       # cas 5, 6
  c(5, 10, 15, 20, 25, 30), c(5, 10, 15, 20, 25, 30)  # cas 7, 8
)
TRUE_PARTITIONS <- lapply(TAILLES_CAS, function(t) rep(seq_along(t), times = t))
LABELS_CAS_C    <- paste("Case", 1:8)
CAS_NAMES       <- c("sim_case1", "sim_case2", "sim_case3", "sim_case4",
                     "cas5_deseq_net", "cas6_deseq", "cas7_K6_net", "cas8_K6")

# Charge les 8 jeux. fichiers[i] contient l'objet CAS_NAMES[i] (liste dont
# $Xs est la liste des réplications propres). Si le nom attendu est absent, on
# prend l'unique objet du fichier.
charger_jeux <- function(fichiers) {
  stopifnot(length(fichiers) == 8)
  jeux <- lapply(seq_along(fichiers), function(i) {
    e <- new.env()
    noms <- load(fichiers[i], envir = e)
    obj <- if (CAS_NAMES[i] %in% noms) get(CAS_NAMES[i], envir = e)
           else if (length(noms) == 1) get(noms, envir = e)
           else stop(sprintf("%s : objet %s introuvable (objets : %s)",
                             fichiers[i], CAS_NAMES[i], paste(noms, collapse = ", ")))
    if (is.null(obj$Xs)) stop(fichiers[i], " : pas de champ $Xs")
    obj
  })
  ok <- sapply(TRUE_PARTITIONS, length) == sapply(jeux, function(d) ncol(d$Xs[[1]]))
  if (!all(ok)) stop("Nombre de variables incohérent pour les cas : ",
                     paste(which(!ok), collapse = ", "))
  jeux
}

# Réplication propre r du cas i (recyclée si moins de réplications disponibles)
jeu_propre <- function(jeux, i, r) {
  Xs <- jeux[[i]]$Xs
  as.matrix(Xs[[((r - 1) %% length(Xs)) + 1]])
}


# ==============================================================================
# 2. CONTAMINATION ET GRAINES
# ==============================================================================
# Reprise à l'identique de sim-V8_ablation_od_sd_12.Rmd et des campagnes
# v6.11 (même générateur ligne pour ligne).

# Conditions de contamination. ci est l'indice de condition qui entre dans la
# graine : casewise vmin = 1, casewise vmax = 2, cellwise = 3. La condition
# "propre" (aucune contamination) a ci = 0.
COND_GRID <- data.frame(
  ci        = c(1L, 2L, 3L),
  regime    = c("casewise", "casewise", "cellwise"),
  direction = c("vmin", "vmax", NA),
  condition = c("casewise vmin", "casewise vmax", "cellwise"),
  stringsAsFactors = FALSE)
LIST_CONDITION <- COND_GRID$condition

# --- Cellwise (FICM strict) : B_ij ~ Bernoulli(frac), cellule -> gamma*sigma_j
add_outliers_cellwise_mask <- function(X, frac, gamma) {
  n <- nrow(X); p <- ncol(X)
  sigma <- apply(X, 2, sd)
  mask  <- matrix(runif(n * p) < frac, n, p)
  Xo <- X
  for (j in seq_len(p)) Xo[mask[, j], j] <- gamma * sigma[j]
  list(X = Xo, mask = mask)
}

# --- Casewise (FDCM strict) : ligne remplacée par N(mu + gamma*s_bar*sqrt(p)*v,
# Cov/1.5), v = vecteur propre de plus petite (vmin) ou plus grande (vmax)
# valeur propre. Le tirage runif(n) des lignes est le PREMIER tirage : les
# lignes contaminées sont donc les mêmes sous vmin et vmax et à tout gamma.
add_outliers_casewise_mask <- function(X, frac, gamma, direction = "vmin") {
  direction <- match.arg(direction, c("vmin", "vmax"))
  n <- nrow(X); p <- ncol(X)
  idx <- which(runif(n) < frac)
  mu  <- colMeans(X); Sig <- cov(X)
  eig <- eigen(Sig, symmetric = TRUE)
  v   <- eig$vectors[, if (direction == "vmin") p else 1]
  s_bar  <- mean(apply(X, 2, sd))
  center <- mu + gamma * s_bar * sqrt(p) * v
  rmvn_psd <- function(m, mu, S) {
    e <- eigen(S, symmetric = TRUE)
    L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(mu))
    sweep(matrix(rnorm(m * length(mu)), m, length(mu)) %*% t(L), 2, mu, "+")
  }
  Xo <- X
  if (length(idx)) Xo[idx, ] <- rmvn_psd(length(idx), center, Sig / 1.5)
  mask <- matrix(FALSE, n, p)
  if (length(idx)) mask[idx, ] <- TRUE
  list(X = Xo, mask = mask)
}

# Contamine X selon une condition de COND_GRID ("propre" = aucune).
contaminer <- function(X, condition, frac, gamma) {
  if (condition == "propre")
    return(list(X = X, mask = matrix(FALSE, nrow(X), ncol(X))))
  cg <- COND_GRID[COND_GRID$condition == condition, ]
  if (nrow(cg) != 1) stop("condition inconnue : ", condition)
  if (cg$regime == "cellwise") add_outliers_cellwise_mask(X, frac, gamma)
  else add_outliers_casewise_mask(X, frac, gamma, direction = cg$direction)
}

# Graine des données : indépendante de gamma et de frac (plan apparié). Pour un
# (cas, rep, condition) donné, le masque est le même à tout gamma, et les
# masques sont emboîtés en frac.
graine_donnees <- function(cas, rep, condition) {
  ci <- if (condition == "propre") 0L else COND_GRID$ci[COND_GRID$condition == condition]
  as.integer(10000L * cas + 100L * rep + ci)
}

# Graine propre à chaque méthode : set.seed avant CHAQUE méthode, pour qu'aucune
# méthode n'hérite de l'état du générateur laissé par la précédente.
graine_methode <- function(g_donnees, id_methode) {
  as.integer(g_donnees + 1000000L * match(id_methode, METHODES_INFO$id))
}


# ==============================================================================
# 3. MÉTHODES
# ==============================================================================

METHODES_INFO <- data.frame(
  id      = c("clv", "clv_rangs", "clv_huber", "robclv", "robclv_od",
              "robclv_sd", "robclv_global", "cellpca_local", "cellpca_global",
              "clv_zscore", "clv_zk_global", "clv_biweight"),
  # [23/12/2026] étiquettes alignées sur les noms du papier
  label   = c("CLV", "CLV-ranks", "CLV-bounded (Huber)", "CLV-ROBPCA",
              "CLV-ROBPCA (od)", "CLV-ROBPCA (sd)", "CLV-ROBPCA-global",
              "CLV-cellPCA", "CLV-cellPCA-global", "CLV-zscore", "CLV-Zk global",
              "CLV-bounded (biweight)"),
  # ordre d'affichage (tableaux, légendes) ; l'ordre des lignes, lui, fixe les
  # graines (graine_methode) et ne doit pas changer
  ordre   = c(1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12, 4),
  famille = c("reference", "marginale", "marginale", "robpca", "robpca",
              "robpca", "robpca", "cellpca", "cellpca", "marginale", "zk",
              "marginale"),
  # TRUE : méthode d'ablation, lancée seulement au point de référence
  ablation = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE,
               FALSE, FALSE, FALSE),
  # couleurs de base de R (figures sobres) : une teinte par méthode
  couleur = c("black", "orange", "purple", "blue", "skyblue",
              "steelblue", "navy", "darkgreen", "green3", "pink", "brown",
              "magenta"),
  stringsAsFactors = FALSE)

# [v2 octane] Table étendue : METHODES_INFO + variantes v2. Pour une campagne
# v2, faire METHODES_INFO <- METHODES_INFO_V2 en tête du Rmd. METHODES_INFO
# lui-même n'est PAS modifié : la campagne existante reste identique.
METHODES_INFO_V2 <- rbind(METHODES_INFO, data.frame(
  id       = c("robclv_v2", "robclv_global_v2",
               # [k=1] garde-fou sur n, 1 composante locale, poids locaux ;
               # seule la puissance des poids change (p = 1 ou 2)
               "robclv_n_p1", "robclv_n_p2", "robclv_global_n_p1", "robclv_global_n_p2"),
  label    = c("RobCLV v2", "RobCLV-global v2",
               "RobCLV (p=1)", "RobCLV (p=2)", "RobCLV-global (p=1)", "RobCLV-global (p=2)"),
  famille  = rep("robpca", 6),
  ablation = rep(FALSE, 6),
  couleur  = c("purple", "plum", "blue", "darkgreen", "navy", "green3"),
  ordre    = 13:18,
  stringsAsFactors = FALSE))

# Paramètres par défaut des méthodes (surchargés par le Rmd)
params_defaut <- function() list(
  alpha      = 0.80,   # alpha de PcaHubert / covMcd (rupture ~ 20 %)
  nstart_clv = 20,     # multistart des CLV de référence (ClustVarLV)
  huber_c    = 1.345,  # constante de Huber (95 % d'efficacité sous normalité)
  k_cell     = 1,      # composantes cellPCA par cluster (CLV-cellPCA)
  iter_max   = 20,
  # [v2 octane] réglages des variantes robclv_v2 / robclv_global_v2 uniquement
  seuil_init_v2  = "n",        # garde-fou de l'init sur n (au lieu de p)
  puiss_v2       = 2,          # w = min(1, 1/ratio)^2 : influence bornée
  k_local_v2     = 3,          # composantes de la ROBPCA locale (robclv_v2)
  poids_local_v2 = "hybride")  # min(poids local, poids global) (robclv_v2)

# --- (a) Transformations marginales ------------------------------------------

# Huberisation colonne par colonne (Huber 1964 ; Raymaekers & Rousseeuw 2021) :
# z = (x - med) / MAD, puis psi_c(z) = max(-c, min(c, z)). La corrélation de
# Pearson sur les données huberisées est la corrélation de Huber marginale.
huberiser <- function(X, c = 1.345) {
  apply(X, 2, function(v) {
    s <- mad(v); if (!is.finite(s) || s < 1e-12) s <- sd(v)
    z <- (v - median(v)) / s
    pmax(-c, pmin(c, z))
  })
}

# [v2, 23/12/2026] CLV-bounded (biweight), eq. (biweight) du papier :
# u_ij = (x_ij - med_j) / (9 MAD_j), MAD non normalisé (constant = 1),
# phi(u) = u (1 - u^2)^2 1(|u| < 1), comme la bicor de WGCNA. CLV classique
# est ensuite appliqué aux colonnes transformées (la corrélation de Pearson
# des phi est la bicor, au centrage par la moyenne près).
biweighter <- function(X) {
  apply(X, 2, function(v) {
    s <- mad(v, constant = 1)
    if (!is.finite(s) || s < 1e-12) s <- sd(v) / 1.4826
    u <- (v - median(v)) / (9 * s)
    u * (1 - u^2)^2 * (abs(u) < 1)
  })
}

clv_classique <- function(X, k, P) {
  res <- ClustVarLV::CLV_kmeans(X = X, method = 1, clust = k,
                                nstart = P$nstart_clv)
  as.integer(ClustVarLV::get_partition(res))
}

# --- CLV-ranks : réaffectation par corrélation de Spearman ---------------------
# [v2] Les données sont transformées en rangs (colonne par colonne) et la
# composante latente de chaque groupe est la 1re composante principale des
# rangs standardisés, comme avant. La réaffectation utilise la corrélation de
# Spearman entre x_j et c_k, c'est-à-dire Pearson entre rang(x_j) et rang(c_k).
# Avant, c'était Pearson entre rang(x_j) et c_k (CLV classique sur les rangs).
# Même plan que CLV classique : nstart départs aléatoires, on garde le meilleur
# critère, ici la somme des rho_s^2 qui est la quantité maximisée à
# l'affectation.
clv_rangs_spearman <- function(X, k, P) {
  R <- scale(apply(X, 2, rank))
  p <- ncol(R)

  # composantes latentes (1re CP des rangs de chaque groupe) et rho_s^2 (p x k)
  rho2_groupes <- function(part) {
    C <- sapply(seq_len(k), function(g) {
      Rg <- R[, part == g, drop = FALSE]
      if (ncol(Rg) == 0) return(rep(0, nrow(R)))     # groupe vide
      svd(Rg, nu = 1, nv = 0)$u[, 1]
    })
    rho2 <- suppressWarnings(stats::cor(R, apply(C, 2, rank))^2)
    rho2[is.na(rho2)] <- 0
    rho2
  }

  meilleure <- NULL; meilleur_crit <- -Inf
  for (s in seq_len(P$nstart_clv)) {
    part <- sample(rep_len(seq_len(k), p))
    for (it in seq_len(P$iter_max)) {
      nouv <- max.col(rho2_groupes(part), ties.method = "first")
      if (all(nouv == part)) break
      part <- nouv
    }
    crit <- sum(rho2_groupes(part)[cbind(seq_len(p), part)])
    if (crit > meilleur_crit) { meilleur_crit <- crit; meilleure <- part }
  }
  as.integer(meilleure)
}

# --- (b) RobCLV-global ----------------------------------------------------------

# Poids ROBPCA GLOBAUX : MÊME fonction de poids que RobCLV (v6.11,
# consol_calcul_base, method = 1) :
#   ratio_i = max(od_i / cutoff.od, sd_i / cutoff.sd),  w_i = min(1, 1 / ratio_i)
# mais calculée UNE fois sur toutes les variables, avec la dimension de
# sous-espace de init_robust_partition (k = min(K + 1, 10)). Poids continus.
poids_robpca_global <- function(Xs, K, alpha = 0.80, dist_poids = "both",
                                puiss = 1) {   # [v2 octane] puiss = 1 : d'origine
  dist_poids <- match.arg(dist_poids, c("both", "od", "sd"))
  k_pca <- max(2L, min(K + 1L, 10L, ncol(Xs) - 1L, nrow(Xs) - 1L))
  pc <- rrcov::PcaHubert(Xs, k = k_pca, scale = FALSE, alpha = alpha)
  r_od <- pc@od / (pc@cutoff.od + 1e-12)
  r_sd <- pc@sd / (pc@cutoff.sd + 1e-12)
  ratio <- switch(dist_poids, both = pmax(r_od, r_sd), od = r_od, sd = r_sd)
  w <- pmin(1, 1 / ratio)^puiss
  w[!is.finite(w)] <- 1
  as.numeric(w)
}

# Transformation pondérée : Xt = diag(sqrt(w)) (Xs - mu_w) / sigma_w, avec
# moyennes et écarts-types pondérés. Alors Xt' Xt / sum(w) est exactement la
# matrice de corrélation pondérée de Xs.
# --- (c) CLV-Zk global : poids issus du Z.k de WGCNA -------------------------
# [v2] Connectivité standardisée de chaque observation dans le réseau des
# observations (Horvath 2011, chap. 12 ; WGCNA::adjacency(t(X), type =
# "distance"), puissance 1) :
#   a_ii' = 1 - d_ii'^2 / max d^2,  k_i = sum_{i' != i} a_ii',
#   Z_i = (k_i - moyenne(k)) / écart-type(k).
# Calculé UNE fois, sur toutes les variables standardisées. Une observation
# atypique est peu connectée (Z_i très négatif). Poids de même forme que
# RobCLV (p = 1) : w_i = 1 si Z_i >= -seuil, w_i = seuil / |Z_i| sinon.
poids_zk_global <- function(Xs, seuil = 2.5) {
  D2 <- as.matrix(stats::dist(Xs))^2
  A  <- 1 - D2 / max(D2)
  diag(A) <- 0
  k  <- rowSums(A)
  Z  <- (k - mean(k)) / stats::sd(k)
  w  <- ifelse(Z >= -seuil, 1, seuil / abs(Z))
  list(poids = as.numeric(w), Z = as.numeric(Z))
}

# Même algorithme que RobCLV global, avec les poids Z.k à la place des poids
# ROBPCA. Initialisation par son propre estimateur : Ward sur 1 - |r_w|, où
# r_w est la corrélation pondérée par les poids Z.k.
clv_zk_global <- function(X, K, iter_max = 20, seuil = 2.5) {
  Xs <- scale(as.matrix(X), center = TRUE, scale = TRUE)
  zk <- poids_zk_global(Xs, seuil)
  tr <- transformer_pondere(Xs, zk$poids)
  Rw <- crossprod(tr$Xt) / tr$sw               # corrélations pondérées
  D  <- stats::as.dist(1 - abs(Rw))
  init <- as.integer(stats::cutree(stats::hclust(D, method = "ward.D2"), k = K))
  init_ok <- length(unique(init)) == K
  if (!init_ok) {
    init <- sample(seq_len(K), ncol(Xs), replace = TRUE)
    if (length(table(init)) < K) init[seq_len(K)] <- seq_len(K)
  }
  res <- clv_moments_ponderes(tr$Xt, tr$sw, K, init, iter_max = iter_max)
  c(res, list(init_ok = init_ok, poids = zk$poids, Z = zk$Z))
}

transformer_pondere <- function(Xs, w) {
  sw  <- sum(w)
  mu  <- colSums(w * Xs) / sw
  Xc  <- sweep(Xs, 2, mu, "-")
  sig <- sqrt(colSums(w * Xc^2) / sw)
  sig[!is.finite(sig) | sig < 1e-12] <- 1
  Z <- sweep(Xc, 2, sig, "/")
  list(Xt = sqrt(w) * Z, sw = sw)
}

# CLV (method = 1, strategy = "none") sur Xt avec moments pondérés exacts.
# C'est le CLV classique de v6.11 (SVD par classe, réaffectation au carré de la
# corrélation), où chaque moyenne empirique 1/n sum_i est remplacée par
# 1/sum(w) sum_i w_i. Avec w = 1, on retrouve exactement le CLV classique.
clv_moments_ponderes <- function(Xt, sw, K, groupes, iter_max = 20) {
  n <- nrow(Xt); p <- ncol(Xt)
  critere <- numeric(K); i_final <- 0L
  for (it in seq_len(iter_max)) {
    comp <- matrix(0, n, K); critere <- numeric(K)
    for (k in seq_len(K)) {
      ind <- which(groupes == k)
      if (length(ind) == 0) next
      if (length(ind) == 1) {
        comp[, k] <- Xt[, ind]; critere[k] <- sum(Xt[, ind]^2) / sw
      } else {
        s <- svd(Xt[, ind, drop = FALSE], nu = 1, nv = 0)
        comp[, k] <- s$u[, 1] * s$d[1]
        critere[k] <- s$d[1]^2 / sw
      }
    }
    # cor^2 pondérée (comp et Xt sont centrés au sens pondéré, var(x_j) = 1)
    cov_kj <- crossprod(comp, Xt) / sw
    var_k  <- colSums(comp^2) / sw
    covaC  <- cov_kj^2 / pmax(var_k, 1e-12)
    covaC[var_k < 1e-12, ] <- 0
    nouv <- apply(covaC, 2, which.max)
    nouv <- handle_empty_clusters(nouv, K, covaC,
                                  iter_label = sprintf("robclv_global, iter=%d", it))
    i_final <- it
    if (all(nouv == groupes)) break
    groupes <- nouv
  }
  list(part = as.integer(groupes), critere = sum(critere), nbiter = i_final)
}

# RobCLV-global. Déroulé identique à CLV_kmeans v6.11 (robust = TRUE,
# init_robust = TRUE, nstart = 1, strategy = "none") jusqu'à l'initialisation
# comprise : même prétraitement, même appel init_robust_partition(), dans le
# même ordre, donc la même partition initiale que RobCLV à graine égale.
# Seule différence : les poids sont globaux et figés au lieu d'être recalculés
# par classe et par itération.
robclv_global <- function(X, K, alpha = 0.80, dist_poids = "both", iter_max = 20,
                          seuil_init = "p", puiss = 1) {   # [v2 octane] défauts d'origine
  Xs   <- scale(as.matrix(X), center = TRUE, scale = TRUE)
  init <- init_robust_partition(Xs, K, alpha = alpha, dist_poids = dist_poids,
                                seuil = seuil_init)
  init_ok <- !is.null(init)
  if (!init_ok) {                       # repli identique à CLV_kmeans (nstart = 1)
    init <- sample(seq_len(K), ncol(Xs), replace = TRUE)
    if (length(table(init)) < K) init[seq_len(K)] <- seq_len(K)
  }
  w  <- poids_robpca_global(Xs, K, alpha = alpha, dist_poids = dist_poids,
                            puiss = puiss)
  tr <- transformer_pondere(Xs, w)
  res <- clv_moments_ponderes(tr$Xt, tr$sw, K, init, iter_max = iter_max)
  c(res, list(init_ok = init_ok, poids = w))
}

# --- Aiguillage ------------------------------------------------------------------

# Exécute une méthode. Renvoie part (partition), init_ok, crit (critère de
# l'algorithme sur sa propre partition) et crit_fun (fonction partition ->
# critère, dans l'espace propre de la méthode ; NULL si non disponible).
run_methode <- function(id, X, k, P, env_v70 = NULL) {
  X <- as.matrix(X)
  # [v2 octane] réglage v2 lu dans P, avec repli si P ne le contient pas
  pv2 <- function(nm) if (is.null(P[[nm]])) params_defaut()[[nm]] else P[[nm]]
  robclv_v611 <- function(dist, ...) {
    res <- CLV_kmeans(X = X, K = k, nstart = 1, robust = TRUE, alpha = P$alpha,
                      init_robust = TRUE, method = 1, strategy = "none",
                      dist_poids = dist, robust_type = "robpca",
                      iter.max = P$iter_max, ...)
    Xs <- scale(X)
    list(part = as.integer(res$clusters[2, ]),
         init_ok = isTRUE(res$param$init_robust_ok),
         crit = as.numeric(res$tabres[1, 1]),
         crit_fun = function(part) critere_robpca(Xs, part, P$alpha, dist))
  }
  marginale <- function(Xm) {
    Xs <- scale(Xm)
    part <- clv_classique(Xm, k, P)
    list(part = part, init_ok = NA,
         crit = critere_classique(Xs, part),
         crit_fun = function(pt) critere_classique(Xs, pt))
  }
  switch(id,
    clv       = marginale(X),
    # [v2] rangs + réaffectation par Spearman (au lieu de Pearson)
    clv_rangs = {
      Xr <- apply(X, 2, rank); Xs <- scale(Xr)
      part <- clv_rangs_spearman(X, k, P)
      list(part = part, init_ok = NA, crit = critere_classique(Xs, part),
           crit_fun = function(pt) critere_classique(Xs, pt))
    },
    clv_huber = marginale(huberiser(X, P$huber_c)),
    # [v2] z-score robuste par cellule, z = (x - médiane) / MAD, tronqué à
    # +/- 2.5 : c'est une huberisation avec c = 2.5 (CLV-Huber : c = 1.345)
    clv_zscore = marginale(huberiser(X, 2.5)),
    # [v2, 23/12/2026] CLV-bounded (biweight), fidèle à l'équation du papier
    clv_biweight = marginale(biweighter(X)),
    # [v2] poids par observation issus du Z.k global de WGCNA
    clv_zk_global = {
      r  <- clv_zk_global(X, k, iter_max = P$iter_max)
      tr <- transformer_pondere(scale(X), r$poids)
      list(part = r$part, init_ok = r$init_ok, crit = r$critere,
           crit_fun = function(pt) critere_pondere(tr$Xt, tr$sw, pt),
           poids = r$poids)
    },
    # [v2, 22/12/2026] réglages retenus pour le papier : garde-fou de l'init
    # sur n, ROBPCA locale à 1 composante, poids à la puissance 1
    robclv    = robclv_v611("both", seuil_init = "n"),
    robclv_od = robclv_v611("od",   seuil_init = "n"),
    robclv_sd = robclv_v611("sd",   seuil_init = "n"),
    # [v2 octane] variantes corrigées
    robclv_v2 = robclv_v611("both",
                            seuil_init  = pv2("seuil_init_v2"),
                            puiss_poids = pv2("puiss_v2"),
                            k_local     = pv2("k_local_v2"),
                            poids_local = pv2("poids_local_v2")),
    # [k=1] garde-fou de l'init sur n, ROBPCA locale à 1 composante, poids
    # locaux (pas d'hybride) ; puissance des poids p = 1 ou 2
    robclv_n_p1 = robclv_v611("both", seuil_init = "n", puiss_poids = 1,
                              k_local = 1, poids_local = "local"),
    robclv_n_p2 = robclv_v611("both", seuil_init = "n", puiss_poids = 2,
                              k_local = 1, poids_local = "local"),
    robclv_global_n_p1 = ,
    robclv_global_n_p2 = {
      puiss_g <- if (id == "robclv_global_n_p1") 1 else 2
      r  <- robclv_global(X, k, alpha = P$alpha, iter_max = P$iter_max,
                          seuil_init = "n", puiss = puiss_g)
      tr <- transformer_pondere(scale(X), r$poids)
      list(part = r$part, init_ok = r$init_ok, crit = r$critere,
           crit_fun = function(pt) critere_pondere(tr$Xt, tr$sw, pt),
           poids = r$poids)
    },
    robclv_global_v2 = {
      r  <- robclv_global(X, k, alpha = P$alpha, iter_max = P$iter_max,
                          seuil_init = pv2("seuil_init_v2"), puiss = pv2("puiss_v2"))
      tr <- transformer_pondere(scale(X), r$poids)
      list(part = r$part, init_ok = r$init_ok, crit = r$critere,
           crit_fun = function(pt) critere_pondere(tr$Xt, tr$sw, pt),
           poids = r$poids)
    },
    robclv_global = {
      r  <- robclv_global(X, k, alpha = P$alpha, iter_max = P$iter_max,
                          seuil_init = "n")   # [v2] garde-fou sur n
      tr <- transformer_pondere(scale(X), r$poids)
      list(part = r$part, init_ok = r$init_ok, crit = r$critere,
           crit_fun = function(pt) critere_pondere(tr$Xt, tr$sw, pt),
           poids = r$poids)
    },
    cellpca_local = {
      res <- CLV_kmeans(X = X, K = k, nstart = 1, robust = TRUE, alpha = P$alpha,
                        init_robust = TRUE, method = 1, strategy = "none",
                        robust_type = "cellpca", k_cell = P$k_cell,
                        cellpca_affect = "huber", iter.max = P$iter_max)
      list(part = as.integer(res$clusters[2, ]),
           init_ok = isTRUE(res$param$init_robust_ok),
           crit = as.numeric(res$tabres[1, 1]), crit_fun = NULL)
    },
    cellpca_global = {
      if (is.null(env_v70)) stop("env_v70 requis pour cellpca_global")
      res <- env_v70$CLV_kmeans(X = X, K = k, nstart = 1, robust = TRUE,
                                alpha = P$alpha, init_robust = TRUE, method = 1,
                                strategy = "none", robust_type = "cellpca",
                                iter.max = P$iter_max)
      list(part = as.integer(res$clusters[2, ]),
           init_ok = isTRUE(res$param$init_robust_ok),
           crit = as.numeric(res$tabres[1, 1]), crit_fun = NULL)
    },
    stop("méthode inconnue : ", id))
}


# ==============================================================================
# 4. CRITÈRES (pour le mécanisme vmin : critère de la partition trouvée contre
#    critère de la vraie partition, dans l'espace de la méthode)
# ==============================================================================

critere_classique <- function(Xs, part) {
  n <- nrow(Xs)
  sum(sapply(unique(part[part > 0]), function(k) {
    ind <- which(part == k)
    if (length(ind) == 1) return(var(Xs[, ind]))
    svd(Xs[, ind, drop = FALSE], nu = 0, nv = 0)$d[1]^2 / (n - 1)
  }))
}

critere_robpca <- function(Xs, part, alpha, dist_poids = "both") {
  sum(sapply(unique(part[part > 0]), function(k) {
    consol_calcul_base(1, Xs, which(part == k), robust = TRUE, alpha = alpha,
                       dist_poids = dist_poids, robust_type = "robpca")$critere
  }))
}

critere_pondere <- function(Xt, sw, part) {
  sum(sapply(unique(part[part > 0]), function(k) {
    ind <- which(part == k)
    if (length(ind) == 1) return(sum(Xt[, ind]^2) / sw)
    svd(Xt[, ind, drop = FALSE], nu = 0, nv = 0)$d[1]^2 / sw
  }))
}


# ==============================================================================
# 5. MÉTRIQUES ET DIAGNOSTICS DES POIDS
# ==============================================================================

safe_ari <- function(part, vrai) {
  if (anyNA(part)) return(NA_real_)
  tryCatch(mclust::adjustedRandIndex(part, vrai), error = function(e) NA_real_)
}
safe_nmi <- function(part, vrai) {
  if (anyNA(part)) return(NA_real_)
  tryCatch(aricode::NMI(as.integer(part), as.integer(vrai)),
           error = function(e) NA_real_)
}

# Poids RobCLV LOCAUX recalculés sur la VRAIE partition (code de production
# consol_calcul_base) : découple le pouvoir de détection des erreurs de
# classification en amont. n x K.
poids_locaux_vraie_partition <- function(X, vrai, alpha, dist_poids = "both",
                                         puiss = 1, k_local = 1, hybride = FALSE) {
  # [v2 octane] puiss, k_local, hybride : mêmes options que CLV_kmeans() ;
  # défauts = comportement d'origine
  Xs <- scale(as.matrix(X))
  K  <- max(vrai)
  op <- options(robclv.puiss_poids = puiss, robclv.k_local = as.integer(k_local),
                robclv.w_global = if (hybride)
                  poids_globaux_robpca(Xs, K, alpha = alpha, dist_poids = dist_poids,
                                       puiss = puiss) else NULL)
  on.exit(options(op), add = TRUE)
  W  <- matrix(1, nrow(Xs), K)
  for (k in seq_len(K)) {
    ind <- which(vrai == k)
    if (length(ind) > 1)
      W[, k] <- consol_calcul_base(1, Xs, ind, robust = TRUE, alpha = alpha,
                                   dist_poids = dist_poids,
                                   robust_type = "robpca")$wt
  }
  W
}

# Détection / fausse alarme / AUC par classe. Une observation est contaminée
# pour la classe k si une de ses cellules contaminées porte sur une variable de
# k. En cellwise à p = 100, quasiment aucune ligne n'est saine : fausse alarme
# et AUC sont alors NA (non définies), ce qui est attendu.
weight_diag <- function(W, mask, vrai, thr = 1 - 1e-8) {
  n <- nrow(W); K <- ncol(W)
  auc_fun <- function(score, pos) {
    m <- sum(pos); q <- sum(!pos)
    if (m == 0 || q == 0) return(NA_real_)
    (sum(rank(score)[pos]) - m * (m + 1) / 2) / (m * q)
  }
  do.call(rbind, lapply(seq_len(K), function(k) {
    vk <- which(vrai == k)
    ct <- if (length(vk)) rowSums(mask[, vk, drop = FALSE]) > 0 else rep(FALSE, n)
    w  <- W[, k]
    data.frame(classe = k, n_contam = sum(ct),
               taux_detect    = if (any(ct))  mean(w[ct]  < thr) else NA_real_,
               taux_fausse_al = if (any(!ct)) mean(w[!ct] < thr) else NA_real_,
               poids_moy_cont = if (any(ct))  mean(w[ct])  else NA_real_,
               poids_moy_sain = if (any(!ct)) mean(w[!ct]) else NA_real_,
               auc            = auc_fun(1 - w, ct))
  }))
}

# Structure de corrélation intra / inter-blocs (sévérité effective)
cor_blocs <- function(M, part) {
  C <- cor(M); ks <- unique(part)
  intra <- mean(unlist(lapply(ks, function(k) {
    b <- C[part == k, part == k, drop = FALSE]; b[upper.tri(b)] })))
  inter <- mean(unlist(lapply(seq_along(ks)[-length(ks)], function(a)
    unlist(lapply(seq_along(ks)[-seq_len(a)], function(b)
      abs(C[part == ks[a], part == ks[b]]))))))
  c(intra = intra, inter = inter)
}
