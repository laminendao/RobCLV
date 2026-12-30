# ==============================================================================
# CLV_kmeans — Version v7.0 (robust_type : robpca | huber | cellpca)
# ==============================================================================
#
# NOUVEAUTÉS v7.0 (18 oct. 2026) vs v6.9 :
#
#  [NEW v7.0] robust_type = "cellpca" : robustesse CELLWISE par IMPUTATION
#          (voie B1 : cellPCA de Centofanti-Hubert-Rousseeuw appliqué UNE FOIS
#          à la matrice prétraitée). X est remplacé par Ximp = Xfit +
#          weights_c * (X - Xfit), puis l'algorithme tourne en CLASSIQUE sur
#          Ximp (robust forcé à FALSE en interne). Prérequis :
#          source("R/cellPCA.R") (version patchée v7.0) et package cellWise.
#          L'objet cellPCA complet est renvoyé dans $cellpca.
#
#  [NEW v7.0] Ximp est RE-STANDARDISÉ après imputation. X étant réduit par
#          l'écart-type classique (gonflé par les cellules aberrantes) avant
#          cellPCA, les colonnes imputées auraient sinon une variance < 1,
#          d'autant plus faible que la variable était contaminée : le CLV
#          classique (covariance) sous-pondérerait ces variables.
#
#  [NEW v7.0] k_cell (nombre de composantes de l'ACP cellwise, distinct de K)
#          vaut K par défaut (k_cell = NULL). Les cellules signalées étant
#          imputées par leur projection sur un sous-espace de dimension k_cell,
#          un k_cell < K tirerait les valeurs imputées vers quelques axes et
#          pourrait créer des corrélations parasites entre blocs.
#
#  [NEW v7.0] INITIALISATION : sous "cellpca", init_robust = TRUE applique
#          EXACTEMENT init_robust_partition() de v6 (ROBPCA global + filtre
#          dist_poids + CAH Ward.D2 sur 1 - |cor|), calculée sur la matrice
#          prétraitée AVANT imputation. Les bras RobCLV, CLV-Huber et cellpca
#          partent donc de la même partition : l'écart d'ARI mesure la
#          robustification, pas le départ. nstart reste forcé à 1.
#
#  [FIX-13 v7.0] run_strategy_kplusone() : critère K+1 = somme des critères
#          de classe + rho x (nb de variables en classe bruit). Sans ce terme,
#          combiné à FIX-11, la meilleure itération était quasi toujours la
#          partition initiale (aucune variable au bruit). Vérifié sur données
#          simulées (4 blocs x 10 variables, 5 % de cellules contaminées).
#
# ------------------------------------------------------------------------------
# CORRECTIFS v6.9 (18 oct. 2026) vs v6.8 (inchangés) :
#
#  [FIX-10] run_strategy_kplusone(), method=2 : affectation et score sur la
#          corrélation SIGNÉE (which.max(covaC[, j]), sans abs), cohérente avec
#          le critère CLV local et avec consol_affect() utilisée par "none" et
#          "sparselv". Une variable anticorrélée à toutes les latentes passe
#          sous rho et rejoint la classe bruit (0).
#
#  [FIX-11] run_strategy_kplusone() et run_strategy_sparselv() : décalage
#          d'une itération supprimé. Le critère, les composantes (et loadings)
#          étaient ceux de la partition de l'itération i, mais la partition
#          renvoyée était celle de l'itération i+1. On mémorise désormais
#          best_groups = partition qui a produit best_crit, et on la renvoie.
#
#  [FIX-12] run_strategy_kplusone() et run_strategy_sparselv() : test de
#          convergence. identical() comparait un vecteur entier (new_groupes)
#          à un vecteur double (colonne de cc_consol) et renvoyait toujours
#          FALSE : les deux stratégies tournaient systématiquement jusqu'à
#          iter.max. Remplacé par all(new_groupes == ...).
#
#  run_strategy_none() et robust_type="robpca"/"huber" ne sont pas modifiés.
#  Les résultats obtenus avec strategy="none" (ou rho = 0) sont inchangés.
#
# ------------------------------------------------------------------------------
# NOUVEAUTÉS de v6.8 (inchangées) :
#
#  [NEW v6.8] robust_type = "robpca" | "huber" sélectionne la NATURE de la
#          robustification, à structure algorithmique constante :
#
#          "robpca" (défaut, = comportement v6.7, RobCLV) :
#             - critère  : variance PONDÉRÉE par les poids ROBPCA (FIX-9)
#             - réaffect.: corrélation pondérée par ces mêmes poids
#             Robustesse par pondération d'OBSERVATION, multivariée, propagée
#             depuis l'ajustement PcaHubert de chaque classe.
#
#          "huber" (= comportement v6.1, CLV-Huber) :
#             - critère  : variance NON pondérée, var(comp) (wt uniformes)
#             - réaffect.: corrélation de Huber MARGINALE (huber_cross), poids
#                          calculés variable par variable via médiane/MAD
#             Robustesse par huberisation MARGINALE au seul niveau de la
#             réaffectation. comp reste issu de PcaHubert dans les deux cas.
#
#          Les deux variantes ne diffèrent donc que par l'endroit et la nature
#          de la robustification, tout le reste (initialisation, stratégies,
#          gestion des classes vides, prétraitement) étant identique. C'est ce
#          qui rend leur comparaison interprétable : à l'inverse, comparer
#          v6.1 et v6.7 mélangerait l'effet de la méthode avec init_robust,
#          FIX-8 et FIX-9.
#
#          method=2 : sous "huber", le poids MCD n'est pas calculé (wt
#          uniformes) et la réaffectation passe par huber_cross. L'appel à
#          covMcd() est donc économisé.
#
#          dist_poids reste sans effet sous robust_type="huber", puisque
#          aucune distance ROBPCA n'entre alors dans le calcul. Un
#          avertissement le signale si les deux sont spécifiés ensemble.
#
#  [PERF v6.8] huber_cross() est VECTORISÉE. L'ancienne double boucle K x p
#          effectuait K*p passages R contenant chacun plusieurs opérations de
#          longueur n (600 passages pour K=6, p=100, à chaque itération de
#          l'algorithme). Toutes les sommes pondérées s'écrivent comme des
#          produits matriciels, le poids w_i = Wc[i,k]*Wx[i,j] dépendant de k
#          ET de j :
#             sw   = Wc' Wx            S_cc = (Wc o comp^2)' Wx
#             S_c  = (Wc o comp)' Wx   S_xx = Wc' (Wx o X^2)
#             S_x  = Wc' (Wx o X)      S_cx = (Wc o comp)' (Wx o X)
#          puis cov = S_cx/sw - mk*mj, var_k = S_cc/sw - mk^2, etc.
#          Équivalence numérique vérifiée (écart max < 1e-15).
#
# ------------------------------------------------------------------------------
# NOUVEAUTÉS de v6.7 (inchangées) :
#
#  [NEW v6.7] dist_poids = "both" | "od" | "sd" gouverne, pour method=1, la ou
#          les distances ROBPCA utilisées à DEUX endroits, de façon cohérente :
#          (1) init_robust_partition() — filtre des observations saines ;
#          (2) consol_calcul_base() — poids par observation et par classe,
#              ratio_i = max(od_i/cutoff.od, sd_i/cutoff.sd) pour "both",
#              puis wt_i = min(1, 1/ratio_i).
#          "both" reproduit exactement le comportement v6.6.
#          method=2 (poids MCD) n'est pas concernée : une seule distance.
#
# ------------------------------------------------------------------------------
# NOUVEAUTÉS de v6.6 (inchangées) :
#
#  [NEW-1] INITIALISATION ROBUSTE (init_robust = TRUE) : ACP robuste globale,
#          filtrage, corrélation sur observations saines, CAH Ward.D2 sur
#          1 - |cor|. Partition déterministe, autoritaire (nstart forcé à 1).
#  [FIX-9] Critère robuste method=1 : variance pondérée par les poids od/sd.
#  [FIX-8] Échelle du critère method=2 : division par sqrt((n^2-1)/12).
#  [FIX-7] res_rob@wt n'existe pas : poids reconstruit depuis od/sd/cutoffs.
#  [FIX-6] method=2 dispose de son propre poids robuste (MCD sur les rangs).
#  [FIX-5] run_strategy_sparselv(), branche method=1 : loadings pondérés.
#  [FIX-1] huber_cross() renvoie une corrélation robuste bornée [-1,1].
#  [FIX-2] run_strategy_kplusone() appelle réellement le code robuste.
#  [FIX-3] run_strategy_none()/run_strategy_sparselv() unifiées sur ce code.
# ==============================================================================


# ------------------------------------------------------------------------------
# 0. FONCTIONS UTILITAIRES
# ------------------------------------------------------------------------------

preprocess_inputs <- function(X, Xu, Xr, sX, sXr, cXu, sXu, EXTr, EXTu) {
  X <- scale(X, center = TRUE, scale = sX)
  if (EXTr == 1) Xr <- scale(Xr, center = TRUE, scale = sXr)
  if (EXTu == 1) Xu <- scale(Xu, center = cXu,  scale = sXu)
  list(X = X, Xr = Xr, Xu = Xu)
}

initialize_components <- function(X, Xr, Xu, K, EXTr, EXTu) {
  a <- NULL
  if (EXTr == 1) {
    q <- ncol(Xr)
    a <- matrix(0, nrow = q, ncol = K,
                dimnames = list(colnames(Xr), paste0("Comp", 1:K)))
  }
  u <- NULL
  if (EXTu == 1) {
    m <- ncol(Xu)
    u <- matrix(runif(m * K), nrow = m, ncol = K)
    for (k in 1:K) u[, k] <- u[, k] / sqrt(crossprod(u[, k]))
    dimnames(u) <- list(colnames(Xu), paste0("Comp", 1:K))
  }
  list(a = a, u = u)
}

# [C5] Réaffecte les variables orphelines vers les clusters vides.
handle_empty_clusters <- function(groupes, K, covaC, iter_label = "") {
  present <- unique(groupes[groupes > 0])
  empty   <- setdiff(seq_len(K), present)
  if (length(empty) == 0) return(groupes)

  warning(sprintf(
    "[CLV_kmeans]%s Cluster(s) vide(s) detecte(s) : %s. Reaffectation automatique.",
    if (nzchar(iter_label)) paste0(" (", iter_label, ")") else "",
    paste(empty, collapse = ", ")
  ))

  for (k_empty in empty) {
    candidates <- which(groupes != 0)
    if (length(candidates) == 0) candidates <- seq_len(ncol(covaC))
    scores     <- apply(covaC[, candidates, drop = FALSE], 2, max)
    j_isolate  <- candidates[which.min(scores)]
    groupes[j_isolate] <- k_empty
  }
  groupes
}

# --- Corrélation robuste de Huber MARGINALE entre composantes et variables ----
# [FIX-1] Renvoie une corrélation robuste bornée dans [-1,1] (pas une
#         covariance brute), donc comparable entre classes de variance
#         différente et directement substituable à la branche Pearson.
# [PERF v6.8] Vectorisée : la double boucle K x p est remplacée par six
#         produits matriciels. Le poids conjoint w_i = Wc[i,k] * Wx[i,j] dépend
#         de k et de j, mais toutes les sommes pondérées sur i s'écrivent
#         comme des produits croisés. Équivalence numérique vérifiée.
#
#   comp : matrice (n x K) des composantes latentes (brutes, non standardisées)
#   X    : matrice (n x p) des variables
#   cc   : constante de Huber (1.345 = standard, 95% d'efficacité sous normalité)
#   -> matrice (K x p) des corrélations robustes cor_H(comp_k, x_j)
huber_cross <- function(comp, X, cc = 1.345) {
  if (!requireNamespace("robustbase", quietly = TRUE))
    stop("Le package 'robustbase' est requis : install.packages('robustbase')")

  comp <- as.matrix(comp)
  X    <- as.matrix(X)

  # Standardisation robuste (médiane / MAD) colonne par colonne, pour le calcul
  # des poids uniquement : le cov/cor final est calculé sur les données brutes.
  z_comp <- apply(comp, 2, function(v) (v - median(v)) / (mad(v) + 1e-12))
  z_X    <- apply(X,    2, function(v) (v - median(v)) / (mad(v) + 1e-12))
  dim(z_comp) <- dim(comp)
  dim(z_X)    <- dim(X)

  # Poids de Huber authentiques : psi(z)/z = min(1, cc/|z|) via robustbase::Mwgt
  Wc <- robustbase::Mwgt(z_comp, cc = cc, psi = "huber")
  Wx <- robustbase::Mwgt(z_X,    cc = cc, psi = "huber")
  dim(Wc) <- dim(comp)
  dim(Wx) <- dim(X)

  sw   <- crossprod(Wc,            Wx)          # (K x p) somme des poids
  S_c  <- crossprod(Wc * comp,     Wx)
  S_x  <- crossprod(Wc,            Wx * X)
  S_cc <- crossprod(Wc * comp^2,   Wx)
  S_xx <- crossprod(Wc,            Wx * X^2)
  S_cx <- crossprod(Wc * comp,     Wx * X)

  mk     <- S_c / sw                            # moyennes pondérées
  mj     <- S_x / sw
  cov_kj <- S_cx / sw - mk * mj
  var_k  <- S_cc / sw - mk^2
  var_j  <- S_xx / sw - mj^2

  # [FIX-1] normalisation -> corrélation robuste bornée
  cov_kj / sqrt(pmax(var_k, 0) * pmax(var_j, 0) + 1e-12)
}


# --- Corrélation pondérée par un poids MULTIVARIÉ (un poids par classe) -------
#   comp : matrice (n x K) des composantes latentes
#   X    : matrice (n x p) des variables
#   W    : matrice (n x K) des poids robustes, une colonne par classe, dans le
#          MÊME ordre que les colonnes de comp
#   -> matrice (K x p) des corrélations robustes cor(comp_k, x_j)
robpca_weighted_cross <- function(comp, X, W) {
  comp <- as.matrix(comp)
  W    <- as.matrix(W)
  n <- nrow(X); p <- ncol(X); K <- ncol(comp)

  M <- matrix(0, nrow = K, ncol = p)
  for (k in seq_len(K)) {
    w  <- W[, k]
    sw <- sum(w)
    if (!is.finite(sw) || sw < 1e-12) { M[k, ] <- 0; next }

    mk <- sum(w * comp[, k]) / sw
    mj <- colSums(w * X) / sw
    ck <- comp[, k] - mk
    Xc <- sweep(X, 2, mj, "-")

    cov_kj <- as.vector((w * ck) %*% Xc) / sw
    var_k  <- sum(w * ck^2) / sw
    var_j  <- colSums(w * Xc^2) / sw

    M[k, ] <- cov_kj / sqrt(var_k * var_j + 1e-12)
  }
  M
}


# --- [NEW v6.8] Aiguillage de la corrélation robuste utilisée en réaffectation
# Les deux robustifications interviennent au MÊME endroit de l'algorithme, ce
# qui rend leur comparaison interprétable :
#   "robpca" : corrélation pondérée par les poids ROBPCA propagés  (RobCLV)
#   "huber"  : corrélation de Huber marginale, poids par variable  (CLV-Huber)
cross_robuste <- function(comp, X, Wt, robust_type = "robpca") {
  if (identical(robust_type, "huber")) {
    huber_cross(comp, X, cc = 1.345)
  } else {
    robpca_weighted_cross(comp, X, Wt)
  }
}


# ------------------------------------------------------------------------------
# 1. CALCUL DE LA COMPOSANTE PAR GROUPE
# ------------------------------------------------------------------------------

consol_calcul_base <- function(method, X, ind, robust = TRUE, alpha = 0.80,
                               dist_poids = c("both", "od", "sd"),
                               robust_type = "robpca") {

  # [NEW v6.7] distance(s) ROBPCA entrant dans le poids de method=1.
  # "both" reproduit exactement le comportement v6.6.
  dist_poids <- match.arg(dist_poids)

  n  <- nrow(X)
  pk <- length(ind)

  Xk <- if (pk == 1) {
    matrix(X[, ind], dimnames = list(rownames(X), colnames(X)[ind]))
  } else {
    X[, ind, drop = FALSE]
  }

  # wt = poids d'observation (longueur n). Par défaut uniformes : cas
  # robust = FALSE, robust_type = "huber", classe à une seule variable, ou
  # repli si l'ajustement robuste échoue.
  wt <- rep(1, n)

  if (pk == 1) {
    comp    <- as.vector(Xk)
    critere <- if (method == 1) var(comp, na.rm = TRUE) else sd(comp, na.rm = TRUE)
    return(list(comp = comp, critere = critere, wt = wt))
  }

  if (method == 1) {
    if (robust) {
      res_rob <- tryCatch(
        rrcov::PcaHubert(Xk, k = 1, scale = FALSE, alpha = alpha),
        error = function(e) {
          warning(sprintf(
            "[CLV_kmeans] PcaHubert a echoue (variables : %s). Retour SVD. Erreur : %s",
            paste(colnames(Xk), collapse = ", "), conditionMessage(e)
          ))
          NULL
        }
      )
      if (!is.null(res_rob)) {
        comp <- as.vector(res_rob@scores[, 1])

        # [FIX-7 v6.5, généralisé v6.7] Le poids est reconstruit à partir des
        # distances réellement calculées par PcaHubert : od (distance
        # orthogonale au sous-espace retenu) et sd (distance de score dans le
        # sous-espace), chacune comparée à son propre seuil. dist_poids décide
        # laquelle ou lesquelles entrent dans le ratio.
        #
        # [NEW v6.8] Sous robust_type = "huber", AUCUNE pondération
        # d'observation n'est appliquée : wt reste uniforme, et la formule de
        # variance pondérée (FIX-9) se réduit alors exactement à var(comp).
        # C'est le comportement de v6.1, la robustesse étant portée par la
        # seule huberisation marginale de la réaffectation.
        wt_rob <- if (identical(robust_type, "huber")) NULL else tryCatch({
          od        <- res_rob@od
          sdist     <- res_rob@sd
          cutoff_od <- res_rob@cutoff.od
          cutoff_sd <- res_rob@cutoff.sd
          r_od      <- od    / (cutoff_od + 1e-12)
          r_sd      <- sdist / (cutoff_sd + 1e-12)

          # [NEW v6.7] garde-fou de dégénérescence : si le sous-espace retenu
          # sature la dimension de la classe, od est identiquement nulle et la
          # variante "od" donnerait wt = 1 partout, c'est-à-dire silencieusement
          # du CLV classique sur cette classe. Idem pour sd si la classe est
          # dégénérée. On avertit au lieu de laisser passer.
          if (dist_poids == "od" && max(r_od) < 1e-8) {
            warning(sprintf(
              "[CLV_kmeans] dist_poids='od' : od nulle sur cette classe (k retenu = %s, p_k = %d) : poids uniformes.",
              as.character(res_rob@k), pk))
            NULL
          } else if (dist_poids == "sd" && max(r_sd) < 1e-8) {
            warning("[CLV_kmeans] dist_poids='sd' : sd nulle sur cette classe : poids uniformes.")
            NULL
          } else {
            ratio <- switch(dist_poids,
                            both = pmax(r_od, r_sd),
                            od   = r_od,
                            sd   = r_sd)
            pmin(1, 1 / ratio)
          }
        }, error = function(e) NULL)

        if (!is.null(wt_rob) && length(wt_rob) == n && !anyNA(wt_rob)) {
          wt <- wt_rob
        } else if (!identical(robust_type, "huber")) {
          warning("[CLV_kmeans] extraction du poids ROBPCA (od/sd/cutoffs) a echoue : poids uniformes utilises.")
        }

        # [FIX-9 v6.6] Critère = variance PONDÉRÉE des scores. La direction
        # était robuste mais la variance incluait les projections des
        # observations aberrantes, ce qui faisait préférer par best-of-nstart
        # des partitions alignées sur la direction de contamination. Si wt est
        # uniforme (repli, ou robust_type="huber"), on retombe EXACTEMENT sur
        # var(comp).
        sw      <- sum(wt)
        mu_w    <- sum(wt * comp) / sw
        critere <- sum(wt * (comp - mu_w)^2) / (sw - 1)
      } else {
        res_svd <- svd(Xk)
        comp    <- res_svd$u[, 1] * res_svd$d[1]
        critere <- (res_svd$d[1])^2 / (n - 1)
      }
    } else {
      res_svd <- svd(Xk)
      comp    <- res_svd$u[, 1] * res_svd$d[1]
      critere <- (res_svd$d[1])^2 / (n - 1)
    }

  } else {
    Xk_use <- if (robust) apply(Xk, 2, rank) else Xk
    comp   <- as.vector(Xk_use %*% rep(1 / pk, pk))

    # [FIX-8 v6.6] En mode robuste, comp est une moyenne de RANGS : on
    # normalise le critère par l'écart-type théorique d'un rang pour le ramener
    # à l'échelle standardisée, SANS modifier comp.
    critere <- if (robust) {
      pk * sd(comp, na.rm = TRUE) / sqrt((n^2 - 1) / 12)
    } else {
      pk * sd(comp, na.rm = TRUE)
    }

    # [v6.4] method=2 n'a pas d'ACP : poids robuste multivarié via distance
    # de Mahalanobis robuste (MCD) calculée sur les mêmes rangs que comp.
    # dist_poids ne s'applique pas ici (une seule distance).
    # [NEW v6.8] Sous robust_type="huber", aucun poids d'observation n'est
    # calculé : l'appel à covMcd() est économisé et la réaffectation repose
    # sur huber_cross.
    if (robust && !identical(robust_type, "huber")) {
      wt_mcd <- tryCatch({
        mcd <- robustbase::covMcd(Xk_use, alpha = alpha)
        RD  <- sqrt(stats::mahalanobis(Xk_use, center = mcd$center, cov = mcd$cov))
        cc  <- sqrt(qchisq(0.975, df = pk))
        pmin(1, cc / RD)
      }, error = function(e) {
        warning(sprintf(
          "[CLV_kmeans] covMcd a echoue pour method=2 (variables : %s). Poids uniformes utilises. Erreur : %s",
          paste(colnames(Xk), collapse = ", "), conditionMessage(e)
        ))
        NULL
      })
      if (!is.null(wt_mcd) && length(wt_mcd) == n && !anyNA(wt_mcd)) {
        wt <- wt_mcd
      }
    }
  }

  list(comp = comp, critere = critere, wt = wt)
}


# ------------------------------------------------------------------------------
# 2. RÉAFFECTATION DES VARIABLES
# ------------------------------------------------------------------------------

consol_affect <- function(method, X, comp, robust = TRUE,
                          EXTr = 0, EXTu = 0,
                          Xr = NULL, Xu = NULL, u = NULL, Wt = NULL,
                          robust_type = "robpca") {
  n <- nrow(X)
  p <- ncol(X)
  K <- ncol(comp)

  if (method == 1) {

    if (robust) {
      # ── [ANCIEN] Spearman (rangs) — CONSERVÉ EN COMMENTAIRE ─────────────────
      # comp_ranked        <- apply(comp, 2, rank)
      # X_ranked           <- apply(X,    2, rank)
      # cova <- crossprod(scale(comp_ranked), scale(X_ranked)) / (n - 1)

      # [NEW v6.8] robust_type arbitre entre pondération ROBPCA (RobCLV) et
      # huberisation marginale (CLV-Huber). Wt NULL -> repli sur Huber.
      cova <- if (!is.null(Wt)) {
        cross_robuste(comp, X, Wt, robust_type)
      } else {
        huber_cross(comp, X, cc = 1.345)
      }
    } else {
      comp_scaled <- scale(comp)
      cova        <- crossprod(comp_scaled, X) / (n - 1)
    }

    covaC <- cova^2

  } else {
    if (EXTu == 1 && !is.null(u) && !is.null(Xu)) {
      comp_scaled <- scale(comp)
      covaC <- matrix(0, nrow = K, ncol = p)
      for (j in seq_len(p)) {
        Pj <- X[, j, drop = FALSE] %*% t(Xu[j, , drop = FALSE])
        covaC[, j] <- diag(crossprod(u, crossprod(Pj, comp_scaled)))
      }
    } else {
      if (robust) {
        covaC <- if (!is.null(Wt)) {
          cross_robuste(comp, X, Wt, robust_type)
        } else {
          huber_cross(comp, X, cc = 1.345)
        }
      } else {
        comp_scaled <- scale(comp)
        covaC       <- crossprod(comp_scaled, X) / (n - 1)
      }
    }
  }

  apply(covaC, 2, which.max)
}


# ------------------------------------------------------------------------------
# 3. STRATÉGIE "none"
# ------------------------------------------------------------------------------

run_strategy_none <- function(X, K, groupes, method, EXTr, EXTu, Xr, Xu,
                              sbegin,
                              iter.max = 20,
                              robust = TRUE, alpha = 0.80,
                              dist_poids = "both",
                              robust_type = "robpca") {
  n <- nrow(X)
  p <- ncol(X)

  cc_consol      <- matrix(0, nrow = p, ncol = iter.max + 1)
  cc_consol[, 1] <- groupes
  critere        <- numeric(K)
  i_final        <- 1L

  for (i in seq_len(iter.max)) {
    critere  <- numeric(K)
    comp     <- matrix(0, nrow = n, ncol = K)
    Wt       <- matrix(1, nrow = n, ncol = K)
    covaC_af <- NULL

    for (k in seq_len(K)) {
      ind <- which(cc_consol[, i] == k)
      if (length(ind) > 0) {
        res        <- consol_calcul_base(method, X, ind,
                                         robust = robust, alpha = alpha,
                                         dist_poids = dist_poids,
                                         robust_type = robust_type)
        critere[k] <- res$critere
        comp[, k]  <- res$comp
        Wt[, k]    <- res$wt
      }
    }

    {
      comp_s  <- scale(comp)
      cova_af <- if (robust) {
        cross_robuste(comp, X, Wt, robust_type)
      } else {
        crossprod(comp_s, X) / (n - 1)
      }
      covaC_af <- if (method == 1) cova_af^2 else cova_af
    }

    new_groupes <- consol_affect(method, X, comp, robust, EXTr, EXTu, Xr, Xu,
                                 u = NULL, Wt = Wt, robust_type = robust_type)

    if (!is.null(covaC_af))
      new_groupes <- handle_empty_clusters(
        new_groupes, K, covaC_af,
        iter_label = sprintf("strategy=none, iter=%d", i)
      )

    cc_consol[, i + 1] <- new_groupes
    i_final            <- i

    if (all(new_groupes == cc_consol[, i])) break
  }

  clusters           <- rbind(groupes, cc_consol[, i_final + 1])
  colnames(clusters) <- colnames(X)

  tabres <- matrix(
    c(sum(critere), sum(critere) / sbegin * 100, i_final),
    nrow = 1,
    dimnames = list(NULL, c("clust.crit.cc", "%S0expl.cc", "nbiter"))
  )

  list(tabres = tabres, clusters = clusters, comp = comp,
       trials = sum(critere))
}


# ------------------------------------------------------------------------------
# 4. STRATÉGIE "sparselv"
# ------------------------------------------------------------------------------

run_strategy_sparselv <- function(X, K, groupes, method, EXTr, EXTu, Xr, Xu,
                                  rho, sbegin,
                                  iter.max = 20, a = NULL, u = NULL,
                                  robust = TRUE, alpha = 0.80,
                                  dist_poids = "both",
                                  robust_type = "robpca") {
  if (rho < 0 || rho > 1) stop("rho doit etre compris entre 0 et 1")

  n <- nrow(X)
  p <- ncol(X)

  cc_consol      <- matrix(0, nrow = p, ncol = iter.max + 1)
  cc_consol[, 1] <- groupes
  best_crit      <- -Inf
  best_comp      <- NULL
  best_groups    <- NULL                       # [FIX-11 v6.9]
  best_sloading  <- vector("list", K)
  best_iter      <- 0

  for (i in seq_len(iter.max)) {
    critere  <- numeric(K)
    comp_mat <- matrix(0, nrow = n, ncol = K)
    loadings <- matrix(0, nrow = p, ncol = K)
    Wt       <- matrix(1, nrow = n, ncol = K)

    for (k in seq_len(K)) {
      ind <- which(cc_consol[, i] == k)
      if (length(ind) > 0) {
        res           <- consol_calcul_base(method, X, ind,
                                            robust = robust, alpha = alpha,
                                            dist_poids = dist_poids,
                                            robust_type = robust_type)
        critere[k]    <- res$critere
        comp_mat[, k] <- res$comp
        Wt[, k]       <- res$wt

        if (robust && method == 1) {
          # [FIX-5 v6.3] loadings robustes ; [NEW v6.8] via cross_robuste, donc
          # pondérés ROBPCA sous "robpca", huberisés marginalement sous "huber".
          raw_load <- cross_robuste(comp_mat[, k, drop = FALSE], X,
                                    Wt[, k, drop = FALSE], robust_type)
        } else {
          raw_load <- crossprod(comp_mat[, k, drop = FALSE], X) / (n - 1)
        }
        if (method == 1)
          raw_load <- raw_load / sqrt(sum(raw_load^2) + 1e-10)
        loadings[, k] <- raw_load
      }
    }

    sload_mat <- loadings
    for (k in seq_len(K)) {
      if (sum(abs(loadings[, k])) > 1e-10) {
        thresh <- rho * max(abs(loadings[, k]))
        sload_mat[abs(loadings[, k]) < thresh, k] <- 0
      }
    }

    total_crit <- sum(critere)

    if (total_crit > best_crit) {
      best_crit   <- total_crit
      best_comp   <- comp_mat
      best_groups <- cc_consol[, i]            # [FIX-11 v6.9] partition qui a produit total_crit
      best_iter   <- i
      best_sloading <- lapply(seq_len(K), function(k) {
        nz <- which(sload_mat[, k] != 0)
        if (length(nz)) {
          m <- sload_mat[nz, k, drop = FALSE]
          rownames(m) <- colnames(X)[nz]; m
        } else numeric(0)
      })
    }

    if (method == 1) {
      covaC       <- sload_mat^2
      new_groupes <- apply(covaC, 1,
                           function(v) if (all(v == 0)) 0L else which.max(v))

      new_groupes <- handle_empty_clusters(
        new_groupes, K, t(covaC),
        iter_label = sprintf("strategy=sparselv, iter=%d", i)
      )

    } else {
      new_groupes <- consol_affect(method, X, comp_mat, robust,
                                   EXTr, EXTu, Xr, Xu, u, Wt = Wt,
                                   robust_type = robust_type)
      {
        comp_s  <- scale(comp_mat)
        cova_af <- if (robust) {
          cross_robuste(comp_mat, X, Wt, robust_type)
        } else {
          crossprod(comp_s, X) / (n - 1)
        }
        covaC_af <- if (method == 1) cova_af^2 else cova_af
        new_groupes <- handle_empty_clusters(
          new_groupes, K, covaC_af,
          iter_label = sprintf("strategy=sparselv, iter=%d", i)
        )
      }
    }

    cc_consol[, i + 1] <- new_groupes
    if (all(new_groupes == cc_consol[, i])) break   # [FIX-12 v6.9]
  }

  final_groups       <- if (is.null(best_groups)) groupes else best_groups  # [FIX-11 v6.9]
  clusters           <- rbind(groupes, final_groups)
  colnames(clusters) <- colnames(X)

  tabres <- matrix(
    c(best_crit, best_crit / sbegin * 100, best_iter),
    nrow = 1,
    dimnames = list(NULL, c("clust.crit.cc", "%S0expl.cc", "nbiter"))
  )

  list(tabres = tabres, clusters = clusters, comp = best_comp,
       sloading = best_sloading, trials = best_crit)
}


# ------------------------------------------------------------------------------
# 5. STRATÉGIE "kplusone"
# ------------------------------------------------------------------------------

run_strategy_kplusone <- function(X, K, groupes, method, EXTr, EXTu, Xr, Xu,
                                  rho, sbegin,
                                  iter.max = 20, a = NULL, u = NULL,
                                  robust = TRUE, alpha = 0.80,
                                  dist_poids = "both",
                                  robust_type = "robpca") {
  if (rho < 0 || rho > 1) stop("rho doit etre compris entre 0 et 1")

  n <- nrow(X)
  p <- ncol(X)

  cc_consol      <- matrix(0, nrow = p, ncol = iter.max + 1)
  cc_consol[, 1] <- groupes
  best_crit      <- -Inf
  best_comp      <- NULL
  best_groups    <- NULL
  best_iter      <- 0
  critere_prev   <- rep(0, K)

  for (i in seq_len(iter.max)) {
    cur_groupes <- cc_consol[, i]

    empty_k <- setdiff(seq_len(K), unique(cur_groupes[cur_groupes > 0]))
    if (length(empty_k) > 0) {
      assigned_vars <- which(cur_groupes > 0)
      if (length(assigned_vars) == 0) assigned_vars <- seq_len(p)
      for (k_empty in empty_k) {
        if (all(critere_prev == 0)) {
          j_rescue <- sample(assigned_vars, 1)
        } else {
          k_of_assigned <- cur_groupes[assigned_vars]
          k_of_assigned[k_of_assigned == 0] <- NA
          crit_of_assigned <- ifelse(is.na(k_of_assigned), Inf,
                                     critere_prev[k_of_assigned])
          j_rescue <- assigned_vars[which.min(crit_of_assigned)]
        }
        cur_groupes[j_rescue] <- k_empty
        assigned_vars <- assigned_vars[assigned_vars != j_rescue]
      }
      cc_consol[, i] <- cur_groupes
    }

    critere  <- numeric(K + 1)
    comp_mat <- matrix(0, nrow = n, ncol = K)
    Wt       <- matrix(1, nrow = n, ncol = K)

    for (k in seq_len(K)) {
      ind <- which(cur_groupes == k)
      if (length(ind) > 0) {
        res           <- consol_calcul_base(method, X, ind,
                                            robust = robust, alpha = alpha,
                                            dist_poids = dist_poids,
                                            robust_type = robust_type)
        critere[k]    <- res$critere
        comp_mat[, k] <- res$comp
        Wt[, k]       <- res$wt
      }
    }
    critere_prev <- critere[seq_len(K)]

    # ── Calcul de covaC ──────────────────────────────────────────────────────
    # method=1, robust : covaC[k,j] = cor_robuste(comp_k,x_j)^2, borné [0,1]
    # method=2, robust : covaC[k,j] = cor_robuste(comp_k,x_j), signée [-1,1]
    # !robust : covaC = cov_Pearson (brute, non pondérée)
    # [NEW v6.8] la corrélation robuste est ROBPCA-pondérée ou huberisée selon
    # robust_type.
    active_k <- which(apply(comp_mat, 2, function(v) any(v != 0)))
    covaC    <- matrix(0, nrow = K, ncol = p)

    if (length(active_k) > 0) {
      comp_active <- comp_mat[, active_k, drop = FALSE]

      if (robust) {
        Wt_active <- Wt[, active_k, drop = FALSE]
        cor_R     <- cross_robuste(comp_active, X, Wt_active, robust_type)
        if (method == 1) {
          covaC[active_k, ] <- cor_R^2
        } else {
          covaC[active_k, ] <- cor_R
        }

      } else {
        cova_active       <- crossprod(comp_active, X) / (n - 1)
        covaC[active_k, ] <- if (method == 1) cova_active^2 else cova_active
      }
    }

    global_max <- max(abs(covaC))
    if (!is.finite(global_max) || global_max == 0) {
      cc_consol[, i + 1] <- cur_groupes
      next
    }

    # ── [FIX-2] Seuil rho : score normalisé ─────────────────────────────────
    new_groupes <- integer(p)
    for (j in seq_len(p)) {
      if (method == 1) {
        k_best  <- which.max(covaC[, j])
        if (robust) {
          score_j <- covaC[k_best, j]
        } else {
          crit_k  <- critere[k_best]
          score_j <- if (crit_k > 1e-10) covaC[k_best, j] / crit_k else 0
        }
      } else {
        # [FIX-10 v6.9] corrélation signée (CLV local), cohérent avec consol_affect
        k_best <- which.max(covaC[, j])
        if (robust) {
          score_j <- covaC[k_best, j]
        } else {
          sd_comp <- sd(comp_mat[, k_best])
          score_j <- if (sd_comp > 1e-10) covaC[k_best, j] / sd_comp else 0
        }
      }
      if (score_j < rho) {
        new_groupes[j] <- 0L
      } else {
        new_groupes[j] <- k_best
      }
    }
    # [FIX-13 v7.0] Critère K+1 (Vigneau-Qannari) : chaque variable de la
    # classe bruit contribue rho. Sans ce terme, envoyer une variable au bruit
    # fait toujours baisser le critère, et la sélection best-of-iterations
    # (FIX-11) retenait systématiquement la partition initiale (sans bruit).
    total_crit <- sum(critere[seq_len(K)]) + rho * sum(cur_groupes == 0)

    if (total_crit > best_crit) {
      best_crit   <- total_crit
      best_comp   <- comp_mat
      best_groups <- cur_groupes                # [FIX-11 v6.9] partition qui a produit total_crit
      best_iter   <- i
    }

    cc_consol[, i + 1] <- new_groupes
    if (all(new_groupes == cur_groupes)) break  # [FIX-12 v6.9]
  }

  final_groups       <- if (is.null(best_groups)) groupes else best_groups  # [FIX-11 v6.9]
  clusters           <- rbind(groupes, final_groups)
  colnames(clusters) <- colnames(X)

  tabres <- matrix(
    c(best_crit, best_crit / sbegin * 100, best_iter),
    nrow = 1,
    dimnames = list(NULL, c("clust.crit.cc", "%S0expl.cc", "nbiter"))
  )

  list(tabres = tabres, clusters = clusters, comp = best_comp,
       trials = best_crit)
}


# ------------------------------------------------------------------------------
# 5bis. INITIALISATION ROBUSTE (ROBPCA + CAH)
# ------------------------------------------------------------------------------
# Partition initiale des variables obtenue en trois temps :
#   1. ACP robuste globale (rrcov::PcaHubert) sur X ; les observations jugées
#      atypiques sont écartées. [NEW v6.7] Le critère d'exclusion suit
#      dist_poids : od seule, sd seule, ou les deux, exactement comme le poids
#      par classe, pour que toute la chaîne repose sur une notion unique
#      d'atypisme.
#   2. Matrice de corrélation des variables calculée sur les seules
#      observations saines.
#   3. CAH (Ward.D2) sur la distance 1 - |cor|, coupée en K classes.
# Retourne NULL (avec avertissement) si PcaHubert échoue.
#
# [NEW v6.8] Cette initialisation est VOLONTAIREMENT identique pour les deux
# valeurs de robust_type : c'est ce qui garantit que RobCLV et CLV-Huber
# partent du même point, et donc que l'écart observé entre eux mesure bien la
# robustification et non le départ.

# --- [v2] Classification hiérarchique de Ward sur 1 - |cor| ------------------
# Étape finale commune des initialisations robustes : ROBPCA (RobCLV) et
# cellPCA (CLV-cellPCA) ne diffèrent que par les données qu'on lui passe.
partition_ward <- function(Xm, K) {
  R <- suppressWarnings(stats::cor(Xm))
  R[is.na(R)] <- 0                    # variable constante : sans lien
  D <- stats::as.dist(1 - abs(R))
  g <- stats::cutree(stats::hclust(D, method = "ward.D2"), k = K)
  if (length(unique(g)) < K) return(NULL)
  as.integer(g)
}

init_robust_partition <- function(X, K, alpha = 0.80,
                                  dist_poids = c("both", "od", "sd"),
                                  seuil = c("p", "n")) {
  dist_poids <- match.arg(dist_poids)
  # [v2 octane] seuil du garde-fou : "p" = max(10, p %/% 2) (comportement
  # d'origine, désactive l'init robuste dès que p > 2n), "n" = max(10, n %/% 2).
  seuil <- match.arg(seuil)
  tryCatch({
    n     <- nrow(X)
    k_pca <- max(2L, min(K + 1L, 10L, ncol(X) - 1L, n - 1L))
    pc    <- rrcov::PcaHubert(X, k = k_pca, scale = FALSE, alpha = alpha)

    ok <- switch(dist_poids,
                 both = (pc@od <= pc@cutoff.od) & (pc@sd <= pc@cutoff.sd),
                 od   = (pc@od <= pc@cutoff.od),
                 sd   = (pc@sd <= pc@cutoff.sd))

    # [NEW v6.7] si la distance retenue ne rejette rien, l'initialisation
    # redevient une CAH sur la corrélation de Pearson brute : on le signale
    # plutôt que de laisser l'initialisation redevenir non robuste en silence.
    if (all(ok) && dist_poids != "both")
      warning(sprintf(
        "[CLV_kmeans] init_robust, dist_poids='%s' : aucune observation filtree.",
        dist_poids))

    # garde-fou : il faut assez d'observations saines pour une corrélation
    # stable ; sinon on garde tout (mieux qu'échouer)
    seuil_min <- if (seuil == "p") max(10L, ncol(X) %/% 2L) else max(10L, n %/% 2L)
    if (sum(ok) < seuil_min) {
      # [v2 octane] repli signalé : il était silencieux avant
      warning(sprintf(
        "[CLV_kmeans] init_robust : %d observations saines sur %d (< %d, seuil '%s') : initialisation NON robuste.",
        sum(ok), n, seuil_min, seuil))
      ok <- rep(TRUE, n)
    }

    D <- stats::as.dist(1 - abs(stats::cor(X[ok, , drop = FALSE])))
    g <- stats::cutree(stats::hclust(D, method = "ward.D2"), k = K)
    if (length(unique(g)) < K) return(NULL)
    as.integer(g)
  }, error = function(e) {
    warning(sprintf(
      "[CLV_kmeans] init_robust_partition a echoue (%s) : depart aleatoire utilise.",
      conditionMessage(e)))
    NULL
  })
}


# ------------------------------------------------------------------------------
# 6. FONCTION PRINCIPALE
# ------------------------------------------------------------------------------

CLV_kmeans <- function(X, Xu = NULL, Xr = NULL,
                       method = 1, sX = TRUE, sXr = TRUE, cXu = TRUE, sXu = TRUE,
                       nstart = 50,
                       K,
                       strategy = "kmeans", rho = 0,
                       init = NULL,
                       iter.max = 20,
                       robust = TRUE,
                       alpha  = 0.80,
                       init_robust = FALSE,
                       dist_poids = c("both", "od", "sd"),
                       robust_type = c("robpca", "huber", "cellpca"),
                       k_cell = NULL,
                       # [v2 octane] seuil du garde-fou de l'init robuste
                       seuil_init = c("p", "n")
) {

  if (!method %in% c(1, 2))
    stop("method must be 1 or 2")
  if (!strategy %in% c("none", "kmeans", "sparselv", "kplusone"))
    stop("strategy must be one of: none, kmeans, sparselv, kplusone")
  if (!is.matrix(X)) X <- as.matrix(X)
  if (!is.logical(robust))
    stop("robust doit etre TRUE ou FALSE")
  if (!is.logical(init_robust))
    stop("init_robust doit etre TRUE ou FALSE")

  dist_poids_manquant <- missing(dist_poids)
  dist_poids  <- match.arg(dist_poids)    # [NEW v6.7]
  robust_type <- match.arg(robust_type)   # [NEW v6.8]
  seuil_init  <- match.arg(seuil_init)    # [v2 octane]

  # [26/12/2026] Valeurs manquantes : acceptées seulement avec CLV-cellPCA-global
  # (robust = TRUE, robust_type = "cellpca"). cellPCA les traite (poids de
  # cellule nul) et Ximp les remplit : la suite (CLV classique sur Ximp) ne voit
  # plus aucun NA. Les autres méthodes refusent toujours les NA.
  na_cellpca <- anyNA(X) && robust && identical(robust_type, "cellpca")
  if (anyNA(X) && !na_cellpca)
    stop("No NA allowed in X (sauf robust_type = 'cellpca')")

  # [NEW v6.8] dist_poids n'a de sens que si des distances ROBPCA entrent dans
  # le calcul. Sous "huber", aucune n'y entre : on le signale pour éviter de
  # croire à une ablation qui n'aurait aucun effet.
  if (robust_type == "huber" && !dist_poids_manquant && dist_poids != "both")
    warning(sprintf(
      "[CLV_kmeans] robust_type='huber' : dist_poids='%s' est sans effet sur la ponderation (aucune distance ROBPCA n'intervient). Il reste actif pour init_robust.",
      dist_poids))
  if (robust_type == "cellpca" && !dist_poids_manquant && dist_poids != "both")
    warning(sprintf(
      "[CLV_kmeans] robust_type='cellpca' : dist_poids='%s' n'agit que sur init_robust (aucune ponderation ROBPCA dans la boucle).",
      dist_poids))

  if (robust && (alpha < 0.5 || alpha > 1))
    stop("alpha doit etre compris entre 0.5 et 1")
  if ((robust || init_robust) && !requireNamespace("rrcov", quietly = TRUE))
    stop("Le package 'rrcov' est requis : install.packages('rrcov')")
  if (robust && !requireNamespace("robustbase", quietly = TRUE))
    stop("Le package 'robustbase' est requis : install.packages('robustbase')")

  n    <- nrow(X)
  p    <- ncol(X)
  EXTr <- if (!is.null(Xr)) 1L else 0L
  EXTu <- if (!is.null(Xu)) 1L else 0L
  if (EXTr + EXTu > 1)
    stop("Cannot use both Xr and Xu at the same time")

  if (robust_type == "cellpca" && !robust)
    warning("[CLV_kmeans] robust_type='cellpca' avec robust=FALSE : cellPCA n'est pas applique (CLV classique).")

  pp <- preprocess_inputs(X, Xu, Xr, sX, sXr, cXu, sXu, EXTr, EXTu)
  X  <- pp$X; Xr <- pp$Xr; Xu <- pp$Xu

  if (!is.null(init)) {
    if (nstart > 1)
      message(sprintf(
        "[CLV_kmeans] init fourni : nstart ignore et force a 1 (etait %d).",
        nstart
      ))
    nstart <- 1L
  }

  # [v6.6] Partition initiale robuste, calculée UNE fois (déterministe) sur les
  # données prétraitées. Elle est AUTORITAIRE : nstart est forcé à 1, car sous
  # contamination les critères issus de départs différents ne sont pas
  # comparables entre eux (chaque partition induit ses propres poids par
  # classe) et la sélection best-of-nstart écartait la solution issue de l'init
  # robuste au profit de partitions erronées à critère marginalement supérieur.
  #
  # [v2] Pour robust_type = "cellpca", l'initialisation ne vient plus de
  # ROBPCA (filtre casewise, incohérent avec une méthode cellwise) : elle est
  # calculée APRÈS l'imputation, par Ward sur les données imputées par cellPCA
  # (voir plus bas). Chaque méthode est ainsi initialisée par son propre
  # estimateur robuste : ROBPCA pour RobCLV, cellPCA pour CLV-cellPCA.
  init_rob_part <- if (init_robust && is.null(init) &&
                       !(robust && identical(robust_type, "cellpca"))) {
    init_robust_partition(X, K, alpha = alpha, dist_poids = dist_poids,
                          seuil = seuil_init)
  } else NULL

  # ============================================================================
  # [NEW v7.0] robust_type = "cellpca" : ROBUSTESSE CELLWISE PAR IMPUTATION.
  # ----------------------------------------------------------------------------
  # Voie B1 : cellPCA est appliqué UNE FOIS à la matrice prétraitée X, qui est
  # remplacée par Ximp = Xfit + weights_c * (X - Xfit). Les cellules aberrantes
  # (poids ~0) sont ramenées vers leur prédiction robuste. La suite tourne en
  # mode CLASSIQUE (robust forcé à FALSE) : la robustesse est portée par Ximp.
  # cellPCA n'est PAS appelé par cluster ni à chaque itération : une cellule
  # est aberrante vis-à-vis de la structure d'ensemble, pas d'un cluster de
  # variables encore inconnu.
  cellpca_fit    <- NULL
  cellpca_col_ok <- NULL
  if (robust && identical(robust_type, "cellpca")) {
    if (!exists("cellPCA"))
      stop("[CLV_kmeans] robust_type='cellpca' : cellPCA introuvable. ",
           "Fais source('R/cellPCA.R') avant d'appeler CLV_kmeans.")
    # cellPCA appelle checkDataSet(), DDC(), etc. de cellWise SANS préfixe :
    # le package doit être ATTACHÉ, pas seulement installé.
    if (!"package:cellWise" %in% search()) {
      if (!requireNamespace("cellWise", quietly = TRUE))
        stop("[CLV_kmeans] cellpca : le package 'cellWise' est requis.")
      attachNamespace("cellWise")
    }

    # Garde-fou : colonnes de variance nulle / NA (devenues NaN après
    # standardisation), qui font planter cellPCA. Retirées avant cellPCA.
    col_ok <- if (!na_cellpca) apply(X, 2, function(cl) {
      s <- stats::sd(cl); is.finite(s) && s > .Machine$double.eps && !anyNA(cl)
    }) else apply(X, 2, function(cl) {
      # [26/12/2026] avec NA : sd sur les valeurs observées ; une colonne
      # avec des NA reste admise (cellPCA les impute)
      s <- stats::sd(cl, na.rm = TRUE)
      is.finite(s) && s > .Machine$double.eps && sum(!is.na(cl)) >= 3
    })
    if (!all(col_ok))
      warning(sprintf(paste0("[CLV_kmeans] cellpca : %d variable(s) de variance ",
              "nulle/NA retiree(s) avant cellPCA (indices : %s)."),
              sum(!col_ok), paste(which(!col_ok), collapse = ", ")))
    if (sum(col_ok) < 2)
      stop("[CLV_kmeans] cellpca : moins de 2 variables exploitables apres ",
           "retrait des colonnes degenerees. cellPCA impossible.")

    X_forcell <- X[, col_ok, drop = FALSE]

    # [NEW v7.0] k_cell = K par défaut, borné par min(n, p_ok).
    if (is.null(k_cell)) k_cell <- K
    k_cell_eff <- min(k_cell, nrow(X_forcell), ncol(X_forcell))
    if (k_cell_eff < k_cell)
      warning(sprintf("[CLV_kmeans] cellpca : k_cell ramene de %d a %d (min(n, p)).",
                      k_cell, k_cell_eff))
    k_cell <- k_cell_eff

    fit_cell <- cellPCA(X_forcell, k = k_cell, trace = FALSE)

    Ximp_full <- X
    Ximp_full[, col_ok] <- fit_cell$Ximp
    # [NEW v7.0] Re-standardisation de Ximp (voir en-tête).
    Ximp_full[, col_ok] <- scale(Ximp_full[, col_ok, drop = FALSE],
                                 center = TRUE, scale = sX)
    # [26/12/2026] colonne écartée (variance nulle) : ses NA éventuels -> 0
    Ximp_full[is.na(Ximp_full)] <- 0
    dimnames(Ximp_full) <- dimnames(pp$X)
    X <- Ximp_full

    # [v2] initialisation cellwise : Ward sur les données imputées
    if (init_robust && is.null(init)) init_rob_part <- partition_ward(X, K)

    robust         <- FALSE            # la robustesse est déjà dans Ximp
    cellpca_fit    <- fit_cell
    cellpca_col_ok <- col_ok
  }

  sbegin <- if (method == 1) sum(apply(X, 2, var)) else sum(apply(X, 2, sd))

  init_list <- initialize_components(X, Xr, Xu, K, EXTr, EXTu)
  a <- init_list$a
  u <- init_list$u

  if (!is.null(init_rob_part) && nstart > 1) {
    message(sprintf(
      "[CLV_kmeans] init_robust=TRUE : nstart ignore et force a 1 (etait %d).",
      nstart))
    nstart <- 1L
  }

  best_res  <- NULL
  best_crit <- -Inf
  trials    <- numeric(nstart)

  for (zz in seq_len(nstart)) {

    groupes <- if (!is.null(init)) {
      init
    } else if (zz == 1L && !is.null(init_rob_part)) {
      init_rob_part
    } else if (strategy == "kplusone" && zz <= max(1L, nstart %/% 2L)) {
      tryCatch({
        km <- stats::kmeans(t(X), centers = K, nstart = 1L,
                            iter.max = iter.max, algorithm = "Lloyd")
        g  <- km$cluster
        if (length(unique(g)) < K) g[seq_len(K)] <- seq_len(K)
        g
      }, error = function(e) {
        g <- sample(seq_len(K), p, replace = TRUE)
        if (length(table(g)) < K) g[seq_len(K)] <- seq_len(K)
        g
      })
    } else {
      g <- sample(seq_len(K), p, replace = TRUE)
      if (length(table(g)) < K) g[seq_len(K)] <- seq_len(K)
      g
    }

    res <- if (strategy == "none" || rho == 0) {
      run_strategy_none(X, K, groupes, method, EXTr, EXTu,
                        Xr, Xu, sbegin, iter.max,
                        robust = robust, alpha = alpha,
                        dist_poids = dist_poids,
                        robust_type = robust_type)
    } else if (strategy == "sparselv") {
      run_strategy_sparselv(X, K, groupes, method, EXTr, EXTu,
                            Xr, Xu, rho, sbegin, iter.max, a, u,
                            robust = robust, alpha = alpha,
                            dist_poids = dist_poids,
                            robust_type = robust_type)
    } else if (strategy == "kplusone") {
      run_strategy_kplusone(X, K, groupes, method, EXTr, EXTu,
                            Xr, Xu, rho, sbegin, iter.max, a, u,
                            robust = robust, alpha = alpha,
                            dist_poids = dist_poids,
                            robust_type = robust_type)
    }

    if (EXTr == 1) res$loading <- a
    if (EXTu == 1) res$loading <- u

    trials[zz] <- res$trials
    if (res$trials > best_crit) {
      best_crit <- res$trials
      best_res  <- res
    }
  }

  best_res$param <- list(
    X        = X,        method   = method,  n      = n,
    p        = p,        K        = K,       nstart = nstart,
    EXTu     = EXTu,     EXTr     = EXTr,    sX     = sX,
    sXr      = sXr,      cXu      = cXu,     sXu    = sXu,
    strategy = strategy, rho      = rho,
    robust        = robust,
    robust_type   = robust_type,
    robust_method = if (!is.null(cellpca_fit))
      "cellPCA (imputation cellwise Ximp, re-standardisee) + CLV classique [voie B1]"
    else if (!robust) "SVD" else if (robust_type == "huber")
      "PcaHubert (comp) + Huber marginal (reaffectation), sans ponderation d'observation"
    else
      "ROBPCA (method=1) + MCD (method=2), poids propages",
    mcd_alpha     = if (robust) alpha else NA,
    dist_poids    = dist_poids,
    init_robust   = init_robust,
    init_robust_ok = init_robust && !is.null(init_rob_part),
    k_cell         = if (!is.null(cellpca_fit)) k_cell else NA,
    cellpca_col_ok = cellpca_col_ok
  )
  # [NEW v7.0] Objet cellPCA complet (Ximp, weights_c, weights_r...) pour
  # diagnostic ; NULL hors robust_type = "cellpca".
  best_res$cellpca <- cellpca_fit

  best_res$trials <- sort(trials, decreasing = TRUE)
  class(best_res) <- "clv"
  best_res
}

# ==============================================================================
# NOTE — état et limites connues
# ==============================================================================
# - v7.0 : robust_type="robpca"/"huber" se comportent exactement comme en v6.9
#   (seul l'ordre de calcul de init_rob_part change, sans effet). Sous
#   "cellpca", param$robust vaut FALSE (CLV classique sur Ximp) ; l'objet
#   cellPCA est dans $cellpca. Sous contamination cellwise, le filtre ROBPCA
#   de init_robust est peu informatif (cf. diagnostics de poids), mais il est
#   identique pour les trois bras : la comparaison reste à départ commun.
#
# - v6.9 : seules run_strategy_kplusone() et run_strategy_sparselv() changent
#   (FIX-10, FIX-11, FIX-12). Les résultats avec strategy="none" ou rho = 0
#   sont identiques à v6.8. Avec kplusone/sparselv, la partition renvoyée et
#   nbiter peuvent différer (convergence désormais détectée, partition
#   cohérente avec le critère).
#
# - Non-régression : robust_type = "robpca" (défaut) reproduit exactement v6.7
#   pour strategy="none". Le seul chemin modifié en v6.8 dans ce cas est
#   huber_cross(), qui n'est plus atteinte (Wt est toujours non NULL depuis
#   les stratégies) et dont la vectorisation est numériquement équivalente.
#
# - robust_type = "huber" reproduit la logique de v6.1 (comp issu de
#   PcaHubert, critère var(comp) non pondéré, réaffectation par corrélation de
#   Huber marginale), mais DANS v6.8 : init_robust, FIX-8 et les correctifs de
#   structure restent actifs. C'est voulu : seule la robustification doit
#   différer entre les deux bras de comparaison.
#
# - dist_poids ne concerne que method=1 sous robust_type="robpca". Sous
#   "huber", il ne joue plus que sur init_robust_partition().
#
# - Asymétrie assumée : pour method=1, comp ET wt proviennent du MÊME
#   ajustement PcaHubert. Pour method=2, wt provient d'un ajustement MCD
#   séparé, calculé sur exactement la même donnée (les rangs) que comp.
#
# - Coût de calcul : huber_cross() est désormais vectorisée (six produits
#   matriciels au lieu de K*p passages R). PcaHubert (method=1) et covMcd
#   (method=2) restent appelés à chaque classe et chaque itération, et
#   dominent le temps de calcul sous robust_type="robpca". Sous "huber",
#   covMcd n'est plus appelée pour method=2.
#
# - Interprétation de l'ablation dist_poids : agissant à la fois sur
#   l'initialisation et sur la pondération, un écart d'ARI entre variantes
#   mélange les deux effets. Pour les séparer, relancer avec init_robust=FALSE
#   et une init commune : si l'écart disparaît, il venait du filtrage initial.
# ==============================================================================
