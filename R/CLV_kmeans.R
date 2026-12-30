# ==============================================================================
# CLV_kmeans — Version v6.11 (robust_type: robpca | huber | cellpca)
# ==============================================================================
# v6.11 = v6.10 (Tony, cellPCA PAR CLUSTER dans la boucle) + corrections :
#
#  [C1] cellpca : la RÉAFFECTATION devient robuste. En v6.10, wt = 1 donc
#       cross_robuste() retombait sur une corrélation de Pearson ordinaire sur
#       les données contaminées. Nouvel argument cellpca_affect :
#         "huber"   (défaut) : corrélation de Huber marginale — chaque cellule
#                              (i,j) est pondérée individuellement, adapté au
#                              cellwise ;
#         "pondere"          : corrélation pondérée par weights_r (poids
#                              casewise de cellPCA sur le cluster), analogue
#                              exact de RobCLV ;
#         "pearson"          : comportement v6.10 (reproduit la campagne).
#  [C2] cellpca : k_cell est réellement transmis à cellPCA (défaut 1, la
#       valeur codée en dur en v6.10 ; l'argument déclaré était ignoré).
#  [C3] cellpca : critère = variance pondérée par wt (identique à var(comp)
#       si wt uniforme), comme FIX-9 pour robpca.
#  [C4] FIX-10 kplusone, method=2 : score SIGNÉ (plus d'abs) — une variable
#       anticorrélée à toutes les composantes ne doit pas passer le seuil rho.
#  [C5] FIX-11 sparselv/kplusone : la partition retenue est celle sur laquelle
#       le meilleur critère a été calculé (décalage d'une itération en v6.10).
#  [C6] FIX-12 : identical() entier/double toujours FALSE -> all(==).
#  [C7] FIX-13 kplusone : critère + rho * (nb de variables bruit).
#  [C8] param$robust_method et param$k_cell corrects sous cellpca.
#  [C9] cellPCA appelé avec V_est = (k_cell > 1) : sauté quand inutile (k=1,
#       résultat identique, plus rapide), activé quand U[,1] en dépend (k>=2).
#       REQUIERT cellPCA_code.R patché (bloc indnot/keep).
# ==============================================================================

is_cellpca <- function(rt) startsWith(rt, "cellpca")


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
#   [C1] "cellpca:huber" -> Huber marginal ; "cellpca:pondere" / "cellpca:pearson"
#        -> corrélation pondérée par Wt (weights_r, ou 1 = Pearson).
cross_robuste <- function(comp, X, Wt, robust_type = "robpca") {
  if (identical(robust_type, "huber") || identical(robust_type, "cellpca:huber")) {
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
                               robust_type = "robpca", k_cell = 1) {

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
    # [MODIF] robust_type = "cellpca" : cellPCA calcule la composante latente de
    # CE cluster, a la place de PcaHubert. Exact analogue de RobCLV :
    #   RobCLV  -> comp = PcaHubert(Xk)@scores[,1]
    #   cellpca -> comp = cellPCA(Xk)$U[,1]
    # La robustesse (au cellwise) est portee par la direction cellPCA du bloc.
    # wt reste uniforme : pas de poids par observation extrait ici. Repli SVD si
    # cellPCA echoue. cellPCA etant iteratif, cet appel par cluster est LENT.
    if (robust && is_cellpca(robust_type)) {
      # cellPCA standardise en interne (DDC/checkDataSet) : on lui passe Xk BRUT,
      # pas scale(Xk). checkDataSet peut retirer des colonnes (peu de valeurs
      # distinctes, variance faible) et cellPCA s'arrete alors par stop() ; le
      # tryCatch renvoie NULL et on retombe sur SVD. On verifie aussi que U a la
      # forme attendue (n lignes) avant de s'en servir.
      res_cell <- tryCatch({
        sdk <- apply(Xk, 2, sd)
        okk <- which(is.finite(sdk) & sdk > 1e-12)
        if (length(okk) < 2)
          stop("moins de 2 variables exploitables dans le cluster.")
        Xk_ok <- as.matrix(Xk[, okk, drop = FALSE])

        # [k = 1, STABLE] On revient à k=1 : k=2 cassait la convergence de cellPCA
        # sur ces petits blocs (itérations qui divergent jusqu'à 100+, résultats
        # instables 0.97 vs 0.68 sur la même entrée). k=1 est déterministe et
        # stable. On plafonne aussi max_iter pour qu'un bloc difficile ne bloque
        # jamais le clustering : si cellPCA n'a pas convergé en 100 itérations, on
        # prend ce qu'il a (ou on retombe sur SVD via le tryCatch).
        # [C2] k_cell transmis (défaut 1), plafonné par la taille du bloc.
        k_use <- max(1L, min(as.integer(k_cell), ncol(Xk_ok) - 1L, n - 1L))
        # [C9] V_est seulement si nécessaire. Avec k=1, l'étape V_est ne fait
        # que décaler U d'une constante (rotation 1x1 = ±1, signe refixé par
        # signflip) : corrélations et variance inchangées -> on la saute (plus
        # rapide). Avec k>=2, U[,1] n'est l'axe principal QUE si V_est=TRUE
        # (sinon base arbitraire du sous-espace) -> obligatoire.
        # Nécessite cellPCA_code.R patché (indnot/keep), sinon V_est=FALSE plante
        # et le tryCatch retombe silencieusement sur SVD.
        fit   <- cellPCA(Xk_ok, k = k_use, trace = FALSE, max_iter = 100,
                         V_est = (k_use > 1))
        U1    <- fit$U
        if (is.null(U1)) stop("cellPCA n'a pas renvoye de scores U.")
        if (is.vector(U1)) U1 <- matrix(U1, ncol = 1)
        if (nrow(U1) != nrow(Xk_ok))
          stop(sprintf("U a %d lignes, attendu %d.", nrow(U1), nrow(Xk_ok)))

        comp1 <- U1[, 1]
        # [CORRECTION 2 - hypothèse NA] cellPCA peut rejeter des lignes entières
        # (messages "rows with only NA's") : la composante contient alors des NA
        # qui faussent l'affectation CLV. Si trop de NA, on juge le résultat non
        # fiable et on signale l'échec (-> repli SVD). Sinon on impute les rares
        # NA par la moyenne de la composante (neutre pour l'affectation).
        n_na <- sum(is.na(comp1))
        if (n_na > 0) {
          if (n_na > 0.2 * length(comp1))
            stop(sprintf("cellPCA a laisse %d/%d scores NA (lignes rejetees).",
                         n_na, length(comp1)))
          comp1[is.na(comp1)] <- mean(comp1, na.rm = TRUE)
        }
        # [C1] poids casewise de cellPCA, utilisés seulement en mode "pondere"
        wr <- fit$weights_r
        if (is.null(wr) || length(wr) != length(comp1) || anyNA(wr) ||
            sum(wr) < 1e-8) wr <- NULL
        list(comp = comp1, wr = wr)
      }, error = function(e) {
        warning(sprintf(
          "[CLV_kmeans] cellpca a echoue (variables : %s). Retour SVD. Erreur : %s",
          paste(colnames(Xk), collapse = ", "), conditionMessage(e)))
        NULL
      })
      if (!is.null(res_cell)) {
        comp <- as.vector(res_cell$comp)
        if (identical(robust_type, "cellpca:pondere") && !is.null(res_cell$wr))
          wt <- res_cell$wr
        # [C3] variance pondérée (= var(comp) si wt uniforme)
        sw      <- sum(wt)
        mu_w    <- sum(wt * comp) / sw
        critere <- sum(wt * (comp - mu_w)^2) / (sw - 1)
      } else {
        res_svd <- svd(Xk)
        comp    <- res_svd$u[, 1] * res_svd$d[1]
        critere <- (res_svd$d[1])^2 / (n - 1)
      }
      return(list(comp = comp, critere = critere, wt = wt))
    }

    if (robust) {
      res_rob <- tryCatch(
        rrcov::PcaHubert(Xk,
                         # [v2 octane] k local réglable (option robclv.k_local,
                         # posée par CLV_kmeans(k_local = ...)) ; 1 = d'origine
                         k = max(1L, min(getOption("robclv.k_local", 1L),
                                         ncol(Xk) - 1L, nrow(Xk) - 1L)),
                         scale = FALSE, alpha = alpha),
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
            # [v2 octane] puissance du poids (1 = d'origine, 2 = influence
            # bornée sur les corrélations) et poids hybrides min(local, global)
            w_loc <- pmin(1, 1 / ratio)^getOption("robclv.puiss_poids", 1)
            w_glb <- getOption("robclv.w_global")
            if (!is.null(w_glb) && length(w_glb) == length(w_loc))
              pmin(w_loc, w_glb) else w_loc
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
                              robust_type = "robpca", k_cell = 1) {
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
                                         robust_type = robust_type, k_cell = k_cell)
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
                                  robust_type = "robpca", k_cell = 1) {
  if (rho < 0 || rho > 1) stop("rho doit etre compris entre 0 et 1")

  n <- nrow(X)
  p <- ncol(X)

  cc_consol      <- matrix(0, nrow = p, ncol = iter.max + 1)
  cc_consol[, 1] <- groupes
  best_crit      <- -Inf
  best_comp      <- NULL
  best_sloading  <- vector("list", K)
  best_iter      <- 0
  best_groups    <- NULL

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
                                            robust_type = robust_type, k_cell = k_cell)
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

    # [C5] FIX-11 : critere a été calculé sur cc_consol[, i]
    if (total_crit > best_crit) {
      best_crit   <- total_crit
      best_comp   <- comp_mat
      best_iter   <- i
      best_groups <- cc_consol[, i]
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
    if (all(new_groupes == cc_consol[, i])) break
  }

  final_groups       <- if (is.null(best_groups)) groupes else best_groups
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
                                  robust_type = "robpca", k_cell = 1) {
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
                                            robust_type = robust_type, k_cell = k_cell)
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
        k_best <- which.max(covaC[, j])
        # [C4] FIX-10 : score signé (CLV local) — pas d'abs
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
    # [C7] FIX-13 : le critère inclut la contribution du groupe bruit
    total_crit <- sum(critere[seq_len(K)]) + rho * sum(cur_groupes == 0)

    # [C5] FIX-11 : critere a été calculé sur cur_groupes, pas new_groupes
    if (total_crit > best_crit) {
      best_crit   <- total_crit
      best_comp   <- comp_mat
      best_groups <- cur_groupes
      best_iter   <- i
    }

    cc_consol[, i + 1] <- new_groupes
    if (all(new_groupes == cur_groupes)) break
  }

  final_groups       <- if (is.null(best_groups)) groupes else best_groups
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

# [v2 octane] Poids ROBPCA GLOBAUX (même formule que RobCLV-global,
# R/robclv_methods.R) : ratio_i = max(od_i / cutoff.od, sd_i / cutoff.sd),
# w_i = min(1, 1 / ratio_i)^puiss, avec k = min(K + 1, 10). Sert aux poids
# hybrides de CLV_kmeans(poids_local = "hybride").
poids_globaux_robpca <- function(X, K, alpha = 0.80,
                                 dist_poids = c("both", "od", "sd"), puiss = 1) {
  dist_poids <- match.arg(dist_poids)
  k_pca <- max(2L, min(K + 1L, 10L, ncol(X) - 1L, nrow(X) - 1L))
  pc <- rrcov::PcaHubert(X, k = k_pca, scale = FALSE, alpha = alpha)
  r_od <- pc@od / (pc@cutoff.od + 1e-12)
  r_sd <- pc@sd / (pc@cutoff.sd + 1e-12)
  ratio <- switch(dist_poids, both = pmax(r_od, r_sd), od = r_od, sd = r_sd)
  w <- pmin(1, 1 / ratio)^puiss
  w[!is.finite(w)] <- 1
  as.numeric(w)
}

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

# --- [v2] Initialisation de CLV-cellPCA : cellPCA puis Ward ------------------
# cellPCA une fois sur toutes les variables (k = K composantes, comme
# CLV-cellPCA-global), puis Ward sur les données imputées Ximp : les cellules
# suspectes sont remplacées par leur prédiction, aucune observation n'est
# écartée (pas de garde-fou n / p). Les deux variantes cellPCA partent ainsi de
# la même partition.
init_cellpca_partition <- function(X, K) {
  tryCatch({
    if (!"package:cellWise" %in% search()) attachNamespace("cellWise")
    col_ok <- apply(X, 2, function(cl) {
      s <- stats::sd(cl); is.finite(s) && s > .Machine$double.eps && !anyNA(cl)
    })
    k_eff <- min(K, nrow(X), sum(col_ok))
    fit   <- cellPCA(X[, col_ok, drop = FALSE], k = k_eff, trace = FALSE)
    Ximp  <- X
    Ximp[, col_ok] <- fit$Ximp
    partition_ward(Ximp, K)
  }, error = function(e) {
    warning(sprintf(
      "[CLV_kmeans] init_cellpca_partition a echoue (%s) : depart aleatoire utilise.",
      conditionMessage(e)))
    NULL
  })
}

# --- [26/12/2026] cellPCA global avec valeurs manquantes ---------------------
# cellPCA une fois sur toutes les variables (k = K), NA compris : une cellule
# manquante reçoit un poids nul et est imputée depuis le sous-espace robuste.
# Le contrôle des colonnes ignore les NA (sd sur les valeurs observées). Une
# colonne écartée (variance nulle) a ses NA remplacés par 0, sa moyenne après
# centrage. Renvoie Ximp (n x p, sans NA) et l'objet cellPCA.
cellpca_imputation <- function(X, K) {
  if (!"package:cellWise" %in% search()) attachNamespace("cellWise")
  col_ok <- apply(X, 2, function(cl) {
    s <- stats::sd(cl, na.rm = TRUE)
    is.finite(s) && s > .Machine$double.eps && sum(!is.na(cl)) >= 3
  })
  if (sum(col_ok) < 2)
    stop("[CLV_kmeans] cellpca : moins de 2 variables exploitables (NA).")
  k_eff <- min(K, nrow(X), sum(col_ok))
  fit   <- cellPCA(X[, col_ok, drop = FALSE], k = k_eff, trace = FALSE)
  Ximp  <- X
  Ximp[, col_ok] <- fit$Ximp
  Ximp[is.na(Ximp)] <- 0
  list(Ximp = Ximp, fit = fit, col_ok = col_ok)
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
                       k_cell = 1,
                       cellpca_affect = c("huber", "pondere", "pearson"),
                       # [v2 octane] options, défauts = comportement d'origine
                       seuil_init  = c("p", "n"),
                       puiss_poids = 1,
                       k_local     = 1,
                       poids_local = c("local", "hybride")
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
  cellpca_affect <- match.arg(cellpca_affect)   # [C1 v6.11]

  # [26/12/2026] Valeurs manquantes : acceptées seulement avec CLV-cellPCA
  # (robust = TRUE, robust_type = "cellpca"), car cellPCA les traite (poids de
  # cellule nul, valeur imputée par le sous-espace robuste). Voir le bloc
  # cellpca plus bas. Les autres méthodes refusent toujours les NA.
  na_cellpca <- anyNA(X) && robust && identical(robust_type, "cellpca")
  if (anyNA(X) && !na_cellpca)
    stop("No NA allowed in X (sauf robust_type = 'cellpca')")

  # [v2 octane] options. Elles sont transmises à consol_calcul_base() par
  # options() locales, restaurées en sortie : aucun effet hors de cet appel.
  seuil_init  <- match.arg(seuil_init)
  poids_local <- match.arg(poids_local)
  if (!is.numeric(puiss_poids) || length(puiss_poids) != 1 || puiss_poids <= 0)
    stop("puiss_poids doit etre un nombre > 0 (1 = d'origine, 2 = influence bornee)")
  if (!is.numeric(k_local) || length(k_local) != 1 || k_local < 1)
    stop("k_local doit etre un entier >= 1 (1 = d'origine)")
  op_v2 <- options(robclv.puiss_poids = puiss_poids,
                   robclv.k_local     = as.integer(k_local),
                   robclv.w_global    = NULL)
  on.exit(options(op_v2), add = TRUE)
  # [C1] code interne transmis aux stratégies : "cellpca:<cellpca_affect>"
  rt_int <- if (robust_type == "cellpca") paste0("cellpca:", cellpca_affect) else robust_type
  if (robust_type == "cellpca" && method == 2)
    warning("[CLV_kmeans] cellpca n'agit que pour method=1 ; method=2 utilise les rangs + MCD.")

  # [NEW v6.8] dist_poids n'a de sens que si des distances ROBPCA entrent dans
  # le calcul. Sous "huber", aucune n'y entre : on le signale pour éviter de
  # croire à une ablation qui n'aurait aucun effet.
  if (robust_type == "huber" && !dist_poids_manquant && dist_poids != "both")
    warning(sprintf(
      "[CLV_kmeans] robust_type='huber' : dist_poids='%s' est sans effet sur la ponderation (aucune distance ROBPCA n'intervient). Il reste actif pour init_robust.",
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

  pp <- preprocess_inputs(X, Xu, Xr, sX, sXr, cXu, sXu, EXTr, EXTu)
  X  <- pp$X; Xr <- pp$Xr; Xu <- pp$Xu

  # [v2 octane] poids hybrides : poids ROBPCA globaux calculés une fois sur X
  # prétraité ; chaque poids local est ensuite borné par min(local, global).
  if (robust && poids_local == "hybride") {
    if (robust_type != "robpca")
      warning("[CLV_kmeans] poids_local='hybride' n'agit que pour robust_type='robpca'.")
    options(robclv.w_global = poids_globaux_robpca(X, K, alpha = alpha,
                                                   dist_poids = dist_poids,
                                                   puiss = puiss_poids))
  }

  # ============================================================================
  # [NEW v6.10] robust_type = "cellpca" : ROBUSTESSE CELLWISE PAR IMPUTATION.
  # ----------------------------------------------------------------------------
  
  # Prerequis : cellPCA() doit etre disponible (source("R/cellPCA.R")) et le
  # package cellWise installe. k_cell est le nombre de composantes de l'ACP
  # cellwise (a NE PAS confondre avec K, le nombre de clusters de variables).
  # [MODIF] robust_type = "cellpca" : cellPCA remplace l'ACP DANS la boucle
  # (calcul de la composante de chaque cluster), exactement comme robpca utilise
  # PcaHubert. Il n'y a PAS d'imputation globale : X n'est pas modifie ici, et
  # robust reste TRUE. On se contente de verifier que cellPCA est disponible et
  # que cellWise est attache (cellPCA appelle checkDataSet/DDC sans prefixe).
  if (robust && identical(robust_type, "cellpca")) {
    if (!exists("cellPCA"))
      stop("[CLV_kmeans] robust_type='cellpca' : cellPCA introuvable. ",
           "Fais source('R/cellPCA.R') avant d'appeler CLV_kmeans.")
    if (!"package:cellWise" %in% search()) {
      if (!requireNamespace("cellWise", quietly = TRUE))
        stop("[CLV_kmeans] cellpca : le package 'cellWise' est requis.")
      attachNamespace("cellWise")
    }
    # [PERF] nstart forcé à 1 : avec nstart=50 x iter.max=20 x K, on atteignait
    # ~4000 appels cellPCA (~2h) par clustering. [v6.11] Attention : ce n'est
    # « sans perte » qu'avec init_robust=TRUE (départ unique déterministe). Avec
    # des départs aléatoires, les nstart solutions diffèrent ; on renonce alors
    # au best-of-nstart pour des raisons de coût. Utiliser init_robust=TRUE.
    if (nstart > 1) {
      message(sprintf(
        "[CLV_kmeans] cellpca : nstart forcé à 1 pour le coût (était %d). Préférer init_robust=TRUE.",
        nstart))
      nstart <- 1L
    }
  }
  cellpca_fit <- NULL

  # [26/12/2026] CLV-cellPCA avec valeurs manquantes. cellPCA est lancé une fois
  # sur toutes les variables (k = K, comme l'initialisation), et seules les
  # cellules MANQUANTES de X sont remplacées par leur valeur imputée Ximp ; les
  # cellules observées restent inchangées. X est ensuite re-standardisé, puis la
  # boucle locale tourne comme d'habitude. Le même Ximp sert à l'initialisation
  # (Ward sur Ximp), qui est donc identique à celle de CLV-cellPCA-global.
  # Sans NA, ce bloc ne s'exécute pas : comportement inchangé.
  ximp_init <- NULL
  na_init   <- NULL
  if (na_cellpca) {
    imp <- cellpca_imputation(X, K)
    na_init <- is.na(X)
    X[na_init] <- imp$Ximp[na_init]
    X <- scale(X, center = TRUE, scale = sX)
    ximp_init <- imp$Ximp
  }


  sbegin <- if (method == 1) sum(apply(X, 2, var)) else sum(apply(X, 2, sd))

  init_list <- initialize_components(X, Xr, Xu, K, EXTr, EXTu)
  a <- init_list$a
  u <- init_list$u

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
  # [v2] CLV-cellPCA est initialisé par cellPCA, RobCLV par ROBPCA : chaque
  # méthode part de son propre estimateur robuste.
  init_rob_part <- if (init_robust && is.null(init)) {
    if (robust && startsWith(robust_type, "cellpca")) {
      if (!is.null(ximp_init)) partition_ward(ximp_init, K)   # [26/12/2026]
      else init_cellpca_partition(X, K)
    } else {
      init_robust_partition(X, K, alpha = alpha, dist_poids = dist_poids,
                            seuil = seuil_init)
    }
  } else NULL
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
                        robust_type = rt_int, k_cell = k_cell)
    } else if (strategy == "sparselv") {
      run_strategy_sparselv(X, K, groupes, method, EXTr, EXTu,
                            Xr, Xu, rho, sbegin, iter.max, a, u,
                            robust = robust, alpha = alpha,
                            dist_poids = dist_poids,
                            robust_type = rt_int, k_cell = k_cell)
    } else if (strategy == "kplusone") {
      run_strategy_kplusone(X, K, groupes, method, EXTr, EXTu,
                            Xr, Xu, rho, sbegin, iter.max, a, u,
                            robust = robust, alpha = alpha,
                            dist_poids = dist_poids,
                            robust_type = rt_int, k_cell = k_cell)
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
    robust_method = if (robust && robust_type == "cellpca" && method == 1)
      sprintf("cellPCA par cluster (comp) + reaffectation '%s'", cellpca_affect)
    else if (!robust) "SVD" else if (robust_type == "huber")
      "PcaHubert (comp) + Huber marginal (reaffectation), sans ponderation d'observation"
    else
      "ROBPCA (method=1) + MCD (method=2), poids propages",
    mcd_alpha     = if (robust) alpha else NA,
    dist_poids    = dist_poids,
    k_cell        = if (robust_type == "cellpca") k_cell else NA,
    cellpca_affect = if (robust_type == "cellpca") cellpca_affect else NA,
    nb_na_imputes = if (is.null(na_init)) 0L else sum(na_init),   # [26/12/2026]
    init_robust   = init_robust,
    init_robust_ok = init_robust && !is.null(init_rob_part),
    # [v2 octane]
    seuil_init  = seuil_init,
    puiss_poids = puiss_poids,
    k_local     = k_local,
    poids_local = poids_local
  )
  # [NEW v6.9] Objet cellPCA complet (Ximp, weights_c, ...) pour diagnostic.
  best_res$cellpca <- cellpca_fit

  best_res$trials <- sort(trials, decreasing = TRUE)
  class(best_res) <- "clv"
  best_res
}

# ==============================================================================
# NOTE — état et limites connues
# ==============================================================================
# - Non-régression : robust_type = "robpca" (défaut) reproduit exactement v6.7.
#   Le seul chemin modifié dans ce cas est huber_cross(), qui n'est plus
#   atteinte (Wt est toujours non NULL depuis les stratégies) et dont la
#   vectorisation est de toute façon numériquement équivalente.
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
