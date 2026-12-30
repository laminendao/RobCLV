# ==============================================================================
# simulation_functions.R — Campagne unifiée RobCLV : plan, exécution, résumés,
# figures et tables du papier
# ==============================================================================
# Hors package : ce fichier sert uniquement à reproduire les simulations.
# Il suppose que le code du package est chargé (source("setup.R") à la racine,
# ou library(RobCLV) une fois le package installé).
#
# Dépendances en plus de celles du package : ggplot2, dplyr, tidyr, knitr
# (+ parallel, de base).
# ==============================================================================


# ==============================================================================
# 0. MOTEUR CLV-cellPCA-global (v7.0)
# ==============================================================================

# v7.0 définit les mêmes noms de fonctions que v6.11 (CLV_kmeans,
# init_robust_partition, ...). On le charge donc dans un environnement séparé
# pour ne pas écraser RobCLV. Renvoie cet environnement, à passer à
# run_methode() pour la méthode cellpca_global.
charger_moteurs <- function(chemin_v70 = "simulations/moteurs/CLV_kmeans_cellpca_global.R") {
  if (!exists("cellPCA", mode = "function"))
    stop("Code RobCLV non chargé : faire source(\"setup.R\") ou library(RobCLV) avant.")
  env_v70 <- new.env(parent = globalenv())
  sys.source(chemin_v70, envir = env_v70)
  invisible(env_v70)
}


# ==============================================================================
# 6. PLAN DE SIMULATION
# ==============================================================================

# Construit la liste des tâches. Une tâche = un jeu (cas, rep, condition,
# gamma, frac) sur lequel tournent toutes les méthodes prévues. Plan du papier :
#   "croise" : si croise = TRUE, plan factoriel taux x gammas_croises ;
#              si croise = FALSE (défaut), deux axes seulement : gammas_croises
#              à frac_ref, et taux à gamma_taux (les seuls points utilisés par
#              les tableaux 5 à 9 et les figures 7 à 10)
#   "ref"    : point (gamma_ref, frac_ref), qui appartient au plan croisé ;
#              seul point où tourne aussi la condition casewise vmax
#   "ext"    : extension gammas_ext à frac_ext (comparaison cellPCA / RobCLV,
#              tableau 10 et figure 11 du papier)
#   "propre" : jeu non contaminé, une fois par (cas, rep)
construire_plan <- function(cas = 1:8, n_rep = 100,
                            taux = c(0.05, 0.10, 0.15, 0.20),
                            gammas_croises = c(2, 4, 6),
                            gammas_ext = c(8, 10, 12), frac_ext = 0.10,
                            gamma_ref = 6, frac_ref = 0.10,
                            croise = FALSE, gamma_taux = 6,
                            conditions = c("casewise vmin", "cellwise"),
                            conditions_ref = "casewise vmax", n_rep_ref = 10,
                            propre = TRUE) {
  grille_gt <- if (croise) expand.grid(gamma = gammas_croises, frac = taux)
               else unique(rbind(data.frame(gamma = gammas_croises, frac = frac_ref),
                                 data.frame(gamma = gamma_taux, frac = taux)))
  pts <- rbind(
    data.frame(grille_gt, plan = "croise"),
    data.frame(gamma = gammas_ext, frac = rep(frac_ext, length(gammas_ext)), plan = "ext"))
  pts$plan[pts$gamma == gamma_ref & pts$frac == frac_ref] <- "ref"
  pts <- pts[!duplicated(pts[, c("gamma", "frac")]), ]
  if (!any(pts$plan == "ref"))
    pts <- rbind(pts, data.frame(gamma = gamma_ref, frac = frac_ref, plan = "ref"))
  grille <- function(cond, pp) merge(
    expand.grid(cas = cas, rep = seq_len(n_rep), condition = cond,
                stringsAsFactors = FALSE), pp, by = NULL)
  pl <- grille(conditions, pts)
  # conditions_ref (casewise vmax) : ablation seulement, au point de référence,
  # avec son propre nombre de réplications (n_rep_ref = 0 pour l'exclure)
  if (length(conditions_ref) && n_rep_ref > 0)
    pl <- rbind(pl, merge(expand.grid(cas = cas, rep = seq_len(n_rep_ref),
                                      condition = conditions_ref, stringsAsFactors = FALSE),
                          pts[pts$plan == "ref", ], by = NULL))
  if (propre)
    pl <- rbind(data.frame(expand.grid(cas = cas, rep = seq_len(n_rep)),
                           condition = "propre", gamma = 0, frac = 0, plan = "propre",
                           stringsAsFactors = FALSE), pl)
  pl$plan <- as.character(pl$plan)
  pl$id <- with(pl, sprintf("c%d_r%03d_%s_g%g_f%g", cas, rep,
                            gsub(" ", "-", condition), gamma, frac))
  rownames(pl) <- NULL
  pl[order(pl$cas, pl$rep, pl$condition, pl$gamma, pl$frac), ]
}

# Méthodes à exécuter sur une tâche : les ablations od / sd tournent partout
# sauf sur l'extension en gamma (réservée à la comparaison cellPCA / RobCLV).
# casewise vmax ne sert qu'à l'ablation : seules les trois variantes RobCLV y tournent.
methodes_tache <- function(tache, methodes) {
  abl <- METHODES_INFO$id[METHODES_INFO$ablation]
  if (tache$condition == "casewise vmax")
    return(intersect(methodes, c("robclv", "robclv_v2", "robclv_global_v2",  # [v2 octane] + v2
                                 "robclv_n_p1", "robclv_n_p2",                # [k=1]
                                 "robclv_global_n_p1", "robclv_global_n_p2", abl)))
  if (tache$plan == "ext") return(setdiff(methodes, abl))
  # [25/12/2026] grille croisée taux x gamma : hors des deux axes du papier
  # (gamma = 6 ou tau = 10 %), seule la variante od + sd (robclv) tourne
  if (tache$plan == "croise" && tache$gamma != 6 && abs(tache$frac - 0.10) > 1e-9)
    return(setdiff(methodes, abl))
  methodes
}


# ==============================================================================
# 7. EXÉCUTION
# ==============================================================================

# Exécute une tâche : contamination, toutes les méthodes, critères, poids.
# Renvoie list(partition = data.frame, poids = data.frame).
executer_tache <- function(tache, jeux, methodes, P, env_v70 = NULL,
                           diag_poids = TRUE) {
  i <- tache$cas; k <- K_CAS[i]; vrai <- TRUE_PARTITIONS[[i]]
  X0 <- jeu_propre(jeux, i, tache$rep)
  g  <- graine_donnees(i, tache$rep, tache$condition)
  set.seed(g)
  ct <- contaminer(X0, tache$condition, tache$frac, tache$gamma)
  ctx <- data.frame(id = tache$id, cas = LABELS_CAS_C[i], rep = tache$rep,
                    condition = tache$condition, gamma = tache$gamma,
                    frac = tache$frac, plan = tache$plan, stringsAsFactors = FALSE)
  rows_part <- list(); rows_poids <- list()

  for (m in methodes_tache(tache, methodes)) {
    gm <- graine_methode(g, m)
    set.seed(gm)
    n_av <- 0L; err <- NA_character_
    t0 <- Sys.time()
    out <- NULL
    # capture.output : cellPCA écrit ses avertissements avec cat()
    invisible(utils::capture.output(out <- withCallingHandlers(
      tryCatch(suppressMessages(run_methode(m, ct$X, k, P, env_v70)),
               error = function(e) { err <<- conditionMessage(e); NULL }),
      warning = function(w) { n_av <<- n_av + 1L; invokeRestart("muffleWarning") })))
    sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

    part <- if (is.null(out)) rep(NA_integer_, ncol(ct$X)) else out$part
    crit_tr <- crit_vr <- NA_real_
    if (!is.null(out) && !is.null(out$crit_fun)) {
      set.seed(gm + 1L)
      crit_tr <- tryCatch(suppressWarnings(out$crit_fun(part)), error = function(e) NA_real_)
      set.seed(gm + 1L)
      crit_vr <- tryCatch(suppressWarnings(out$crit_fun(vrai)), error = function(e) NA_real_)
    }
    rows_part[[m]] <- cbind(ctx, data.frame(
      methode = m, ARI = safe_ari(part, vrai), NMI = safe_nmi(part, vrai),
      echec = is.null(out), erreur = err, n_avert = n_av,
      init_ok = if (is.null(out)) NA else out$init_ok,
      crit_algo = if (is.null(out)) NA_real_ else out$crit,
      crit_trouve = crit_tr, crit_vrai = crit_vr, sec = sec,
      partition = paste(part, collapse = ","), stringsAsFactors = FALSE))

    # Diagnostic des poids, sur jeu contaminé uniquement
    if (diag_poids && tache$condition != "propre" &&
        m %in% c("robclv", "robclv_od", "robclv_sd", "robclv_global",
                 "robclv_v2", "robclv_global_v2",             # [v2 octane] + v2
                 "robclv_n_p1", "robclv_n_p2",                # [k=1]
                 "robclv_global_n_p1", "robclv_global_n_p2",
                 "clv_zk_global")) {                          # [v2] Z.k
      set.seed(gm + 2L)
      pv2 <- function(nm) if (is.null(P[[nm]])) params_defaut()[[nm]] else P[[nm]]
      W <- tryCatch(suppressWarnings(
        if (m == "clv_zk_global") {                                       # [v2] Z.k
          matrix(poids_zk_global(scale(ct$X))$poids, nrow(ct$X), k)
        } else if (m == "robclv_global") {
          w <- poids_robpca_global(scale(ct$X), k, alpha = P$alpha)
          matrix(w, nrow(ct$X), k)
        } else if (m == "robclv_global_v2") {
          w <- poids_robpca_global(scale(ct$X), k, alpha = P$alpha, puiss = pv2("puiss_v2"))
          matrix(w, nrow(ct$X), k)
        } else if (m %in% c("robclv_global_n_p1", "robclv_global_n_p2")) {   # [k=1]
          w <- poids_robpca_global(scale(ct$X), k, alpha = P$alpha,
                                   puiss = if (m == "robclv_global_n_p1") 1 else 2)
          matrix(w, nrow(ct$X), k)
        } else if (m %in% c("robclv_n_p1", "robclv_n_p2")) {                 # [k=1]
          poids_locaux_vraie_partition(ct$X, vrai, P$alpha, "both",
                                       puiss = if (m == "robclv_n_p1") 1 else 2,
                                       k_local = 1, hybride = FALSE)
        } else if (m == "robclv_v2") {
          poids_locaux_vraie_partition(ct$X, vrai, P$alpha, "both",
                                       puiss   = pv2("puiss_v2"),
                                       k_local = pv2("k_local_v2"),
                                       hybride = pv2("poids_local_v2") == "hybride")
        } else {
          dist <- switch(m, robclv = "both", robclv_od = "od", robclv_sd = "sd")
          poids_locaux_vraie_partition(ct$X, vrai, P$alpha, dist)
        }), error = function(e) NULL)
      if (!is.null(W))
        rows_poids[[m]] <- cbind(ctx, methode = m, weight_diag(W, ct$mask, vrai),
                                 stringsAsFactors = FALSE)
    }
  }
  list(partition = do.call(rbind, rows_part),
       poids     = if (length(rows_poids)) do.call(rbind, rows_poids) else NULL)
}

# Exécute la campagne avec reprise : les tâches déjà présentes dans rds_out sont
# sautées. Parallélisation par fork (macOS / Linux) avec n_coeurs > 1 ; chaque
# tâche fixe ses propres graines, donc le résultat ne dépend ni de l'ordre ni du
# nombre de cœurs. Sauvegarde après chaque paquet de taille_paquet tâches.
executer_campagne <- function(plan, jeux, methodes, P, env_v70 = NULL,
                              rds_out, n_coeurs = 1, taille_paquet = 24,
                              diag_poids = TRUE) {
  if (requireNamespace("RhpcBLASctl", quietly = TRUE))
    RhpcBLASctl::blas_set_num_threads(1)
  res <- if (file.exists(rds_out)) readRDS(rds_out)
         else list(partition = NULL, poids = NULL)
  faites <- unique(res$partition$id)
  a_faire <- plan[!plan$id %in% faites, ]
  cat(sprintf("Tâches : %d au total, %d déjà faites, %d à exécuter (%d cœur(s))\n",
              nrow(plan), length(faites), nrow(a_faire), n_coeurs))
  if (nrow(a_faire) == 0) return(invisible(res))

  paquets <- split(seq_len(nrow(a_faire)),
                   ceiling(seq_len(nrow(a_faire)) / taille_paquet))
  t_start <- Sys.time(); fait <- 0
  un <- function(j) tryCatch(
    executer_tache(a_faire[j, ], jeux, methodes, P, env_v70, diag_poids),
    error = function(e) { message("Tâche ", a_faire$id[j], " : ", conditionMessage(e)); NULL })

  for (pq in paquets) {
    out <- if (n_coeurs > 1) parallel::mclapply(pq, un, mc.cores = n_coeurs,
                                                mc.preschedule = FALSE)
           else lapply(pq, un)
    out <- Filter(function(o) is.list(o) && !is.null(o$partition), out)
    res$partition <- rbind(res$partition, do.call(rbind, lapply(out, `[[`, "partition")))
    res$poids     <- rbind(res$poids,     do.call(rbind, lapply(out, `[[`, "poids")))
    saveRDS(res, rds_out)
    fait <- fait + length(pq)
    el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
    cat(sprintf("  %d/%d | %.1f min | ~%.0f min restantes\n",
                fait, nrow(a_faire), el, el / fait * (nrow(a_faire) - fait)))
  }
  rownames(res$partition) <- NULL
  if (!is.null(res$poids)) rownames(res$poids) <- NULL
  saveRDS(res, rds_out)
  invisible(res)
}

# Estimation du temps : chronomètre chaque méthode sur une tâche par condition
# du cas le plus lourd, puis extrapole au plan.
estimer_duree <- function(plan, jeux, methodes, P, env_v70 = NULL, cas_test = 1,
                          n_coeurs = 1) {
  tt <- plan[plan$cas == cas_test & plan$rep == 1 & plan$plan %in% c("ref", "propre"), ]
  r  <- do.call(rbind, lapply(seq_len(nrow(tt)), function(j)
    executer_tache(tt[j, ], jeux, methodes, P, env_v70, diag_poids = FALSE)$partition))
  sec_m <- tapply(r$sec, r$methode, mean)
  n_m <- sapply(names(sec_m), function(m)
    sum(sapply(seq_len(nrow(plan)), function(j) m %in% methodes_tache(plan[j, ], methodes))))
  tab <- data.frame(methode = names(sec_m),
                    nom = METHODES_INFO$label[match(names(sec_m), METHODES_INFO$id)],
                    sec_par_jeu = round(as.numeric(sec_m), 1),
                    n_jeux = as.integer(n_m),
                    heures = round(as.numeric(sec_m) * n_m / 3600 / n_coeurs, 2))
  out <- rbind(tab, data.frame(methode = "TOTAL", nom = "", sec_par_jeu = NA, n_jeux = NA,
                               heures = sum(tab$heures)))
  rownames(out) <- NULL
  out
}


# ==============================================================================
# 8. RÉSUMÉS
# ==============================================================================

# Ajoute étiquettes et facteurs ordonnés
# plan (facultatif) : ne garde que les couples (jeu, méthode) prévus par ce
# plan, pour que des résultats d'un plan plus large présents dans le .rds
# (réplications ou points en trop) n'entrent pas dans les tableaux.
preparer_resultats <- function(res, plan = NULL) {
  if (!is.null(plan)) {
    pl <- plan[plan$id %in% unique(res$partition$id), ]
    ok <- unlist(lapply(seq_len(nrow(pl)), function(j)
      paste(pl$id[j], methodes_tache(pl[j, ], METHODES_INFO$id))))
    res$partition <- res$partition[paste(res$partition$id, res$partition$methode) %in% ok, ]
    if (!is.null(res$poids))
      res$poids <- res$poids[paste(res$poids$id, res$poids$methode) %in% ok, ]
  }
  d <- res$partition
  d$label <- factor(METHODES_INFO$label[match(d$methode, METHODES_INFO$id)],
                    levels = METHODES_INFO$label[order(METHODES_INFO$ordre)])
  d$cas   <- factor(d$cas, levels = LABELS_CAS_C)
  d$condition <- factor(d$condition, levels = c("propre", LIST_CONDITION))
  d$ratio_crit <- d$crit_trouve / d$crit_vrai
  p <- res$poids
  if (!is.null(p)) {
    p$label <- factor(METHODES_INFO$label[match(p$methode, METHODES_INFO$id)],
                      levels = METHODES_INFO$label[order(METHODES_INFO$ordre)])
    p$cas <- factor(p$cas, levels = LABELS_CAS_C)
    p$condition <- factor(p$condition, levels = LIST_CONDITION)
  }
  list(partition = d, poids = p)
}

# Tableau ARI / NMI moyens, écarts-types, récupération exacte, échecs
resume_partition <- function(d, by = c("condition", "plan", "gamma", "frac", "label")) {
  d %>% dplyr::group_by(dplyr::across(dplyr::all_of(by))) %>%
    dplyr::summarise(ARI_moy = mean(ARI, na.rm = TRUE), ARI_sd = sd(ARI, na.rm = TRUE),
                     NMI_moy = mean(NMI, na.rm = TRUE),
                     p_exact = mean(ARI > 0.999, na.rm = TRUE),
                     n = dplyr::n(), n_echec = sum(echec),
                     n_init_ko = sum(init_ok %in% FALSE),
                     n_avert = sum(n_avert), sec_moy = mean(sec), .groups = "drop") %>%
    dplyr::mutate(dplyr::across(where(is.numeric) & !dplyr::any_of(c("gamma", "frac", "n",
                    "n_echec", "n_init_ko", "n_avert")), ~ round(.x, 3)))
}

# Tableau ARI "moy (sd)" par cas et méthode, au point de référence
table_ari_ref <- function(d, methodes = NULL) {
  dd <- d[d$plan == "ref", ]
  if (!is.null(methodes)) dd <- dd[dd$methode %in% methodes, ]
  dd %>% dplyr::group_by(condition, cas, label) %>%
    dplyr::summarise(v = sprintf("%.2f (%.2f)", mean(ARI, na.rm = TRUE),
                                 sd(ARI, na.rm = TRUE)), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = label, values_from = v) %>%
    dplyr::arrange(condition, cas)
}

resume_poids <- function(p, by = c("condition", "plan", "gamma", "frac", "label")) {
  p %>% dplyr::group_by(dplyr::across(dplyr::all_of(by))) %>%
    dplyr::summarise(detect = mean(taux_detect, na.rm = TRUE),
                     fausse_al = mean(taux_fausse_al, na.rm = TRUE),
                     poids_cont = mean(poids_moy_cont, na.rm = TRUE),
                     poids_sain = mean(poids_moy_sain, na.rm = TRUE),
                     auc = mean(auc, na.rm = TRUE), n_auc_def = sum(!is.na(auc)),
                     .groups = "drop") %>%
    dplyr::mutate(dplyr::across(c(detect, fausse_al, poids_cont, poids_sain, auc),
                                ~ round(.x, 3)))
}

# Différences appariées (même jeu) méthode - référence
deltas_apparies <- function(d, ref = "robclv") {
  r <- d[d$methode == ref, c("id", "ARI")]; names(r)[2] <- "ARI_ref"
  dd <- merge(d[d$methode != ref, ], r, by = "id")
  dd$delta <- dd$ARI - dd$ARI_ref
  dd
}

# Contrôle du plan : nombre de résultats par méthode et point, NA comptés
controle_completude <- function(d) {
  d %>% dplyr::group_by(plan, condition, label) %>%
    dplyr::summarise(n = dplyr::n(), n_NA = sum(is.na(ARI)), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = label, values_from = c(n, n_NA))
}


# ==============================================================================
# 9. FIGURES (étiquettes en anglais pour le journal)
# ==============================================================================

# Thème des figures du papier : sans titre ni sous-titre (la légende est
# portée par la caption LaTeX), cadre noir fin, bandeaux de facettes sans fond.
# Les figures sont enregistrées à leur taille d'impression (7 pouces de large
# environ), base = 9 donne donc des caractères de 9 pt dans le document.
theme_diag <- function(base = 9) {
  ggplot2::theme_bw(base_size = base) +
    ggplot2::theme(plot.title = ggplot2::element_blank(),
                   plot.subtitle = ggplot2::element_blank(),
                   legend.position = "bottom",
                   legend.title = ggplot2::element_blank(),
                   legend.key.width = ggplot2::unit(1.5, "lines"),
                   legend.margin = ggplot2::margin(0, 0, 0, 0),
                   legend.box.margin = ggplot2::margin(-4, 0, 0, 0),
                   plot.margin = ggplot2::margin(3, 4, 3, 3),
                   panel.spacing = ggplot2::unit(0.6, "lines"),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "grey92",
                                                            linewidth = 0.3),
                   panel.border = ggplot2::element_rect(colour = "black", fill = NA,
                                                        linewidth = 0.4),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = base),
                   strip.placement = "outside",
                   axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.3),
                   axis.text = ggplot2::element_text(colour = "black", size = base - 1))
}

# Étiquettes des conditions dans les bandeaux de facettes (plotmath)
LAB_CONDITION <- c("propre"        = "Clean",
                   "casewise vmin" = "Casewise~(italic(v)[min])",
                   "casewise vmax" = "Casewise~(italic(v)[max])",
                   "cellwise"      = "Cellwise")
lab_cond <- function() ggplot2::labeller(
  condition = ggplot2::as_labeller(LAB_CONDITION, default = ggplot2::label_parsed))

# Les figures de synthèse n'affichent pas casewise vmax, qui n'existe qu'au
# point de référence (ablation).
sans_vmax <- function(x) {
  x <- x[as.character(x$condition) != "casewise vmax", ]
  x$condition <- droplevels(factor(x$condition))
  x
}

couleurs_methodes <- function() setNames(METHODES_INFO$couleur, METHODES_INFO$label)

# Sauvegarde PNG (300 dpi) + PDF (cairo_pdf). Le titre et le sous-titre sont
# toujours affichés dans le Rmd ; titre_fichier = FALSE les retire des fichiers
# enregistrés (version papier, la légende étant portée par la caption LaTeX).
# Réglage global : options(clv.titre_fichier = FALSE).
sauver_fig <- function(p, nom, dossier, width = 10, height = 6,
                       titre_fichier = getOption("clv.titre_fichier", FALSE)) {
  if (is.null(p)) return(invisible(NULL))
  dir.create(dossier, recursive = TRUE, showWarnings = FALSE)
  pf <- if (titre_fichier) p else p + ggplot2::labs(title = NULL, subtitle = NULL)
  ggplot2::ggsave(file.path(dossier, paste0(nom, ".png")), pf,
                  width = width, height = height, dpi = 300, bg = "white")
  # PDF via cairo_pdf (glyphes grecs). Sur macOS sans XQuartz, cairo ne se
  # charge pas : on garde alors le seul PNG et on écarte l'ancien PDF, pour que
  # LaTeX (qui préfère le .pdf au .png) ne prenne pas une figure obsolète.
  f_pdf <- file.path(dossier, paste0(nom, ".pdf"))
  # les avertissements ggplot ordinaires (valeurs hors échelle, etc.) ne
  # doivent pas interrompre l'écriture : on ne teste que l'erreur et la taille
  ok <- tryCatch({
    suppressWarnings(ggplot2::ggsave(f_pdf, pf, width = width, height = height,
                                     device = grDevices::cairo_pdf, bg = "white"))
    file.exists(f_pdf) && file.size(f_pdf) > 0
  }, error = function(e) {
    message("PDF non écrit pour ", nom, " : ", conditionMessage(e)); FALSE
  })
  if (!ok && file.exists(f_pdf))
    file.rename(f_pdf, sub("\\.pdf$", "_obsolete.pdf", f_pdf))
  print(p)
  invisible(p)
}

# Point de référence (gamma, taux) lu dans les résultats
point_ref <- function(d) {
  r <- d[d$plan == "ref", ]
  list(gamma = r$gamma[1], frac = r$frac[1], n_rep = length(unique(d$rep)))
}
fmt_ref <- function(d) {
  r <- point_ref(d)
  sprintf("gamma = %g, contamination rate = %g %%, %d replications per case",
          r$gamma, 100 * r$frac, r$n_rep)
}

# Courbe ARI moyen selon gamma ou frac. Le jeu propre est placé en 0.
# fine = un cas, épaisse = moyenne sur les cas.
# fixe : valeur de l'autre paramètre (taux si axe = "gamma", gamma si axe = "frac")
fig_courbe <- function(d, axe = c("gamma", "frac"), fixe = NULL, metrique = "ARI",
                       methodes = NULL, alpha_mcd = NULL) {
  axe <- match.arg(axe)
  if (is.null(methodes)) methodes <- METHODES_INFO$id[!METHODES_INFO$ablation]
  if (is.null(fixe)) fixe <- if (axe == "gamma") point_ref(d)$frac else point_ref(d)$gamma
  garde <- if (axe == "gamma") abs(d$frac - fixe) < 1e-9 else d$gamma == fixe
  dd <- d[(garde | d$plan == "propre") & d$methode %in% methodes, ]
  dd <- dd[dd$condition %in% c("propre", unique(as.character(dd$condition[dd$plan != "propre"]))), ]
  conds <- setdiff(intersect(LIST_CONDITION, unique(as.character(dd$condition))),
                   "casewise vmax")
  # le jeu propre est dupliqué dans chaque condition, en x = 0
  pr <- dd[dd$condition == "propre", ]
  dd <- rbind(dd[as.character(dd$condition) %in% conds, ],
              do.call(rbind, lapply(conds, function(cn) {
                x <- pr; x$condition <- cn; x })))
  dd$condition <- factor(dd$condition, levels = conds)
  dd$x <- if (axe == "gamma") dd$gamma else 100 * dd$frac
  dd$x[dd$plan == "propre"] <- 0
  agg <- dd %>% dplyr::group_by(condition, label, cas, x) %>%
    dplyr::summarise(m = mean(.data[[metrique]], na.rm = TRUE), .groups = "drop")
  p <- ggplot2::ggplot(agg, ggplot2::aes(x, m, colour = label)) +
    ggplot2::geom_line(ggplot2::aes(group = interaction(label, cas)), alpha = 0.2,
                       linewidth = 0.3) +
    ggplot2::stat_summary(ggplot2::aes(group = label), fun = mean, geom = "line",
                          linewidth = 0.8) +
    ggplot2::stat_summary(ggplot2::aes(group = label), fun = mean, geom = "point",
                          size = 1.3) +
    ggplot2::facet_wrap(~ condition, labeller = lab_cond()) +
    ggplot2::scale_colour_manual(values = couleurs_methodes()) +
    ggplot2::scale_y_continuous(limits = c(min(0, min(agg$m, na.rm = TRUE)), 1)) +
    ggplot2::scale_x_continuous(breaks = sort(unique(agg$x))) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE)) +
    ggplot2::labs(x = if (axe == "gamma") expression(gamma)
                      else expression("Contamination rate" ~ tau ~ "(%)"),
                  y = paste("Mean", metrique), colour = NULL,
                  title = sprintf("Mean %s as a function of %s", metrique,
                                  if (axe == "gamma") "the amplitude gamma"
                                  else "the contamination rate"),
                  subtitle = paste0(
                    if (axe == "gamma") sprintf("Contamination rate fixed at %g %%", 100 * fixe)
                    else sprintf("Amplitude fixed at gamma = %g", fixe),
                    "; x = 0: uncontaminated data; thin lines: cases 1 to 8, thick: mean",
                    if (axe == "frac" && !is.null(alpha_mcd))
                      sprintf("; dotted: ROBPCA breakdown (1 - alpha = %g %%)",
                              100 * (1 - alpha_mcd)) else "")) +
    theme_diag()
  if (axe == "frac" && !is.null(alpha_mcd))
    p <- p + ggplot2::geom_vline(xintercept = 100 * (1 - alpha_mcd), linetype = 3,
                                 linewidth = 0.4)
  p
}

# Boxplots au point de référence, par condition (et par cas si par_cas)
fig_boxplot_ref <- function(d, methodes = NULL, par_cas = FALSE, metrique = "ARI") {
  if (is.null(methodes)) methodes <- METHODES_INFO$id[!METHODES_INFO$ablation]
  dd <- sans_vmax(d[d$plan == "ref" & d$methode %in% methodes, ])
  p <- ggplot2::ggplot(dd, ggplot2::aes(label, .data[[metrique]], fill = label)) +
    ggplot2::geom_boxplot(width = 0.65, outlier.size = 0.4, colour = "grey20",
                          linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dotted", colour = "grey50") +
    ggplot2::scale_fill_manual(values = couleurs_methodes()) +
    ggplot2::labs(x = NULL, y = metrique, fill = NULL,
                  title = sprintf("%s of the methods at the reference point%s", metrique,
                                  if (par_cas) ", by case" else ", all cases pooled"),
                  subtitle = fmt_ref(d)) +
    theme_diag() +
    ggplot2::theme(legend.position = "none",
                   axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
  if (par_cas) p + ggplot2::facet_grid(condition ~ cas, labeller = lab_cond())
  else p + ggplot2::facet_wrap(~ condition, labeller = lab_cond())
}

# Ablation od / sd au point de référence : contaminé contre propre, par cas
fig_ablation <- function(d, condition_sel) {
  ab <- c("robclv", "robclv_od", "robclv_sd")
  dd <- d[d$methode %in% ab & (d$plan == "propre" |
          (d$plan == "ref" & d$condition == condition_sel)), ]
  dd$scen <- factor(ifelse(dd$plan == "propre", "Clean data", "Contaminated data"),
                    levels = c("Clean data", "Contaminated data"))
  lab <- c(robclv = "od + sd", robclv_od = "od", robclv_sd = "sd")
  dd$var <- factor(lab[dd$methode], levels = lab)
  ggplot2::ggplot(dd, ggplot2::aes(var, ARI, fill = scen)) +
    ggplot2::geom_boxplot(width = 0.7, position = ggplot2::position_dodge(0.8),
                          colour = "grey20", linewidth = 0.3, outlier.size = 0.4) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dotted", colour = "grey50") +
    ggplot2::facet_grid(~ cas) +
    ggplot2::scale_fill_manual(values = c("Clean data" = "grey85",
                                          "Contaminated data" = "red")) +
    ggplot2::scale_y_continuous(limits = c(-0.15, 1.10), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(x = "Weighting distance", y = "ARI", fill = NULL,
                  title = sprintf("Ablation of the ROBPCA distances (CLV-ROBPCA), %s",
                                  condition_sel),
                  subtitle = paste("Clean vs contaminated data;", fmt_ref(d))) +
    theme_diag() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
}

# AUC des poids au point de référence (local od+sd, od, sd, et global)
fig_auc <- function(p) {
  pp <- p[p$plan == "ref" & !is.na(p$auc) &
           !(p$condition == "casewise vmax" & p$methode == "robclv_global"), ]
  if (nrow(pp) == 0) return(NULL)
  ggplot2::ggplot(pp, ggplot2::aes(label, auc, fill = label)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_boxplot(width = 0.6, colour = "grey20", linewidth = 0.3,
                          outlier.size = 0.4) +
    ggplot2::facet_grid(~ condition, scales = "free_x", space = "free_x",
                        labeller = lab_cond()) +
    ggplot2::scale_fill_manual(values = couleurs_methodes()) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(x = NULL, y = "AUC", fill = NULL,
                  title = "Detection power of the observation weights (AUC)",
                  subtitle = paste0("Weights computed on the true partition; 0.5 = no separation; ",
                                    fmt_ref(p))) +
    theme_diag() +
    ggplot2::theme(legend.position = "none",
                   axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
}

# Poids moyens des lignes contaminées et saines au point de référence
fig_poids_moyens <- function(p) {
  pp <- p[p$plan == "ref" &
           !(p$condition == "casewise vmax" & p$methode == "robclv_global"), ] %>%
    tidyr::pivot_longer(c(poids_moy_cont, poids_moy_sain), names_to = "groupe",
                        values_to = "poids") %>%
    dplyr::filter(!is.na(poids)) %>%
    dplyr::mutate(groupe = factor(groupe, c("poids_moy_cont", "poids_moy_sain"),
                                  c("Contaminated rows", "Clean rows")))
  ggplot2::ggplot(pp, ggplot2::aes(label, poids, fill = groupe)) +
    ggplot2::geom_boxplot(width = 0.65, colour = "grey20", linewidth = 0.3,
                          outlier.size = 0.4) +
    ggplot2::facet_grid(~ condition, scales = "free_x", space = "free_x",
                        labeller = lab_cond()) +
    ggplot2::scale_fill_manual(values = c("Contaminated rows" = "red",
                                          "Clean rows" = "grey85")) +
    ggplot2::scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(x = NULL, y = "Mean weight", fill = NULL,
                  title = "Mean weight of contaminated and clean observations",
                  subtitle = paste0("Weights computed on the true partition; ",
                                    fmt_ref(p))) +
    theme_diag() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
}

# AUC selon gamma ou frac (RobCLV local et global)
fig_auc_courbe <- function(p, axe = c("gamma", "frac"), fixe = NULL) {
  axe <- match.arg(axe)
  if (is.null(fixe)) fixe <- if (axe == "gamma") point_ref(p)$frac else point_ref(p)$gamma
  garde <- if (axe == "gamma") abs(p$frac - fixe) < 1e-9 else p$gamma == fixe
  pp <- sans_vmax(p[garde & p$methode %in% c("robclv", "robclv_global") & !is.na(p$auc), ])
  if (nrow(pp) == 0) return(NULL)
  pp$x <- if (axe == "gamma") pp$gamma else 100 * pp$frac
  ggplot2::ggplot(pp, ggplot2::aes(x, auc, colour = label)) +
    ggplot2::scale_x_continuous(breaks = sort(unique(pp$x))) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
    ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 0.8) +
    ggplot2::stat_summary(fun = mean, geom = "point", size = 1.3) +
    ggplot2::facet_wrap(~ condition, labeller = lab_cond()) +
    ggplot2::scale_colour_manual(values = couleurs_methodes()) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = if (axe == "gamma") expression(gamma)
                      else expression("Contamination rate" ~ tau ~ "(%)"),
                  y = "Mean AUC", colour = NULL,
                  title = sprintf("Detection power of the weights as a function of %s",
                                  if (axe == "gamma") "gamma" else "the contamination rate"),
                  subtitle = if (axe == "gamma")
                    sprintf("Contamination rate fixed at %g %%; local vs global ROBPCA weights",
                            100 * fixe)
                  else sprintf("Amplitude fixed at gamma = %g; local vs global ROBPCA weights",
                               fixe)) +
    theme_diag()
}

# Mécanisme vmin : ARI et rapport crit(partition trouvée) / crit(vraie
# partition) en fonction de gamma. Un rapport > 1 avec un ARI faible signifie
# que le critère préfère une partition fausse : critère et qualité de
# partition divergent au-delà de gamma*.
fig_critere_ari <- function(d, condition_sel = "casewise vmin",
                            methodes = c("clv", "robclv", "robclv_global")) {
  fr <- point_ref(d)$frac
  dd <- d[(abs(d$frac - fr) < 1e-9 | d$plan == "propre") & d$methode %in% methodes &
            d$condition %in% c("propre", condition_sel), ]
  dd$x <- ifelse(dd$plan == "propre", 0, dd$gamma)
  long <- rbind(
    data.frame(label = dd$label, x = dd$x, cas = dd$cas, mesure = "ARI", v = dd$ARI),
    data.frame(label = dd$label, x = dd$x, cas = dd$cas,
               mesure = "Criterion ratio, found / true partition", v = dd$ratio_crit))
  ggplot2::ggplot(long, ggplot2::aes(x, v, colour = label)) +
    ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 0.8) +
    ggplot2::stat_summary(fun = mean, geom = "point", size = 1.3) +
    ggplot2::facet_wrap(~ mesure, scales = "free_y") +
    ggplot2::scale_x_continuous(breaks = sort(unique(long$x))) +
    ggplot2::scale_colour_manual(values = couleurs_methodes()) +
    ggplot2::labs(x = expression(gamma), y = NULL, colour = NULL,
                  title = sprintf("CLV criterion vs partition quality, %s", condition_sel),
                  subtitle = sprintf(paste("Ratio > 1: the criterion prefers the found partition",
                                           "to the true one; rate = %g %%, gamma = 0: clean data"),
                                     100 * point_ref(d)$frac)) +
    theme_diag()
}

# Différences appariées (méthode - référence) au point de référence
fig_delta <- function(dd) {
  x <- sans_vmax(dd[dd$plan == "ref", ])
  ggplot2::ggplot(x, ggplot2::aes(label, delta, fill = label)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4) +
    ggplot2::geom_boxplot(outlier.size = 0.4, colour = "grey20", linewidth = 0.3) +
    ggplot2::facet_wrap(~ condition, labeller = lab_cond()) +
    ggplot2::scale_fill_manual(values = couleurs_methodes()) +
    ggplot2::labs(x = NULL, y = "ARI difference with CLV-ROBPCA",
                  title = "Paired ARI difference with CLV-ROBPCA at the reference point",
                  subtitle = paste("Same contaminated data set for both methods; > 0: better than CLV-ROBPCA;",
                                   fmt_ref(x))) +
    theme_diag() +
    ggplot2::theme(legend.position = "none",
                   axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
}


# ==============================================================================
# 10. DIAGNOSTICS PRÉALABLES SUR LES DONNÉES (repris de l'ablation V8_12)
# ==============================================================================

# Contrôle des masques : taux de cellules et de lignes touchées
controle_masques <- function(jeux, frac, gamma, cas = 1) {
  X <- jeu_propre(jeux, cas, 1)
  do.call(rbind, lapply(LIST_CONDITION, function(cn) {
    set.seed(graine_donnees(cas, 1, cn))
    m <- contaminer(X, cn, frac, gamma)$mask
    data.frame(condition = cn, frac = frac, n = nrow(X), p = ncol(X),
               cellules = round(mean(m), 4),
               lignes = round(mean(rowSums(m) > 0), 4))
  }))
}

# Sévérité effective : déplacement par variable (en écarts-types) et effet sur
# les corrélations intra / inter-blocs
controle_severite <- function(jeux, frac, gamma, cas = 1:8) {
  do.call(rbind, lapply(cas, function(i) {
    X <- jeu_propre(jeux, i, 1); part <- TRUE_PARTITIONS[[i]]
    p <- ncol(X); sdj <- apply(X, 2, sd); s_bar <- mean(sdj)
    ev <- eigen(cov(X), symmetric = TRUE)$vectors
    c0 <- cor_blocs(X, part)
    do.call(rbind, lapply(LIST_CONDITION, function(cn) {
      cg <- COND_GRID[COND_GRID$condition == cn, ]
      set.seed(graine_donnees(i, 1, cn))
      c1 <- cor_blocs(contaminer(X, cn, frac, gamma)$X, part)
      depl <- if (cg$regime == "cellwise") gamma else
        mean(abs(gamma * s_bar * sqrt(p) * ev[, if (cg$direction == "vmin") p else 1]) / sdj)
      data.frame(cas = LABELS_CAS_C[i], condition = cn,
                 depl_par_variable = round(depl, 2),
                 intra_propre = round(c0[["intra"]], 3), intra_contam = round(c1[["intra"]], 3),
                 inter_propre = round(c0[["inter"]], 3), inter_contam = round(c1[["inter"]], 3))
    }))
  }))
}

# Carte des outliers od / sd (Hubert, Rousseeuw & Vanden Branden 2005) :
# propre, vmin, vmax, avec le même masque de lignes dans les trois panneaux
donnees_carte_od_sd <- function(jeux, cas_diag, frac, gamma, alpha) {
  carte <- function(X, mask) {
    fit <- rrcov::PcaHubert(scale(X), alpha = alpha)
    data.frame(sd = as.numeric(fit@sd), od = as.numeric(fit@od),
               c_sd = fit@cutoff.sd, c_od = fit@cutoff.od,
               contaminated = rowSums(mask) > 0)
  }
  d <- do.call(rbind, lapply(cas_diag, function(i) {
    X <- jeu_propre(jeux, i, 1)
    set.seed(2026L + i); cv <- contaminer(X, "casewise vmin", frac, gamma)
    set.seed(2026L + i); cx <- contaminer(X, "casewise vmax", frac, gamma)
    stopifnot(identical(cv$mask, cx$mask))
    rbind(cbind(cas = LABELS_CAS_C[i], jeu = "clean", carte(X, cv$mask)),
          cbind(cas = LABELS_CAS_C[i], jeu = "vmin",  carte(cv$X, cv$mask)),
          cbind(cas = LABELS_CAS_C[i], jeu = "vmax",  carte(cx$X, cx$mask)))
  }))
  d$jeu <- factor(d$jeu, levels = c("clean", "vmin", "vmax"))
  attr(d, "param") <- list(frac = frac, gamma = gamma, alpha = alpha)
  d
}

fig_carte_od_sd <- function(dc) {
  pa <- attr(dc, "param")
  seuils <- unique(dc[, c("cas", "jeu", "c_sd", "c_od")])
  ggplot2::ggplot(dc, ggplot2::aes(sd, od)) +
    ggplot2::geom_vline(data = seuils, ggplot2::aes(xintercept = c_sd), colour = "blue",
                        linewidth = 0.5) +
    ggplot2::geom_hline(data = seuils, ggplot2::aes(yintercept = c_od), colour = "blue",
                        linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(colour = contaminated), size = 1, alpha = 0.7) +
    ggplot2::facet_wrap(~ cas + jeu, scales = "free", ncol = 3) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "red"),
                                 labels = c(`FALSE` = "clean", `TRUE` = "contaminated")) +
    ggplot2::labs(x = "Score distance", y = "Orthogonal distance", colour = NULL,
                  title = "ROBPCA outlier map",
                  subtitle = if (!is.null(pa)) sprintf(paste0(
                    "Clean data vs casewise vmin / vmax; replication 1, rate = %g %%,\n",
                    "gamma = %g, alpha = %g; blue lines: cutoffs; same contaminated rows"),
                    100 * pa$frac, pa$gamma, pa$alpha)) +
    theme_diag()
}

# Position des lignes contaminées dans la typologie de Hubert
table_quadrants <- function(dc) {
  dc[dc$contaminated, ] %>%
    dplyr::mutate(quadrant = dplyr::case_when(
      sd <= c_sd & od <= c_od ~ "regular",
      sd >  c_sd & od <= c_od ~ "good leverage",
      sd <= c_sd & od >  c_od ~ "orthogonal outlier",
      TRUE                    ~ "bad leverage")) %>%
    dplyr::count(cas, jeu, quadrant, name = "n") %>%
    dplyr::group_by(cas, jeu) %>% dplyr::mutate(pct = round(100 * n / sum(n))) %>%
    dplyr::ungroup()
}

# Cercle des corrélations, propre / vmin / vmax (signes alignés sur le propre)
fig_cercle <- function(jeux, cas_diag, frac, gamma, axes = c(1, 2)) {
  cercle <- function(X, part) {
    a <- prcomp(X, scale. = TRUE); co <- cor(X, a$x[, axes])
    ine <- 100 * a$sdev^2 / sum(a$sdev^2)
    data.frame(x = co[, 1], y = co[, 2], cluster = factor(part),
               pct = sprintf("Dim %d: %.1f %%\nDim %d: %.1f %%",
                             axes[1], ine[axes[1]], axes[2], ine[axes[2]]))
  }
  br <- c(-0.5, 0, 0.5)
  aligner <- function(df, ref) {
    for (v in c("x", "y")) if (sum(df[[v]] * ref[[v]]) < 0) df[[v]] <- -df[[v]]
    df
  }
  d <- do.call(rbind, lapply(cas_diag, function(i) {
    X <- jeu_propre(jeux, i, 1); part <- TRUE_PARTITIONS[[i]]
    set.seed(2026L + i); cv <- contaminer(X, "casewise vmin", frac, gamma)
    set.seed(2026L + i); cx <- contaminer(X, "casewise vmax", frac, gamma)
    c0 <- cercle(X, part)
    rbind(cbind(cas = LABELS_CAS_C[i], jeu = "clean", c0),
          cbind(cas = LABELS_CAS_C[i], jeu = "vmin", aligner(cercle(cv$X, part), c0)),
          cbind(cas = LABELS_CAS_C[i], jeu = "vmax", aligner(cercle(cx$X, part), c0)))
  }))
  d$jeu <- factor(d$jeu, levels = c("clean", "vmin", "vmax"))
  th <- seq(0, 2 * pi, length.out = 200)
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_path(data = data.frame(x = cos(th), y = sin(th)), colour = "grey70",
                       linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(xend = x, yend = y, colour = cluster), x = 0, y = 0,
                          linewidth = 0.4, alpha = 0.75,
                          arrow = ggplot2::arrow(length = ggplot2::unit(0.1, "cm"))) +
    ggplot2::facet_grid(jeu ~ cas, switch = "y") +
    ggplot2::geom_text(data = unique(d[, c("cas", "jeu", "pct")]),
                       ggplot2::aes(x = -1.05, y = -1.12, label = pct), hjust = 0, vjust = 0,
                       size = 2.8, colour = "grey30", lineheight = 0.9,
                       inherit.aes = FALSE) +
    ggplot2::coord_fixed(xlim = c(-1.05, 1.05), ylim = c(-1.15, 1.05)) +
    ggplot2::scale_x_continuous(breaks = br) + ggplot2::scale_y_continuous(breaks = br) +
    ggplot2::scale_colour_manual(values = c("black", "red", "blue", "darkgreen", "orange",
                                          "purple", "brown", "magenta", "cyan4", "grey50")) +
    ggplot2::labs(x = sprintf("Dim %d", axes[1]), y = sprintf("Dim %d", axes[2]),
                  colour = "True cluster",
                  title = "Correlation circles of the variables",
                  subtitle = sprintf(paste0("Clean data vs casewise vmin / vmax\n",
                                            "Standardized PCA, replication 1, rate = %g %%, gamma = %g;",
                                            " percentage of inertia in each panel"),
                                     100 * frac, gamma)) +
    theme_diag()
}

# Plan factoriel des individus, premier ou dernier plan
fig_nuage <- function(jeux, cas_diag, frac, gamma, plan = c("first", "last")) {
  plan <- match.arg(plan)
  nuage <- function(X, mask) {
    a <- prcomp(X, scale. = TRUE); q <- ncol(a$x)
    ax <- if (plan == "first") c(1, 2) else c(q - 1, q)
    data.frame(x = a$x[, ax[1]], y = a$x[, ax[2]], contaminated = rowSums(mask) > 0)
  }
  d <- do.call(rbind, lapply(cas_diag, function(i) {
    X <- jeu_propre(jeux, i, 1)
    set.seed(2026L + i); cv <- contaminer(X, "casewise vmin", frac, gamma)
    set.seed(2026L + i); cx <- contaminer(X, "casewise vmax", frac, gamma)
    rbind(cbind(cas = LABELS_CAS_C[i], jeu = "clean", nuage(X, cv$mask)),
          cbind(cas = LABELS_CAS_C[i], jeu = "vmin", nuage(cv$X, cv$mask)),
          cbind(cas = LABELS_CAS_C[i], jeu = "vmax", nuage(cx$X, cx$mask)))
  }))
  d$jeu <- factor(d$jeu, levels = c("clean", "vmin", "vmax"))
  d <- d[order(d$contaminated), ]
  ggplot2::ggplot(d, ggplot2::aes(x, y, colour = contaminated)) +
    ggplot2::geom_point(size = 1.1, alpha = 0.8) +
    ggplot2::facet_grid(jeu ~ cas, scales = "free", switch = "y") +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "red"),
                                 labels = c(`FALSE` = "clean", `TRUE` = "contaminated")) +
    ggplot2::labs(x = NULL, y = NULL, colour = NULL,
                  title = sprintf("Observations on the %s principal plane",
                                  if (plan == "first") "first" else "last"),
                  subtitle = sprintf(paste0("Clean data vs casewise vmin / vmax\n",
                                            "Standardized PCA, replication 1, rate = %g %%, gamma = %g"),
                                     100 * frac, gamma)) +
    theme_diag()
}


# ==============================================================================
# 11. TABLEAUX ET FIGURES AU FORMAT DU PAPIER
# ==============================================================================
# Les tableaux sont renvoyés sous forme de data.frame larges ; kable_papier()
# les met en forme (meilleure valeur en gras, en LaTeX ou en HTML). Le régime
# "casewise" des tableaux 5 à 10 est la direction vmin, comme dans le papier.

ETIQ_REGIME <- c("casewise vmin" = "casewise", "casewise vmax" = "casewise vmax",
                 "cellwise" = "cellwise")

# Met une valeur en gras selon le format de sortie
gras <- function(x, ok, format = c("latex", "html")) {
  format <- match.arg(format)
  ifelse(ok, if (format == "latex") paste0("\\textbf{", x, "}") else paste0("<b>", x, "</b>"), x)
}

# Agrégation générique : une ligne par (cas, méthode), une colonne par niveau
# de `colonne`. Cellule "moy (sd)" ou "moy". La meilleure valeur (max ou min)
# de chaque (cas, colonne) est en gras, ex aequo compris (après arrondi).
.tableau_large <- function(dd, valeur, digits = 2, avec_sd = TRUE,
                           meilleur = c("max", "min", "aucun"), format = "latex",
                           ligne = "label") {
  meilleur <- match.arg(meilleur)
  dd <- dd[!is.na(dd$colonne), ]
  agg <- dd %>% dplyr::group_by(cas, ligne = .data[[ligne]], colonne) %>%
    dplyr::summarise(m = mean(.data[[valeur]], na.rm = TRUE),
                     s = sd(.data[[valeur]], na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(mr = round(m, digits)) %>%
    dplyr::group_by(cas, colonne) %>%
    dplyr::mutate(best = if (meilleur == "max") mr == max(mr, na.rm = TRUE)
                         else if (meilleur == "min") mr == min(mr, na.rm = TRUE)
                         else FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(txt = if (avec_sd) sprintf(paste0("%.", digits, "f (%.", digits, "f)"), m, s)
                        else sprintf(paste0("%.", digits, "f"), m),
                  txt = gras(txt, best, format))
  w <- agg %>% dplyr::select(cas, ligne, colonne, txt) %>%
    tidyr::pivot_wider(names_from = colonne, values_from = txt) %>%
    dplyr::arrange(cas, ligne)
  w <- w[, c("cas", "ligne", levels(dd$colonne)[levels(dd$colonne) %in% names(w)])]
  names(w)[1:2] <- c("Case", "Method")
  w$Case <- as.character(w$Case)
  w
}

# Ne garde que les méthodes demandées, dans l'ordre de METHODES_INFO
.filtrer_methodes <- function(d, methodes) {
  if (is.null(methodes)) methodes <- METHODES_INFO$id
  d <- d[d$methode %in% methodes, ]
  d$label <- droplevels(d$label)
  d
}

# Tableau 4 : ARI moyen sur données propres, cas en lignes, méthodes en colonnes
tab_propre <- function(d, metrique = "ARI", methodes = NULL, digits = 3, format = "latex") {
  dd <- .filtrer_methodes(d[d$plan == "propre", ], methodes)
  agg <- dd %>% dplyr::group_by(cas, label) %>%
    dplyr::summarise(m = mean(.data[[metrique]], na.rm = TRUE), .groups = "drop") %>%
    dplyr::group_by(cas) %>%
    dplyr::mutate(best = round(m, digits) == max(round(m, digits), na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(txt = gras(sprintf(paste0("%.", digits, "f"), m), best, format))
  w <- agg %>% dplyr::select(cas, label, txt) %>%
    tidyr::pivot_wider(names_from = label, values_from = txt) %>% dplyr::arrange(cas)
  names(w)[1] <- "Case"; w$Case <- as.character(w$Case)
  w
}

# Tableaux 5 et 6 : moy (sd) à taux fixe, par méthode, régime et gamma
tab_gamma <- function(d, metrique = "ARI", frac = 0.10, gammas = c(2, 4, 6),
                      conditions = c("casewise vmin", "cellwise"), methodes = NULL,
                      digits = 2, format = "latex") {
  dd <- .filtrer_methodes(d[d$plan != "propre" & abs(d$frac - frac) < 1e-9 &
                              d$gamma %in% gammas & d$condition %in% conditions, ], methodes)
  niv <- as.vector(t(outer(ETIQ_REGIME[conditions], paste0("γ=", gammas), paste)))
  dd$colonne <- factor(paste(ETIQ_REGIME[as.character(dd$condition)], paste0("γ=", dd$gamma)),
                       levels = niv)
  .tableau_large(dd, metrique, digits, TRUE, "max", format)
}

# Tableaux 8 et 9 : moy (sd) à gamma fixe, par méthode, régime et taux
tab_taux <- function(d, metrique = "ARI", gamma = 4, taux = c(0.05, 0.10, 0.15, 0.20),
                     conditions = c("casewise vmin", "cellwise"), methodes = NULL,
                     digits = 2, format = "latex") {
  dd <- .filtrer_methodes(d[d$plan != "propre" & d$gamma == gamma &
                              round(d$frac, 6) %in% round(taux, 6) &
                              d$condition %in% conditions, ], methodes)
  niv <- as.vector(t(outer(ETIQ_REGIME[conditions], sprintf("τ=%g%%", 100 * taux), paste)))
  dd$colonne <- factor(paste(ETIQ_REGIME[as.character(dd$condition)],
                             sprintf("τ=%g%%", 100 * dd$frac)), levels = niv)
  .tableau_large(dd, metrique, digits, TRUE, "max", format)
}

# Tableau 7 : dégradation = ARI moyen contaminé - ARI moyen propre (même cas,
# même méthode). La plus faible dégradation (valeur la plus haute) en gras.
tab_degradation <- function(d, metrique = "ARI", frac = 0.10, gammas = c(2, 4, 6),
                            conditions = c("casewise vmin", "cellwise"), methodes = NULL,
                            digits = 3, format = "latex") {
  d <- .filtrer_methodes(d, methodes)
  base <- d[d$plan == "propre", ] %>% dplyr::group_by(cas, methode) %>%
    dplyr::summarise(b = mean(.data[[metrique]], na.rm = TRUE), .groups = "drop")
  dd <- d[d$plan != "propre" & abs(d$frac - frac) < 1e-9 & d$gamma %in% gammas &
            d$condition %in% conditions, ]
  dd <- merge(dd, base, by = c("cas", "methode"))
  dd$deg <- dd[[metrique]] - dd$b
  niv <- as.vector(t(outer(ETIQ_REGIME[conditions], paste0("γ=", gammas), paste)))
  dd$colonne <- factor(paste(ETIQ_REGIME[as.character(dd$condition)], paste0("γ=", dd$gamma)),
                       levels = niv)
  dd$cas <- factor(dd$cas, levels = LABELS_CAS_C)
  .tableau_large(dd, "deg", digits, FALSE, "max", format)
}

# Tableau 2 : ablation, ARI moyen au point de référence par condition et
# distance. En gras : la variante la plus faible de chaque (cas, condition).
tab_ablation <- function(d, metrique = "ARI", digits = 2, format = "latex") {
  ab  <- c(robclv = "od + sd", robclv_od = "od", robclv_sd = "sd")
  dd  <- d[d$plan == "ref" & d$methode %in% names(ab), ]
  cds <- intersect(LIST_CONDITION, unique(as.character(dd$condition)))
  dd$colonne <- factor(paste(dd$condition, ab[dd$methode]),
                       levels = as.vector(t(outer(cds, ab, paste))))
  dd$groupe <- dd$condition
  agg <- dd %>% dplyr::group_by(cas, groupe, colonne) %>%
    dplyr::summarise(m = mean(.data[[metrique]], na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(mr = round(m, digits)) %>%
    dplyr::group_by(cas, groupe) %>% dplyr::mutate(best = mr == min(mr)) %>% dplyr::ungroup() %>%
    dplyr::mutate(txt = gras(sprintf(paste0("%.", digits, "f"), m), best, format))
  w <- agg %>% dplyr::select(cas, colonne, txt) %>%
    tidyr::pivot_wider(names_from = colonne, values_from = txt) %>% dplyr::arrange(cas)
  w <- w[, c("cas", levels(dd$colonne)[levels(dd$colonne) %in% names(w)])]
  names(w)[1] <- "Case"; w$Case <- as.character(w$Case)
  w
}

# Tableau 3 : diagnostic des poids au point de référence (détection, fausse
# alarme, AUC), moyennés sur classes et réplications. AUC la plus faible de
# chaque (cas, condition) en gras.
tab_poids <- function(p, digits = 3, format = "latex",
                      methodes = c("robclv", "robclv_od", "robclv_sd", "robclv_global")) {
  ab <- c(robclv = "od + sd", robclv_od = "od", robclv_sd = "sd", robclv_global = "global")
  pp <- p[p$plan == "ref" & p$methode %in% methodes, ]
  cds <- intersect(LIST_CONDITION, unique(as.character(pp$condition)))
  long <- pp %>% dplyr::group_by(cas, condition, methode) %>%
    dplyr::summarise(Detection = mean(taux_detect, na.rm = TRUE),
                     `False alarm` = mean(taux_fausse_al, na.rm = TRUE),
                     AUC = mean(auc, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_longer(c(Detection, `False alarm`, AUC), names_to = "Measure", values_to = "v") %>%
    dplyr::group_by(cas, condition, Measure) %>%
    dplyr::mutate(best = Measure == "AUC" & round(v, digits) == min(round(v, digits), na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(txt = ifelse(is.nan(v) | is.na(v), "--",
                               gras(sprintf(paste0("%.", digits, "f"), v), best %in% TRUE, format)),
                  colonne = factor(paste(condition, ab[methode]),
                                   levels = as.vector(t(outer(cds, ab[methodes], paste)))),
                  Measure = factor(Measure, c("Detection", "False alarm", "AUC")))
  w <- long %>% dplyr::select(cas, Measure, colonne, txt) %>%
    tidyr::pivot_wider(names_from = colonne, values_from = txt) %>% dplyr::arrange(cas, Measure)
  w <- w[, c("cas", "Measure", levels(long$colonne)[levels(long$colonne) %in% names(w)])]
  names(w)[1] <- "Case"; w$Case <- as.character(w$Case)
  w
}

# Tableau 10 : CLV-cellPCA contre RobCLV, moy (sd), tous les gamma à frac fixe
tab_cellpca_robclv <- function(d, metrique = "ARI", frac = 0.10,
                               conditions = c("cellwise", "casewise vmin"),
                               methodes = c("cellpca_local", "robclv"),
                               digits = 3, format = "latex") {
  dd <- .filtrer_methodes(d[d$plan != "propre" & abs(d$frac - frac) < 1e-9 &
                              d$condition %in% conditions, ], methodes)
  gs <- sort(unique(dd$gamma))
  out <- do.call(rbind, lapply(conditions, function(cn) {
    x <- dd[dd$condition == cn, ]
    x$colonne <- factor(paste0("γ=", x$gamma), levels = paste0("γ=", gs))
    w <- .tableau_large(x, metrique, digits, TRUE, "max", format)
    cbind(Regime = ETIQ_REGIME[cn], w)
  }))
  rownames(out) <- NULL
  out
}

# Mise en forme : cas répété effacé, kable LaTeX (booktabs) ou HTML
kable_papier <- function(tab, caption = NULL, format = "latex") {
  tab <- as.data.frame(tab, check.names = FALSE)
  for (cl in intersect(c("Regime", "Case"), names(tab))) {
    rep_ <- c(FALSE, tab[[cl]][-1] == tab[[cl]][-nrow(tab)])
    if (cl == "Case" && "Regime" %in% names(tab))
      rep_ <- rep_ & c(FALSE, tab$Regime[-1] == tab$Regime[-nrow(tab)])
    tab[[cl]][rep_] <- ""
  }
  if (format == "latex") {
    nm <- names(tab)
    nm <- gsub("%", "\\%", nm, fixed = TRUE)
    nm <- gsub("γ", "$\\gamma$", nm, fixed = TRUE)
    nm <- gsub("τ", "$\\tau$", nm, fixed = TRUE)
    names(tab) <- nm
  }
  knitr::kable(tab, format = format, escape = FALSE, booktabs = TRUE,
               caption = caption, row.names = FALSE)
}

# Figures 7 à 10 : boxplots par méthode, cas en lignes, taux en colonnes
fig_box_cas_taux <- function(d, condition_sel = "casewise vmin", gamma = 4,
                             taux = c(0.05, 0.10, 0.15, 0.20), metrique = "ARI",
                             methodes = NULL) {
  dd <- .filtrer_methodes(d[d$plan != "propre" & d$gamma == gamma &
                              round(d$frac, 6) %in% round(taux, 6) &
                              d$condition == condition_sel, ], methodes)
  # plotmath : la lettre grecque s'affiche quelle que soit la police
  niv <- sprintf("tau == '%g %%'", 100 * taux)
  dd$tau <- factor(sprintf("tau == '%g %%'", 100 * dd$frac), levels = niv)
  ggplot2::ggplot(dd, ggplot2::aes(label, .data[[metrique]], fill = label)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50",
                        linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dotted", colour = "grey50",
                        linewidth = 0.3) +
    ggplot2::geom_boxplot(width = 0.6, outlier.size = 0.2, colour = "grey20",
                          linewidth = 0.25) +
    ggplot2::facet_grid(cas ~ tau, labeller = ggplot2::labeller(tau = ggplot2::label_parsed)) +
    ggplot2::scale_fill_manual(values = couleurs_methodes()) +
    ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1)) +
    ggplot2::labs(x = NULL, y = metrique, fill = NULL,
                  title = sprintf("%s as a function of the contamination rate, %s", metrique,
                                  condition_sel),
                  subtitle = sprintf("gamma = %g; cases in rows, rates in columns; dashed: %s = 0, dotted: %s = 1",
                                     gamma, metrique, metrique)) +
    theme_diag() +
    ggplot2::theme(legend.position = "none",
                   axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                       size = 7),
                   strip.text.y = ggplot2::element_text(angle = 0))
}

# Figure 11 : distribution de l'ARI de CLV-cellPCA et RobCLV sur les 8 cas,
# par régime et gamma, à frac fixe
fig_cellpca_robclv <- function(d, frac = 0.10, conditions = c("casewise vmin", "cellwise"),
                               metrique = "ARI") {
  dd <- d[d$plan != "propre" & abs(d$frac - frac) < 1e-9 & d$condition %in% conditions &
            d$methode %in% c("cellpca_local", "robclv"), ]
  dd$label <- droplevels(dd$label)
  dd$g <- factor(dd$gamma, levels = sort(unique(dd$gamma)))
  dd$condition <- factor(as.character(dd$condition), levels = conditions)
  ggplot2::ggplot(dd, ggplot2::aes(g, .data[[metrique]], fill = label)) +
    ggplot2::geom_boxplot(width = 0.7, position = ggplot2::position_dodge(0.8),
                          outlier.size = 0.4, colour = "grey20", linewidth = 0.3) +
    ggplot2::facet_wrap(~ condition, labeller = lab_cond()) +
    ggplot2::scale_fill_manual(values = couleurs_methodes()) +
    ggplot2::labs(x = expression(gamma), y = metrique, fill = NULL,
                  title = sprintf("%s of CLV-cellPCA and CLV-ROBPCA as a function of gamma", metrique),
                  subtitle = sprintf("All eight cases pooled, contamination rate = %g %%", 100 * frac)) +
    theme_diag()
}
