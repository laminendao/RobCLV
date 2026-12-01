# ==============================================================================
# verifier_garde_fou.R — Le garde-fou de init_robust_partition() s'est-il
# déclenché dans la campagne du papier ?
# ==============================================================================
# Le garde-fou d'origine (seuil "p") repasse à une initialisation NON robuste
# quand moins de max(10, p %/% 2) observations sont jugées saines par ROBPCA.
# Ce script rejoue, pour chaque tâche du plan de la campagne, exactement les
# données vues par les méthodes (même graine, même contamination), applique la
# ROBPCA de l'initialisation et compte les observations saines, pour les trois
# variantes de distance (both / od / sd).
#
# Méthodes concernées par l'init robuste : robclv (both), robclv_od (od),
# robclv_sd (sd), robclv_global (both), clv_huber (both), cellpca_local (both).
# Non concernées : clv, clv_rangs, cellpca_global (moteur v7.0, même règle,
# lancé ici avec "both" aussi).
#
# Usage (depuis la racine du dépôt) :
#   Rscript simulations/verifier_garde_fou.R            # 100 réplications
#   Rscript simulations/verifier_garde_fou.R 10         # test rapide
# Sorties : simulations/resultats/v2/verif_garde_fou.rds et .csv (détail)
#           simulations/resultats/v2/verif_garde_fou_resume.csv
# ==============================================================================

source("setup.R")

args  <- commandArgs(TRUE)
N_REP <- if (length(args)) as.integer(args[1]) else 100L

# --- Même plan que campagne_unifiee.Rmd ---------------------------------------
P <- params_defaut(); P$alpha <- 0.80
plan <- construire_plan(cas = 1:8, n_rep = N_REP,
                        taux = c(0.05, 0.10, 0.15, 0.20), gammas_croises = c(2, 4, 6),
                        gammas_ext = c(8, 10, 12), frac_ext = 0.10,
                        gamma_ref = 6, frac_ref = 0.10, croise = FALSE, gamma_taux = 6,
                        n_rep_ref = min(10L, N_REP))
jeux <- charger_jeux(sprintf("data/cas%02d.RData", 1:8))
cat(sprintf("%d tâches (%d réplications)\n", nrow(plan), N_REP))

# --- Une tâche : données identiques à executer_tache(), puis ROBPCA de l'init --
verifier_tache <- function(j) {
  t  <- plan[j, ]
  i  <- t$cas; K <- K_CAS[i]
  X0 <- jeu_propre(jeux, i, t$rep)
  set.seed(graine_donnees(i, t$rep, t$condition))
  X  <- contaminer(X0, t$condition, t$frac, t$gamma)$X
  Xs <- scale(X)                      # = prétraitement de CLV_kmeans (sX = TRUE) et de robclv_global
  n  <- nrow(Xs); p <- ncol(Xs)
  k_pca <- max(2L, min(K + 1L, 10L, p - 1L, n - 1L))
  pc <- tryCatch(rrcov::PcaHubert(Xs, k = k_pca, scale = FALSE, alpha = P$alpha),
                 error = function(e) NULL)
  if (is.null(pc)) return(data.frame(t[, c("id", "cas", "rep", "condition", "gamma", "frac", "plan")],
                                     n = n, p = p, ok_both = NA, ok_od = NA, ok_sd = NA))
  ok_od <- pc@od <= pc@cutoff.od
  ok_sd <- pc@sd <= pc@cutoff.sd
  data.frame(t[, c("id", "cas", "rep", "condition", "gamma", "frac", "plan")],
             n = n, p = p,
             ok_both = sum(ok_od & ok_sd), ok_od = sum(ok_od), ok_sd = sum(ok_sd))
}

n_coeurs <- max(1L, parallel::detectCores() - 1L)
t0  <- Sys.time()
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(plan)), verifier_tache,
                                         mc.cores = n_coeurs))
cat(sprintf("Terminé en %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# --- Seuils et déclenchements --------------------------------------------------
res$seuil_p <- pmax(10L, res$p %/% 2L)    # règle d'origine
res$seuil_n <- pmax(10L, res$n %/% 2L)    # règle corrigée (seuil_init = "n")
for (d in c("both", "od", "sd")) {
  ok <- res[[paste0("ok_", d)]]
  res[[paste0("decl_p_", d)]] <- ok < res$seuil_p
  res[[paste0("decl_n_", d)]] <- ok < res$seuil_n
}

# --- Résumé par cas x condition x (gamma, frac) ---------------------------------
cle <- c("cas", "condition", "plan", "gamma", "frac")
resume <- aggregate(cbind(n_taches = 1, ok_both_moy = ok_both,
                          decl_p_both = decl_p_both, decl_p_od = decl_p_od,
                          decl_p_sd = decl_p_sd, decl_n_both = decl_n_both) ~
                      cas + condition + plan + gamma + frac,
                    data = transform(res, n_taches = 1), FUN = sum)
resume$ok_both_moy <- resume$ok_both_moy / resume$n_taches
resume <- resume[order(resume$cas, resume$condition, resume$gamma, resume$frac), ]

dossier <- "simulations/resultats/v2"
dir.create(dossier, recursive = TRUE, showWarnings = FALSE)
saveRDS(res, file.path(dossier, "verif_garde_fou.rds"))
write.csv(res, file.path(dossier, "verif_garde_fou.csv"), row.names = FALSE)
write.csv(resume, file.path(dossier, "verif_garde_fou_resume.csv"), row.names = FALSE)

# --- Bilan à l'écran -------------------------------------------------------------
cat("\n=== Dimensions des cas ===\n")
print(unique(res[, c("cas", "n", "p", "seuil_p", "seuil_n")]), row.names = FALSE)

cat("\n=== Déclenchements du garde-fou d'ORIGINE (seuil p), toutes tâches ===\n")
tot <- sapply(c("both", "od", "sd"), function(d) sum(res[[paste0("decl_p_", d)]], na.rm = TRUE))
print(c(taches = nrow(res), tot))

decl <- subset(resume, decl_p_both > 0 | decl_p_od > 0 | decl_p_sd > 0)
if (nrow(decl)) {
  cat("\n=== Conditions où il s'est déclenché (nombre de réplications) ===\n")
  print(decl[, c("cas", "condition", "gamma", "frac", "n_taches", "ok_both_moy",
                 "decl_p_both", "decl_p_od", "decl_p_sd")], row.names = FALSE)
} else {
  cat("\nAucun déclenchement : l'initialisation robuste a toujours été active.\n")
}
cat(sprintf("\nAvec le seuil corrigé (n) : %d déclenchements (both).\n",
            sum(res$decl_n_both, na.rm = TRUE)))
