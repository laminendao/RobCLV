# ==============================================================================
# setup.R — Charge le code RobCLV sans installer le package
# ==============================================================================
# À lancer depuis la racine du dépôt : source("setup.R")
# Une fois le package installé, cette ligne se remplace par library(RobCLV).
# ==============================================================================

local({
  pkgs <- c("rrcov", "robustbase", "ClustVarLV", "mclust", "aricode", "cellWise")
  manq <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(manq))
    stop("Packages manquants : ", paste(manq, collapse = ", "),
         "\n  install.packages(c(\"", paste(manq, collapse = "\", \""), "\"))")
  if (!file.exists("R/robclv_methods.R"))
    stop("Lancer setup.R depuis la racine du dépôt RobCLV/ (getwd() = ", getwd(), ")")
})

# cellPCA() appelle checkDataSet(), DDC(), ... sans préfixe : cellWise doit être attaché
suppressPackageStartupMessages(library(cellWise))

for (f in list.files("R", pattern = "\\.R$", full.names = TRUE))
  source(f)
rm(f)
