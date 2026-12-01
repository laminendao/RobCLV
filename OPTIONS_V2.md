# Options v2 de RobCLV (corrections issues d'octane)

*Mise en place le 30 novembre 2026, sur la branche `corrections-octane`.*

Toutes les corrections sont des **options désactivées par défaut**. Avec les réglages par défaut, le code donne **exactement** les mêmes résultats qu'avant : partitions et critères identiques au bit près, vérifiés sur octane et sur les cas 1 et 7, propres et contaminés. `METHODES_INFO`, `resultats_papier.rds` et les identifiants existants (`robclv`, `robclv_global`, ...) ne changent pas.

---

## 1. Pourquoi ces options

Sur le jeu octane (n = 39, p = 226, 6 échantillons à alcool), RobCLV ne résistait pas aux outliers (ARI propre vs contaminé ≈ 0,13 à K = 3). Trois causes ont été identifiées :

1. **Garde-fou de l'initialisation.** `init_robust_partition()` repassait à une initialisation non robuste si moins de `max(10, p %/% 2)` observations étaient saines. Dès que p > 2n, cette condition est toujours vraie : l'initialisation robuste était désactivée, et sans avertissement. Or une corrélation deux à deux dépend de n, pas de p.
2. **Fonction de poids non bornée.** Avec w = min(1, 1/ratio), la contribution d'un outlier aux corrélations est w · z² ∝ ratio : elle croît avec l'outlyingness. Des outliers extrêmes gardent donc beaucoup d'influence malgré un poids faible.
3. **Détection locale trop faible.** Avec k = 1 dans la ROBPCA de chaque groupe, une seule composante absorbe la direction de l'outlier dans un bloc de variables très corrélées. Les 6 échantillons à alcool recevaient alors des poids de 0,3 à 1 en local, contre 0,07 à 0,14 en global.

Les causes 1 et 2 doivent être corrigées **ensemble** : chacune seule ne suffit pas.

---

## 2. Les options

### 2.1 `CLV_kmeans()` (R/CLV_kmeans.R)

| Argument | Défaut (origine) | Valeur v2 | Effet |
|---|---|---|---|
| `seuil_init` | `"p"` | `"n"` | Seuil du garde-fou de l'init robuste : `max(10, p %/% 2)` ou `max(10, n %/% 2)` |
| `puiss_poids` | `1` | `2` | w = min(1, 1/ratio)^puiss_poids. Avec 2, la contribution d'un outlier aux corrélations est bornée |
| `k_local` | `1` | `3` | Nombre de composantes de la ROBPCA locale (par groupe). Borné à min(k_local, p_k − 1, n − 1) |
| `poids_local` | `"local"` | `"hybride"` | `"hybride"` : poids de chaque observation = min(poids local, poids global). N'agit que pour `robust_type = "robpca"` |

Les réglages sont recopiés dans `res$param` (`seuil_init`, `puiss_poids`, `k_local`, `poids_local`) pour la traçabilité.

### 2.2 Fonctions de `R/robclv_methods.R`

| Fonction | Nouvel argument | Défaut | Effet |
|---|---|---|---|
| `poids_robpca_global()` | `puiss` | `1` | Puissance des poids globaux |
| `robclv_global()` | `seuil_init`, `puiss` | `"p"`, `1` | Les deux corrections pour RobCLV-global |

### 2.3 Fonctions internes (R/CLV_kmeans.R)

| Fonction | Nouvel argument | Défaut |
|---|---|---|
| `init_robust_partition()` | `seuil = c("p", "n")` | `"p"` |
| `poids_globaux_robpca()` | *(nouvelle fonction)* | – |

`poids_globaux_robpca()` calcule les poids ROBPCA globaux utilisés par l'option hybride. C'est la même formule que `poids_robpca_global()` (k = min(K + 1, 10)).

### 2.4 Moteur v7.0 (simulations/moteurs/CLV_kmeans_cellpca_global.R)

Seul le garde-fou est corrigé : `CLV_kmeans(..., seuil_init = c("p", "n"))`, avec `"p"` par défaut. Les options de poids ne concernent pas cellPCA.

### 2.5 Mécanisme interne

`CLV_kmeans()` transmet `puiss_poids`, `k_local` et les poids globaux à `consol_calcul_base()` par des `options()` locales (`robclv.puiss_poids`, `robclv.k_local`, `robclv.w_global`). Elles sont restaurées à la sortie de `CLV_kmeans()` (`on.exit`) et n'ont aucun effet ailleurs. Ne pas les poser à la main : passer par les arguments.

### 2.6 Nouvel avertissement

Quand le garde-fou se déclenche, un message l'indique désormais, quelle que soit l'option :

```
[CLV_kmeans] init_robust : 31 observations saines sur 39 (< 113, seuil 'p') : initialisation NON robuste.
```

C'est le seul changement visible avec les réglages par défaut, et il ne modifie aucun résultat.

---

## 3. Nouvelles méthodes

Elles sont accessibles par `run_methode()`, comme les autres :

| Identifiant | Libellé | Contenu |
|---|---|---|
| `robclv_global_v2` | RobCLV-global v2 | `seuil_init = "n"`, `puiss = 2` |
| `robclv_v2` | RobCLV v2 | `seuil_init = "n"`, `puiss_poids = 2`, `k_local = 3`, `poids_local = "hybride"` |

Leurs réglages sont lus dans `P` (`params_defaut()`), donc modifiables sans toucher au code :

```r
P <- params_defaut()
P$seuil_init_v2  # "n"
P$puiss_v2       # 2
P$k_local_v2     # 3        (robclv_v2 seulement)
P$poids_local_v2 # "hybride" (robclv_v2 seulement)
```

Si `P` est construit à la main et ne contient pas ces champs, les valeurs de `params_defaut()` sont prises.

**Elles ne sont pas dans `METHODES_INFO`**, pour que la campagne existante reste identique. Elles sont dans `METHODES_INFO_V2` (= `METHODES_INFO` + 2 lignes).

---

## 4. Utilisation

### 4.1 Appel direct

```r
source("setup.R")

# comportement d'origine (inchangé)
fit0 <- CLV_kmeans(X = X, K = 3, nstart = 1, robust = TRUE, alpha = 0.80,
                   init_robust = TRUE, method = 1, strategy = "none",
                   robust_type = "robpca")

# RobCLV v2 local
fit2 <- CLV_kmeans(X = X, K = 3, nstart = 1, robust = TRUE, alpha = 0.80,
                   init_robust = TRUE, method = 1, strategy = "none",
                   robust_type = "robpca",
                   seuil_init = "n", puiss_poids = 2,
                   k_local = 3, poids_local = "hybride")
fit2$clusters[2, ]   # partition
fit2$param           # réglages utilisés

# RobCLV-global v2
r <- robclv_global(X, K = 3, seuil_init = "n", puiss = 2)
r$part
```

### 4.2 Par identifiant (comme dans les simulations)

```r
P <- params_defaut()
run_methode("robclv_global_v2", X, 3, P)$part
run_methode("robclv_v2",        X, 3, P)$part
```

### 4.3 Campagne de simulation v2

Tout est dans `simulations/campagne_v2.Rmd`. Elle reprend le même plan, les mêmes données et les mêmes graines que `campagne_unifiee.Rmd` :

- par défaut, elle n'exécute que `robclv_v2` et `robclv_global_v2`, puis fusionne leurs résultats avec ceux de `resultats_papier.rds`. C'est valable parce que les méthodes v1 donnent des résultats identiques sur cette branche ;
- avec `RELANCER_V1 <- TRUE`, elle relance tout, avec un contrôle de non-régression contre les résultats du papier ;
- elle écrit tout dans `simulations/resultats/v2/` : `resultats_v2.rds`, `resultats_v1_v2_fusion.rds`, `deltas_v2_v1.rds`, `images/` et `tables/` ;
- elle compare v2 et v1 de façon appariée : données propres (coût de la robustesse), point de référence, courbes selon γ et le taux, diagnostic des poids (détection et fausses alarmes), et elle refait les tableaux du papier avec les méthodes v2.

Le diagnostic des poids couvre aussi les méthodes v2 (`executer_tache()`), grâce aux arguments `puiss`, `k_local` et `hybride` de `poids_locaux_vraie_partition()`. Leurs valeurs par défaut reproduisent le comportement d'origine.

Pour une ablation sur une seule correction, il suffit de modifier `P`. Par exemple, pour l'init corrigée seule avec les poids d'origine :

```r
P$puiss_v2 <- 1
```

---

## 5. Résultats de vérification (30/11/2026)

### Non-régression (réglages par défaut)
Les méthodes `robclv`, `robclv_od`, `robclv_sd` et `robclv_global` ont été lancées sur octane (33 et 39 obs.) et sur les cas 1 et 7 (réplication 1, propre et casewise vmin 10 %, γ = 6) : **24/24 partitions et critères identiques** avant et après modification. `clv`, `clv_rangs`, `clv_huber` et cellPCA ne passent pas par le code modifié.

### Octane, ARI propre (33) vs contaminé (39)

| Méthode | K = 2 | K = 3 | K = 4 | K = 5 |
|---|---|---|---|---|
| robclv | −0,01 | 0,13 | 0,25 | 0,25 |
| robclv_global | 0,02 | 0,19 | 0,30 | 0,41 |
| **robclv_v2** | 0,63 | 0,69 | **0,75** | **0,85** |
| **robclv_global_v2** | **0,87** | **0,90** | 0,44 | 0,47 |

Oracle (CLV sur les observations retenues) à K = 3 : 0,88. Le creux à K = 4–5 correspond à une coupure fragile du dendrogramme (deux fusions à 4,0 et 3,9).

### Cas simulés (1 réplication, ARI vs vraie partition)

| | robclv | robclv_global | robclv_v2 | robclv_global_v2 |
|---|---|---|---|---|
| Cas 1 propre | 1,00 | 1,00 | 1,00 | 1,00 |
| Cas 1 vmin | 1,00 | 0,41 | 1,00 | 1,00 |
| Cas 7 propre | 1,00 | 1,00 | 1,00 | 1,00 |
| Cas 7 vmin | 0,95 | 0,32 | 1,00 | 1,00 |

**Le garde-fou ne s'est pas déclenché dans les cas 1 et 7** (n = 100 et 120, p ≈ 100) : sur ces cas, les résultats publiés ne sont pas affectés par le bug. Il reste à le vérifier sur les cas 2 à 6 et 8.

---

## 6. Points ouverts

- **k_local = 3** n'a été validé que sur octane. La campagne dira s'il faut le garder, ou passer à une règle comme min(K + 1, p_k − 1).
- **Coût sur données propres** : sur octane, les poids au carré rendent RobCLV-global un peu moins stable au sous-échantillonnage (7 répétitions sur 30 vers 0,45–0,5, contre 2 en version d'origine). À quantifier dans la campagne, ainsi que les fausses alarmes.
- **Contamination cellwise** : l'effet des options n'a pas encore été testé.
- **Standardisation classique** `scale(X)` avant ROBPCA : non modifiée. Elle n'a pas posé de problème sur octane une fois les corrections faites.
- Les résultats sur les cas simulés ne reposent que sur **1 réplication** : ce sont des indications, pas des conclusions.

---

## 7. Fichiers modifiés

| Fichier | Modifications |
|---|---|
| `R/CLV_kmeans.R` | `init_robust_partition(seuil)`, `poids_globaux_robpca()` (nouvelle), `consol_calcul_base()` (k local, puissance, hybride), `CLV_kmeans()` (4 arguments, `res$param`) |
| `R/robclv_methods.R` | `METHODES_INFO_V2`, champs v2 de `params_defaut()`, `poids_robpca_global(puiss)`, `robclv_global(seuil_init, puiss)`, `run_methode()` : `robclv_v2`, `robclv_global_v2` |
| `simulations/moteurs/CLV_kmeans_cellpca_global.R` | `init_robust_partition(seuil)`, `CLV_kmeans(seuil_init)` |
| `simulations/simulation_functions.R` | diagnostic des poids et tâches casewise vmax pour les méthodes v2 |
| `simulations/campagne_v2.Rmd` | *(nouveau)* campagne v2 et comparaison avec la v1 |
| `simulations/verifier_garde_fou.R` | *(nouveau)* vérification du garde-fou sur le plan complet |
| `application/octane_v2.Rmd` | *(nouveau)* analyse octane avec les méthodes v2 |

Vérification du garde-fou (01/12/2026) : sur les 15 280 tâches de la campagne du papier, il ne s'est **jamais** déclenché (au moins 67 observations saines pour un seuil de 50 à 52). Les résultats publiés ne sont pas affectés.

Toutes les modifications sont repérées dans le code par le commentaire `[v2 octane]`.
