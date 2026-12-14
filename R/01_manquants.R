###############################################################################
# Projet MSDC - Étape 1 : données manquantes   (cours 5, TP6 « Handling missing data »)
#
# À lancer depuis la racine du projet, après 00_prepa.R.
# Entrées : Data/train.rds, Data/test.rds, Data/sub10k.rds
# Sorties :
#   figures/01_*.png                        graphiques pour le mémoire
#   Data/na_resultats.rds                    tableaux (taux de NA, lien avec y, tests)
#   Data/train_cc.rds, Data/test_cc.rds      stratégie 1 : cas complets
#   Data/train_na.rds, Data/test_na.rds      stratégie 2 : modalité « Manquant »
#   Data/train_imp.rds, Data/test_imp.rds    stratégie 3 : imputation par ACM itérative (missMDA)
#   Data/mice_sub10k.rds                     imputation multiple (mice) sur 3 000 patients
#
# Packages : VIM, FactoMineR, missMDA, mice (DescTools si installé, comme dans le TP6)
# Durée : quelques minutes (imputeMCA sur ~70 000 lignes est l'étape la plus longue).
###############################################################################

rm(list = ls())
library(VIM)
library(FactoMineR)
library(missMDA)
library(mice)

graine <- 2026
set.seed(graine)
chemin_data <- if (file.exists(file.path("Data", "train.rds"))) "Data" else "."
dir.create("figures", showWarnings = FALSE)
fig <- function(nom, w = 1000, h = 700) png(file.path("figures", nom), width = w, height = h, res = 110)

train  <- readRDS(file.path(chemin_data, "train.rds"))
test   <- readRDS(file.path(chemin_data, "test.rds"))
sub10k <- readRDS(file.path(chemin_data, "sub10k.rds"))

# Les codes CIM-9 détaillés (diag_*_code3) servent seulement aux tests multiples :
# on ne les impute pas (des centaines de modalités).
vars_code3 <- grep("_code3$", names(train), value = TRUE)

# -----------------------------------------------------------------------------
# 1. Taux de valeurs manquantes (sur l'apprentissage)
# -----------------------------------------------------------------------------
taux_na <- sort(round(100 * colMeans(is.na(train[, setdiff(names(train), vars_code3)])), 2),
                decreasing = TRUE)
taux_na <- taux_na[taux_na > 0]
var_na  <- names(taux_na)
cat("Variables avec des NA (% sur l'apprentissage) :\n"); print(taux_na)
cat("\nPatients avec au moins un NA :",
    round(100 * mean(rowSums(is.na(train[, var_na])) > 0), 1), "%\n")

# -----------------------------------------------------------------------------
# 2. Visualisation (comme dans le TP6)
# -----------------------------------------------------------------------------
# 2a. Proportions et combinaisons de manquants
# Noms courts pour que toutes les étiquettes s'affichent
noms_courts <- c(medical_specialty = "specialite", payer_code = "payeur",
                 admission_type = "type_adm", admission_source = "source_adm",
                 discharge = "sortie", race = "race", diag_3_grp = "diag3",
                 diag_2_grp = "diag2", diag_1_grp = "diag1")
d_aggr <- train[, var_na]
names(d_aggr) <- ifelse(names(d_aggr) %in% names(noms_courts), noms_courts[names(d_aggr)], names(d_aggr))
fig("01_aggr.png", 1300, 750)
res.aggr <- aggr(d_aggr, numbers = FALSE, sortVars = TRUE, prop = TRUE,
                 cex.axis = 0.8, gap = 2, oma = c(7, 5, 2, 2),
                 ylab = c("Proportion de NA", "Combinaisons de NA"))
dev.off()
print(res.aggr$missings)

# 2b. Matrice des données triée par y (sous-échantillon, pour la lisibilité)
fig("01_matrixplot.png", 1200, 700)
matrixplot(sub10k[order(sub10k$y), c("y", var_na)], cex.axis = 0.6)
dev.off()

# -----------------------------------------------------------------------------
# 3. Structure des manquants : les NA arrivent-ils ensemble ?
# -----------------------------------------------------------------------------
pattern <- is.na(train[, var_na])

# 3a. V de Cramér deux à deux entre indicatrices de NA (TP6 : PairApply + CramerV)
cramer_v <- function(x, y) {
  tab <- table(x, y)
  if (min(dim(tab)) < 2) return(NA)
  chi2 <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  as.numeric(sqrt(chi2 / (sum(tab) * (min(dim(tab)) - 1))))
}
if (requireNamespace("DescTools", quietly = TRUE)) {
  matcram <- DescTools::PairApply(pattern, DescTools::CramerV)
} else {
  matcram <- outer(seq_along(var_na), seq_along(var_na),
                   Vectorize(function(i, j) cramer_v(pattern[, i], pattern[, j])))
  dimnames(matcram) <- list(var_na, var_na)
}
cat("\nV de Cramér entre indicatrices de NA :\n"); print(round(matcram, 2))

# 3b. ACM du pattern de manquants (TP6 : MCA(pattern))
pattern_df <- as.data.frame(lapply(as.data.frame(pattern), function(x)
  factor(ifelse(x, "NA", "obs"))))
pattern_df <- pattern_df[, sapply(pattern_df, nlevels) == 2, drop = FALSE]
# Les NA très rares (diag_*, < 2 %) ont des coordonnées extrêmes qui écrasent le
# graphique : on les met en variables supplémentaires (projetées, sans influencer les axes).
rares <- which(colMeans(pattern_df == "NA") < 0.02)
if (ncol(pattern_df) >= 2) {
  set.seed(graine)
  ech <- sample(nrow(pattern_df), min(10000, nrow(pattern_df)))
  res.mca.pat <- MCA(pattern_df[ech, ], graph = FALSE,
                     quali.sup = if (length(rares) > 0 && length(rares) < ncol(pattern_df) - 1) rares else NULL)
  fig("01_acm_pattern.png", 900, 800)
  print(plot(res.mca.pat, invisible = "ind", title = "ACM du pattern de valeurs manquantes"))
  dev.off()
}

# -----------------------------------------------------------------------------
# 4. Mécanisme : MCAR, MAR ou MNAR ?
# -----------------------------------------------------------------------------
# 4a. Lien entre « la variable est manquante » et la réponse y.
#     Si le taux de réadmission diffère selon que la variable est observée ou non,
#     le manquant n'est pas MCAR (et ignorer les NA peut biaiser les résultats).
lien_y <- do.call(rbind, lapply(var_na, function(v) {
  manq <- is.na(train[[v]])
  data.frame(variable = v,
             pct_NA = round(100 * mean(manq), 1),
             readm_si_NA  = round(100 * mean(train$y[manq]  == "Yes"), 2),
             readm_si_obs = round(100 * mean(train$y[!manq] == "Yes"), 2),
             p_value = signif(chisq.test(table(manq, train$y))$p.value, 3))
}))
cat("\nTaux de réadmission (%) selon que la variable est manquante ou observée :\n")
print(lien_y, row.names = FALSE)

# 4b. Le manquant est-il prévisible à partir des variables observées ? (MAR)
#     Régression logistique de l'indicatrice de NA sur des variables complètes.
vars_completes <- c("age", "gender", "time_in_hospital", "num_lab_procedures",
                    "num_procedures", "num_medications", "number_inpatient",
                    "number_emergency", "number_diagnoses", "A1C_tested",
                    "diabetesMed", "change", "y")
vars_completes <- vars_completes[colSums(is.na(train[, vars_completes])) == 0]
test_mar <- list()
for (v in intersect(c("payer_code", "medical_specialty", "admission_type", "race"), var_na)) {
  d <- train[, vars_completes]
  d$manquant <- as.integer(is.na(train[[v]]))
  m <- glm(manquant ~ ., data = d, family = binomial)
  dev_expl <- 1 - m$deviance / m$null.deviance
  test_mar[[v]] <- list(modele = m, deviance_expliquee = dev_expl,
                        anova = anova(m, test = "Chisq"))
  cat(sprintf("\nNA de %-18s : part de déviance expliquée = %.3f\n", v, dev_expl))
  print(round(anova(m, test = "Chisq")[-1, c("Deviance", "Pr(>Chi)")], 4))
}
# Lecture : des variables très significatives => le manquant dépend des données
# observées => MCAR rejeté, MAR plausible. (MNAR ne peut pas se tester avec les données.)

# -----------------------------------------------------------------------------
# 5. Stratégie 1 : cas complets
# -----------------------------------------------------------------------------
# On ne compte que les variables gardées pour la modélisation (pas les codes détaillés).
cc_train <- complete.cases(train[, var_na]); cc_test <- complete.cases(test[, var_na])
train_cc <- train[cc_train, ]; test_cc <- test[cc_test, ]
cat("\nCas complets : apprentissage", nrow(train_cc), "/", nrow(train),
    sprintf("(%.1f %%)", 100 * mean(cc_train)),
    "| réadmis :", round(100 * mean(train_cc$y == "Yes"), 2), "% contre",
    round(100 * mean(train$y == "Yes"), 2), "% au total\n")
# Stratégie 1bis (proche de l'article) : on retire d'abord les VARIABLES avec
# beaucoup de NA (payer_code, medical_specialty : > 40 %), puis les LIGNES qui
# ont encore un NA dans les variables restantes (peu nombreuses).
var_trop_na <- c("payer_code", "medical_specialty")
var_peu_na  <- setdiff(var_na, var_trop_na)
cc2_train <- complete.cases(train[, var_peu_na]); cc2_test <- complete.cases(test[, var_peu_na])
train_cc2 <- train[cc2_train, setdiff(names(train), var_trop_na)]
test_cc2  <- test[cc2_test,  setdiff(names(test),  var_trop_na)]
cat("Variables retirées puis cas complets : apprentissage", nrow(train_cc2), "/", nrow(train),
    sprintf("(%.1f %%)", 100 * mean(cc2_train)),
    "| réadmis :", round(100 * mean(train_cc2$y == "Yes"), 2), "%\n")

# -----------------------------------------------------------------------------
# 6. Stratégie 2 : modalité « Manquant »
# -----------------------------------------------------------------------------
ajoute_modalite_na <- function(d, vars) {
  for (v in vars) {
    x <- as.character(d[[v]]); x[is.na(x)] <- "Missing"
    d[[v]] <- factor(x)
  }
  d
}
train_na <- ajoute_modalite_na(train, var_na)
test_na  <- ajoute_modalite_na(test,  var_na)
# mêmes niveaux dans l'apprentissage et le test
for (v in var_na) test_na[[v]] <- factor(test_na[[v]], levels = levels(train_na[[v]]))

# -----------------------------------------------------------------------------
# 7. Stratégie 3 : imputation par ACM itérative régularisée (missMDA::imputeMCA)
# -----------------------------------------------------------------------------
# Les variables à imputer sont qualitatives -> imputeMCA (version qualitative de
# imputePCA vue en cours). On impute avec d'autres variables qualitatives
# complètes qui aident à prédire les NA. y est EXCLUE de l'imputation (sinon on
# utiliserait la réponse pour construire les prédicteurs). L'imputation est
# non supervisée : on peut donc l'appliquer à l'apprentissage et au test ensemble.
vars_aide <- c("age", "gender", "A1Cresult", "max_glu_serum", "change",
               "diabetesMed", "insulin", "metformin")
vars_aide <- intersect(vars_aide, names(train))
vars_mca  <- c(var_na, vars_aide)

tout <- rbind(train[, vars_mca], test[, vars_mca])
tout[] <- lapply(tout, function(x) factor(as.character(x)))   # facteurs non ordonnés

# Choix du nombre de dimensions par validation croisée (sur un sous-échantillon : lent)
set.seed(graine)
ech <- sample(nrow(tout), min(3000, nrow(tout)))
ncp_est <- estim_ncpMCA(tout[ech, ], ncp.max = 5, method.cv = "Kfold",
                        nbsim = 20, pNA = 0.05, verbose = FALSE)
ncp <- ncp_est$ncp
cat("\nNombre de dimensions retenu pour imputeMCA :", ncp, "\n")

res.imp <- imputeMCA(tout, ncp = ncp)
imp <- res.imp$completeObs
n_tr <- nrow(train)
train_imp <- train; test_imp <- test
for (v in var_na) {
  train_imp[[v]] <- factor(imp[[v]][1:n_tr])
  test_imp[[v]]  <- factor(imp[[v]][(n_tr + 1):nrow(imp)], levels = levels(train_imp[[v]]))
}

# Contrôle : les proportions imputées ressemblent-elles aux proportions observées ?
compare_imp <- lapply(var_na, function(v) {
  obs <- prop.table(table(train[[v]]))
  imp_v <- prop.table(table(train_imp[[v]][is.na(train[[v]])]))
  round(100 * cbind(observees = obs, imputees = imp_v[names(obs)]), 1)
})
names(compare_imp) <- var_na
cat("\nProportions (%) des modalités : valeurs observées vs valeurs imputées\n")
print(compare_imp)

# -----------------------------------------------------------------------------
# 8. Sauvegarde des 3 stratégies (avant mice, pour ne rien perdre si on l'interrompt)
# -----------------------------------------------------------------------------
saveRDS(train_cc,  file.path(chemin_data, "train_cc.rds"))
saveRDS(test_cc,   file.path(chemin_data, "test_cc.rds"))
saveRDS(train_cc2, file.path(chemin_data, "train_cc2.rds"))
saveRDS(test_cc2,  file.path(chemin_data, "test_cc2.rds"))
saveRDS(train_na,  file.path(chemin_data, "train_na.rds"))
saveRDS(test_na,   file.path(chemin_data, "test_na.rds"))
saveRDS(train_imp, file.path(chemin_data, "train_imp.rds"))
saveRDS(test_imp,  file.path(chemin_data, "test_imp.rds"))
cat("\nJeux des 3 stratégies enregistrés dans", chemin_data, "\n")

# -----------------------------------------------------------------------------
# 9. Imputation multiple avec mice (sous-échantillon de 3 000 patients)
# -----------------------------------------------------------------------------
# Méthode « polyreg » (régression multinomiale) pour les facteurs à plus de
# 2 modalités. y est incluse ici : en imputation multiple, il est recommandé
# d'inclure la réponse du modèle d'analyse (sinon les liens sont atténués).
# mice avec « polyreg » ajuste une régression multinomiale par variable et par
# itération : avec des facteurs à 10-17 modalités c'est très lent. On l'utilise
# donc à titre de comparaison sur 3 000 patients, avec 5 itérations, et on limite
# les prédicteurs (quickpred : seulement les variables assez corrélées).
set.seed(graine)
n_mice <- min(3000, nrow(sub10k))
d_mice <- sub10k[sample(nrow(sub10k), n_mice),
                 c("y", vars_mca, "time_in_hospital", "number_inpatient", "num_medications")]
d_mice[] <- lapply(d_mice, function(x) if (is.ordered(x)) factor(as.character(x)) else x)
# Âge regroupé : les tranches < 40 ans comptent très peu de patients (et parfois
# aucun réadmis), ce qui fait exploser les coefficients de la logistique
# (quasi-séparation : coefficients ~ 12, p ~ 0,97).
age_num <- as.integer(sub("^\\[(\\d+)-.*$", "\\1", as.character(d_mice$age)))
d_mice$age <- cut(age_num, breaks = c(-Inf, 40, 60, 80, Inf), right = FALSE,
                  labels = c("<40", "40-59", "60-79", "80+"))
pred <- quickpred(d_mice, mincor = 0.05, include = c("y", "age"))
meth <- make.method(d_mice)
meth[meth == "polyreg"] <- "polyreg"; meth[meth == "logreg"] <- "logreg"
t0 <- Sys.time()
res.mice <- mice(d_mice, m = 5, maxit = 5, method = meth, predictorMatrix = pred,
                 seed = graine, printFlag = TRUE)
cat("Durée mice :", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
# convergence
# (plot() d'un objet mice fait plusieurs pages : on choisit les variables principales)
fig("01_mice_convergence.png", 1100, 900)
print(plot(res.mice, c("medical_specialty", "payer_code", "admission_type", "race")))
dev.off()

# Analyse sur les 5 jeux imputés + combinaison par les règles de Rubin,
# comparée à l'analyse en cas complets.
# (formule écrite en toutes lettres dans with() : mice l'évalue dans chaque jeu imputé)
fit_mi <- with(res.mice, glm(y ~ age + admission_type + discharge + admission_source +
                               number_inpatient + time_in_hospital, family = binomial))
formule <- y ~ age + admission_type + discharge + admission_source + number_inpatient + time_in_hospital
pool_mi <- summary(pool(fit_mi))
fit_cc  <- glm(formule, data = d_mice, family = binomial)       # glm supprime les NA = cas complets
cat("\nLogistique sur le sous-échantillon : imputation multiple (pool) vs cas complets\n")
comp <- merge(data.frame(terme = pool_mi$term, coef_MI = round(pool_mi$estimate, 3),
                         p_MI = signif(pool_mi$p.value, 2)),
              data.frame(terme = names(coef(fit_cc)), coef_CC = round(coef(fit_cc), 3),
                         p_CC = signif(summary(fit_cc)$coefficients[, 4], 2)),
              by = "terme", all = TRUE)
print(comp, row.names = FALSE)
cat("n utilisé en cas complets :", nobs(fit_cc), "sur", nrow(d_mice), "\n")

# -----------------------------------------------------------------------------
# 10. Sauvegarde des résultats
# -----------------------------------------------------------------------------
saveRDS(res.mice,  file.path(chemin_data, "mice_sub10k.rds"))
saveRDS(list(taux_na = taux_na, var_na = var_na, cramer = matcram, lien_y = lien_y,
             mar_deviance = sapply(test_mar, `[[`, "deviance_expliquee"),
             ncp_mca = ncp, compare_imp = compare_imp, mice_vs_cc = comp,
             n_cc = c(train = nrow(train_cc), test = nrow(test_cc))),
        file.path(chemin_data, "na_resultats.rds"))
cat("\nÉtape 1 terminée. Figures dans figures/, jeux dans", chemin_data, "\n")
