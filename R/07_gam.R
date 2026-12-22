###############################################################################
# Projet MSDC - Étape 7 : modèle additif généralisé (cours 6, TP5)
#
# À lancer depuis la racine du projet, après 00 et 01.
# Entrées : Data/train_na.rds, Data/test_na.rds
# Sorties : figures/07_*.png, Data/gam_resultats.rds
#
# Question : l'effet des variables numériques sur le risque de réadmission
# est-il linéaire (sur l'échelle logit), comme le suppose la logistique ?
# Si non, un GAM (effets lisses s()) prédit-il mieux ?
# Packages : mgcv (fourni avec R), pROC ; mgcViz facultatif (check1D du TP5)
###############################################################################

rm(list = ls())
library(mgcv)
library(pROC)
graine <- 2026
set.seed(graine)
chemin_data <- if (file.exists(file.path("Data", "train_na.rds"))) "Data" else "."
dir.create("figures", showWarnings = FALSE)
fig <- function(nom, w = 1000, h = 800) png(file.path("figures", nom), width = w, height = h, res = 110)

train <- readRDS(file.path(chemin_data, "train_na.rds"))
test  <- readRDS(file.path(chemin_data, "test_na.rds"))

# Âge regroupé en 4 classes (quasi-séparation sinon, cf. étape 1)
regroupe_age <- function(a) {
  borne <- as.numeric(sub("^\\[(\\d+)-.*$", "\\1", as.character(a)))
  cut(borne, c(-Inf, 40, 60, 80, Inf), right = FALSE, labels = c("<40", "40-59", "60-79", "80+"))
}
train$age <- regroupe_age(train$age); test$age <- regroupe_age(test$age)
# y en 0/1 pour mgcv
train$y01 <- as.integer(train$y == "Yes"); test$y01 <- as.integer(test$y == "Yes")

# -----------------------------------------------------------------------------
# 1. Variables
# -----------------------------------------------------------------------------
num_vars <- c("time_in_hospital", "num_lab_procedures", "num_procedures", "num_medications",
              "number_outpatient", "number_emergency", "number_inpatient", "number_diagnoses",
              "n_med_change")
# qualitatives : toutes sauf identifiants, réponse, codes détaillés et A1C_tested
# (redondante avec A1Cresult)
exclues <- c("encounter_id", "patient_nbr", "y", "y01", "readmitted3", "A1C_tested",
             grep("_code3$", names(train), value = TRUE), num_vars)
quali_vars <- setdiff(names(train), exclues)
# Modalités rares (< 100 patients dans l'apprentissage) regroupées en "Rare" :
# sinon leurs coefficients explosent (quasi-séparation, écart type énorme),
# ce qui rend aussi les bandes de confiance des graphiques illisibles.
# Les niveaux sont appris sur l'apprentissage et appliqués au test.
seuil_rare <- 100
for (v in quali_vars) {
  x_tr <- as.character(train[[v]]); x_te <- as.character(test[[v]])
  eff <- table(x_tr)
  rares <- names(eff)[eff < seuil_rare]
  if (length(rares) > 0) {
    cat(sprintf("%-18s : regroupées en 'Rare' -> %s\n", v, paste(rares, collapse = ", ")))
    x_tr[x_tr %in% rares] <- "Rare"
    x_te[x_te %in% rares | !(x_te %in% names(eff))] <- "Rare"
  }
  train[[v]] <- factor(x_tr)
  test[[v]]  <- factor(x_te, levels = levels(train[[v]]))
}
cat("Qualitatives :", length(quali_vars), "| numériques :", length(num_vars), "\n")
cat("Valeurs distinctes des numériques (pour choisir k) :\n")
print(sapply(train[num_vars], function(x) length(unique(x))))

partie_quali <- paste(quali_vars, collapse = " + ")

# -----------------------------------------------------------------------------
# 2. Modèle 0 : logistique (tout linéaire) -- point de départ du TP5
# -----------------------------------------------------------------------------
# bam() = gam() pour grands jeux de données (comme bamV pour gefcom_big au TP5)
f0 <- as.formula(paste("y01 ~", partie_quali, "+", paste(num_vars, collapse = " + ")))
t0 <- Sys.time()
fit0 <- bam(f0, family = binomial, data = train, method = "fREML")
cat("\nModèle 0 (logistique) ajusté en", round(difftime(Sys.time(), t0, units = "secs")), "s\n")

# -----------------------------------------------------------------------------
# 3. Modèle 1 : effets lisses sur les numériques
# -----------------------------------------------------------------------------
# k (nombre de nœuds) < nombre de valeurs distinctes ; bases "cr" comme au TP5.
# select = TRUE : pénalité supplémentaire qui peut annuler un effet inutile.
# n_med_change (0 à 4) reste linéaire : trop peu de valeurs.
f1 <- as.formula(paste("y01 ~", partie_quali,
  "+ s(time_in_hospital, bs = 'cr', k = 8)",
  "+ s(num_lab_procedures, bs = 'cr', k = 10)",
  "+ s(num_procedures, bs = 'cr', k = 4)",
  "+ s(num_medications, bs = 'cr', k = 10)",
  "+ s(number_outpatient, bs = 'cr', k = 4)",
  "+ s(number_emergency, bs = 'cr', k = 4)",
  "+ s(number_inpatient, bs = 'cr', k = 5)",
  "+ s(number_diagnoses, bs = 'cr', k = 6)",
  "+ n_med_change"))
t0 <- Sys.time()
fit1 <- bam(f1, family = binomial, data = train, method = "fREML", discrete = TRUE, select = TRUE)
cat("Modèle 1 (GAM) ajusté en", round(difftime(Sys.time(), t0, units = "secs")), "s\n")

cat("\n=== Effets lisses du GAM (edf proche de 1 => effet quasi linéaire ; proche de 0 => effet supprimé) ===\n")
print(round(summary(fit1)$s.table, 3))

# Vérification de k (k-index < 1 avec p-valeur faible => k peut-être trop petit)
cat("\n=== Vérification du nombre de nœuds (k.check) ===\n")
print(round(k.check(fit1), 3))

# Graphiques des effets lisses (échelle logit, bandes de confiance à 95 %)
# On ne trace que les effets non supprimés par select = TRUE (edf > 0,5)
edf <- summary(fit1)$s.table[, "edf"]
a_tracer <- which(edf > 0.5)
fig("07_gam_effets.png", 1300, 900)
par(mfrow = c(2, ceiling(length(a_tracer) / 2)))
for (i in a_tracer) {
  plot(fit1, select = i, shade = TRUE, shade.col = "lightblue", seWithMean = FALSE,
       rug = TRUE, ylab = "effet sur le logit", main = names(edf)[i])
  abline(h = 0, lty = 2, col = "grey50")
}
dev.off()

# -----------------------------------------------------------------------------
# 4. Modèle 2 : interaction durée x nombre de médicaments (ti, TP5)
# -----------------------------------------------------------------------------
f2 <- update(f1, . ~ . + ti(num_medications, time_in_hospital, bs = "cr", k = c(5, 5)))
fit2 <- bam(f2, family = binomial, data = train, method = "fREML", discrete = TRUE, select = TRUE)
cat("\n=== Interaction ti(num_medications, time_in_hospital) ===\n")
print(round(summary(fit2)$s.table["ti(num_medications,time_in_hospital)", , drop = FALSE], 3))
fig("07_gam_interaction.png", 900, 800)
vis.gam(fit2, view = c("num_medications", "time_in_hospital"), plot.type = "contour",
        type = "link", main = "Logit du risque selon médicaments et durée (modèle 2)")
dev.off()

# -----------------------------------------------------------------------------
# 5. Lien logit ou cloglog (événement rare) ?
# -----------------------------------------------------------------------------
fit1_cll <- bam(f1, family = binomial(link = "cloglog"), data = train,
                method = "fREML", discrete = TRUE, select = TRUE)

# -----------------------------------------------------------------------------
# 6. Comparaison des modèles sur l'apprentissage (AIC, test de déviance)
# -----------------------------------------------------------------------------
comp_aic <- AIC(fit0, fit1, fit2, fit1_cll)
comp_aic$modele <- c("0 logistique", "1 GAM", "2 GAM + interaction", "1 GAM lien cloglog")
cat("\n=== AIC (plus petit = meilleur) ; df = degrés de liberté effectifs ===\n")
print(comp_aic[order(comp_aic$AIC), ])
# (anova(fit0, fit1) n'est pas fiable ici : avec select = TRUE, le GAM peut avoir
#  moins de degrés de liberté effectifs que la logistique -> on compare l'AIC
#  et la part de déviance expliquée)
cat("\n=== Part de déviance expliquée ===\n")
print(round(sapply(list(logistique = fit0, GAM = fit1, GAM_interaction = fit2,
                        GAM_cloglog = fit1_cll), function(m) summary(m)$dev.expl), 4))

# -----------------------------------------------------------------------------
# 7. (Facultatif) Résidus par classes comme au TP5 : mgcViz::check1D
# -----------------------------------------------------------------------------
if (requireNamespace("mgcViz", quietly = TRUE)) {
  v0 <- mgcViz::getViz(fit0, nsim = 30)   # simulations nécessaires pour l_gridCheck1D
  fig("07_check1D_inpatient.png", 900, 650)
  print(mgcViz::check1D(v0, "number_inpatient") + mgcViz::l_gridCheck1D(mean))
  dev.off()
}

# -----------------------------------------------------------------------------
# 8. Prédiction sur le jeu de test : AUC
# -----------------------------------------------------------------------------
auc_test <- function(fit, nom) {
  p <- predict(fit, newdata = test, type = "response")
  r <- roc(test$y01, p, levels = c(0, 1), direction = "<", quiet = TRUE)
  ci <- as.numeric(ci.auc(r))
  data.frame(modele = nom, AUC = round(ci[2], 3), IC_bas = round(ci[1], 3), IC_haut = round(ci[3], 3))
}
res_auc <- rbind(auc_test(fit0, "0 logistique"), auc_test(fit1, "1 GAM"),
                 auc_test(fit2, "2 GAM + interaction"), auc_test(fit1_cll, "1 GAM cloglog"))
cat("\n=== AUC sur le jeu de test ===\n"); print(res_auc, row.names = FALSE)

p0 <- predict(fit0, newdata = test, type = "response")
p1 <- predict(fit1, newdata = test, type = "response")
r0 <- roc(test$y01, p0, levels = c(0, 1), direction = "<", quiet = TRUE)
r1 <- roc(test$y01, p1, levels = c(0, 1), direction = "<", quiet = TRUE)
cat("\nTest de DeLong (AUC GAM vs logistique) : p =", signif(roc.test(r1, r0)$p.value, 3), "\n")
fig("07_gam_roc.png", 750, 750)
plot(r0, col = "grey40", main = "Courbes ROC sur le test")
plot(r1, col = "red", add = TRUE)
legend("bottomright", c(sprintf("Logistique (AUC = %.3f)", auc(r0)),
                        sprintf("GAM (AUC = %.3f)", auc(r1))),
       col = c("grey40", "red"), lwd = 2, bty = "n")
dev.off()

# -----------------------------------------------------------------------------
# Sauvegarde (pour l'étape 8)
# -----------------------------------------------------------------------------
saveRDS(list(fit0 = fit0, fit1 = fit1, fit2 = fit2, fit1_cll = fit1_cll,
             aic = comp_aic, auc = res_auc, score_test_gam = p1, score_test_logit = p0),
        file.path(chemin_data, "gam_resultats.rds"))
cat("\nÉtape 7 terminée. Figures dans figures/07_*.png\n")
