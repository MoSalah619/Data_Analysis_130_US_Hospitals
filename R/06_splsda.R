###############################################################################
# Projet MSDC - Étape 6 : sPLS-DA (cours 4, TP4 : mixOmics::splsda + perf)
#
# À lancer depuis la racine du projet, après 00 et 01.
# Entrées : Data/train_na.rds, Data/test_na.rds, Data/sub10k.rds
# Sorties : figures/06_*.png, Data/splsda_resultats.rds
#
# Idée : contrairement à l'ACP/FAMD (étape 2), les axes sont construits pour
# SÉPARER les réadmis des autres (méthode supervisée), et chaque axe ne garde
# que quelques variables (keepX) -> sélection de variables.
# Packages : mixOmics (Bioconductor), pROC
#   install.packages("BiocManager"); BiocManager::install("mixOmics")
###############################################################################

rm(list = ls())
library(mixOmics)
library(pROC)
graine <- 2026
set.seed(graine)
chemin_data <- if (file.exists(file.path("Data", "train_na.rds"))) "Data" else "."
dir.create("figures", showWarnings = FALSE)
fig <- function(nom, w = 1000, h = 800) png(file.path("figures", nom), width = w, height = h, res = 110)

train <- readRDS(file.path(chemin_data, "train_na.rds"))
test  <- readRDS(file.path(chemin_data, "test_na.rds"))
sub10k <- readRDS(file.path(chemin_data, "sub10k.rds"))

# -----------------------------------------------------------------------------
# 1. Matrice X (indicatrices) et réponse Y
# -----------------------------------------------------------------------------
# Âge regroupé en 4 classes (comme pour les modèles logistiques)
regroupe_age <- function(a) {
  borne <- as.numeric(sub("^\\[(\\d+)-.*$", "\\1", as.character(a)))
  cut(borne, c(-Inf, 40, 60, 80, Inf), right = FALSE, labels = c("<40", "40-59", "60-79", "80+"))
}
train$age <- regroupe_age(train$age); test$age <- regroupe_age(test$age)

# Variables explicatives : tout sauf identifiants, réponse, codes détaillés,
# et A1C_tested (redondante avec A1Cresult)
exclues <- c("encounter_id", "patient_nbr", "y", "readmitted3", "A1C_tested",
             grep("_code3$", names(train), value = TRUE))
vars_x <- setdiff(names(train), exclues)
cat("Variables explicatives :", length(vars_x), "\n")

# model.matrix : chaque modalité devient une colonne 0/1 (une modalité de
# référence par variable en moins), les numériques restent telles quelles
formule_x <- as.formula(paste("~", paste(vars_x, collapse = " + ")))
X_train <- model.matrix(formule_x, data = train)[, -1]
X_test  <- model.matrix(formule_x, data = test)[, -1]
Y_train <- train$y; Y_test <- test$y

# sous-échantillon pour le réglage (perf / tune sont lents sur 49 000 lignes)
ech <- which(train$encounter_id %in% sub10k$encounter_id)

# Colonnes (quasi) constantes retirées : une modalité très rare donne une
# colonne nulle dans certains plis de validation croisée (écart type nul),
# ce qui fait planter perf()/tune.splsda(). On garde les colonnes non nulles
# chez au moins 20 patients du sous-échantillon (et pas toutes égales).
# Mêmes colonnes dans le test.
nz <- colSums(X_train[ech, ] != 0)
binaire <- apply(X_train, 2, function(x) all(x %in% c(0, 1)))
garde <- apply(X_train[ech, ], 2, sd) > 0 &
         (!binaire | (nz >= 20 & nz <= length(ech) - 20))
cat("Colonnes retirées car trop rares :", sum(!garde), "\n")
print(colnames(X_train)[!garde])
X_train <- X_train[, garde]; X_test <- X_test[, colnames(X_train)]
cat("X :", nrow(X_train), "patients x", ncol(X_train), "colonnes\n")

# -----------------------------------------------------------------------------
# 2. PLS-DA sans sparsité : nombre de composantes (perf, comme au TP4)
# -----------------------------------------------------------------------------
# Distance de classement : centroids.dist (patient affecté au groupe dont le
# centre est le plus proche). max.dist classe presque tout le monde en "No"
# quand une classe ne fait que 9 % des patients.
# Y binaire : en théorie 1 composante suffit ; on regarde jusqu'à 3.
# Mesure : BER (balanced error rate) = moyenne des erreurs des deux classes.
# Avec 9 % de réadmis, le taux d'erreur global est trompeur (prédire toujours
# "No" donne 9 % d'erreur).
plsda0 <- plsda(X_train[ech, ], Y_train[ech], ncomp = 3)
set.seed(graine)
perf0 <- tryCatch(
  perf(plsda0, validation = "Mfold", folds = 5, nrepeat = 1,
       dist = "centroids.dist", auc = FALSE, progressBar = FALSE),
  error = function(e) { message("perf() a échoué : ", conditionMessage(e)); NULL })
if (!is.null(perf0)) {
  cat("\nPLS-DA : taux d'erreur (overall et BER) selon le nombre de composantes\n")
  print(round(perf0$error.rate$overall, 3)); print(round(perf0$error.rate$BER, 3))
  fig("06_plsda_perf.png", 900, 650)
  plot(perf0, sd = TRUE, legend.position = "horizontal")
  dev.off()
}

# -----------------------------------------------------------------------------
# 3. sPLS-DA : nombre de variables gardées par composante (tune.splsda)
# -----------------------------------------------------------------------------
ncomp <- 2
grille_keepX <- c(5, 10, 15, 20, 30, 50)
# nrepeat = 1 : avec plusieurs répétitions, mixOmics fait un test t sur les
# erreurs pour choisir ncomp, qui plante quand les erreurs sont identiques.
# On fixe ncomp = 2 nous-mêmes, donc ce test est inutile.
set.seed(graine)
tune <- tryCatch(
  tune.splsda(X_train[ech, ], Y_train[ech], ncomp = ncomp,
              test.keepX = grille_keepX, validation = "Mfold", folds = 5,
              nrepeat = 1, dist = "centroids.dist", measure = "BER",
              progressBar = FALSE),
  error = function(e) { message("tune.splsda() a échoué : ", conditionMessage(e)); NULL })
if (!is.null(tune)) {
  keepX <- tune$choice.keepX
  cat("BER selon keepX (lignes) et composante (colonnes) :\n")
  print(round(tune$error.rate, 3))
  fig("06_splsda_tune.png", 900, 650)
  print(plot(tune))
  dev.off()
} else {
  keepX <- rep(20, ncomp)   # valeur par défaut raisonnable si le réglage échoue
}
cat("\nkeepX retenu par composante :", keepX, "\n")

# -----------------------------------------------------------------------------
# 4. Modèle final sur tout l'apprentissage
# -----------------------------------------------------------------------------
res.splsda <- splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)

fig("06_splsda_individus.png", 1000, 800)
plotIndiv(res.splsda, ind.names = FALSE, ellipse = TRUE, legend = TRUE,
          col.per.group = c("grey60", "red"), pch = 16, cex = 0.4,
          title = "sPLS-DA : patients sur les composantes 1 et 2")
dev.off()

fig("06_splsda_loadings_comp1.png", 1000, 800)
plotLoadings(res.splsda, comp = 1, contrib = "max", method = "mean",
             legend.color = c("grey60", "red"), title = "Variables de la composante 1")
dev.off()
if (ncomp >= 2) {
  fig("06_splsda_loadings_comp2.png", 1000, 800)
  plotLoadings(res.splsda, comp = 2, contrib = "max", method = "mean",
               legend.color = c("grey60", "red"), title = "Variables de la composante 2")
  dev.off()
}

# Variables sélectionnées (comme selectVar au TP4)
sel <- lapply(1:ncomp, function(k) {
  s <- selectVar(res.splsda, comp = k)$value
  data.frame(composante = k, variable = rownames(s), poids = round(s$value.var, 3))
})
sel <- do.call(rbind, sel)
cat("\nVariables sélectionnées (poids = loading) :\n"); print(sel, row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. Évaluation sur le jeu de test
# -----------------------------------------------------------------------------
pred <- predict(res.splsda, newdata = X_test, dist = "centroids.dist")
classe <- factor(pred$class$centroids.dist[, ncomp], levels = levels(Y_test))
cat("\nMatrice de confusion (test, centroids.dist) :\n")
print(table(predit = classe, observe = Y_test))
# score continu = valeur prédite pour la classe "Yes" -> courbe ROC et AUC
score <- pred$predict[, "Yes", ncomp]
roc_test <- roc(Y_test, score, levels = c("No", "Yes"), direction = "<", quiet = TRUE)
cat("AUC test :", round(auc(roc_test), 3),
    " IC 95 % :", round(as.numeric(ci.auc(roc_test))[c(1, 3)], 3), "\n")
seuil <- coords(roc_test, "best", ret = c("threshold", "sensitivity", "specificity"))
cat("Seuil de Youden :\n"); print(round(seuil, 3))

fig("06_splsda_roc.png", 750, 750)
plot(roc_test, main = sprintf("sPLS-DA : courbe ROC sur le test (AUC = %.3f)", auc(roc_test)))
dev.off()

# -----------------------------------------------------------------------------
# Sauvegarde (pour l'étape 8)
# -----------------------------------------------------------------------------
saveRDS(list(modele = res.splsda, keepX = keepX, perf_plsda = perf0, tune = tune,
             variables = sel, score_test = score, roc_test = roc_test),
        file.path(chemin_data, "splsda_resultats.rds"))
cat("\nÉtape 6 terminée. Figures dans figures/06_*.png\n")
