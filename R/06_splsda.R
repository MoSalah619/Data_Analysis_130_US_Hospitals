# ==========================================
# PROJET MSDC - ETAPE 6
# sPLS-DA
# ==========================================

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

# ==========================================
# Matrice X (indicatrices) et réponse Y
# ==========================================

#Âge regroupé en 4 classes
regroupe_age <- function(a) {
  borne <- as.numeric(sub("^\\[(\\d+)-.*$", "\\1", as.character(a)))
  cut(borne, c(-Inf, 40, 60, 80, Inf), right = FALSE, labels = c("<40", "40-59", "60-79", "80+"))
}

train$age <- regroupe_age(train$age); test$age <- regroupe_age(test$age)

#Variables explicatives
exclues <- c("encounter_id", "patient_nbr", "y", "readmitted3", "A1C_tested",
             grep("_code3$", names(train), value = TRUE))

vars_x <- setdiff(names(train), exclues)

cat("Variables explicatives :", length(vars_x), "\n")

#Matrice des indicatrices
formule_x <- as.formula(paste("~", paste(vars_x, collapse = " + ")))
X_train <- model.matrix(formule_x, data = train)[, -1]
X_test  <- model.matrix(formule_x, data = test)[, -1]
Y_train <- train$y; Y_test <- test$y

#Sous-échantillon pour le réglage
ech <- which(train$encounter_id %in% sub10k$encounter_id)

#Colonnes trop rares retirées
nz <- colSums(X_train[ech, ] != 0)
binaire <- apply(X_train, 2, function(x) all(x %in% c(0, 1)))

garde <- apply(X_train[ech, ], 2, sd) > 0 &
         (!binaire | (nz >= 20 & nz <= length(ech) - 20))

cat("Colonnes retirées car trop rares :", sum(!garde), "\n")
print(colnames(X_train)[!garde])

X_train <- X_train[, garde]; X_test <- X_test[, colnames(X_train)]

cat("X :", nrow(X_train), "patients x", ncol(X_train), "colonnes\n")

# ==========================================
# PLS-DA sans sparsité : nombre de composantes
# ==========================================

#PLS-DA : nombre de composantes (BER, centroids.dist)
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

# ==========================================
# SPLS-DA : nombre de variables gardées par composante
# ==========================================

ncomp <- 2
grille_keepX <- c(5, 10, 15, 20, 30, 50)

#nrepeat = 1, ncomp fixé à 2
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
  keepX <- rep(20, ncomp)
}

cat("\nkeepX retenu par composante :", keepX, "\n")

# ==========================================
# Modèle final sur tout l'apprentissage
# ==========================================

res.splsda <- splsda(X_train, Y_train, ncomp = ncomp, keepX = keepX)

fig("06_splsda_individus.png", 1000, 800)

plotIndiv(res.splsda, ind.names = FALSE, ellipse = TRUE, legend = TRUE,
          col = c("grey60", "red"), pch = 16, cex = 0.4,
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

#Variables sélectionnées
sel <- lapply(1:ncomp, function(k) {
  s <- selectVar(res.splsda, comp = k)$value
  data.frame(composante = k, variable = rownames(s), poids = round(s$value.var, 3))
})

sel <- do.call(rbind, sel)

cat("\nVariables sélectionnées (poids = loading) :\n"); print(sel, row.names = FALSE)

# ==========================================
# Évaluation sur le jeu de test
# ==========================================

pred <- predict(res.splsda, newdata = X_test, dist = "centroids.dist")
classe <- factor(pred$class$centroids.dist[, ncomp], levels = levels(Y_test))

cat("\nMatrice de confusion (test, centroids.dist) :\n")
print(table(predit = classe, observe = Y_test))

#Score continu = valeur prédite pour la classe "Yes"
score <- pred$predict[, "Yes", ncomp]
roc_test <- roc(
  Y_test,
  score,
  levels = c("No", "Yes"),
  direction = "<",
  quiet = TRUE
)

cat("AUC test :", round(auc(roc_test), 3),
    " IC 95 % :", round(as.numeric(ci.auc(roc_test))[c(1, 3)], 3), "\n")

seuil <- coords(roc_test, "best", ret = c("threshold", "sensitivity", "specificity"))

cat("Seuil de Youden :\n"); print(round(seuil, 3))

fig("06_splsda_roc.png", 750, 750)

plot(
  roc_test,
  main = sprintf("sPLS-DA : courbe ROC sur le test (AUC = %.3f)", auc(roc_test))
)

dev.off()

# ==========================================
# Sauvegarde
# ==========================================

saveRDS(list(modele = res.splsda, keepX = keepX, perf_plsda = perf0, tune = tune,
             variables = sel, score_test = score, roc_test = roc_test),
        file.path(chemin_data, "splsda_resultats.rds"))

cat("\nÉtape 6 terminée. Figures dans figures/06_*.png\n")
