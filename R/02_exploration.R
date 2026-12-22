###############################################################################
# Projet MSDC - Étape 2 : analyse factorielle exploratoire   (cours 4, TP4)
#
# À lancer depuis la racine du projet, après 00_prepa.R et 01_manquants.R.
# Entrées : Data/train_na.rds, Data/sub10k.rds
# Sorties : figures/02_*.png, Data/famd_resultats.rds
#
# Travail sur le sous-échantillon de 10 000 patients (lisibilité des graphiques,
# temps de calcul). y est en variable SUPPLÉMENTAIRE : elle ne construit pas les
# axes, on regarde seulement où se placent les réadmis.
# Packages : FactoMineR (factoextra et elasticnet facultatifs)
###############################################################################

rm(list = ls())
library(FactoMineR)
graine <- 2026
set.seed(graine)
chemin_data <- if (file.exists(file.path("Data", "train_na.rds"))) "Data" else "."
dir.create("figures", showWarnings = FALSE)
fig <- function(nom, w = 1000, h = 800) png(file.path("figures", nom), width = w, height = h, res = 110)

train_na <- readRDS(file.path(chemin_data, "train_na.rds"))
sub10k   <- readRDS(file.path(chemin_data, "sub10k.rds"))
# même sous-échantillon, mais avec la modalité « Missing » (étape 1)
d <- train_na[train_na$encounter_id %in% sub10k$encounter_id, ]
cat("Sous-échantillon :", nrow(d), "patients,", round(100 * mean(d$y == "Yes"), 1), "% de réadmis\n")

num_vars <- c("time_in_hospital", "num_lab_procedures", "num_procedures", "num_medications",
              "number_outpatient", "number_emergency", "number_inpatient", "number_diagnoses",
              "n_med_change")
quali_vars <- c("age", "gender", "race", "admission_type", "admission_source", "discharge",
                "medical_specialty", "diag_1_grp", "A1Cresult", "max_glu_serum",
                "change", "diabetesMed", "insulin", "metformin")
quali_vars <- intersect(quali_vars, names(d))
# Variables en SUPPLÉMENTAIRE dans la FAMD : elles ne construisent pas les axes
# (modalités trop rares qui tireraient un axe à elles seules, ou variable
# redondante), mais on regarde où elles se placent.
meds_autres <- setdiff(c("repaglinide", "glimepiride", "glipizide", "glyburide",
                         "pioglitazone", "rosiglitazone"), quali_vars)
sup_vars <- intersect(c("payer_code", "diag_2_grp", "diag_3_grp", "A1C_tested", meds_autres),
                      names(d))
d$age <- factor(as.character(d$age))   # facteur simple (FAMD n'accepte pas les facteurs ordonnés)

# -----------------------------------------------------------------------------
# 1. ACP sur les variables numériques du séjour (comme PCA(...) au TP4)
# -----------------------------------------------------------------------------
d_pca <- d[, c(num_vars, "y")]
res.pca <- PCA(d_pca, scale.unit = TRUE, quali.sup = ncol(d_pca), ncp = 5, graph = FALSE)
cat("\nACP - valeurs propres :\n"); print(round(head(res.pca$eig, 6), 2))

fig("02_acp_variables.png", 850, 850)
print(plot(res.pca, choix = "var", title = "ACP des variables du séjour (cercle des corrélations)"))
dev.off()
fig("02_acp_individus.png", 1000, 800)
print(plot(res.pca, choix = "ind", habillage = ncol(d_pca), label = "quali", cex = 0.6,
           title = "ACP : individus colorés selon la réadmission"))
dev.off()
cat("\nACP - réadmission (variable supplémentaire), v-test sur les axes :\n")
print(round(res.pca$quali.sup$v.test, 2))

# -----------------------------------------------------------------------------
# 2. FAMD : analyse factorielle de données mixtes (quanti + quali)
# -----------------------------------------------------------------------------
d_famd <- d[, c(num_vars, quali_vars, sup_vars, "y")]
d_famd[] <- lapply(d_famd, function(x) if (is.factor(x)) droplevels(x) else x)
i_sup <- which(names(d_famd) %in% c(sup_vars, "y"))
res.famd <- FAMD(d_famd, ncp = 10, sup.var = i_sup, graph = FALSE)
cat("\nFAMD - valeurs propres :\n"); print(round(head(res.famd$eig, 8), 2))

fig("02_famd_eboulis.png", 900, 600)
k_eig <- min(15, nrow(res.famd$eig))
barplot(res.famd$eig[1:k_eig, 2], names.arg = 1:k_eig, col = "steelblue",
        xlab = "Dimension", ylab = "% d'inertie", main = "FAMD : éboulis des valeurs propres")
dev.off()

fig("02_famd_variables.png", 900, 850)
print(plot(res.famd, choix = "var", invisible = c("quali.sup", "quanti.sup"),
           title = "FAMD : liaison des variables aux axes 1 et 2"))
dev.off()

fig("02_famd_modalites.png", 1100, 900)
print(plot(res.famd, choix = "quali", invisible = "quali.sup", cex = 0.7,
           title = "FAMD : modalités des variables actives"))
dev.off()

# Nuage des individus tracé à la main (le graphique de FactoMineR ajoute des
# étiquettes illisibles) : réadmis en rouge, par-dessus, + centres des deux groupes
fig("02_famd_individus.png", 1000, 800)
co <- res.famd$ind$coord
ordre <- order(d_famd$y)            # les "Yes" sont dessinés en dernier
plot(co[ordre, 1], co[ordre, 2], pch = 16, cex = 0.4,
     col = ifelse(d_famd$y[ordre] == "Yes", adjustcolor("red", 0.6), adjustcolor("grey50", 0.3)),
     xlab = sprintf("Dim 1 (%.1f %%)", res.famd$eig[1, 2]),
     ylab = sprintf("Dim 2 (%.1f %%)", res.famd$eig[2, 2]),
     main = "FAMD : individus colorés selon la réadmission")
abline(h = 0, v = 0, lty = 2)
cy <- aggregate(co[, 1:2], list(y = d_famd$y), mean)
points(cy[, 2], cy[, 3], pch = 23, cex = 2, bg = c("grey20", "red"))
legend("topright", c("No", "Yes", "centre du groupe"), pch = c(16, 16, 23),
       col = c("grey50", "red", "black"), pt.bg = c(NA, NA, "white"), bty = "n")
dev.off()

# Description automatique des axes (variables les plus liées à chaque dimension)
desc <- dimdesc(res.famd, axes = 1:3)
cat("\nFAMD - variables quantitatives liées à l'axe 1 :\n"); print(head(desc$Dim.1$quanti, 8))
cat("\nFAMD - variables qualitatives liées à l'axe 1 :\n");  print(head(desc$Dim.1$quali, 8))
cat("\nFAMD - variables quantitatives liées à l'axe 2 :\n"); print(head(desc$Dim.2$quanti, 8))
cat("\nFAMD - variables qualitatives liées à l'axe 2 :\n");  print(head(desc$Dim.2$quali, 8))

# Variables supplémentaires : liaison aux axes (rapport de corrélation eta2)
cat("\nFAMD - variables supplémentaires : liaison aux axes 1 à 3 (eta2)\n")
print(round(res.famd$quali.sup$eta2[, 1:3], 3))
fig("02_famd_supplementaires.png", 1100, 900)
print(plot(res.famd, choix = "quali", invisible = "quali", cex = 0.7,
           title = "FAMD : modalités supplémentaires (payeur, diag 2-3, médicaments, y)"))
dev.off()

# Où se placent les réadmis ? (coordonnées et v-tests de la variable supplémentaire y)
cat("\nFAMD - modalités de y (supplémentaire) : coordonnées\n")
lignes_y <- grep("^y_|^(No|Yes)$", rownames(res.famd$quali.sup$coord))
print(round(res.famd$quali.sup$coord[lignes_y, 1:5], 3))
if (!is.null(res.famd$quali.sup$v.test)) {
  cat("v-tests (|v| > 2 : position significativement différente du centre)\n")
  print(round(res.famd$quali.sup$v.test[lignes_y, 1:5], 2))
  cat("\nToutes les modalités supplémentaires avec |v-test| > 3 sur les axes 1-3 :\n")
  vt <- res.famd$quali.sup$v.test[, 1:3]
  print(round(vt[apply(abs(vt) > 3, 1, any), , drop = FALSE], 1))
}

# -----------------------------------------------------------------------------
# 3. (Bonus, P3) ACP sparse sur les variables numériques (elasticnet::spca, TP4)
# -----------------------------------------------------------------------------
res.spca <- NULL
if (requireNamespace("elasticnet", quietly = TRUE)) {
  X <- scale(as.matrix(d[, num_vars]))
  res.spca <- elasticnet::spca(X, K = 3, type = "predictor", sparse = "varnum", para = c(3, 3, 3))
  cat("\nACP sparse (3 variables par composante) - chargements non nuls :\n")
  print(round(res.spca$loadings[rowSums(res.spca$loadings != 0) > 0, ], 3))
  cat("% de variance expliquée (sPCA) :", round(100 * res.spca$pev, 1),
      "| ACP classique :", round(res.pca$eig[1:3, 2], 1), "\n")
}

# -----------------------------------------------------------------------------
# Sauvegarde
# -----------------------------------------------------------------------------
saveRDS(list(pca = res.pca, famd = res.famd, dimdesc = desc, spca = res.spca),
        file.path(chemin_data, "famd_resultats.rds"))
cat("\nÉtape 2 terminée. Figures dans figures/02_*.png\n")
