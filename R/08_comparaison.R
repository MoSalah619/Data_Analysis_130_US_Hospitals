###############################################################################
# Projet MSDC - Étape 8 : évaluation finale sur le jeu de TEST (cours 2, TP2)
#
# À lancer depuis la racine du projet (ou depuis Data/), après 00, 01, 06, 07.
# Entrées : train_na.rds, test_na.rds (+ splsda_resultats.rds, gam_resultats.rds
#           s'ils existent ; train/test_cc, _cc2, _imp pour les stratégies NA)
# Sorties : figures/08_*.png, Data/comparaison_resultats.rds
#
# Les modèles AIC, BIC et lasso de l'étape 4-5 sont ré-ajustés à l'identique
# (mêmes recodages, même procédure, même graine) puis évalués sur le test,
# que ni la sélection ni l'ajustement n'ont vu.
# Packages : pROC, glmnet
###############################################################################

rm(list = ls())
library(pROC)
library(glmnet)
graine <- 2026
chemin_data <- if (file.exists(file.path("Data", "train_na.rds"))) "Data" else "."
dir_fig <- if (dir.exists("figures")) "figures" else if (dir.exists("../figures")) "../figures" else { dir.create("figures"); "figures" }
fig <- function(nom, w = 1000, h = 800) png(file.path(dir_fig, nom), width = w, height = h, res = 110)
lire <- function(nom) { f <- file.path(chemin_data, nom); if (file.exists(f)) readRDS(f) else NULL }

train <- lire("train_na.rds")
test  <- lire("test_na.rds")

# -----------------------------------------------------------------------------
# 1. Mêmes recodages que le script 04 (appliqués au train ET au test)
# -----------------------------------------------------------------------------
exclure <- c("encounter_id", "patient_nbr", "readmitted3",
             "diag_1_code3", "diag_2_code3", "diag_3_code3", "A1C_tested")
prepare <- function(d) {
  d <- d[, !names(d) %in% exclure]
  age <- factor(as.character(d$age), levels = levels(factor(train$age, ordered = FALSE)))
  d$age_grp <- factor(age, labels = c(rep("<40", 4), rep("40-59", 2), rep("60-79", 2), rep("80+", 2)))
  d$age <- NULL
  d$age_grp   <- relevel(d$age_grp, ref = "40-59")
  d$discharge <- relevel(d$discharge, ref = "Home")
  d$A1Cresult <- relevel(d$A1Cresult, ref = "None")
  d
}
train_log <- prepare(train)
test_log  <- prepare(test)
y_test <- test_log$y
cat("Apprentissage :", nrow(train_log), "| test :", nrow(test_log), "\n")

# -----------------------------------------------------------------------------
# 2. Modèles logistiques (même procédure que le script 04)
# -----------------------------------------------------------------------------
modele_complet <- glm(y ~ ., data = train_log, family = binomial)

# BIC : sélection descendante depuis le modèle complet
f_modele <- file.path(chemin_data, "modeles_logistiques.rds")
if (file.exists(f_modele)) {
  m <- readRDS(f_modele); modele_AIC <- m$AIC; modele_BIC <- m$BIC
  cat("Modèles AIC et BIC relus depuis", f_modele, "\n")
} else {
  cat("Sélection BIC (quelques minutes)...\n")
  modele_BIC <- step(modele_complet, direction = "backward",
                     k = log(nobs(modele_complet)), trace = 0)
  cat("Sélection AIC (quelques minutes)...\n")
  modele_reduit_2 <- update(modele_complet, . ~ . - race - rosiglitazone - max_glu_serum
                            - glyburide - pioglitazone - glipizide)
  modele_AIC <- step(modele_reduit_2, direction = "backward", trace = 0)
  saveRDS(list(AIC = modele_AIC, BIC = modele_BIC), f_modele)
}
cat("\nVariables BIC :", attr(terms(modele_BIC), "term.labels"), "\n")
cat("Variables AIC :", attr(terms(modele_AIC), "term.labels"), "\n")

# -----------------------------------------------------------------------------
# 3. Lasso / ridge / elastic-net (même codage que le script 05 : model.matrix)
# -----------------------------------------------------------------------------
X_train <- model.matrix(y ~ ., data = train_log)[, -1]
X_test  <- model.matrix(y ~ ., data = test_log)[, -1]
cat("Matrice X :", ncol(X_train), "colonnes\n")
set.seed(graine)
plis <- sample(rep(1:5, length.out = nrow(X_train)))
cv_lasso <- cv.glmnet(X_train, train_log$y, family = "binomial", alpha = 1, foldid = plis)
cv_ridge <- cv.glmnet(X_train, train_log$y, family = "binomial", alpha = 0, foldid = plis)
cv_en    <- cv.glmnet(X_train, train_log$y, family = "binomial", alpha = 0.5, foldid = plis)

# -----------------------------------------------------------------------------
# 4. Scores sur le test et AUC
# -----------------------------------------------------------------------------
scores <- list(
  "Logistique complète"  = predict(modele_complet, newdata = test_log, type = "response"),
  "Logistique AIC"       = predict(modele_AIC, newdata = test_log, type = "response"),
  "Logistique BIC"       = predict(modele_BIC, newdata = test_log, type = "response"),
  "Lasso (lambda.min)"   = as.numeric(predict(cv_lasso, X_test, s = "lambda.min", type = "response")),
  "Lasso (lambda.1se)"   = as.numeric(predict(cv_lasso, X_test, s = "lambda.1se", type = "response")),
  "Ridge (lambda.min)"   = as.numeric(predict(cv_ridge, X_test, s = "lambda.min", type = "response")),
  "Elastic-net 0,5 (lambda.min)" = as.numeric(predict(cv_en, X_test, s = "lambda.min", type = "response"))
)
nb_var <- c(length(coef(modele_complet)) - 1, length(coef(modele_AIC)) - 1, length(coef(modele_BIC)) - 1,
            sum(coef(cv_lasso, s = "lambda.min")[-1] != 0), sum(coef(cv_lasso, s = "lambda.1se")[-1] != 0),
            ncol(X_train), sum(coef(cv_en, s = "lambda.min")[-1] != 0))

res_gam <- lire("gam_resultats.rds")
if (!is.null(res_gam)) { scores[["GAM"]] <- as.numeric(res_gam$score_test_gam); nb_var <- c(nb_var, NA) }
res_spls <- lire("splsda_resultats.rds")
if (!is.null(res_spls)) { scores[["sPLS-DA"]] <- as.numeric(res_spls$score_test); nb_var <- c(nb_var, 15) }

rocs <- lapply(scores, function(s) roc(y_test, s, levels = c("No", "Yes"), direction = "<", quiet = TRUE))
tab <- do.call(rbind, lapply(names(rocs), function(n) {
  r <- rocs[[n]]; ci <- as.numeric(ci.auc(r))
  yd <- coords(r, "best", ret = c("threshold", "sensitivity", "specificity"))[1, ]
  data.frame(modele = n, AUC = round(ci[2], 3), IC_bas = round(ci[1], 3), IC_haut = round(ci[3], 3),
             seuil_Youden = round(yd$threshold, 3), sensibilite = round(yd$sensitivity, 3),
             specificite = round(yd$specificity, 3))
}))
tab$nb_coef_non_nuls <- nb_var
tab <- tab[order(-tab$AUC), ]
cat("\n=== Performances sur le jeu de TEST (", length(y_test), "patients ) ===\n")
print(tab, row.names = FALSE)

# Le meilleur modèle est-il significativement meilleur que les autres ? (DeLong)
meilleur <- tab$modele[1]
delong <- sapply(setdiff(names(rocs), meilleur), function(n) roc.test(rocs[[meilleur]], rocs[[n]])$p.value)
cat("\nTest de DeLong :", meilleur, "contre chaque autre modèle (p-valeurs)\n")
print(signif(delong, 3))

# Matrice de confusion du modèle BIC au seuil de Youden
s_bic <- tab$seuil_Youden[tab$modele == "Logistique BIC"]
cat("\nModèle BIC, seuil de Youden =", s_bic, ":\n")
print(table(predit = ifelse(scores[["Logistique BIC"]] >= s_bic, "Yes", "No"), observe = y_test))

fig("08_roc_comparaison.png", 850, 850)
cols <- c("black", "red", "blue", "darkgreen", "orange", "purple", "brown", "grey50", "deeppink")
noms_trace <- intersect(c("Logistique complète", "Logistique AIC", "Logistique BIC", "Lasso (lambda.min)",
                          "Lasso (lambda.1se)", "GAM", "sPLS-DA"), names(rocs))
for (i in seq_along(noms_trace)) {
  plot(rocs[[noms_trace[i]]], col = cols[i], lwd = 1.5, add = i > 1,
       main = "Courbes ROC sur le jeu de test")
}
legend("bottomright", sprintf("%s (AUC = %.3f)", noms_trace, sapply(rocs[noms_trace], auc)),
       col = cols[seq_along(noms_trace)], lwd = 2, bty = "n", cex = 0.85)
dev.off()

# -----------------------------------------------------------------------------
# 5. Rééquilibrage : logistique BIC pondérée (réadmis x 10)
# -----------------------------------------------------------------------------
# Montre que repondérer les classes déplace le seuil (plus de réadmis détectés)
# sans améliorer la capacité à distinguer les deux groupes (AUC).
poids <- ifelse(train_log$y == "Yes", sum(train_log$y == "No") / sum(train_log$y == "Yes"), 1)
m_pond <- suppressWarnings(glm(formula(modele_BIC), data = train_log, family = binomial, weights = poids))
p_pond <- predict(m_pond, newdata = test_log, type = "response")
r_pond <- roc(y_test, p_pond, levels = c("No", "Yes"), direction = "<", quiet = TRUE)
sens_05 <- function(p) c(sensibilite = mean(p[y_test == "Yes"] >= 0.5), specificite = mean(p[y_test == "No"] < 0.5))
cat("\n=== Rééquilibrage (modèle BIC) ===\n")
print(round(rbind("BIC normal, seuil 0,5"  = c(AUC = auc(rocs[["Logistique BIC"]]), sens_05(scores[["Logistique BIC"]])),
                  "BIC pondéré, seuil 0,5" = c(AUC = auc(r_pond), sens_05(p_pond))), 3))

# -----------------------------------------------------------------------------
# 6. Effet de la stratégie de données manquantes (modèle BIC, mêmes variables)
# -----------------------------------------------------------------------------
strat <- list(na = c("train_na.rds", "test_na.rds"), cc = c("train_cc.rds", "test_cc.rds"),
              imp = c("train_imp.rds", "test_imp.rds"), cc2 = c("train_cc2.rds", "test_cc2.rds"))
noms_strat <- c(na = "Modalité Missing", cc = "Cas complets", imp = "Imputation imputeMCA",
                cc2 = "Sans payeur/spécialité + cas complets")
res_strat <- do.call(rbind, lapply(names(strat), function(s) {
  tr <- lire(strat[[s]][1]); te <- lire(strat[[s]][2])
  if (is.null(tr) || is.null(te)) return(NULL)
  tr <- prepare(tr); te <- prepare(te)
  m <- glm(formula(modele_BIC), data = tr, family = binomial)
  r <- roc(te$y, predict(m, newdata = te, type = "response"), levels = c("No", "Yes"),
           direction = "<", quiet = TRUE)
  ci <- as.numeric(ci.auc(r))
  data.frame(strategie = noms_strat[s], n_train = nrow(tr), n_test = nrow(te),
             AUC = round(ci[2], 3), IC_bas = round(ci[1], 3), IC_haut = round(ci[3], 3))
}))
cat("\n=== Modèle BIC selon la stratégie de données manquantes ===\n")
print(res_strat, row.names = FALSE)
cat("(les jeux de test diffèrent : cas complets = patients sans NA seulement)\n")

saveRDS(list(performances = tab, delong = delong, strategies_na = res_strat,
             cv_lasso = cv_lasso, scores = scores),
        file.path(chemin_data, "comparaison_resultats.rds"))
cat("\nÉtape 8 terminée. Figure :", file.path(dir_fig, "08_roc_comparaison.png"), "\n")
