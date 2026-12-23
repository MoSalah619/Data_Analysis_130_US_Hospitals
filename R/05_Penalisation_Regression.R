# ==========================================
# PROJET MSDC - ETAPE 5
# Ridge, Lasso et Elastic Net
# ==========================================

library(glmnet)

#Chargement
train <- readRDS("Data/train_na.rds")

#Exclusion des variables non utilisées
exclure <- c(
  "encounter_id",
  "patient_nbr",
  "readmitted3",
  "diag_1_code3",
  "diag_2_code3",
  "diag_3_code3",
  "A1C_tested"
)

train_pen <- train[, !names(train) %in% exclure]

#Regroupement de l'âge (identique à l'étape 4)
train_pen$age_grp <- factor(
  as.character(train_pen$age),
  levels = levels(train_pen$age),
  labels = c(
    rep("<40", 4),
    rep("40-59", 2),
    rep("60-79", 2),
    rep("80+", 2)
  )
)

train_pen$age <- NULL

#Même référence que dans la régression logistique
train_pen$age_grp <- relevel(train_pen$age_grp, ref = "40-59")
train_pen$discharge <- relevel(train_pen$discharge, ref = "Home")
train_pen$A1Cresult <- relevel(train_pen$A1Cresult, ref = "None")

#Matrice des variables explicatives
X_pen <- model.matrix(y ~ ., data = train_pen)[, -1]

#Variable réponse : 0 = No, 1 = Yes
y_pen <- as.integer(train_pen$y == "Yes")

#Vérifications
cat("Dimensions de X :", dim(X_pen), "\n")
cat("Valeurs manquantes :", sum(is.na(X_pen)), "\n")
cat("Répartition de y :\n")
print(table(y_pen))

# ==========================================
# Ridge avec validation croisée
# ==========================================

set.seed(2026)

cv_ridge <- cv.glmnet(
  x = X_pen,
  y = y_pen,
  family = "binomial",
  alpha = 0,
  nfolds = 5,
  type.measure = "deviance",
  standardize = TRUE
)

# Valeurs optimales de lambda
cat("Ridge - lambda.min :", cv_ridge$lambda.min, "\n")
cat("Ridge - lambda.1se :", cv_ridge$lambda.1se, "\n")

# Déviance moyenne minimale en validation croisée
cat("Déviance CV minimale :", min(cv_ridge$cvm), "\n")

# ==========================================
# COURBE CV RIDGE
# ==========================================
 
#Affichage
plot(cv_ridge)

# Export PDF pour le rapport
pdf("figures/cv_ridge.pdf", width = 7, height = 4.5)

plot(cv_ridge)

dev.off()

# ==========================================
# Lasso avec validation croisée
# ==========================================

set.seed(2026)

cv_lasso <- cv.glmnet(
  x = X_pen,
  y = y_pen,
  family = "binomial",
  alpha = 1,
  nfolds = 5,
  type.measure = "deviance",
  standardize = TRUE
)

# Lambda sélectionné
cat("Lasso - lambda.min :", cv_lasso$lambda.min, "\n")
cat("Lasso - lambda.1se :", cv_lasso$lambda.1se, "\n")

# Déviance minimale
cat("Déviance CV minimale :", min(cv_lasso$cvm), "\n")

# Nombre de coefficients non nuls
cat("Coefficients non nuls (lambda.min) :",
    sum(coef(cv_lasso, s = "lambda.min") != 0) - 1, "\n")

cat("Coefficients non nuls (lambda.1se) :",
    sum(coef(cv_lasso, s = "lambda.1se") != 0) - 1, "\n")

# ==========================================
# GRAPHIQUES LASSO
# ==========================================

# Courbe de validation croisée
pdf("figures/cv_lasso.pdf", width = 7, height = 4.5)
plot(cv_lasso)
dev.off()

#Trajectoires des coefficients
pdf("figures/trajectoires_lasso.pdf", width = 7, height = 4.5)

plot(
  cv_lasso$glmnet.fit,
  xvar = "lambda",
  label = FALSE
)

dev.off()

# Affichage dans RStudio
plot(cv_lasso)

plot(
  cv_lasso$glmnet.fit,
  xvar = "lambda",
  label = FALSE
)

# ==========================================
# Elastic Net : validation croisée
# ==========================================

set.seed(2026)

#alpha = 0.5
cv_elastic <- cv.glmnet(
  x = X_pen,
  y = y_pen,
  family = "binomial",
  alpha = 0.5,
  nfolds = 5,
  type.measure = "deviance",
  standardize = TRUE
)

# Lambda sélectionné
cat("Elastic Net - lambda.min :",
    cv_elastic$lambda.min, "\n")

cat("Elastic Net - lambda.1se :",
    cv_elastic$lambda.1se, "\n")

# Déviance minimale
cat("Déviance CV minimale :",
    min(cv_elastic$cvm), "\n")

# Nombre de coefficients non nuls
cat("Coefficients non nuls (lambda.min) :",
    sum(coef(cv_elastic, s = "lambda.min") != 0) - 1, "\n")

cat("Coefficients non nuls (lambda.1se) :",
    sum(coef(cv_elastic, s = "lambda.1se") != 0) - 1, "\n")

# ==========================================
# Comparaison des valeurs d'alpha
# Validation croisée sur les mêmes plis
# ==========================================

set.seed(2026)

# Même répartition en 5 plis pour tous les modèles
foldid <- sample(rep(1:5, length.out = length(y_pen)))

# Valeurs de alpha à comparer
alphas <- c(0, 0.25, 0.5, 0.75, 1)

# Validation croisée pour chaque alpha
cv_modeles <- lapply(alphas, function(a) {
  
  cv.glmnet(
    x = X_pen,
    y = y_pen,
    family = "binomial",
    alpha = a,
    foldid = foldid,
    type.measure = "deviance",
    standardize = TRUE
  )
  
})

names(cv_modeles) <- paste0("alpha_", alphas)

# Tableau comparatif
comparaison_pen <- data.frame(
  alpha = alphas,
  
  lambda_min = sapply(
    cv_modeles,
    function(m) m$lambda.min
  ),
  
  deviance_CV = sapply(
    cv_modeles,
    function(m) min(m$cvm)
  ),
  
  nb_coefficients = sapply(
    cv_modeles,
    function(m) {
      sum(coef(m, s = "lambda.min") != 0) - 1
    }
  )
)

print(comparaison_pen, row.names = FALSE)

# ==========================================
# GRAPHIQUE COMPARATIF
# Déviance CV selon alpha
# ==========================================

# Export PDF
pdf("figures/comparaison_alpha.pdf", width = 6, height = 4)

plot(
  comparaison_pen$alpha,
  comparaison_pen$deviance_CV,
  type = "b",
  pch = 19,
  xlab = expression(alpha),
  ylab = "Déviance CV minimale",
  ylim = range(comparaison_pen$deviance_CV) + c(-0.0001, 0.0001)
)

dev.off()

# Affichage dans RStudio
plot(
  comparaison_pen$alpha,
  comparaison_pen$deviance_CV,
  type = "b",
  pch = 19,
  xlab = expression(alpha),
  ylab = "Déviance CV minimale",
  ylim = range(comparaison_pen$deviance_CV) + c(-0.0001, 0.0001)
)

# ==========================================
# Variables retenues par Lasso à lambda.1se
# ==========================================

coef_1se <- coef(cv_modeles[["alpha_1"]], s = "lambda.1se")

variables_1se <- data.frame(
  Variable = rownames(coef_1se),
  Coefficient = as.numeric(coef_1se)
)

variables_1se <- subset(
  variables_1se,
  Coefficient != 0 & Variable != "(Intercept)"
)

print(variables_1se, row.names = FALSE)