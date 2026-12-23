# ==========================================
# PROJET MSDC - ETAPE 4
# Regression logistique
# ==========================================

#Chargement des données
train <- readRDS("Data/train_na.rds")
test  <- readRDS("Data/test_na.rds")

#Variables à exclure des modèles
exclure <- c(
  "encounter_id",      
  "patient_nbr",       
  "readmitted3",       
  "diag_1_code3",      
  "diag_2_code3",
  "diag_3_code3",
  "A1C_tested"         
)

#Construction de la base de modélisation
train_log <- train[, !names(train) %in% exclure]

#Transformer age en facteur non ordonné
#pour faciliter l'interprétation des coefficients
train_log$age <- factor(train_log$age, ordered = FALSE)

#Vérifications
cat("Dimensions :", dim(train_log), "\n")
cat("Nombre de NA :", sum(is.na(train_log)), "\n")
cat("Variable cible :\n")
print(table(train_log$y))

#Vérifier les modalités de certaines variables
lapply(
  train_log[, c("age", "A1Cresult", "diag_1_grp", "discharge")],
  levels
)

# ==========================================
# Regroupement de l'âge
# ==========================================

train_log$age_grp <- factor(
  as.character(train_log$age),
  levels = levels(train_log$age),
  labels = c(
    rep("<40", 4),
    rep("40-59", 2),
    rep("60-79", 2),
    rep("80+", 2)
  )
)

# Supprimer l'ancienne variable age
train_log$age <- NULL

# Vérifier la répartition des nouvelles classes
table(train_log$age_grp, train_log$y)

# Définir les catégories de référence
train_log$age_grp <- relevel(train_log$age_grp, ref = "40-59")
train_log$discharge <- relevel(train_log$discharge, ref = "Home")
train_log$A1Cresult <- relevel(train_log$A1Cresult, ref = "None")

# Vérifier les références
lapply(
  train_log[, c("age_grp", "discharge", "A1Cresult")],
  levels
)

# ==========================================
#  Premier modèle logistique
# ==========================================

#y doit être un facteur avec No puis Yes
levels(train_log$y)

# Modèle logistique complet
modele_complet <- glm(
  y ~ .,
  data = train_log,
  family = binomial(link = "logit")
)

# Informations générales
cat("Convergence :", modele_complet$converged, "\n")
cat("Nombre de coefficients :", length(coef(modele_complet)), "\n")
cat("AIC :", AIC(modele_complet), "\n")
cat("BIC :", BIC(modele_complet), "\n")

# Vérifier les coefficients non estimables
cat("Coefficients NA :", sum(is.na(coef(modele_complet))), "\n")

# ==========================================
# Odds ratios et IC à 95 %
# ==========================================

#Récupérer les coefficients et erreurs standards
coef_tab <- summary(modele_complet)$coefficients

#Construire le tableau des OR ajustés
resultats_or <- data.frame(
  variable = rownames(coef_tab),
  OR = exp(coef_tab[, "Estimate"]),
  IC_inf = exp(coef_tab[, "Estimate"] -
                 1.96 * coef_tab[, "Std. Error"]),
  IC_sup = exp(coef_tab[, "Estimate"] +
                 1.96 * coef_tab[, "Std. Error"]),
  p_value = coef_tab[, "Pr(>|z|)"]
)

#Retirer la constante
resultats_or <- resultats_or[
  resultats_or$variable != "(Intercept)", 
]

#Afficher les OR de quelques variables importantes
variables_interet <- c(
  "number_inpatient",
  "number_emergency",
  "time_in_hospital",
  "number_diagnoses",
  "num_medications",
  "age_grp<40",
  "age_grp60-79",
  "age_grp80+",
  "dischargeCare facility",
  "dischargeHome with care",
  "A1Cresult>7",
  "A1Cresult>8",
  "A1CresultNorm"
)

resultats_cibles <- resultats_or[
  resultats_or$variable %in% variables_interet,
]

print(
  transform(
    resultats_cibles,
    OR = round(OR, 3),
    IC_inf = round(IC_inf, 3),
    IC_sup = round(IC_sup, 3),
    p_value = signif(p_value, 3)
  ),
  row.names = FALSE
)

# ==========================================
# Comparaison AIC : retrait d'une variable
# ==========================================

comparaison_retraits <- drop1(
  modele_complet,
  test = "Chisq"
)

# Afficher les résultats triés par AIC croissant
comparaison_retraits <- comparaison_retraits[
  order(comparaison_retraits$AIC),
]

print(comparaison_retraits)

# ==========================================
# Première réduction du modèle
# ==========================================

# Supprimer race du modèle complet
modele_reduit_1 <- update(
  modele_complet,
  . ~ . - race
)

# Comparer les modèles
comparaison <- data.frame(
  Modele = c("Complet", "Sans race"),
  Nb_coefficients = c(
    length(coef(modele_complet)),
    length(coef(modele_reduit_1))
  ),
  AIC = c(
    AIC(modele_complet),
    AIC(modele_reduit_1)
  ),
  BIC = c(
    BIC(modele_complet),
    BIC(modele_reduit_1)
  )
)

print(comparaison)

# Vérifier la convergence
modele_reduit_1$converged

# ==========================================
# Modèle réduit candidat
# ==========================================

modele_reduit_2 <- update(
  modele_complet,
  . ~ . - race - rosiglitazone - max_glu_serum
  - glyburide - pioglitazone - glipizide
)

comparaison <- data.frame(
  Modele = c("Complet", "Sans race", "Réduit 2"),
  Nb_coefficients = c(
    length(coef(modele_complet)),
    length(coef(modele_reduit_1)),
    length(coef(modele_reduit_2))
  ),
  AIC = c(
    AIC(modele_complet),
    AIC(modele_reduit_1),
    AIC(modele_reduit_2)
  ),
  BIC = c(
    BIC(modele_complet),
    BIC(modele_reduit_1),
    BIC(modele_reduit_2)
  )
)

print(comparaison)

cat("Convergence :", modele_reduit_2$converged, "\n")
cat("Coefficients NA :", sum(is.na(coef(modele_reduit_2))), "\n")

# Sélection descendante AIC à partir du modèle réduit 2
modele_AIC <- step(
  modele_reduit_2,
  direction = "backward",
  trace = 1
)

# Résultats du modèle sélectionné par AIC
cat("AIC final :", AIC(modele_AIC), "\n")
cat("BIC final :", BIC(modele_AIC), "\n")
cat("Nombre de coefficients :", length(coef(modele_AIC)), "\n")
cat("Convergence :", modele_AIC$converged, "\n")

# Variables conservées
attr(terms(modele_AIC), "term.labels")


# ==========================================
# BIC sélection descendante modèle complet
# ==========================================

modele_BIC <- step(
  modele_complet,
  direction = "backward",
  k = log(nobs(modele_complet)),
  trace = 1
)

# Résultats finaux
cat("AIC :", AIC(modele_BIC), "\n")
cat("BIC :", BIC(modele_BIC), "\n")
cat("Nombre de coefficients :", length(coef(modele_BIC)), "\n")
cat("Convergence :", modele_BIC$converged, "\n")

cat("\nVariables sélectionnées :\n")
print(attr(terms(modele_BIC), "term.labels"))

# ==========================================
# OR DU MODELE BIC
# ==========================================

tab <- summary(modele_BIC)$coefficients

OR_BIC <- data.frame(
  Variable = rownames(tab),
  OR = exp(tab[, "Estimate"]),
  IC_inf = exp(tab[, "Estimate"] - 1.96 * tab[, "Std. Error"]),
  IC_sup = exp(tab[, "Estimate"] + 1.96 * tab[, "Std. Error"]),
  p_value = tab[, "Pr(>|z|)"]
)

# Retirer l'intercept
OR_BIC <- OR_BIC[OR_BIC$Variable != "(Intercept)", ]

# Affichage arrondi
OR_BIC$OR <- round(OR_BIC$OR, 3)
OR_BIC$IC_inf <- round(OR_BIC$IC_inf, 3)
OR_BIC$IC_sup <- round(OR_BIC$IC_sup, 3)
OR_BIC$p_value <- signif(OR_BIC$p_value, 3)

print(OR_BIC, row.names = FALSE)

# ==========================================
# OR DU MODELE AIC
# ==========================================

#coefficients du modèle AIC
tab_AIC <- summary(modele_AIC)$coefficients

#OR et IC à 95 %
OR_AIC <- data.frame(
  Variable = rownames(tab_AIC),
  OR = exp(tab_AIC[, "Estimate"]),
  IC_inf = exp(tab_AIC[, "Estimate"] -
                 1.96 * tab_AIC[, "Std. Error"]),
  IC_sup = exp(tab_AIC[, "Estimate"] +
                 1.96 * tab_AIC[, "Std. Error"]),
  p_value = tab_AIC[, "Pr(>|z|)"]
)

#Retirer la constante
OR_AIC <- OR_AIC[
  OR_AIC$Variable != "(Intercept)",
]

#Afficher les coefficients des 5 variables
#communes aux modèles AIC et BIC
variables_communes <- c(
  "time_in_hospital",
  "number_inpatient",
  "number_diagnoses",
  "diabetesMedYes",
  "dischargeCare facility",
  "dischargeHome with care",
  "dischargeMissing",
  "dischargeOther"
)

OR_AIC_commun <- OR_AIC[
  OR_AIC$Variable %in% variables_communes,
]

OR_AIC_commun[, 2:4] <- round(
  OR_AIC_commun[, 2:4], 3
)

OR_AIC_commun$p_value <- signif(
  OR_AIC_commun$p_value, 3
)

print(OR_AIC_commun, row.names = FALSE)

# ==========================================
# INTERACTION HbA1c x DIAGNOSTIC
# Exploration des effectifs
# ==========================================

# Tableau : diagnostic principal x mesure HbA1c
tab_interaction <- table(
  train$diag_1_grp,
  train$A1C_tested
)

print(tab_interaction)

# Taux de réhospitalisation selon les deux variables
taux_interaction <- aggregate(
  as.numeric(train$y == "Yes"),
  by = list(
    Diagnostic = train$diag_1_grp,
    A1C_tested = train$A1C_tested
  ),
  FUN = mean
)

names(taux_interaction)[3] <- "Taux_readmission"

taux_interaction$Taux_readmission <-
  round(100 * taux_interaction$Taux_readmission, 2)

print(taux_interaction)

# ==========================================
# Test INTERACTION HbA1c x DIAGNOSTIC
# ==========================================

# exclusion de la catégorie très rare Missing
train_inter <- subset(
  train_log,
  diag_1_grp != "Missing"
)

# Supprimer les niveaux inutilisés
train_inter$diag_1_grp <- droplevels(train_inter$diag_1_grp)

# Réintroduire A1C_tested
train_inter$A1C_tested <- train$A1C_tested[
  train$diag_1_grp != "Missing"
]

# Modèle sans interaction
m0 <- glm(
  y ~ time_in_hospital +
    number_inpatient +
    number_diagnoses +
    diabetesMed +
    discharge +
    A1C_tested +
    diag_1_grp,
  data = train_inter,
  family = binomial
)

# Modèle avec interaction
m1 <- glm(
  y ~ time_in_hospital +
    number_inpatient +
    number_diagnoses +
    diabetesMed +
    discharge +
    A1C_tested * diag_1_grp,
  data = train_inter,
  family = binomial
)

# Comparaison par test du rapport de vraisemblance
anova(m0, m1, test = "Chisq")

# Comparaison AIC / BIC
data.frame(
  Modele = c("Sans interaction", "Avec interaction"),
  AIC = c(AIC(m0), AIC(m1)),
  BIC = c(BIC(m0), BIC(m1))
)

# ==========================================
# FOREST PLOT DES OR (MODELE BIC)
# ==========================================

library(ggplot2)

# Copier les résultats déjà calculés
forest_data <- OR_BIC

# Libellés plus lisibles pour le rapport
noms <- c(
  "time_in_hospital" = "Durée du séjour (+1 jour)",
  "number_inpatient" = "Hospitalisations antérieures (+1)",
  "number_diagnoses" = "Nombre de diagnostics (+1)",
  "diabetesMedYes" = "Traitement antidiabétique : oui",
  "dischargeCare facility" = "Sortie : établissement de soins",
  "dischargeHome with care" = "Sortie : domicile avec soins",
  "dischargeMissing" = "Sortie : information manquante",
  "dischargeOther" = "Sortie : autre"
)

forest_data$Libelle <- unname(noms[forest_data$Variable])

# Définir l'ordre d'affichage
forest_data$Libelle <- factor(
  forest_data$Libelle,
  levels = rev(unname(noms))
)

# Graphique
p_forest <- ggplot(
  forest_data,
  aes(x = OR, y = Libelle)
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_errorbarh(
    aes(xmin = IC_inf, xmax = IC_sup),
    height = 0.18,
    linewidth = 0.6
  ) +
  geom_point(
    size = 2.5,
    color = "#21618C"
  ) +
  scale_x_log10() +
  labs(
    title = "Régression logistique - modèle BIC",
    subtitle = "Odds ratios ajustés et intervalles de confiance à 95 %",
    x = "Odds ratio (échelle logarithmique)",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

print(p_forest)

# Enregistrement
ggsave(
  "figures/forest_plot_BIC.pdf",
  plot = p_forest,
  width = 9,
  height = 5,
  units = "in"
)

# ==========================================
# Comparaison descriptive AIC / BIC
# Sur l'échantillon d'apprentissage
# ==========================================

library(pROC)

# Probabilités prédites
p_AIC <- predict(modele_AIC, type = "response")
p_BIC <- predict(modele_BIC, type = "response")

# Courbes ROC
roc_AIC <- roc(
  response = train_log$y,
  predictor = p_AIC,
  levels = c("No", "Yes"),
  direction = "<",
  quiet = TRUE
)

roc_BIC <- roc(
  response = train_log$y,
  predictor = p_BIC,
  levels = c("No", "Yes"),
  direction = "<",
  quiet = TRUE
)

# AUC
cat("AUC AIC :", as.numeric(auc(roc_AIC)), "\n")
cat("AUC BIC :", as.numeric(auc(roc_BIC)), "\n")