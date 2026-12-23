# =====================================
# MSDC - Exploration des données finales
# =====================================

library(ggplot2)

# Chargement
train <- readRDS("Data/train_na.rds")
test <- readRDS("Data/test_na.rds")

dim(train)
dim(test)

# Noms et types des variables
str(train)

# Distribution de la variable cible
table(train$y)
prop.table(table(train$y))

# Valeurs manquantes restantes
sort(colSums(is.na(train)), decreasing = TRUE)

# Vérifier que train et test ont les mêmes colonnes
identical(names(train), names(test))

# ==========================================
# PARTIE 1
# Identification des variables explicatives
# ==========================================

# Variables à exclure des tests principaux
exclure <- c(
  "encounter_id",
  "patient_nbr",
  "readmitted3",
  "y",
  "diag_1_code3",
  "diag_2_code3",
  "diag_3_code3",
  "A1C_tested"
)

# Variables explicatives principales
X <- train[, !names(train) %in% exclure]

# Identification des variables quantitatives
vars_quanti <- names(X)[sapply(X, is.numeric)]

# Identification des variables qualitatives
vars_quali <- names(X)[sapply(X, is.factor)]

cat("Nombre de variables explicatives :", ncol(X), "\n")

cat("\nVariables quantitatives :\n")
print(vars_quanti)

cat("\nVariables qualitatives :\n")
print(vars_quali)

# Vérification : nombre de modalités des variables qualitatives
cat("\nNombre de modalités par variable qualitative :\n")
print(sapply(X[vars_quali], nlevels))

# ==========================================
# PARTIE 2
# Tests univariés et p-values brutes
# ==========================================

# Welch pour les variables quantitatives
p_quanti <- sapply(vars_quanti, function(v) {
  t.test(train[[v]] ~ train$y)$p.value
})

# Chi-deux pour les variables qualitatives
p_quali <- sapply(vars_quali, function(v) {
  tab <- table(train[[v]], train$y)
  
  test <- suppressWarnings(chisq.test(tab))
  
  test$p.value
})

#Regrouper les résultats
resultats_tests <- data.frame(
  variable = c(vars_quanti, vars_quali),
  type = c(rep("Quantitative", length(vars_quanti)),
           rep("Qualitative", length(vars_quali))),
  p_value = c(unname(p_quanti), unname(p_quali))
)

#Trier par p-value croissante
resultats_tests <- resultats_tests[
  order(resultats_tests$p_value),
]

rownames(resultats_tests) <- NULL

#Afficher les résultats
print(resultats_tests, row.names = FALSE)

#Vérifier les conditions du Chi-deux
controle_chi2 <- sapply(vars_quali, function(v) {
  tab <- table(train[[v]], train$y)
  attendu <- suppressWarnings(chisq.test(tab)$expected)
  
  c(
    effectif_min = min(attendu),
    pct_attendu_inf_5 = mean(attendu < 5) * 100
  )
})

print(round(t(controle_chi2), 2))

# ==========================================
# ETAPE 3 - PARTIE 3
# Corrections des tests multiples
# ==========================================

set.seed(2026)

# Variables dont le Chi-deux classique
# présente des effectifs théoriques insuffisants

vars_chi2_sim <- c(
  "payer_code",
  "repaglinide",
  "admission_source",
  "diag_1_grp"
)

#Recalcul des p-values par Monte-Carlo

p_simulees <- sapply(vars_chi2_sim, function(v) {
  
  tab <- table(train[[v]], train$y)
  
  chisq.test(
    tab,
    simulate.p.value = TRUE,
    B = 19999
  )$p.value
  
})

cat("P-values obtenues par simulation :\n")
print(p_simulees)


#Remplacer les anciennes p-values

for (v in vars_chi2_sim) {
  resultats_tests$p_value[
    resultats_tests$variable == v
  ] <- p_simulees[v]
}


#Corrections pour tests multiples

resultats_tests$p_bonferroni <- p.adjust(
  resultats_tests$p_value,
  method = "bonferroni"
)

resultats_tests$p_holm <- p.adjust(
  resultats_tests$p_value,
  method = "holm"
)

resultats_tests$p_BH <- p.adjust(
  resultats_tests$p_value,
  method = "BH"
)


#Variables significatives au seuil de 5 %

alpha <- 0.05

resultats_tests$sig_brut <- resultats_tests$p_value < alpha

resultats_tests$sig_bonferroni <-
  resultats_tests$p_bonferroni < alpha

resultats_tests$sig_holm <-
  resultats_tests$p_holm < alpha

resultats_tests$sig_BH <-
  resultats_tests$p_BH < alpha


#Trier les résultats

resultats_tests <- resultats_tests[
  order(resultats_tests$p_value),
]

rownames(resultats_tests) <- NULL


#Tableau des p-values ajustées

print(
  resultats_tests[
    , c(
      "variable",
      "p_value",
      "p_bonferroni",
      "p_holm",
      "p_BH"
    )
  ],
  row.names = FALSE
)


# Nombre de variables significatives
# selon chaque méthode

nb_significatifs <- colSums(
  resultats_tests[
    , c(
      "sig_brut",
      "sig_bonferroni",
      "sig_holm",
      "sig_BH"
    )
  ]
)

cat("\nNombre de variables significatives :\n")
print(nb_significatifs)


# Variables retenues par BH

cat("\nVariables significatives après BH :\n")

print(
  resultats_tests$variable[
    resultats_tests$sig_BH
  ]
)

# ==========================================
# ETAPE 3 - PARTIE 4A
# Tailles d'effet des variables quantitatives
# ==========================================

effets_quanti <- do.call(rbind, lapply(vars_quanti, function(v) {
  
  # Valeurs par groupe
  x_no <- train[[v]][train$y == "No"]
  x_yes <- train[[v]][train$y == "Yes"]
  
  # Test de Welch
  test <- t.test(x_yes, x_no)
  
  data.frame(
    variable = v,
    moyenne_non = mean(x_no),
    moyenne_oui = mean(x_yes),
    difference = mean(x_yes) - mean(x_no),
    IC_inf = test$conf.int[1],
    IC_sup = test$conf.int[2],
    p_BH = resultats_tests$p_BH[
      resultats_tests$variable == v
    ]
  )
  
}))

# Arrondir pour l'affichage
effets_quanti[, 2:6] <- round(effets_quanti[, 2:6], 3)

print(effets_quanti, row.names = FALSE)

# ==========================================
# Histogrammes des p-values — version épurée
# ==========================================

#Données pour l'histogramme : p-values brutes et ajustées par BH
donnees_hist <- rbind(
  data.frame(p_value = resultats_tests$p_value, Methode = "p-values brutes"),
  data.frame(p_value = resultats_tests$p_BH, Methode = "p-values ajustées (BH)")
)

p_hist <- ggplot(
  donnees_hist,
  aes(x = p_value)
) +
  geom_histogram(
    breaks = seq(0, 1, by = 0.05),
    fill = "#21618C",
    color = "white"
  ) +
  geom_vline(
    xintercept = 0.05,
    linetype = "dashed",
    color = "#C0392B",
    linewidth = 0.7
  ) +
  facet_wrap(~ Methode, nrow = 1) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "p-value",
    y = "Nombre de variables"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(p_hist)

ggsave(
  "figures/histogrammes_pvalues.pdf",
  plot = p_hist,
  width = 8,
  height = 3.2,
  units = "in"
)
