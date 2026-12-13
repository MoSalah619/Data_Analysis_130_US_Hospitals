###############################################################################
# Projet MSDC - Étape 0 : préparation des données
# Données : UCI Diabetes 130-US hospitals for years 1999-2008 (id 296)
#
# À lancer depuis la racine du projet RStudio (là où est le .Rproj).
# Entrées  : Data/diabetic_data.csv, Data/IDs_mapping.csv
# Sorties  : Data/diab_prep.rds  (jeu nettoyé complet, NA conservés)
#            Data/train.rds, Data/test.rds (découpage 70/30 stratifié sur y)
#            Data/sub10k.rds     (sous-échantillon stratifié de l'apprentissage,
#                                 pour les méthodes lourdes : ACM, mice, bnlearn...)
#            Data/prepa_log.rds  (effectifs à chaque étape, pour le mémoire)
#
# Uniquement du R de base : aucun package à installer pour cette étape.
###############################################################################

rm(list = ls())
graine <- 2026
set.seed(graine)

# Dossier des données : "Data" si on est à la racine du projet,
# "." si le répertoire de travail est déjà Data/ (cas fréquent dans RStudio).
chemin_data <- if (file.exists(file.path("Data", "diabetic_data.csv"))) "Data" else "."
fichier_data <- file.path(chemin_data, "diabetic_data.csv")
fichier_ids  <- file.path(chemin_data, "IDs_mapping.csv")
if (!file.exists(fichier_data) || !file.exists(fichier_ids)) {
  stop("CSV introuvables. Répertoire de travail actuel : ", getwd(),
       "\nOuvre le .Rproj (ou Session > Set Working Directory) pour te placer à la racine du projet.")
}

journal <- data.frame(etape = character(), n_lignes = integer(),
                      n_patients = integer(), stringsAsFactors = FALSE)
noter <- function(etape, d) {
  journal[nrow(journal) + 1, ] <<- list(etape, nrow(d), length(unique(d$patient_nbr)))
  cat(sprintf("%-55s : %6d séjours, %6d patients\n",
              etape, nrow(d), length(unique(d$patient_nbr))))
}

# -----------------------------------------------------------------------------
# 1. Import
# -----------------------------------------------------------------------------
# Les valeurs manquantes sont codées "?" dans le fichier UCI.
diab <- read.csv(fichier_data, na.strings = c("?", ""), stringsAsFactors = FALSE)
cat("Dimensions brutes :", dim(diab), "\n")
noter("0. Données brutes", diab)

# -----------------------------------------------------------------------------
# 2. Table de correspondance des identifiants (IDs_mapping.csv)
# -----------------------------------------------------------------------------
# Le fichier contient 3 petites tables les unes sous les autres, séparées par
# une ligne vide (ou ","). Chaque table commence par "<nom>_id,description".
lire_mapping <- function(fichier) {
  lignes <- readLines(fichier, warn = FALSE)
  lignes <- trimws(lignes)
  debuts <- grep("_id,description$", lignes)
  res <- list()
  for (k in seq_along(debuts)) {
    nom <- sub(",description$", "", lignes[debuts[k]])
    fin <- if (k < length(debuts)) debuts[k + 1] - 1 else length(lignes)
    bloc <- lignes[(debuts[k] + 1):fin]
    bloc <- bloc[bloc != "" & bloc != ","]
    id   <- as.integer(sub(",.*$", "", bloc))
    desc <- sub("^[^,]*,", "", bloc)
    desc <- gsub('^"|"$', "", desc)
    res[[nom]] <- data.frame(id = id, description = desc, stringsAsFactors = FALSE)
  }
  res
}
ids <- lire_mapping(fichier_ids)
print(names(ids))   # admission_type_id, discharge_disposition_id, admission_source_id

# -----------------------------------------------------------------------------
# 3. Filtres sur les individus
# -----------------------------------------------------------------------------
# 3a. Sexe invalide (quelques lignes "Unknown/Invalid")
diab <- diab[diab$gender %in% c("Female", "Male"), ]
noter("1. Sexe valide", diab)

# 3b. Un seul séjour par patient : le premier (encounter_id le plus petit),
#     pour avoir des observations indépendantes.
diab <- diab[order(diab$patient_nbr, diab$encounter_id), ]
diab <- diab[!duplicated(diab$patient_nbr), ]
noter("2. Premier séjour par patient", diab)

# 3c. Retrait des sorties par décès ou en soins palliatifs (ces patients ne
#     peuvent pas être réhospitalisés). Codes d'après IDs_mapping.csv :
#     11 = Expired, 13/14 = Hospice, 19/20/21 = Expired (home / medical facility / unknown)
print(ids$discharge_disposition_id[ids$discharge_disposition_id$id %in% c(11, 13, 14, 19, 20, 21), ])
diab <- diab[!(diab$discharge_disposition_id %in% c(11, 13, 14, 19, 20, 21)), ]
noter("3. Hors décès / soins palliatifs", diab)

# -----------------------------------------------------------------------------
# 4. Variable réponse
# -----------------------------------------------------------------------------
diab$readmitted3 <- factor(diab$readmitted, levels = c("NO", ">30", "<30"))
diab$y <- factor(ifelse(diab$readmitted == "<30", "Oui", "Non"),
                 levels = c("Non", "Oui"))
diab$readmitted <- NULL
cat("\nRéponse y (réadmission < 30 jours) :\n")
print(table(diab$y)); print(round(prop.table(table(diab$y)), 3))

# 4b. Tirage des indices apprentissage / test (70/30 stratifié sur y) dès
#     maintenant : les regroupements qui dépendent des fréquences observées
#     (top 10 des spécialités, médicaments quasi constants) sont appris sur
#     l'apprentissage seulement, pour ne rien emprunter au test.
#     Plus aucune ligne n'est retirée après ce point, donc les indices restent valables.
set.seed(graine)
idx_oui <- which(diab$y == "Oui")
idx_non <- which(diab$y == "Non")
idx_train <- sort(c(sample(idx_oui, round(0.7 * length(idx_oui))),
                    sample(idx_non, round(0.7 * length(idx_non)))))

# -----------------------------------------------------------------------------
# 5. Variables d'admission : libellés + regroupements
# -----------------------------------------------------------------------------
# Attention : certains codes sont en fait des valeurs manquantes "cachées"
# ("NULL", "Not Available", "Not Mapped", "Unknown/Invalid"). On les passe en NA
# pour qu'elles soient traitées à l'étape 1 (données manquantes).
codes_manquants <- function(table_id) {
  table_id$id[grepl("NULL|Not Available|Not Mapped|Unknown|Invalid",
                    table_id$description, ignore.case = TRUE)]
}

# Type d'admission
na_adm <- codes_manquants(ids$admission_type_id)
diab$admission_type <- with(diab, ifelse(admission_type_id %in% na_adm, NA,
                        ifelse(admission_type_id == 1, "Urgence",
                        ifelse(admission_type_id == 2, "Urgent (non vital)",
                        ifelse(admission_type_id == 3, "Programmée", "Autre")))))

# Mode de sortie
na_dis <- codes_manquants(ids$discharge_disposition_id)
diab$discharge <- with(diab, ifelse(discharge_disposition_id %in% na_dis, NA,
                   ifelse(discharge_disposition_id == 1, "Domicile",
                   ifelse(discharge_disposition_id %in% c(6, 8), "Domicile avec soins",
                   ifelse(discharge_disposition_id %in% c(3, 4, 5, 15, 22, 23, 24, 27, 28, 29, 30),
                          "Établissement de soins", "Autre")))))

# Provenance
na_src <- codes_manquants(ids$admission_source_id)
diab$admission_source <- with(diab, ifelse(admission_source_id %in% na_src, NA,
                          ifelse(admission_source_id == 7, "Urgences",
                          ifelse(admission_source_id %in% c(1, 2, 3), "Adressé par un médecin",
                          ifelse(admission_source_id %in% c(4, 5, 6, 10, 18, 22, 25, 26),
                                 "Transfert", "Autre")))))

diab$admission_type_id <- diab$discharge_disposition_id <- diab$admission_source_id <- NULL

# -----------------------------------------------------------------------------
# 6. Diagnostics : regroupement des codes CIM-9 (Strack et al., 2014)
# -----------------------------------------------------------------------------
groupe_cim9 <- function(code) {
  out <- rep("Autre", length(code))
  out[is.na(code)] <- NA
  num <- suppressWarnings(as.numeric(code))   # codes V.. et E.. -> NA -> "Autre"
  out[!is.na(num) & ((num >= 390 & num <= 459) | floor(num) == 785)] <- "Circulatoire"
  out[!is.na(num) & ((num >= 460 & num <= 519) | floor(num) == 786)] <- "Respiratoire"
  out[!is.na(num) & ((num >= 520 & num <= 579) | floor(num) == 787)] <- "Digestif"
  out[!is.na(num) & floor(num) == 250]                               <- "Diabète"
  out[!is.na(num) & (num >= 800 & num <= 999)]                       <- "Blessure"
  out[!is.na(num) & (num >= 710 & num <= 739)]                       <- "Musculo-squelettique"
  out[!is.na(num) & ((num >= 580 & num <= 629) | floor(num) == 788)] <- "Génito-urinaire"
  out[!is.na(num) & (num >= 140 & num <= 239)]                       <- "Néoplasme"
  out
}
for (d in c("diag_1", "diag_2", "diag_3")) {
  diab[[paste0(d, "_grp")]] <- groupe_cim9(diab[[d]])
}
# Les codes détaillés (3 premiers caractères) sont gardés pour les tests multiples (étape 3).
for (d in c("diag_1", "diag_2", "diag_3")) {
  diab[[paste0(d, "_code3")]] <- substr(diab[[d]], 1, 3)
  diab[[d]] <- NULL
}
cat("\nFamilles de diag_1 :\n"); print(sort(table(diab$diag_1_grp, useNA = "ifany"), decreasing = TRUE))

# -----------------------------------------------------------------------------
# 7. Autres variables qualitatives
# -----------------------------------------------------------------------------
# Âge : tranches de 10 ans -> facteur ordonné
diab$age <- factor(diab$age, levels = paste0("[", seq(0, 90, 10), "-", seq(10, 100, 10), ")"),
                   ordered = TRUE)

# Spécialité médicale : on garde les 10 plus fréquentes (dans l'apprentissage), le reste -> "Autre".
# Les NA sont conservés (traités à l'étape 1).
top_spe <- names(sort(table(diab$medical_specialty[idx_train]), decreasing = TRUE))[1:10]   # appris sur l'apprentissage
diab$medical_specialty <- ifelse(is.na(diab$medical_specialty), NA,
                          ifelse(diab$medical_specialty %in% top_spe,
                                 diab$medical_specialty, "Autre"))

# Analyses : "None" = non mesuré. Ce n'est PAS une valeur manquante mais une
# information (question secondaire sur l'HbA1c). Dans certaines versions du
# fichier, "None" est lu comme vide -> on le remet.
for (v in c("A1Cresult", "max_glu_serum")) {
  diab[[v]][is.na(diab[[v]]) | diab[[v]] == "None"] <- "Non mesuré"
}
diab$A1C_mesure <- factor(ifelse(diab$A1Cresult == "Non mesuré", "Non", "Oui"))

# -----------------------------------------------------------------------------
# 8. Médicaments
# -----------------------------------------------------------------------------
meds <- c("metformin", "repaglinide", "nateglinide", "chlorpropamide", "glimepiride",
          "acetohexamide", "glipizide", "glyburide", "tolbutamide", "pioglitazone",
          "rosiglitazone", "acarbose", "miglitol", "troglitazone", "tolazamide",
          "examide", "citoglipton", "insulin", "glyburide.metformin",
          "glipizide.metformin", "glimepiride.pioglitazone",
          "metformin.rosiglitazone", "metformin.pioglitazone")
meds <- intersect(meds, names(diab))   # read.csv remplace "-" par "." dans les noms
# Nombre de médicaments dont la dose a changé pendant le séjour
diab$n_med_change <- rowSums(sapply(diab[meds], function(x) x %in% c("Up", "Down")))
# Suppression des médicaments quasi constants (> 99 % de "No")
part_no <- sapply(diab[idx_train, meds], function(x) mean(x == "No"))   # appris sur l'apprentissage
meds_rares <- names(part_no)[part_no > 0.99]
cat("\nMédicaments supprimés (> 99 % de 'No') :", meds_rares, "\n")
diab[meds_rares] <- NULL
meds_gardes <- setdiff(meds, meds_rares)

# -----------------------------------------------------------------------------
# 9. Variables retirées et typage final
# -----------------------------------------------------------------------------
# weight : ~97 % de manquants -> retiré de l'analyse, mais son taux est noté
# pour le mémoire. payer_code et medical_specialty : NA conservés pour l'étape 1.
taux_na_initial <- round(100 * colMeans(is.na(diab)), 1)
cat("\nTaux de NA (%) :\n"); print(taux_na_initial[taux_na_initial > 0])
diab$weight <- NULL

num_vars <- c("time_in_hospital", "num_lab_procedures", "num_procedures",
              "num_medications", "number_outpatient", "number_emergency",
              "number_inpatient", "number_diagnoses", "n_med_change")
for (v in num_vars) diab[[v]] <- as.integer(diab[[v]])

quali_vars <- setdiff(names(diab), c(num_vars, "encounter_id", "patient_nbr", "age", "y"))
for (v in quali_vars) diab[[v]] <- factor(diab[[v]])
# niveaux de référence lisibles
diab$A1Cresult     <- relevel(diab$A1Cresult, ref = "Non mesuré")
diab$max_glu_serum <- relevel(diab$max_glu_serum, ref = "Non mesuré")

rownames(diab) <- NULL
noter("4. Jeu préparé", diab)
str(diab)

# -----------------------------------------------------------------------------
# 10. Découpage apprentissage / test (70/30, stratifié sur y, graine fixe)
# -----------------------------------------------------------------------------
# (idx_train a été tiré à la section 4b, juste après la création de y)
train <- diab[idx_train, ]
test  <- diab[-idx_train, ]
cat("\nApprentissage :", nrow(train), "| Test :", nrow(test), "\n")
cat("Part de réadmissions < 30 j : train =", round(mean(train$y == "Oui"), 4),
    "| test =", round(mean(test$y == "Oui"), 4), "\n")

# Sous-échantillon stratifié de 10 000 patients de l'apprentissage
set.seed(graine)
n_sub <- min(10000, nrow(train))
t_oui <- which(train$y == "Oui"); t_non <- which(train$y == "Non")
n_oui <- round(n_sub * length(t_oui) / nrow(train))
sub10k <- train[sort(c(sample(t_oui, n_oui), sample(t_non, n_sub - n_oui))), ]

# -----------------------------------------------------------------------------
# 11. Sauvegarde
# -----------------------------------------------------------------------------
saveRDS(diab,   file.path(chemin_data, "diab_prep.rds"))
saveRDS(train,  file.path(chemin_data, "train.rds"))
saveRDS(test,   file.path(chemin_data, "test.rds"))
saveRDS(sub10k, file.path(chemin_data, "sub10k.rds"))
saveRDS(list(journal = journal, taux_na_initial = taux_na_initial,
             meds_rares = meds_rares, meds_gardes = meds_gardes,
             num_vars = num_vars, graine = graine),
        file.path(chemin_data, "prepa_log.rds"))

cat("\nEffectifs à chaque étape :\n"); print(journal)
cat("\nFichiers écrits dans", chemin_data, ": diab_prep.rds, train.rds, test.rds, sub10k.rds, prepa_log.rds\n")
