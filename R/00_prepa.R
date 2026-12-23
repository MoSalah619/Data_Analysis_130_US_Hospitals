# ==========================================
# PROJET MSDC - ETAPE 0
# Préparation des données
# ==========================================

rm(list = ls())

graine <- 2026

set.seed(graine)

#Dossier des données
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

# ==========================================
# Import
# ==========================================

#Les valeurs manquantes sont codées "?" dans le fichier UCI
diab <- read.csv(fichier_data, na.strings = c("?", ""), stringsAsFactors = FALSE)

cat("Dimensions brutes :", dim(diab), "\n")

noter("0. Données brutes", diab)

# ==========================================
# Table de correspondance des identifiants
# ==========================================

#Lecture des 3 tables du fichier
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

print(names(ids))

# ==========================================
# Filtres sur les individus
# ==========================================

diab <- diab[diab$gender %in% c("Female", "Male"), ]

noter("1. Sexe valide", diab)

diab <- diab[order(diab$patient_nbr, diab$encounter_id), ]
diab <- diab[!duplicated(diab$patient_nbr), ]

noter("2. Premier séjour par patient", diab)

print(ids$discharge_disposition_id[ids$discharge_disposition_id$id %in% c(11, 13, 14, 19, 20, 21), ])

diab <- diab[!(diab$discharge_disposition_id %in% c(11, 13, 14, 19, 20, 21)), ]

noter("3. Hors décès / soins palliatifs", diab)

# ==========================================
# Variable réponse
# ==========================================

diab$readmitted3 <- factor(diab$readmitted, levels = c("NO", ">30", "<30"))

diab$y <- factor(ifelse(diab$readmitted == "<30", "Yes", "No"),
                 levels = c("No", "Yes"))

diab$readmitted <- NULL

cat("\nRéponse y (réadmission < 30 jours) :\n")
print(table(diab$y)); print(round(prop.table(table(diab$y)), 3))

set.seed(graine)

idx_oui <- which(diab$y == "Yes")
idx_non <- which(diab$y == "No")

idx_train <- sort(c(sample(idx_oui, round(0.7 * length(idx_oui))),
                    sample(idx_non, round(0.7 * length(idx_non)))))

# ==========================================
# Variables d'admission : libellés + regroupements
# ==========================================

#Codes signifiant inconnu -> NA
codes_manquants <- function(table_id) {
  table_id$id[grepl("NULL|Not Available|Not Mapped|Unknown|Invalid",
                    table_id$description, ignore.case = TRUE)]
}

#Type d'admission
na_adm <- codes_manquants(ids$admission_type_id)

diab$admission_type <- with(diab, ifelse(admission_type_id %in% na_adm, NA,
                        ifelse(admission_type_id == 1, "Emergency",
                        ifelse(admission_type_id == 2, "Urgent",
                        ifelse(admission_type_id == 3, "Elective", "Other")))))

#Mode de sortie
na_dis <- codes_manquants(ids$discharge_disposition_id)

diab$discharge <- with(diab, ifelse(discharge_disposition_id %in% na_dis, NA,
                   ifelse(discharge_disposition_id == 1, "Home",
                   ifelse(discharge_disposition_id %in% c(6, 8), "Home with care",
                   ifelse(discharge_disposition_id %in% c(3, 4, 5, 15, 22, 23, 24, 27, 28, 29, 30),
                          "Care facility", "Other")))))

#Provenance
na_src <- codes_manquants(ids$admission_source_id)

diab$admission_source <- with(diab, ifelse(admission_source_id %in% na_src, NA,
                          ifelse(admission_source_id == 7, "Emergency room",
                          ifelse(admission_source_id %in% c(1, 2, 3), "Referral",
                          ifelse(admission_source_id %in% c(4, 5, 6, 10, 18, 22, 25, 26),
                                 "Transfer", "Other")))))

diab$admission_type_id <- diab$discharge_disposition_id <- diab$admission_source_id <- NULL

# ==========================================
# Diagnostics : regroupement des codes CIM-9
# ==========================================

groupe_cim9 <- function(code) {
  out <- rep("Other", length(code))
  out[is.na(code)] <- NA
  num <- suppressWarnings(as.numeric(code))   # codes V.. et E.. -> NA -> "Other"
  out[!is.na(num) & ((num >= 390 & num <= 459) | floor(num) == 785)] <- "Circulatory"
  out[!is.na(num) & ((num >= 460 & num <= 519) | floor(num) == 786)] <- "Respiratory"
  out[!is.na(num) & ((num >= 520 & num <= 579) | floor(num) == 787)] <- "Digestive"
  out[!is.na(num) & floor(num) == 250]                               <- "Diabetes"
  out[!is.na(num) & (num >= 800 & num <= 999)]                       <- "Injury"
  out[!is.na(num) & (num >= 710 & num <= 739)]                       <- "Musculoskeletal"
  out[!is.na(num) & ((num >= 580 & num <= 629) | floor(num) == 788)] <- "Genitourinary"
  out[!is.na(num) & (num >= 140 & num <= 239)]                       <- "Neoplasms"
  out
}

for (d in c("diag_1", "diag_2", "diag_3")) {
  diab[[paste0(d, "_grp")]] <- groupe_cim9(diab[[d]])
}

#Codes détaillés gardés pour les tests
for (d in c("diag_1", "diag_2", "diag_3")) {
  diab[[paste0(d, "_code3")]] <- substr(diab[[d]], 1, 3)
  diab[[d]] <- NULL
}

cat("\nFamilles de diag_1 :\n"); print(sort(table(diab$diag_1_grp, useNA = "ifany"), decreasing = TRUE))

# ==========================================
# Autres variables qualitatives
# ==========================================

diab$age <- factor(diab$age, levels = paste0("[", seq(0, 90, 10), "-", seq(10, 100, 10), ")"),
                   ordered = TRUE)

#Spécialité médicale
top_spe <- names(sort(table(diab$medical_specialty[idx_train]), decreasing = TRUE))[1:10]

diab$medical_specialty <- ifelse(is.na(diab$medical_specialty), NA,
                          ifelse(diab$medical_specialty %in% top_spe,
                                 diab$medical_specialty, "Other"))

#Analyses : None = non mesuré
for (v in c("A1Cresult", "max_glu_serum")) {
  diab[[v]][is.na(diab[[v]])] <- "None"
}

diab$A1C_tested <- factor(ifelse(diab$A1Cresult == "None", "No", "Yes"))

# ==========================================
# Médicaments
# ==========================================

meds <- c("metformin", "repaglinide", "nateglinide", "chlorpropamide", "glimepiride",
          "acetohexamide", "glipizide", "glyburide", "tolbutamide", "pioglitazone",
          "rosiglitazone", "acarbose", "miglitol", "troglitazone", "tolazamide",
          "examide", "citoglipton", "insulin", "glyburide.metformin",
          "glipizide.metformin", "glimepiride.pioglitazone",
          "metformin.rosiglitazone", "metformin.pioglitazone")

meds <- intersect(meds, names(diab))   # read.csv remplace "-" par "." dans les noms

#Nombre de médicaments dont la dose a changé pendant le séjour
diab$n_med_change <- rowSums(sapply(diab[meds], function(x) x %in% c("Up", "Down")))

#Suppression des médicaments quasi constants
part_no <- sapply(diab[idx_train, meds], function(x) mean(x == "No"))
meds_rares <- names(part_no)[part_no > 0.99]

cat("\nMédicaments supprimés (> 99 % de 'No') :", meds_rares, "\n")

diab[meds_rares] <- NULL
meds_gardes <- setdiff(meds, meds_rares)

# ==========================================
# Variables retirées et typage final
# ==========================================

#Retrait de weight
taux_na_initial <- round(100 * colMeans(is.na(diab)), 1)

cat("\nTaux de NA (%) :\n"); print(taux_na_initial[taux_na_initial > 0])

diab$weight <- NULL

num_vars <- c("time_in_hospital", "num_lab_procedures", "num_procedures",
              "num_medications", "number_outpatient", "number_emergency",
              "number_inpatient", "number_diagnoses", "n_med_change")

for (v in num_vars) diab[[v]] <- as.integer(diab[[v]])

quali_vars <- setdiff(
  names(diab),
  c(num_vars, "encounter_id", "patient_nbr", "age", "y")
)

for (v in quali_vars) diab[[v]] <- factor(diab[[v]])

#Niveaux de référence lisibles
diab$A1Cresult     <- relevel(diab$A1Cresult, ref = "None")
diab$max_glu_serum <- relevel(diab$max_glu_serum, ref = "None")

rownames(diab) <- NULL

noter("4. Jeu préparé", diab)

str(diab)

# ==========================================
# Découpage apprentissage / test
# ==========================================

train <- diab[idx_train, ]
test  <- diab[-idx_train, ]

cat("\nApprentissage :", nrow(train), "| Test :", nrow(test), "\n")

cat("Part de réadmissions < 30 j : train =", round(mean(train$y == "Yes"), 4),
    "| test =", round(mean(test$y == "Yes"), 4), "\n")

#Sous-échantillon stratifié de 10 000 patients de l'apprentissage
set.seed(graine)

n_sub <- min(10000, nrow(train))
t_oui <- which(train$y == "Yes"); t_non <- which(train$y == "No")
n_oui <- round(n_sub * length(t_oui) / nrow(train))
sub10k <- train[sort(c(sample(t_oui, n_oui), sample(t_non, n_sub - n_oui))), ]

# ==========================================
# Sauvegarde
# ==========================================

saveRDS(diab,   file.path(chemin_data, "diab_prep.rds"))
saveRDS(train,  file.path(chemin_data, "train.rds"))
saveRDS(test,   file.path(chemin_data, "test.rds"))
saveRDS(sub10k, file.path(chemin_data, "sub10k.rds"))

saveRDS(list(journal = journal, taux_na_initial = taux_na_initial,
             meds_rares = meds_rares, meds_gardes = meds_gardes,
             num_vars = num_vars, graine = graine),
        file.path(chemin_data, "prepa_log.rds"))

cat("\nEffectifs à chaque étape :\n"); print(journal)
cat(
  "\nFichiers écrits dans",
  chemin_data,
  ": diab_prep.rds, train.rds, test.rds, sub10k.rds, prepa_log.rds\n"
)
