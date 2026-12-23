# ==========================================
# PROJET MSDC - ETAPE 1
# Données manquantes
# ==========================================

rm(list = ls())

library(VIM)
library(FactoMineR)
library(missMDA)
library(mice)

graine <- 2026

set.seed(graine)

chemin_data <- if (file.exists(file.path("Data", "train.rds"))) "Data" else "."

dir.create("figures", showWarnings = FALSE)

fig <- function(nom, w = 1000, h = 700) png(file.path("figures", nom), width = w, height = h, res = 110)

train  <- readRDS(file.path(chemin_data, "train.rds"))
test   <- readRDS(file.path(chemin_data, "test.rds"))
sub10k <- readRDS(file.path(chemin_data, "sub10k.rds"))

#Codes CIM-9 détaillés non imputés
vars_code3 <- grep("_code3$", names(train), value = TRUE)

# ==========================================
# Taux de valeurs manquantes
# ==========================================

taux_na <- sort(round(100 * colMeans(is.na(train[, setdiff(names(train), vars_code3)])), 2),
                decreasing = TRUE)

taux_na <- taux_na[taux_na > 0]
var_na  <- names(taux_na)

cat("Variables avec des NA (% sur l'apprentissage) :\n"); print(taux_na)

cat("\nPatients avec au moins un NA :",
    round(100 * mean(rowSums(is.na(train[, var_na])) > 0), 1), "%\n")

# ==========================================
# Visualisation
# ==========================================

noms_courts <- c(medical_specialty = "specialite", payer_code = "payeur",
                 admission_type = "type_adm", admission_source = "source_adm",
                 discharge = "sortie", race = "race", diag_3_grp = "diag3",
                 diag_2_grp = "diag2", diag_1_grp = "diag1")

d_aggr <- train[, var_na]

names(d_aggr) <- ifelse(names(d_aggr) %in% names(noms_courts), noms_courts[names(d_aggr)], names(d_aggr))

fig("01_aggr.png", 1300, 750)

res.aggr <- aggr(d_aggr, numbers = FALSE, sortVars = TRUE, prop = TRUE,
                 cex.axis = 0.8, gap = 2, oma = c(7, 5, 2, 2),
                 ylab = c("Proportion de NA", "Combinaisons de NA"))

dev.off()

print(res.aggr$missings)

fig("01_matrixplot.png", 1200, 700)

matrixplot(sub10k[order(sub10k$y), c("y", var_na)], cex.axis = 0.6)

dev.off()

# ==========================================
# Structure des manquants : les NA arrivent-ils ensemble ?
# ==========================================

pattern <- is.na(train[, var_na])

cramer_v <- function(x, y) {
  tab <- table(x, y)
  if (min(dim(tab)) < 2) return(NA)
  chi2 <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  as.numeric(sqrt(chi2 / (sum(tab) * (min(dim(tab)) - 1))))
}

if (requireNamespace("DescTools", quietly = TRUE)) {
  matcram <- DescTools::PairApply(pattern, DescTools::CramerV)
} else {
  matcram <- outer(seq_along(var_na), seq_along(var_na),
                   Vectorize(function(i, j) cramer_v(pattern[, i], pattern[, j])))
  dimnames(matcram) <- list(var_na, var_na)
}

cat("\nV de Cramér entre indicatrices de NA :\n"); print(round(matcram, 2))

pattern_df <- as.data.frame(lapply(as.data.frame(pattern), function(x)
  factor(ifelse(x, "NA", "obs"))))

pattern_df <- pattern_df[, sapply(pattern_df, nlevels) == 2, drop = FALSE]

#NA rares en supplémentaires
rares <- which(colMeans(pattern_df == "NA") < 0.02)

if (ncol(pattern_df) >= 2) {
  set.seed(graine)
  ech <- sample(nrow(pattern_df), min(10000, nrow(pattern_df)))
  res.mca.pat <- MCA(pattern_df[ech, ], graph = FALSE,
                     quali.sup = if (length(rares) > 0 && length(rares) < ncol(pattern_df) - 1) rares else NULL)
  fig("01_acm_pattern.png", 900, 800)
  print(plot(res.mca.pat, invisible = "ind", title = "ACM du pattern de valeurs manquantes"))
  dev.off()
}

# ==========================================
# Mécanisme : MCAR, MAR ou MNAR ?
# ==========================================

lien_y <- do.call(rbind, lapply(var_na, function(v) {
  manq <- is.na(train[[v]])
  data.frame(variable = v,
             pct_NA = round(100 * mean(manq), 1),
             readm_si_NA  = round(100 * mean(train$y[manq]  == "Yes"), 2),
             readm_si_obs = round(100 * mean(train$y[!manq] == "Yes"), 2),
             p_value = signif(chisq.test(table(manq, train$y))$p.value, 3))
}))

cat("\nTaux de réadmission (%) selon que la variable est manquante ou observée :\n")
print(lien_y, row.names = FALSE)

vars_completes <- c("age", "gender", "time_in_hospital", "num_lab_procedures",
                    "num_procedures", "num_medications", "number_inpatient",
                    "number_emergency", "number_diagnoses", "A1C_tested",
                    "diabetesMed", "change", "y")

vars_completes <- vars_completes[colSums(is.na(train[, vars_completes])) == 0]
test_mar <- list()

for (v in intersect(c("payer_code", "medical_specialty", "admission_type", "race"), var_na)) {
  d <- train[, vars_completes]
  d$manquant <- as.integer(is.na(train[[v]]))
  m <- glm(manquant ~ ., data = d, family = binomial)
  dev_expl <- 1 - m$deviance / m$null.deviance
  test_mar[[v]] <- list(modele = m, deviance_expliquee = dev_expl,
                        anova = anova(m, test = "Chisq"))
  cat(sprintf("\nNA de %-18s : part de déviance expliquée = %.3f\n", v, dev_expl))
  print(round(anova(m, test = "Chisq")[-1, c("Deviance", "Pr(>Chi)")], 4))
}

# ==========================================
# Stratégie 1 : cas complets
# ==========================================

#Stratégie 1 : cas complets
cc_train <- complete.cases(train[, var_na]); cc_test <- complete.cases(test[, var_na])
train_cc <- train[cc_train, ]; test_cc <- test[cc_test, ]

cat("\nCas complets : apprentissage", nrow(train_cc), "/", nrow(train),
    sprintf("(%.1f %%)", 100 * mean(cc_train)),
    "| réadmis :", round(100 * mean(train_cc$y == "Yes"), 2), "% contre",
    round(100 * mean(train$y == "Yes"), 2), "% au total\n")

#Stratégie 1bis : sans payeur ni spécialité, puis cas complets
var_trop_na <- c("payer_code", "medical_specialty")
var_peu_na  <- setdiff(var_na, var_trop_na)
cc2_train <- complete.cases(train[, var_peu_na]); cc2_test <- complete.cases(test[, var_peu_na])
train_cc2 <- train[cc2_train, setdiff(names(train), var_trop_na)]
test_cc2  <- test[cc2_test,  setdiff(names(test),  var_trop_na)]

cat("Variables retirées puis cas complets : apprentissage", nrow(train_cc2), "/", nrow(train),
    sprintf("(%.1f %%)", 100 * mean(cc2_train)),
    "| réadmis :", round(100 * mean(train_cc2$y == "Yes"), 2), "%\n")

# ==========================================
# Stratégie 2 : modalité « Manquant »
# ==========================================

ajoute_modalite_na <- function(d, vars) {
  for (v in vars) {
    x <- as.character(d[[v]]); x[is.na(x)] <- "Missing"
    d[[v]] <- factor(x)
  }
  d
}

train_na <- ajoute_modalite_na(train, var_na)
test_na  <- ajoute_modalite_na(test,  var_na)

#Mêmes niveaux dans l'apprentissage et le test
for (v in var_na) test_na[[v]] <- factor(test_na[[v]], levels = levels(train_na[[v]]))

# ==========================================
# Stratégie 3 : imputation par ACM itérative régularisée
# ==========================================

#Imputation par imputeMCA (sans y)
vars_aide <- c("age", "gender", "A1Cresult", "max_glu_serum", "change",
               "diabetesMed", "insulin", "metformin")

vars_aide <- intersect(vars_aide, names(train))
vars_mca  <- c(var_na, vars_aide)

tout <- rbind(train[, vars_mca], test[, vars_mca])
tout[] <- lapply(tout, function(x) factor(as.character(x)))   # facteurs non ordonnés

#Choix du nombre de dimensions par validation croisée
set.seed(graine)

ech <- sample(nrow(tout), min(3000, nrow(tout)))

ncp_est <- estim_ncpMCA(tout[ech, ], ncp.max = 5, method.cv = "Kfold",
                        nbsim = 20, pNA = 0.05, verbose = FALSE)

ncp <- ncp_est$ncp

cat("\nNombre de dimensions retenu pour imputeMCA :", ncp, "\n")

res.imp <- imputeMCA(tout, ncp = ncp)
imp <- res.imp$completeObs
n_tr <- nrow(train)
train_imp <- train; test_imp <- test

for (v in var_na) {
  train_imp[[v]] <- factor(imp[[v]][1:n_tr])
  test_imp[[v]]  <- factor(imp[[v]][(n_tr + 1):nrow(imp)], levels = levels(train_imp[[v]]))
}

#Contrôle des proportions imputées
compare_imp <- lapply(var_na, function(v) {
  obs <- prop.table(table(train[[v]]))
  imp_v <- prop.table(table(train_imp[[v]][is.na(train[[v]])]))
  round(100 * cbind(observees = obs, imputees = imp_v[names(obs)]), 1)
})

names(compare_imp) <- var_na

cat("\nProportions (%) des modalités : valeurs observées vs valeurs imputées\n")
print(compare_imp)

# ==========================================
# Sauvegarde des 3 stratégies
# ==========================================

saveRDS(train_cc,  file.path(chemin_data, "train_cc.rds"))
saveRDS(test_cc,   file.path(chemin_data, "test_cc.rds"))
saveRDS(train_cc2, file.path(chemin_data, "train_cc2.rds"))
saveRDS(test_cc2,  file.path(chemin_data, "test_cc2.rds"))
saveRDS(train_na,  file.path(chemin_data, "train_na.rds"))
saveRDS(test_na,   file.path(chemin_data, "test_na.rds"))
saveRDS(train_imp, file.path(chemin_data, "train_imp.rds"))
saveRDS(test_imp,  file.path(chemin_data, "test_imp.rds"))

cat("\nJeux des 3 stratégies enregistrés dans", chemin_data, "\n")

# ==========================================
# Imputation multiple avec mice
# ==========================================

#mice sur 3000 patients
set.seed(graine)

n_mice <- min(3000, nrow(sub10k))

d_mice <- sub10k[sample(nrow(sub10k), n_mice),
                 c("y", vars_mca, "time_in_hospital", "number_inpatient", "num_medications")]

d_mice[] <- lapply(
  d_mice,
  function(x) if (is.ordered(x)) factor(as.character(x)) else x
)

#Âge regroupé
age_num <- as.integer(sub("^\\[(\\d+)-.*$", "\\1", as.character(d_mice$age)))

d_mice$age <- cut(age_num, breaks = c(-Inf, 40, 60, 80, Inf), right = FALSE,
                  labels = c("<40", "40-59", "60-79", "80+"))

pred <- quickpred(d_mice, mincor = 0.05, include = c("y", "age"))
meth <- make.method(d_mice)

meth[meth == "polyreg"] <- "polyreg"; meth[meth == "logreg"] <- "logreg"

t0 <- Sys.time()

res.mice <- mice(d_mice, m = 5, maxit = 5, method = meth, predictorMatrix = pred,
                 seed = graine, printFlag = TRUE)

cat("Durée mice :", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

#Convergence
fig("01_mice_convergence.png", 1100, 900)

print(plot(res.mice, c("medical_specialty", "payer_code", "admission_type", "race")))

dev.off()

#Analyse sur les 5 jeux imputés + combinaison par les règles de Rubin
fit_mi <- with(res.mice, glm(y ~ age + admission_type + discharge + admission_source +
                               number_inpatient + time_in_hospital, family = binomial))

formule <- y ~ age + admission_type + discharge + admission_source + number_inpatient + time_in_hospital
pool_mi <- summary(pool(fit_mi))
fit_cc  <- glm(formule, data = d_mice, family = binomial)

cat("\nLogistique sur le sous-échantillon : imputation multiple (pool) vs cas complets\n")

comp <- merge(data.frame(terme = pool_mi$term, coef_MI = round(pool_mi$estimate, 3),
                         p_MI = signif(pool_mi$p.value, 2)),
              data.frame(terme = names(coef(fit_cc)), coef_CC = round(coef(fit_cc), 3),
                         p_CC = signif(summary(fit_cc)$coefficients[, 4], 2)),
              by = "terme", all = TRUE)

print(comp, row.names = FALSE)
cat("n utilisé en cas complets :", nobs(fit_cc), "sur", nrow(d_mice), "\n")

# ==========================================
# Sauvegarde des résultats
# ==========================================

saveRDS(res.mice,  file.path(chemin_data, "mice_sub10k.rds"))

saveRDS(list(taux_na = taux_na, var_na = var_na, cramer = matcram, lien_y = lien_y,
             mar_deviance = sapply(test_mar, `[[`, "deviance_expliquee"),
             ncp_mca = ncp, compare_imp = compare_imp, mice_vs_cc = comp,
             n_cc = c(train = nrow(train_cc), test = nrow(test_cc))),
        file.path(chemin_data, "na_resultats.rds"))

cat("\nÉtape 1 terminée. Figures dans figures/, jeux dans", chemin_data, "\n")
