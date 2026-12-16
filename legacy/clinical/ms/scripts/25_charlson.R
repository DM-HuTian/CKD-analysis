# Charlson Comorbidity Index (CCI) of the 12 participants from the MV-FIT baseline interview.
# Weights of the original index (Charlson et al., J Chronic Dis 1987) and age points of the combined age-comorbidity score (Charlson et al., J Clin Epidemiol 1994).
# Three versions: without the renal item (kidney function defines the two groups), with the renal item (measured GFR < 60 mL/min/1.73 m², i.e. CKD G3-G5),
# and each of these with age points. Not covered by the interview, so scored 0: hemiplegia, moderate or severe liver disease, metastatic solid tumour, AIDS.
# Inputs: the raw export, the wide table with the participant labels (folder 临床数据核对_2026-11-18) and the donor table of the immune analysis (for the naive CD8 model).
RAW <- "/mnt/user-data/attachments/c2335a87-aafc-565f-af88-e47be54d66d6/bedc049b-filtered_patients.csv"     # raw export
WIDE <- "/home/claude/clin/out/MVFIT_clinical_function_wide.csv"                                          # MVFIT_clinical_function_wide.csv
DONOR <- "/home/claude/clin/ic/immune_clinical_donor_table.csv"                                           # data/immune_clinical_donor_table.csv
W   <- read.csv(WIDE, check.names = FALSE, colClasses = c(probanden_id = "character"))
raw <- read.csv(RAW, colClasses = "character", check.names = FALSE, na.strings = character(0)); raw <- raw[match(W$probanden_id, raw$pseudo_id), ]; stopifnot(nrow(raw) == 12)
donor <- W$donor; stopifnot(identical(donor, c(paste0("HIGH", 1:6), paste0("LOW", 1:6))))
mGFR <- c(85.8, 86.4, 61.9, 88.2, 93.9, 94.5, 21.7, 33.7, 34.8, 37.1, 9.4, 31.2); age <- c(83, 70, 85, 75, 71, 75, 84, 72, 70, 87, 83, 74)   # as in the manuscript
item <- function(v) { k <- paste0("INT/t_int_mvfit_int_", v); stopifnot(k %in% names(raw)); suppressWarnings(as.numeric(raw[[k]])) }
yes <- function(...) Reduce(`|`, lapply(c(...), function(v) { x <- item(v); !is.na(x) & x == 1 }))          # answer code 1 = yes (gateway and sub-items)

C <- data.frame(donor,
  myocardial_infarction  = yes("mi_1"),
  heart_failure          = yes("herz_1"),
  peripheral_arterial    = yes("khk_10"),
  cerebrovascular        = yes("stroke_1", "neuro_1_1"),                                    # stroke or other cerebrovascular disease
  dementia               = yes("neuro_1_15"),
  chronic_pulmonary      = yes("lunge_1_2", "lunge_1_4", "lunge_1_5", "lunge_1_6"),         # bronchiectasis, COPD, emphysema, asthma
  connective_tissue      = yes("rheum_1_1", "rheum_1_5", "rheum_1_6", "rheum_1_7", "rheum_1_9"),  # rheumatoid arthritis, SLE, poly-/dermatomyositis, scleroderma, mixed connective tissue disease
  peptic_ulcer           = yes("gastro_1_5", "gastro_1_6"),
  mild_liver             = yes("gastro_2_2", "gastro_2_8"),                                 # chronic hepatitis, cirrhosis (portal hypertension not recorded)
  diabetes               = yes("diab_1"),
  diabetes_end_organ     = yes("diab_1") & yes("diab_6", "diab_7", "diab_8"),               # retinopathy, nephropathy, foot or leg damage
  solid_tumour           = yes(sprintf("krebs_1_%d", setdiff(1:15, c(4, 9)))),              # skin cancer (item 4, type not recorded) and leukaemia (item 9) not counted here
  skin_cancer            = yes("krebs_1_4"),
  leukaemia_lymphoma     = yes("blut_1_2", "blut_1_3", "krebs_1_9"),
  renal_mGFR_below_60    = mGFR < 60)
C$diabetes_uncomplicated <- C$diabetes & !C$diabetes_end_organ
w1 <- c("myocardial_infarction", "heart_failure", "peripheral_arterial", "cerebrovascular", "dementia", "chronic_pulmonary", "connective_tissue", "peptic_ulcer", "mild_liver", "diabetes_uncomplicated")
w2 <- c("diabetes_end_organ", "solid_tumour", "leukaemia_lymphoma")
C$age_points <- findInterval(age, c(50, 60, 70, 80))                                        # 50-59: 1, 60-69: 2, 70-79: 3, 80 or older: 4
C$CCI_without_renal <- rowSums(C[, w1]) + 2 * rowSums(C[, w2])
C$CCI_with_renal    <- C$CCI_without_renal + 2 * C$renal_mGFR_below_60
C$CCI_age_without_renal <- C$CCI_without_renal + C$age_points
C$CCI_age_with_renal    <- C$CCI_with_renal + C$age_points
C$CCI_skin_cancer_counted <- C$CCI_without_renal + 2 * (C$skin_cancer & !C$solid_tumour)    # sensitivity: skin cancer counted as a solid tumour
write.csv(C, "charlson_per_participant.csv", row.names = FALSE)
print(C[, c("donor", w1[colSums(C[, w1]) > 0], w2[colSums(C[, w2]) > 0], "skin_cancer", "renal_mGFR_below_60", "age_points", "CCI_without_renal", "CCI_with_renal", "CCI_age_without_renal", "CCI_age_with_renal")], row.names = FALSE)

# group summary: median (range) and exact permutation rank-sum test (all 924 splits of 12 into 6 + 6)
hi <- grepl("^HIGH", donor); splits <- combn(12, 6)
perm_p <- function(x) { r <- rank(x); obs <- sum(r[hi]); null <- apply(splits, 2, function(i) sum(r[i])); mean(abs(null - 39) >= abs(obs - 39) - 1e-9) }
S <- do.call(rbind, lapply(c("CCI_without_renal", "CCI_with_renal", "CCI_age_without_renal", "CCI_age_with_renal", "CCI_skin_cancer_counted"), function(k) { x <- C[[k]]
  data.frame(score = k, high = sprintf("%g (%g to %g)", median(x[hi]), min(x[hi]), max(x[hi])), low = sprintf("%g (%g to %g)", median(x[!hi]), min(x[!hi]), max(x[!hi])),
             mean_high = round(mean(x[hi]), 2), mean_low = round(mean(x[!hi]), 2), P_exact = round(perm_p(x), 3)) }))
print(S, row.names = FALSE)

# relation to measured GFR and to the naive fraction of CD8 T cells (Spearman), and the primary count model with the CCI added
suppressPackageStartupMessages(library(glmmTMB))
Dn <- read.csv(DONOR); stopifnot(identical(Dn$donor, donor)); Dn$cci <- C$CCI_without_renal; Dn$cci_age <- C$CCI_age_without_renal
cat(sprintf("\nSpearman: CCI without renal item vs mGFR rho = %.2f; vs naive CD8 fraction rho = %.2f | age-adjusted CCI vs naive CD8 rho = %.2f\n",
            cor(C$CCI_without_renal, mGFR, method = "spearman"), cor(C$CCI_without_renal, Dn$naive_CD8, method = "spearman"), cor(C$CCI_age_without_renal, Dn$naive_CD8, method = "spearman")))
fit <- function(f) { m <- glmmTMB(f, family = betabinomial(), data = Dn); s <- summary(m)$coefficients$cond["I(mGFR/10)", ]; exp(c(OR = s[[1]], lo = s[[1]] - 1.96 * s[[2]], hi = s[[1]] + 1.96 * s[[2]])) }
print(round(rbind(primary = fit(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ I(mGFR / 10) + batch),
                  plus_CCI = fit(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ I(mGFR / 10) + batch + cci),
                  plus_age_adjusted_CCI = fit(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ I(mGFR / 10) + batch + cci_age)), 2))
