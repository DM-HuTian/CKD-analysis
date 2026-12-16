# Charlson Comorbidity Index (CCI) of the 12 participants from the MV-FIT baseline interview.
# Original weights (Charlson 1987); age points of the combined age-comorbidity score (Charlson 1994).
# Renal item, original definition: serum creatinine > 3 mg/dL (265 umol/L); without creatinine (LOW5): measured GFR < 15.
# Not covered by the interview, so scored 0: hemiplegia, moderate or severe liver disease, metastatic solid tumour, AIDS.
RAW   <- "~/Desktop/filtered_patients.csv"
WIDE  <- "~/Desktop/CKD-SINGLECELL/临床数据核对_2026-11-18/MVFIT_clinical_function_wide.csv"
DONOR <- "~/Desktop/CKD-SINGLECELL/免疫细胞与临床数据_2026-11-23/data/immune_clinical_donor_table.csv"
ok <- file.exists(c(RAW, WIDE, DONOR)); if (!all(ok)) stop("file not found: ", paste(c(RAW, WIDE, DONOR)[!ok], collapse = ", "))
W   <- read.csv(WIDE, check.names = FALSE, colClasses = c(probanden_id = "character"))
raw <- read.csv(RAW, colClasses = "character", check.names = FALSE, na.strings = character(0)); raw <- raw[match(W$probanden_id, raw$pseudo_id), ]; stopifnot(nrow(raw) == 12)
donor <- W$donor; stopifnot(identical(donor, c(paste0("HIGH", 1:6), paste0("LOW", 1:6))))
mGFR <- c(85.8, 86.4, 61.9, 88.2, 93.9, 94.5, 21.7, 33.7, 34.8, 37.1, 9.4, 31.2); age <- c(83, 70, 85, 75, 71, 75, 84, 72, 70, 87, 83, 74)   # as in the manuscript
item <- function(v) { k <- paste0("INT/t_int_mvfit_int_", v); stopifnot(k %in% names(raw)); suppressWarnings(as.numeric(raw[[k]])) }
yes  <- function(...) Reduce(`|`, lapply(c(...), function(v) { x <- item(v); !is.na(x) & x == 1 }))     # answer code 1 = yes
crea <- suppressWarnings(as.numeric(raw[["LAB/t_lab_crea_s"]]))                                       # serum creatinine, umol/L

C <- data.frame(donor,
  myocardial_infarction  = yes("mi_1"),
  heart_failure          = yes("herz_1"),
  peripheral_arterial    = yes("khk_10"),
  cerebrovascular        = yes("stroke_1", "neuro_1_1"),
  dementia               = yes("neuro_1_15"),
  chronic_pulmonary      = yes("lunge_1_2", "lunge_1_4", "lunge_1_5", "lunge_1_6"),
  connective_tissue      = yes("rheum_1_1", "rheum_1_5", "rheum_1_6", "rheum_1_7", "rheum_1_9"),
  peptic_ulcer           = yes("gastro_1_5", "gastro_1_6"),
  mild_liver             = yes("gastro_2_2", "gastro_2_8"),
  diabetes               = yes("diab_1"),
  diabetes_end_organ     = yes("diab_1") & yes("diab_6", "diab_7", "diab_8"),
  solid_tumour           = yes(sprintf("krebs_1_%d", setdiff(1:15, c(4, 9)))),
  leukaemia_lymphoma     = yes("blut_1_2", "blut_1_3", "krebs_1_9"),
  renal                  = ifelse(is.na(crea), mGFR < 15, crea > 265))
C$diabetes_uncomplicated <- C$diabetes & !C$diabetes_end_organ
w1 <- c("myocardial_infarction", "heart_failure", "peripheral_arterial", "cerebrovascular", "dementia", "chronic_pulmonary", "connective_tissue", "peptic_ulcer", "mild_liver", "diabetes_uncomplicated")
w2 <- c("diabetes_end_organ", "solid_tumour", "leukaemia_lymphoma", "renal")
C$CCI <- rowSums(C[, w1]) + 2 * rowSums(C[, w2])
C$age_points <- findInterval(age, c(50, 60, 70, 80))
C$CCI_age_adjusted <- C$CCI + C$age_points
write.csv(C, "charlson_per_participant.csv", row.names = FALSE)
cat("\nPer participant\n"); print(C[, c("donor", "renal", "CCI", "age_points", "CCI_age_adjusted")], row.names = FALSE)

hi <- grepl("^HIGH", donor); splits <- combn(12, 6)
perm_p <- function(x) { r <- rank(x); obs <- sum(r[hi]); null <- apply(splits, 2, function(i) sum(r[i])); mean(abs(null - 39) >= abs(obs - 39) - 1e-9) }
S <- do.call(rbind, lapply(c("CCI", "CCI_age_adjusted"), function(k) { x <- C[[k]]
  data.frame(score = k, high_median_range = sprintf("%g (%g to %g)", median(x[hi]), min(x[hi]), max(x[hi])), low_median_range = sprintf("%g (%g to %g)", median(x[!hi]), min(x[!hi]), max(x[!hi])), P_exact = round(perm_p(x), 3)) }))
cat("\nBy group\n"); print(S, row.names = FALSE)

Dn <- read.csv(DONOR); stopifnot(identical(Dn$donor, donor)); Dn$cci <- C$CCI
cat(sprintf("\nSpearman: CCI vs mGFR rho = %.2f; CCI vs naive CD8 fraction rho = %.2f\n", cor(C$CCI, mGFR, method = "spearman"), cor(C$CCI, Dn$naive_CD8, method = "spearman")))
if (requireNamespace("glmmTMB", quietly = TRUE)) {
  or <- function(f) { m <- glmmTMB::glmmTMB(f, family = glmmTMB::betabinomial(), data = Dn); exp(summary(m)$coefficients$cond["I(mGFR/10)", 1]) }
  cat(sprintf("Naive CD8 vs mGFR, odds ratio per 10 mL/min/1.73 m2: %.2f without CCI, %.2f with CCI in the model\n",
              or(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ I(mGFR / 10) + batch), or(cbind(n_naiveCD8, n_CD8 - n_naiveCD8) ~ I(mGFR / 10) + batch + cci)))
} else cat("glmmTMB is not installed: the odds ratios are skipped\n")
cat("\nWritten:", file.path(getwd(), "charlson_per_participant.csv"), "\n")
