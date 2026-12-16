# Donor-level analysis table: immune-cell composition from the scRNA-seq cell counts (same denominators as the manuscript)
# joined with GFR, function tests and baseline characteristics. Donor labels only.
U  <- "/mnt/user-data/uploads/singcell"; O <- "/home/claude/clin/ms/out"
cc <- read.csv(file.path(U, "01_scRNA/01_cellcount_per_sample_ct.csv"), check.names = FALSE)
M  <- read.csv(file.path(O, "donor_master.csv")); P <- read.csv(file.path(O, "table1_per_donor.csv"))
FX <- read.csv("/home/claude/clin/ms/deliver_fx/Function_GFR_per_participant_2026-11-20.csv")
stopifnot(identical(cc$sample, M$donor), identical(P$donor, M$donor), identical(FX$donor, M$donor))
ct <- setdiff(names(cc), c("sample", "group")); n <- function(k) { stopifnot(all(k %in% ct)); rowSums(cc[, k, drop = FALSE]) }
cd8 <- c("Naive CD8 T cells", "Central memory CD8 T cells", "Effector memory CD8 T cells", "Terminal effector CD8 T cells")
cd4 <- c("Naive CD4 T cells", "Th1 cells", "Th2 cells", "Th17 cells", "Th1/Th17 cells", "Follicular helper T cells", "T regulatory cells", "Terminal effector CD4 T cells")
unc <- c("MAIT cells", "Vd2 gd T cells", "Non-Vd2 gd T cells"); Tl <- c(cd8, cd4, unc)
bl  <- c("Naive B cells", "Non-switched memory B cells", "Switched memory B cells", "Exhausted B cells", "Plasmablasts")
mo  <- c("Classical monocytes", "Intermediate monocytes", "Non classical monocytes"); dc <- c("Myeloid dendritic cells", "Plasmacytoid dendritic cells"); nk <- "Natural killer cells"
all <- n(ct)
D <- data.frame(donor = M$donor, group = M$group, sex = M$sex, batch = M$batch, n_cells = all,
  # counts kept for count-based models
  n_T = n(Tl), n_CD8 = n(cd8), n_CD4 = n(cd4), n_B = n(bl), n_NK = n(nk), n_mono = n(mo), n_naiveCD8 = n("Naive CD8 T cells"), n_naiveCD4 = n("Naive CD4 T cells"),
  # lineages, % of all cells
  T_cells = 100 * n(Tl) / all, B_cells = 100 * n(bl) / all, NK_cells = 100 * n(nk) / all, Monocytes = 100 * n(mo) / all, Dendritic_cells = 100 * n(dc) / all,
  # T-cell compartment
  CD8_of_T = 100 * n(cd8) / n(Tl), CD4_CD8_ratio = n(cd4) / n(cd8),
  naive_CD8 = 100 * n("Naive CD8 T cells") / n(cd8), CM_CD8 = 100 * n("Central memory CD8 T cells") / n(cd8), EM_CD8 = 100 * n("Effector memory CD8 T cells") / n(cd8), TE_CD8 = 100 * n("Terminal effector CD8 T cells") / n(cd8),
  naive_CD4 = 100 * n("Naive CD4 T cells") / n(cd4), Treg_CD4 = 100 * n("T regulatory cells") / n(cd4), Tfh_CD4 = 100 * n("Follicular helper T cells") / n(cd4),
  Th1_CD4 = 100 * n("Th1 cells") / n(cd4), Th2_CD4 = 100 * n("Th2 cells") / n(cd4), Th17_CD4 = 100 * n(c("Th17 cells", "Th1/Th17 cells")) / n(cd4), TE_CD4 = 100 * n("Terminal effector CD4 T cells") / n(cd4),
  MAIT_of_T = 100 * n("MAIT cells") / n(Tl), gd_T_of_T = 100 * n(c("Vd2 gd T cells", "Non-Vd2 gd T cells")) / n(Tl),
  # B cells and monocytes
  naive_B = 100 * n("Naive B cells") / n(bl), memory_B = 100 * n(c("Non-switched memory B cells", "Switched memory B cells")) / n(bl),
  classical_mono = 100 * n("Classical monocytes") / n(mo), CD16_mono = 100 * n(c("Intermediate monocytes", "Non classical monocytes")) / n(mo),
  # blood count (routine laboratory; 11 donors): lymphocytes and monocytes (10^9/L), monocyte-to-lymphocyte and neutrophil-to-lymphocyte ratios, and estimated absolute naive CD8 T cells
  lymphocytes_blood = M$lymph, monocytes_blood = M$mono_cbc, MLR = M$mono_cbc / M$lymph, NLR = M$nlr, naive_CD8_per_uL = M$abs_naive_cd8,
  stringsAsFactors = FALSE)
stopifnot(all(abs(100 * D$MLR / (1 + D$MLR) - M$mono_frac_cbc) < 1e-9, na.rm = TRUE), all(abs(D$NLR - M$neut / M$lymph) < 0.006, na.rm = TRUE), identical(M$sex, P$sex), all(abs(D$naive_CD8 - M$naive_cd8_pct) < 1e-9), all(abs(D$naive_CD4 - M$naive_cd4_pct) < 1e-9), identical(as.numeric(D$n_CD8), as.numeric(M$nCD8)), identical(as.numeric(D$n_T), as.numeric(M$nT)))
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
C <- data.frame(mGFR = M$mGFR, eGFR = M$eGFR09, UACR_log = log10(M$uacr), urea = M$urea, uric_acid = M$uric, age = M$age, female = as.numeric(M$sex == "F"),
  BMI = M$bmi, waist = M$waist, body_fat = M$fat_pct, lean_mass_z = ave(M$lean_kg, M$sex, FUN = z), SBP = M$sbp, DBP = M$dbp, PWV = M$pwv,
  gait_speed = M$gait, TUG = M$tug, chair_rise = M$chair5, grip_z = ave(M$grip, M$sex, FUN = z), jump_height = FX$jump_height_max_cm, Tinetti = M$tinetti, performance_score = M$perf,
  hip_T = P$hip_t, haemoglobin = M$hgb, HbA1c = M$hba1c, LDL = M$ldl, potassium = P$potassium,
  cardiometabolic_n = rowSums(P[, c("htn_dx", "t2dm", "mi", "hf", "af", "stroke", "pad")]), hypertension = P$htn_dx, atrial_fibrillation = P$af, cardiovascular_disease = P$cvd,
  drugs_4plus = P$drugs_ge4, GDS15 = P$gds15, MMSE = M$mmse)
I  <- read.csv(file.path(O, "interview_decoded.csv")); stopifnot(identical(I$donor, M$donor), all(C$cardiometabolic_n == I$cardiomet_n))
stopifnot(all(abs(C$jump_height - P$jump_cm) < 1e-9 | (is.na(C$jump_height) & is.na(P$jump_cm))), all(abs(C$gait_speed - FX$gait_usual_m_s) < 1e-9, na.rm = TRUE), all(abs(C$chair_rise - FX$chair_rise_5x_s) < 1e-9))
D <- cbind(D, C)
write.csv(D, "immune_clinical_donor_table.csv", row.names = FALSE)
cat(dim(D), "\n"); print(colSums(is.na(D))[colSums(is.na(D)) > 0])
print(colSums(D[, c("female", "hypertension", "atrial_fibrillation", "cardiovascular_disease")]))
