# Builds the donor-level master table used by every table and figure of the clinical supplement.
suppressPackageStartupMessages(library(glmmTMB))
U <- "/mnt/user-data/uploads/singcell"; OUT <- "/home/claude/clin/ms/out"
W  <- read.csv("/home/claude/clin/out/MVFIT_clinical_function_wide.csv", check.names = FALSE)
f2 <- read.csv(file.path(U, "F2/SourceData_F2.csv")); names(f2)[1] <- "donor"
f1 <- read.csv(file.path(U, "F1/SourceData_F1_donor_QC.csv")); names(f1)[1] <- "donor"
cc <- read.csv(file.path(U, "01_scRNA/01_cellcount_per_sample_ct.csv"), check.names = FALSE)
stopifnot(identical(W$donor, f2$donor), identical(W$donor, f1$donor), identical(W$donor, cc$sample))
stopifnot(isTRUE(all.equal(W$mgfr_manuscript, f2$mGFR)), isTRUE(all.equal(round(W$bmi, 1), round(f1$bmi, 1))))

ct   <- setdiff(names(cc), c("sample", "group"))
cd8  <- c("Naive CD8 T cells", "Central memory CD8 T cells", "Effector memory CD8 T cells", "Terminal effector CD8 T cells")
cd4  <- c("Naive CD4 T cells", "Th1 cells", "Th2 cells", "Th17 cells", "Th1/Th17 cells", "Follicular helper T cells", "T regulatory cells", "Terminal effector CD4 T cells")
othT <- c("MAIT cells", "Vd2 gd T cells", "Non-Vd2 gd T cells")
bl   <- c("Naive B cells", "Non-switched memory B cells", "Switched memory B cells", "Exhausted B cells", "Plasmablasts")
nk   <- "Natural killer cells"
mono <- c("Classical monocytes", "Intermediate monocytes", "Non classical monocytes")
rest <- setdiff(ct, c(cd8, cd4, othT, bl, nk, mono)); cat("cell types outside lymphocytes and monocytes:", paste(rest, collapse = "; "), "\n")
stopifnot(all(c(cd8, cd4, othT, bl, nk, mono) %in% ct))

z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
kd <- function(g) as.character(cut(g, c(0, 15, 30, 45, 60, 90, Inf), c("G5", "G4", "G3b", "G3a", "G2", "G1"), right = FALSE))
sid_date <- function(s) { m <- regmatches(s, regexec("^C(\\d{2})(\\d{2})(\\d{2})\\d{3}$", s))[[1]]; if (length(m) < 4) NA else as.numeric(as.Date(sprintf("20%s-%s-%s", m[2], m[3], m[4]))) }
bt <- as.numeric(substr(W$blood_draw_time, 1, 2)) + as.numeric(substr(W$blood_draw_time, 4, 5)) / 60

M <- data.frame(
  donor = W$donor, group = W$group, sex = W$sex, age = f2$age, batch = f2$batch,
  mGFR = f2$mGFR, mGFR_recalc = W$mgfr_indexed_recalc, kdigo_g = kd(f2$mGFR),
  crea = W$crea_s_umol_l, eGFR09 = W$egfr_ckdepi2009, eGFR21 = W$egfr_ckdepi2021, urea = W$urea_s_mmol_l, uric = W$uric_acid_umol_l,
  uacr = W$uacr_mg_g, kdigo_a = ifelse(is.na(W$uacr_mg_g), NA, ifelse(W$uacr_mg_g < 30, "A1", ifelse(W$uacr_mg_g <= 300, "A2", "A3"))),
  hgb = W$hgb_g_dl, wbc = W$wbc_gpt_l, neut = W$neut_abs, lymph = W$lymph_abs, mono_cbc = W$mono_abs, nlr = W$nlr, plt = W$plt_gpt_l,
  hba1c = W$hba1c_pct, chol = W$chol_mmol_l, ldl = W$ldl_mmol_l, hdl = W$hdl_mmol_l, tg = W$tg_mmol_l,
  hba1c_ge65 = ifelse(is.na(W$hba1c_pct), NA, as.numeric(W$hba1c_pct >= 6.5)), dm_interview = W$diabetes_interview,
  sbp = W$sbp_mean_1to3, dbp = W$dbp_mean_1to3, hr = W$hr_mean_1to3, pwv = W$pwv_m_s,
  height = W$height_cm, weight = W$weight_kg, bmi = W$bmi, waist = W$waist_cm, fat_pct = W$dxa_fat_pct, lean_kg = W$dxa_lean_kg, phase_angle = W$bia_phase_angle,
  gait = W$gait_usual_m_s, tug = W$tug_best_s, chair5 = W$chair_rise_5x_s, grip = W$grip_max_kg, tinetti = W$tinetti_total, mmse = W$mmse_total,
  blood_clock_h = bt, meal_h = W$hours_since_last_meal, vacc_days = W$days_since_last_vaccination, exam_period = W$exam_period,
  label_interval_days = sapply(W$sample_id, sid_date) - as.numeric(as.Date(W$iohexol_date)),
  n_cells = f1$n_cells, nCD8 = rowSums(cc[, cd8]), nN8 = cc[["Naive CD8 T cells"]], nTE8 = cc[["Terminal effector CD8 T cells"]],
  nCD4 = rowSums(cc[, cd4]), nN4 = cc[["Naive CD4 T cells"]], nT = rowSums(cc[, c(cd8, cd4, othT)]), nB = rowSums(cc[, bl]), nNK = cc[[nk]],
  nMono = rowSums(cc[, mono]), stringsAsFactors = FALSE)
# One fixed precision for derived clinical values, so that tables, figures and published source data give identical statistics
for (v in c("sbp", "dbp", "hr", "bmi", "fat_pct", "lean_kg", "uacr")) M[[v]] <- round(M[[v]], 1)
for (v in c("nlr", "blood_clock_h", "meal_h")) M[[v]] <- round(M[[v]], 2)
M$gait <- round(M$gait, 3)
M$nLymph <- M$nT + M$nB + M$nNK
M$perf <- rowMeans(cbind(z(M$gait), -z(M$tug), -z(M$chair5), ave(M$grip, M$sex, FUN = z)), na.rm = TRUE)
M$naive_cd8_pct <- 100 * M$nN8 / M$nCD8
M$naive_cd4_pct <- 100 * M$nN4 / M$nCD4
# whole-blood equivalents from the analyser lymphocyte count (10^9/L = 10^3 cells per microlitre)
M$abs_naive_cd8 <- 1000 * M$lymph * M$nN8 / M$nLymph
M$abs_cd8       <- 1000 * M$lymph * M$nCD8 / M$nLymph
M$abs_naive_cd4 <- 1000 * M$lymph * M$nN4 / M$nLymph
M$abs_cd4       <- 1000 * M$lymph * M$nCD4 / M$nLymph
M$mono_frac_cbc <- 100 * M$mono_cbc / (M$mono_cbc + M$lymph)
M$mono_frac_sc  <- 100 * M$nMono / (M$nMono + M$nLymph)
stopifnot(identical(as.numeric(M$nCD8), as.numeric(f2$nCD8)), identical(as.numeric(M$nN8), as.numeric(f2$nN8)), identical(as.numeric(M$nN4), as.numeric(f2$nN4)))
write.csv(M, file.path(OUT, "donor_master.csv"), row.names = FALSE)
cat("master:", dim(M), "\n")
print(M[, c("donor", "kdigo_g", "kdigo_a", "eGFR09", "lymph", "nLymph", "nMono", "abs_naive_cd8", "abs_cd8", "mono_frac_cbc", "mono_frac_sc", "label_interval_days", "perf")], digits = 3, row.names = FALSE)
