# De-identified donor-level source data for Supplementary Figs. 12-14 (no participant IDs, sample labels or dates).
OUT <- "/home/claude/clin/ms/out"; FIG <- "/home/claude/clin/ms/fig"; M <- read.csv(file.path(OUT, "donor_master.csv"))
I <- read.csv(file.path(OUT, "interview_decoded.csv")); stopifnot(identical(M$donor, I$donor), identical(as.numeric(M$dm_interview), as.numeric(I$dm_dx)))   # interview items decoded with the data dictionary
r <- function(v, d) round(v, d)
S12 <- data.frame(donor = M$donor, group = M$group, sex = M$sex, age = M$age, mGFR = M$mGFR, eGFR_ckdepi2009 = M$eGFR09, creatinine_umol_l = M$crea, urea_mmol_l = M$urea, uric_acid_umol_l = M$uric,
  uacr_mg_g = M$uacr, haemoglobin_g_dl = M$hgb, leukocytes_gpt_l = M$wbc, neutrophils_gpt_l = M$neut, lymphocytes_gpt_l = M$lymph, monocytes_gpt_l = M$mono_cbc, platelets_gpt_l = M$plt,
  hba1c_pct = M$hba1c, ldl_mmol_l = M$ldl, hdl_mmol_l = M$hdl, triglycerides_mmol_l = M$tg, bmi = M$bmi, waist_cm = M$waist, body_fat_pct = M$fat_pct, lean_mass_kg = M$lean_kg,
  sbp_mmhg = M$sbp, dbp_mmhg = M$dbp, heart_rate_per_min = M$hr, pwv_m_s = M$pwv, gait_speed_m_s = M$gait, tug_s = M$tug, chair_rise_5x_s = M$chair5, grip_kg = M$grip,
  tinetti = M$tinetti, mmse = M$mmse)
write.csv(S12, file.path(FIG, "SuppFig12_source_data.csv"), row.names = FALSE)
S13 <- data.frame(donor = M$donor, group = M$group, sex = M$sex, depth_batch = M$batch, mGFR = M$mGFR, eGFR_ckdepi2009 = M$eGFR09, eGFR_ckdepi2021 = M$eGFR21, CD8_T = M$nCD8, naive_CD8 = M$nN8)
write.csv(S13, file.path(FIG, "SuppFig13_source_data.csv"), row.names = FALSE)
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
S14 <- data.frame(donor = M$donor, group = M$group, sex = M$sex, depth_batch = M$batch, mGFR = M$mGFR, mGFR_database = r(M$mGFR_recalc, 1), CD8_T = M$nCD8, naive_CD8 = M$nN8,
  lymphocytes_sc = M$nLymph, lymphocytes_gpt_l = M$lymph, age = M$age, bmi = M$bmi, waist_cm = M$waist, body_fat_pct = M$fat_pct, lean_mass_kg = M$lean_kg,
  sbp_mmhg = M$sbp, dbp_mmhg = M$dbp, heart_rate_per_min = M$hr, hba1c_pct = M$hba1c, ldl_mmol_l = M$ldl, uacr_mg_g = M$uacr, haemoglobin_g_dl = M$hgb,
  monocytes_gpt_l = M$mono_cbc, nlr = M$nlr, gait_speed_m_s = M$gait, tug_s = M$tug, chair_rise_5x_s = M$chair5, grip_kg = M$grip, tinetti = M$tinetti,
  clock_time_blood_h = M$blood_clock_h, hours_since_meal = M$meal_h, days_since_vaccination = M$vacc_days, examination_period = M$exam_period,
  hba1c_ge_6.5 = M$hba1c_ge65,
  # study interview (0 = no, 1 = yes unless stated)
  diabetes = I$dm_dx, hypertension_treated = I$htn_rx, cardiovascular_disease = I$cvd, atrial_fibrillation = I$af, cardiac_catheterisation = I$cath, cardiometabolic_diagnoses = I$cardiomet_n,
  four_or_more_drugs = I$drugs_ge4, ever_smoker = I$smoke_ever, current_smoker = I$smoke_now, alcohol_4_per_week = I$alcohol_4wk, covid19_reported = I$covid_ever, gds15 = I$gds15,
  acute_illness_6_weeks = I$acute_6wk, cancer = I$cancer, rheumatoid_arthritis = I$ra)
write.csv(S14, file.path(FIG, "SuppFig14_source_data.csv"), row.names = FALSE)
cat("written:", list.files(FIG), "\n"); str(S14, vec.len = 3)
