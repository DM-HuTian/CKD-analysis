# Independent per-participant check of the function/GFR extract: every column is rebuilt in R directly from the raw export
# (and, for age, sex, manuscript mGFR and estimated GFR, from the values printed in the manuscript or the donor master table) and compared cell by cell.
RAW <- "/mnt/user-data/attachments/c2335a87-aafc-565f-af88-e47be54d66d6/bedc049b-filtered_patients.csv"
W   <- read.csv("/home/claude/clin/out/MVFIT_clinical_function_wide.csv", check.names = FALSE, colClasses = c(probanden_id = "character"))
raw <- read.csv(RAW, colClasses = "character", check.names = FALSE, na.strings = character(0)); raw <- raw[match(W$probanden_id, raw$pseudo_id), ]; stopifnot(nrow(raw) == 12)
M   <- read.csv("/home/claude/clin/ms/out/donor_master.csv")
X   <- read.csv("/home/claude/clin/ms/deliver_fx/Function_GFR_per_participant_2026-11-20.csv", check.names = FALSE, encoding = "UTF-8", stringsAsFactors = FALSE)
MS <- data.frame(donor = c(paste0("HIGH", 1:6), paste0("LOW", 1:6)), mGFR = c(85.8, 86.4, 61.9, 88.2, 93.9, 94.5, 21.7, 33.7, 34.8, 37.1, 9.4, 31.2),
  kdigo = c("G2", "G2", "G2", "G2", "G1", "G1", "G4", "G3b", "G3b", "G3b", "G5", "G3b"), age = c(83, 70, 85, 75, 71, 75, 84, 72, 70, 87, 83, 74),
  sex = c("F", "M", "M", "M", "F", "F", "F", "M", "M", "M", "M", "F"), bmi = c(22.5, 23.5, 27.8, 35.6, 26.8, 39.7, 28.4, 27.1, 30.1, 30.6, 33.3, 22.1))    # manuscript, Table 1
stopifnot(identical(X$donor, MS$donor), identical(W$donor, MS$donor), identical(M$donor, MS$donor))
n <- function(col) { stopifnot(col %in% names(raw)); suppressWarnings(as.numeric(raw[[col]])) }
r1 <- function(v, d) floor(abs(round(v * 10^d, 8)) + 0.5) * sign(v) / 10^d
E <- list()
E$group <- ifelse(grepl("^HIGH", MS$donor), "High mGFR", "Low mGFR"); E$sex <- MS$sex; E$age_years <- MS$age; E$mgfr_indexed_manuscript <- MS$mGFR; E$kdigo_gfr_category <- MS$kdigo
E$mgfr_absolute <- n("MEX/MGFR/t_mgfr_mgfr_mgfr")
wt <- n("MEX/SOMATOM/t_somatom_som_weight"); ht <- n("MEX/SOMATOM/t_somatom_som_height"); bsa <- 0.007184 * wt^0.425 * ht^0.725
E$bsa_dubois_m2 <- r1(bsa, 4); E$mgfr_indexed_recalculated <- r1(E$mgfr_absolute * 1.73 / bsa, 1)
E$creatinine_umol_l <- n("LAB/t_lab_crea_s"); E$egfr_ckdepi2009 <- M$eGFR09
for (i in 1:3) { E[[paste0("sbp", i)]] <- n(sprintf("MEX/BLOODPRE/t_bloodpre_rr_ps%d", i)); E[[paste0("dbp", i)]] <- n(sprintf("MEX/BLOODPRE/t_bloodpre_rr_pd%d", i)); E[[paste0("hr", i)]] <- n(sprintf("MEX/BLOODPRE/t_bloodpre_rr_hr%d", i)) }
E$sbp_mean <- r1((E$sbp1 + E$sbp2 + E$sbp3) / 3, 1); E$dbp_mean <- r1((E$dbp1 + E$dbp2 + E$dbp3) / 3, 1); E$hr_mean <- r1((E$hr1 + E$hr2 + E$hr3) / 3, 1)
E$pwv_m_s <- n("MEX/PWV/t_pwv_pwv_velocity"); E$weight_kg <- wt; E$height_cm <- ht; E$bmi <- MS$bmi; stopifnot(all(abs(r1(wt / (ht / 100)^2, 1) - MS$bmi) < 1e-9)); E$waist_cm <- n("MEX/SOMATOM/t_somatom_som_waist")
cv <- function(v) r1(ifelse(v > 10, v / 100, v), 3)                       # gait speed entered in cm/s for some participants
E$gait_usual_m_s <- cv(n("MEX/GAIT/t_gait_gait_velocity")); E$gait_max_m_s <- cv(n("MEX/GAIT/t_gait_gait_velocity_max")); gw <- n("MEX/GAIT/t_gait_gait_walker_yn"); E$gait_walking_aid <- ifelse(is.na(gw), NA, as.numeric(gw == 1))
E$tug_trial1_s <- n("MEX/TUG/t_tug_tug_timer_time"); E$tug_trial2_s <- n("MEX/TUG/t_tug_tug_timer_time_2"); E$tug_best_s <- pmin(E$tug_trial1_s, E$tug_trial2_s); E$tug_walking_aid_trial1 <- n("MEX/TUG/t_tug_tug_walker_yn")
g <- function(side) apply(sapply(1:3, function(t) n(sprintf("MEX/HANDGRIP/t_handgrip_greif_m%d_%s", t, side))), 1, max, na.rm = TRUE)
E$grip_max_left_kg <- g("left"); E$grip_max_right_kg <- g("right"); E$grip_max_kg <- pmax(E$grip_max_left_kg, E$grip_max_right_kg)
E$chair_rise_5x_s <- n("MEX/JUMP_5CHRT/t_jump_5chrt_jump_5chrt_totaltime")
# Tinetti: stored total where present; otherwise the sum of the 16 item scores
items <- c("standup", "standup_balance", "standing_stability", "balance_closedeyes", "rotation", "push", "sitdown", "balance", "step_initiation", "step_height", "step_length", "step_symmetry", "step_continuity", "step_deviation", "trunk_stability", "step_width")
it <- sapply(items, function(k) n(paste0("MEX/TINETTI/t_tinetti_tinetti_", k))); rec <- n("MEX/TINETTI/t_tinetti_tinetti_score"); stopifnot(!anyNA(it))
der <- 28 - rowSums(sweep(-it, 2, apply(it, 2, max), "+"))                      # 28 minus the points lost on each item (highest code of the item minus the code given)
cat("Tinetti: the item rule reproduces", sum(der[!is.na(rec)] == rec[!is.na(rec)]), "of", sum(!is.na(rec)), "stored totals\n"); stopifnot(all(der[!is.na(rec)] == rec[!is.na(rec)]))
E$tinetti_total <- ifelse(is.na(rec), der, rec); E$tinetti_total_source <- ifelse(is.na(rec), "derived", "recorded")
mx <- function(stem) { m <- sapply(c("", "_2", "_3"), function(s) n(paste0(stem, s))); apply(m, 1, function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)) }
E$jump_height_max_cm <- mx("MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_jumpheight"); E$jump_efi_max_pct <- mx("MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_efi")
E$dxa_fat_pct <- r1(n("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_fat"), 1); E$dxa_lean_kg <- n("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_lean_mass") / 1000; E$dxa_bmc_kg <- n("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_bmc") / 1000
E$dxa_spine_bmd <- n("MEX/DXA_APSPINE/t_dxa_apspine_dxa_apspine_bmd"); E$dxa_spine_t <- n("MEX/DXA_APSPINE/t_dxa_apspine_dxa_apspine_t_score")
E$dxa_hip_left_bmd <- n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_bmd"); E$dxa_hip_left_t <- n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score"); E$dxa_hip_right_bmd <- n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_bmd_right"); E$dxa_hip_right_t <- n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score_right")
cols <- setdiff(names(X), "donor"); stopifnot(setequal(cols, names(E))); bad <- 0; cells <- 0
for (k in cols) { a <- X[[k]]; b <- E[[k]]; cells <- cells + length(a)
  ok <- if (is.character(b)) identical(as.character(a), b) else (identical(is.na(a), is.na(b)) && all(abs(as.numeric(a) - b)[!is.na(b)] < 1e-9))
  if (!ok) { bad <- bad + 1; w <- which(is.na(a) != is.na(b) | (!is.na(b) & !is.character(b) & abs(suppressWarnings(as.numeric(a)) - suppressWarnings(as.numeric(b))) >= 1e-9)); cat("DIFF", k, "at", paste(X$donor[w], collapse = ","), "| file:", paste(a[w], collapse = " "), "| recomputed:", paste(b[w], collapse = " "), "\n") } }
cat(sprintf("columns compared: %d; cells: %d; empty cells in file: %d; columns that differ: %d\n", length(cols), cells, sum(is.na(X[, cols])), bad)); if (bad > 0) quit(status = 1)
