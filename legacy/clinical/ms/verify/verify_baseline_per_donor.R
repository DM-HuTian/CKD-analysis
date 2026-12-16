# Independent per-participant check of the values behind Table 1 (out/table1_per_donor.csv): each column is rebuilt in R from the raw export
# (age, sex, BMI and measured GFR from the values printed in the manuscript; estimated GFR and the Tinetti total from the donor master table, as in verify_table1.R).
RAW <- "/mnt/user-data/attachments/c2335a87-aafc-565f-af88-e47be54d66d6/bedc049b-filtered_patients.csv"
W   <- read.csv("/home/claude/clin/out/MVFIT_clinical_function_wide.csv", check.names = FALSE, colClasses = c(probanden_id = "character"))
raw <- read.csv(RAW, colClasses = "character", check.names = FALSE, na.strings = character(0)); raw <- raw[match(W$probanden_id, raw$pseudo_id), ]; stopifnot(nrow(raw) == 12)
M   <- read.csv("/home/claude/clin/ms/out/donor_master.csv")
P   <- read.csv("/home/claude/clin/ms/out/table1_per_donor.csv", check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
MS <- data.frame(donor = c(paste0("HIGH", 1:6), paste0("LOW", 1:6)), mGFR = c(85.8, 86.4, 61.9, 88.2, 93.9, 94.5, 21.7, 33.7, 34.8, 37.1, 9.4, 31.2),
  kdigo = c("G2", "G2", "G2", "G2", "G1", "G1", "G4", "G3b", "G3b", "G3b", "G5", "G3b"), age = c(83, 70, 85, 75, 71, 75, 84, 72, 70, 87, 83, 74),
  sex = c("F", "M", "M", "M", "F", "F", "F", "M", "M", "M", "M", "F"), bmi = c(22.5, 23.5, 27.8, 35.6, 26.8, 39.7, 28.4, 27.1, 30.1, 30.6, 33.3, 22.1))
stopifnot(identical(P$donor, MS$donor), identical(W$donor, MS$donor), identical(M$donor, MS$donor))
n <- function(col) { stopifnot(col %in% names(raw)); suppressWarnings(as.numeric(raw[[col]])) }
I <- function(v) n(paste0("INT/t_int_mvfit_int_", v)); L <- function(v) n(paste0("LAB/t_lab_", v))
yes <- function(v, code = 1) { x <- I(v); ifelse(is.na(x), 0, as.numeric(x == code)) }
r1 <- function(v, d) floor(abs(round(v * 10^d, 8)) + 0.5) * sign(v) / 10^d
E <- list(group = ifelse(grepl("^HIGH", MS$donor), "HIGH", "LOW"), sex = MS$sex, age = MS$age, bmi = MS$bmi, kdigo_g = MS$kdigo)
E$mGFR <- MS$mGFR                                                         # compared after rounding the stored value to one decimal (31.19 is printed as 31.2)
E$weight <- n("MEX/SOMATOM/t_somatom_som_weight"); E$height <- n("MEX/SOMATOM/t_somatom_som_height")
E$smoking <- ifelse(yes("rau_3") == 1, "current", ifelse(yes("rau_1") == 1, "former", "never")); E$alcohol_4wk <- yes("alko_2", 4); E$living_alone <- as.numeric(I("sozio_5") == 1)
E$crea <- L("crea_s"); E$eGFR09 <- M$eGFR09; E$urea <- L("urea_s"); E$uric <- L("hrs_s"); E$uacr <- r1(L("alb_u_crea_u_t"), 1); E$kdigo_a <- ifelse(is.na(E$uacr), NA, ifelse(E$uacr < 30, "A1", ifelse(E$uacr <= 300, "A2", "A3")))
bp <- function(p) r1(rowMeans(sapply(1:3, function(i) n(sprintf("MEX/BLOODPRE/t_bloodpre_rr_%s%d", p, i)))), 1)
E$sbp <- bp("ps"); E$dbp <- bp("pd"); E$hr <- bp("hr"); E$pwv <- n("MEX/PWV/t_pwv_pwv_velocity")
E$htn_dx <- yes("khk_1"); E$t2dm <- as.numeric(yes("diab_1") == 1 & yes("diab_3", 2) == 1); E$dyslip <- yes("stoff_1"); E$mi <- yes("mi_1"); E$hf <- yes("herz_1"); E$stroke <- yes("stroke_1"); E$pad <- yes("khk_10"); E$cabg <- yes("mi_8")
E$cvd <- pmax(E$mi, E$hf, E$stroke, E$pad, E$cabg); E$af <- yes("mi_5"); E$cath <- yes("mi_4"); E$kidney_dx <- yes("niere_1"); E$lung <- yes("lunge_1"); E$cancer <- yes("krebs_1"); E$ra <- yes("rheum_1_1"); E$gout <- yes("stoff_2")
E$htn_rx <- yes("khk_2"); E$dm_insulin <- yes("diab_2c"); E$dm_tablets <- yes("diab_2b"); E$drugs_ge4 <- yes("med_3")
E$hgb <- r1(L("hgb") * 1.6114, 1); E$wbc <- L("wbc"); E$lymph <- L("ly_e"); E$potassium <- L("k_s"); E$hba1c <- L("hba1c"); E$chol <- L("chol_s"); E$ldl <- L("ldlch"); E$hdl <- L("hdlch"); E$tg <- L("tg_s")
g <- n("MEX/GAIT/t_gait_gait_velocity"); E$gait <- r1(ifelse(g > 10, g / 100, g), 3); E$tug <- pmin(n("MEX/TUG/t_tug_tug_timer_time"), n("MEX/TUG/t_tug_tug_timer_time_2")); E$chair5 <- n("MEX/JUMP_5CHRT/t_jump_5chrt_jump_5chrt_totaltime")
E$grip <- apply(sapply(c(outer(1:3, c("left", "right"), function(t, s) sprintf("MEX/HANDGRIP/t_handgrip_greif_m%d_%s", t, s))), n), 1, max, na.rm = TRUE)
jm <- sapply(c("", "_2", "_3"), function(s) n(paste0("MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_jumpheight", s))); E$jump_cm <- apply(jm, 1, function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE))
items <- c("standup", "standup_balance", "standing_stability", "balance_closedeyes", "rotation", "push", "sitdown", "balance", "step_initiation", "step_height", "step_length", "step_symmetry", "step_continuity", "step_deviation", "trunk_stability", "step_width")
it <- sapply(items, function(k) n(paste0("MEX/TINETTI/t_tinetti_tinetti_", k))); rec <- n("MEX/TINETTI/t_tinetti_tinetti_score"); der <- 28 - rowSums(sweep(-it, 2, apply(it, 2, max), "+")); stopifnot(all(der[!is.na(rec)] == rec[!is.na(rec)]))
E$tinetti <- ifelse(is.na(rec), der, rec); E$walking_aid <- as.numeric(yes("hilf_1_1") == 1 | yes("hilf_1_4") == 1); E$care_level <- yes("inan_14")
E$fat_pct <- r1(n("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_fat"), 1); E$lean_kg <- r1(r1(n("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_lean_mass") / 1000, 2), 1)
E$hip_t_left <- n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score"); E$hip_t_right <- n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score_right"); E$hip_t <- pmin(E$hip_t_left, E$hip_t_right)
E$mmse <- n("MEX/MMSE/t_mmse_mmse_score"); G <- sapply(1:15, function(i) I(paste0("gds_", i))); G[, c(1, 5, 7, 11, 13)] <- 1 - G[, c(1, 5, 7, 11, 13)]; E$gds15 <- rowSums(G)
cols <- setdiff(names(P), "donor"); stopifnot(setequal(cols, names(E))); bad <- 0
for (k in cols) { a <- P[[k]]; b <- E[[k]]; if (k == "mGFR") a <- round(a, 1)
  ok <- if (is.character(b)) identical(is.na(a), is.na(b)) && all(a[!is.na(b)] == b[!is.na(b)]) else (identical(is.na(a), is.na(b)) && all(abs(as.numeric(a) - b)[!is.na(b)] < 1e-9))
  if (!ok) { bad <- bad + 1; cat("DIFF", k, "| file:", paste(a, collapse = " "), "| recomputed:", paste(b, collapse = " "), "\n") } }
cat(sprintf("columns compared: %d; cells: %d; empty cells: %d; columns that differ: %d\n", length(cols), 12 * length(cols), sum(is.na(P[, cols])), bad)); if (bad > 0) quit(status = 1)
