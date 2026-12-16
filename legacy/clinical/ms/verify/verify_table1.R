# Independent recomputation of Table 1 (baseline characteristics) in R.
# Sources: the raw export (read directly, by column name), the per-donor values printed in the manuscript's Table 1 (typed in below),
# and - only for estimated GFR and the Tinetti total, which need dates or item-level derivation - the donor master table.
# Every cell of the Python-built table (high, low, all, n) is compared with the value computed here. Donor labels only; nothing identifying is printed.
RAW <- "/mnt/user-data/attachments/c2335a87-aafc-565f-af88-e47be54d66d6/bedc049b-filtered_patients.csv"
W   <- read.csv("/home/claude/clin/out/MVFIT_clinical_function_wide.csv", check.names = FALSE, colClasses = c(probanden_id = "character"))
raw <- read.csv(RAW, colClasses = "character", check.names = FALSE, na.strings = character(0))
raw <- raw[match(W$probanden_id, raw$pseudo_id), ]; stopifnot(nrow(raw) == 12, !anyNA(raw$pseudo_id))
M   <- read.csv("/home/claude/clin/ms/out/donor_master.csv")
T1  <- read.csv("/home/claude/clin/ms/out/Table1_baseline_characteristics.csv", colClasses = "character", check.names = FALSE, encoding = "UTF-8", na.strings = character(0))
# per-donor values as printed in the manuscript (Table 1, version 9)
MS <- data.frame(donor = c(paste0("HIGH", 1:6), paste0("LOW", 1:6)),
  mGFR = c(85.8, 86.4, 61.9, 88.2, 93.9, 94.5, 21.7, 33.7, 34.8, 37.1, 9.4, 31.2),
  kdigo = c("G2", "G2", "G2", "G2", "G1", "G1", "G4", "G3b", "G3b", "G3b", "G5", "G3b"),
  age = c(83, 70, 85, 75, 71, 75, 84, 72, 70, 87, 83, 74), sex = c("F", "M", "M", "M", "F", "F", "F", "M", "M", "M", "M", "F"),
  bmi = c(22.5, 23.5, 27.8, 35.6, 26.8, 39.7, 28.4, 27.1, 30.1, 30.6, 33.3, 22.1))
stopifnot(identical(W$donor, MS$donor), identical(M$donor, MS$donor))
# The figure source data hold 31.19 for LOW6, which the manuscript prints as 31.2; the stored value is used so that the all-participant mean (56.549) is not moved onto a rounding tie (56.55)
stopifnot(isTRUE(all.equal(round(M$mGFR, 1), MS$mGFR)), sum(M$mGFR != MS$mGFR) == 1); MS$mGFR <- M$mGFR
kd <- as.character(cut(MS$mGFR, c(0, 15, 30, 45, 60, 90, Inf), c("G5", "G4", "G3b", "G3a", "G2", "G1"), right = FALSE)); stopifnot(identical(kd, MS$kdigo))
hi <- grepl("^HIGH", MS$donor); lo <- !hi
n  <- function(col) { stopifnot(col %in% names(raw)); suppressWarnings(as.numeric(raw[[col]])) }
I  <- function(v) n(paste0("INT/t_int_mvfit_int_", v))
L  <- function(v) n(paste0("LAB/t_lab_", v))
yes <- function(v, code = 1) { x <- I(v); ifelse(is.na(x), 0, as.numeric(x == code)) }       # filter questions that were not asked count as "no"
r1 <- function(v, d) floor(abs(round(v * 10^d, 8)) + 0.5) * sign(v) / 10^d                 # half-up rounding to d decimals
f  <- function(v, d) { r <- r1(v, d); r[r == 0] <- 0; sub("-", "−", formatC(r, format = "f", digits = d), fixed = TRUE) }
msd <- function(v, d, dr = d) { v <- v[!is.na(v)]; sprintf("%s ± %s (%s to %s)", f(mean(v), d), f(sd(v), d), f(min(v), dr), f(max(v), dr)) }
med <- function(v, d = NA) { v <- v[!is.na(v)]; m <- median(v); if (!is.na(d)) return(sprintf("%s (%s to %s)", f(m, d), f(min(v), d), f(max(v), d)))
  sprintf("%s (%s to %s)", f(m, ifelse(m == round(m), 0, 1)), f(min(v), 0), f(max(v), 0)) }
cnt <- function(x, g, N) { k <- sum(x[g], na.rm = TRUE); nn <- sum(!is.na(x[g])); if (nn == N) as.character(k) else sprintf("%d/%d", k, nn) }
E <- list()                                                                                  # key -> c(high, low, all, n_high, n_low)
num_row <- function(key, v, d, dr = d, how = "msd", md = NA, sub = rep(TRUE, 12)) { fn <- if (how == "msd") function(x) msd(x, d, dr) else function(x) med(x, md)
  v <- ifelse(sub, v, NA); E[[key]] <<- c(fn(v[hi]), fn(v[lo]), fn(v), sum(!is.na(v[hi])), sum(!is.na(v[lo]))) }
cnt_row <- function(key, x) E[[key]] <<- c(cnt(x, hi, 6), cnt(x, lo, 6), cnt(x, hi | lo, 12), sum(!is.na(x[hi])), sum(!is.na(x[lo])))
lev_row <- function(key, x, levels) for (l in levels) E[[paste0(key, ":", l)]] <<- c(sum(x[hi] == l, na.rm = TRUE), sum(x[lo] == l, na.rm = TRUE), sum(x == l, na.rm = TRUE), sum(!is.na(x[hi])), sum(!is.na(x[lo])))

# demographic characteristics and body size
num_row("age", MS$age, 1, 0); cnt_row("women", as.numeric(MS$sex == "F")); num_row("weight", n("MEX/SOMATOM/t_somatom_som_weight"), 1); num_row("bmi", MS$bmi, 1)
smoke <- ifelse(yes("rau_3") == 1, "current", ifelse(yes("rau_1") == 1, "former", "never")); stopifnot(!anyNA(I("rau_1"))); lev_row("smoking", smoke, c("never", "former", "current"))
stopifnot(!anyNA(I("alko_2")) || all(I("alko_2")[!is.na(I("alko_2"))] %in% 0:4)); cnt_row("alcohol_4wk", yes("alko_2", 4)); stopifnot(!anyNA(I("sozio_5"))); cnt_row("living_alone", as.numeric(I("sozio_5") == 1))
# kidney function
num_row("mGFR", MS$mGFR, 1); lev_row("kdigo_g", MS$kdigo, c("G1", "G2", "G3a", "G3b", "G4", "G5"))
num_row("crea", L("crea_s"), 0); num_row("eGFR09", M$eGFR09, 0); num_row("urea", L("urea_s"), 1); num_row("uric", L("hrs_s"), 0)
uacr <- r1(L("alb_u_crea_u_t"), 1); num_row("uacr", uacr, how = "med", md = 1, d = 1); lev_row("kdigo_a", ifelse(is.na(uacr), NA, ifelse(uacr < 30, "A1", ifelse(uacr <= 300, "A2", "A3"))), c("A1", "A2", "A3"))
# blood pressure (mean of readings 1 to 3 per participant, to one decimal) and pulse-wave velocity
bp <- function(p) r1(rowMeans(sapply(1:3, function(i) n(sprintf("MEX/BLOODPRE/t_bloodpre_rr_%s%d", p, i)))), 1)
num_row("sbp", bp("ps"), 0); num_row("dbp", bp("pd"), 0); num_row("hr", bp("hr"), 0); num_row("pwv", n("MEX/PWV/t_pwv_pwv_velocity"), 1)
# coexisting conditions and medication (study interview)
for (k in c("khk_1", "diab_1", "mi_1", "mi_4", "mi_5", "mi_8", "herz_1", "stroke_1", "khk_10", "niere_1", "stoff_1", "stoff_2", "lunge_1", "krebs_1", "med_3", "inan_14")) stopifnot(all(I(k) %in% c(0, 1)))
cnt_row("htn_dx", yes("khk_1")); cnt_row("t2dm", as.numeric(yes("diab_1") == 1 & yes("diab_3", 2) == 1)); stopifnot(identical(yes("diab_1"), yes("diab_3", 2))); cnt_row("dyslip", yes("stoff_1"))
cvd <- pmax(yes("mi_1"), yes("herz_1"), yes("stroke_1"), yes("khk_10"), yes("mi_8")); cnt_row("cvd", cvd)
cnt_row("mi", yes("mi_1")); cnt_row("hf", yes("herz_1")); cnt_row("stroke", yes("stroke_1")); cnt_row("pad", yes("khk_10")); cnt_row("cabg", yes("mi_8")); cnt_row("af", yes("mi_5")); cnt_row("cath", yes("mi_4"))
cnt_row("kidney_dx", yes("niere_1")); cnt_row("lung", yes("lunge_1")); cnt_row("cancer", yes("krebs_1")); cnt_row("ra", yes("rheum_1_1")); cnt_row("gout", yes("stoff_2"))
cnt_row("htn_rx", yes("khk_2")); cnt_row("dm_insulin", yes("diab_2c")); cnt_row("dm_tablets", yes("diab_2b")); cnt_row("drugs_ge4", yes("med_3"))
# laboratory values
num_row("hgb", r1(L("hgb") * 1.6114, 1), 1); num_row("wbc", L("wbc"), 2); num_row("lymph", L("ly_e"), 2); num_row("potassium", L("k_s"), 1); num_row("hba1c", L("hba1c"), 1)
num_row("chol", L("chol_s"), 2); num_row("ldl", L("ldlch"), 2); num_row("hdl", L("hdlch"), 2); num_row("tg", L("tg_s"), 2)
# physical function
g <- n("MEX/GAIT/t_gait_gait_velocity"); num_row("gait", r1(ifelse(g > 10, g / 100, g), 3), 2)
num_row("tug", pmin(n("MEX/TUG/t_tug_tug_timer_time"), n("MEX/TUG/t_tug_tug_timer_time_2"), na.rm = TRUE), 1); num_row("chair5", n("MEX/JUMP_5CHRT/t_jump_5chrt_jump_5chrt_totaltime"), 1)
grip <- apply(sapply(c(outer(1:3, c("left", "right"), function(t, s) sprintf("MEX/HANDGRIP/t_handgrip_greif_m%d_%s", t, s))), n), 1, max, na.rm = TRUE)
num_row("grip_F", grip, 1, sub = MS$sex == "F"); num_row("grip_M", grip, 1, sub = MS$sex == "M")
jmp <- sapply(c("", "_2", "_3"), function(s) n(paste0("MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_jumpheight", s))); num_row("jump_cm", apply(jmp, 1, function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)), 0)
num_row("tinetti", M$tinetti, how = "med", d = 0); rec <- n("MEX/TINETTI/t_tinetti_tinetti_score"); stopifnot(all(rec[!is.na(rec)] == M$tinetti[!is.na(rec)]), sum(!is.na(rec)) == 7)
cnt_row("walking_aid", as.numeric(yes("hilf_1_1") == 1 | yes("hilf_1_4") == 1)); cnt_row("care_level", yes("inan_14"))
# body composition and bone density
num_row("fat_pct", r1(n("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_fat"), 1), 1); num_row("lean_kg", r1(r1(n("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_lean_mass") / 1000, 2), 1), 1)
num_row("hip_t", pmin(n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score"), n("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score_right")), 1)
# cognition and mood
num_row("mmse", n("MEX/MMSE/t_mmse_mmse_score"), how = "med", d = 0)
G <- sapply(1:15, function(i) I(paste0("gds_", i))); stopifnot(all(G %in% c(0, 1))); G[, c(1, 5, 7, 11, 13)] <- 1 - G[, c(1, 5, 7, 11, 13)]; num_row("gds15", rowSums(G), how = "med", d = 0)

# ---- comparison with the table
D <- T1[T1$high != "", ]; stopifnot(!anyDuplicated(D$key)); bad <- 0
for (k in D$key) { if (is.null(E[[k]])) { cat("NOT RECOMPUTED:", k, "\n"); bad <- bad + 1; next }
  got <- unlist(D[D$key == k, c("high", "low", "all", "n_high", "n_low")]); exp <- as.character(E[[k]])
  if (!identical(unname(got), exp)) { bad <- bad + 1; cat("DIFF", k, "| table:", paste(got, collapse = " | "), "| recomputed:", paste(exp, collapse = " | "), "\n") } }
miss <- setdiff(names(E), D$key); if (length(miss)) cat("recomputed but not in the table:", paste(miss, collapse = ", "), "\n")
cat(sprintf("data rows in the table: %d; recomputed: %d; cells compared: %d; rows that differ: %d\n", nrow(D), length(E), 5 * nrow(D), bad))
if (bad > 0) quit(status = 1)
