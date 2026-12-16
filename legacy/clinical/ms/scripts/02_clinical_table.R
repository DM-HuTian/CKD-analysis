# Supplementary table: clinical characteristics by group, in the conventions of manuscript Table 1
# (mean +/- SD (range); two-sided exact permutation rank-sum test with mid-ranks; Fisher's exact test for counts).
OUT <- "/home/claude/clin/ms/out"; M <- read.csv(file.path(OUT, "donor_master.csv"))
I <- read.csv(file.path(OUT, "interview_decoded.csv")); stopifnot(identical(M$donor, I$donor), identical(as.numeric(M$dm_interview), as.numeric(I$dm_dx)))   # interview items decoded with the data dictionary
M <- cbind(M, I[, setdiff(names(I), c("donor", "group"))])
hi <- M$group == "HIGH"; lo <- M$group == "LOW"
perm_p <- function(x, y) { x <- x[!is.na(x)]; y <- y[!is.na(y)]; n1 <- length(x); N <- n1 + length(y); if (n1 < 2 || N - n1 < 2) return(c(NA, NA))
  r <- rank(c(x, y)); obs <- abs(sum(r[1:n1]) - n1 * (N + 1) / 2); cmb <- combn(N, n1); s <- abs(colSums(matrix(r[cmb], nrow = n1)) - n1 * (N + 1) / 2)
  c(mean(s >= obs - 1e-9), 2 / ncol(cmb)) }
stopifnot(abs(perm_p(M$mGFR[hi], M$mGFR[lo])[1] - 2 / 924) < 1e-12)          # reproduces the manuscript's P = 0.0022 for mGFR
# Values are rounded half up on the decimal value (a mean of exactly 38.55 is printed as 38.6), independent of binary floating-point representation
f <- function(v, d) { x <- round(v * 10^d, 8); r <- floor(abs(x) + 0.5) * sign(x) / 10^d; r[r == 0] <- 0; sub("-", "\u2212", formatC(r, format = "f", digits = d), fixed = TRUE) }
msd <- function(v, d) { v <- v[!is.na(v)]; sprintf("%s ± %s (%s to %s)", f(mean(v), d), f(sd(v), d), f(min(v), d), f(max(v), d)) }
med <- function(v, d) { v <- v[!is.na(v)]; sprintf("%s (%s to %s)", f(median(v), d), f(min(v), d), f(max(v), d)) }
fp  <- function(p) if (is.na(p)) "" else if (p > 0.995) "1.0" else formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")
spec <- list(   # column, label, digits, summary, domain
  c("mGFR", "Measured GFR, mL/min/1.73 m²", 1, "msd", "Kidney"), c("crea", "Serum creatinine, µmol/L", 0, "msd", "Kidney"),
  c("eGFR09", "Estimated GFR (CKD-EPI 2009), mL/min/1.73 m²", 0, "msd", "Kidney"), c("urea", "Serum urea, mmol/L", 1, "msd", "Kidney"),
  c("uric", "Serum uric acid, µmol/L", 0, "msd", "Kidney"), c("uacr", "Urinary albumin-to-creatinine ratio, mg/g, median (range)", 1, "med", "Kidney"),
  c("hgb", "Haemoglobin, g/dL", 1, "msd", "Blood count"), c("wbc", "Leukocytes, 10⁹/L", 2, "msd", "Blood count"), c("neut", "Neutrophils, 10⁹/L", 2, "msd", "Blood count"),
  c("lymph", "Lymphocytes, 10⁹/L", 2, "msd", "Blood count"), c("mono_cbc", "Monocytes, 10⁹/L", 2, "msd", "Blood count"),
  c("nlr", "Neutrophil-to-lymphocyte ratio", 2, "msd", "Blood count"), c("plt", "Platelets, 10⁹/L", 0, "msd", "Blood count"),
  c("hba1c", "HbA1c, %", 1, "msd", "Metabolic"), c("chol", "Total cholesterol, mmol/L", 2, "msd", "Metabolic"), c("ldl", "LDL cholesterol, mmol/L", 2, "msd", "Metabolic"),
  c("hdl", "HDL cholesterol, mmol/L", 2, "msd", "Metabolic"), c("tg", "Triglycerides, mmol/L", 2, "msd", "Metabolic"),
  c("sbp", "Systolic blood pressure, mmHg", 0, "msd", "Cardiovascular"), c("dbp", "Diastolic blood pressure, mmHg", 0, "msd", "Cardiovascular"),
  c("hr", "Heart rate, per min", 0, "msd", "Cardiovascular"), c("pwv", "Pulse-wave velocity, m/s", 1, "msd", "Cardiovascular"),
  c("waist", "Waist circumference, cm", 1, "msd", "Body composition"), c("fat_pct", "Body fat (DXA), %", 1, "msd", "Body composition"),
  c("lean_kg", "Lean mass (DXA), kg", 1, "msd", "Body composition"), c("phase_angle", "Phase angle (bioimpedance), °", 1, "msd", "Body composition"),
  c("gait", "Usual gait speed, m/s", 2, "msd", "Physical performance"), c("tug", "Timed up-and-go, s", 1, "msd", "Physical performance"),
  c("chair5", "Five-times chair rise, s", 1, "msd", "Physical performance"), c("grip", "Grip strength, kg", 1, "msd", "Physical performance"),
  c("tinetti", "Tinetti score (0 to 28), median (range)", 0, "med", "Physical performance"), c("perf", "Physical performance score, z", 2, "msd", "Physical performance"),
  c("mmse", "Mini-Mental State Examination (0 to 30), median (range)", 0, "med", "Cognition"),
  c("meal_h", "Time since last meal, h", 1, "msd", "Blood sampling"))
rows <- lapply(spec, function(s) { v <- M[[s[1]]]; d <- as.integer(s[3]); fn <- if (s[4] == "msd") msd else med; p <- perm_p(v[hi], v[lo])
  data.frame(domain = s[5], characteristic = s[2], n_high = sum(!is.na(v[hi])), high = fn(v[hi], d), n_low = sum(!is.na(v[lo])), low = fn(v[lo], d), P = fp(p[1]), min_attainable_P = signif(p[2], 2), variable = s[1]) })
T <- do.call(rbind, rows)
cnt <- function(x, levels) paste(sapply(levels, function(l) sum(x == l, na.rm = TRUE)), collapse = "/")
fis <- function(a, b) fisher.test(table(factor(a), factor(b)))$p.value
cat_rows <- rbind(
  data.frame(domain = "Kidney", characteristic = "KDIGO GFR category by measured GFR, G1/G2/G3b/G4/G5", n_high = 6, high = cnt(M$kdigo_g[hi], c("G1", "G2", "G3b", "G4", "G5")), n_low = 6,
             low = cnt(M$kdigo_g[lo], c("G1", "G2", "G3b", "G4", "G5")), P = "", min_attainable_P = NA, variable = "kdigo_g"),
  data.frame(domain = "Kidney", characteristic = "KDIGO albuminuria category, A1/A2/A3", n_high = sum(!is.na(M$kdigo_a[hi])), high = cnt(M$kdigo_a[hi], c("A1", "A2", "A3")), n_low = sum(!is.na(M$kdigo_a[lo])),
             low = cnt(M$kdigo_a[lo], c("A1", "A2", "A3")), P = fp(fis(M$kdigo_a[!is.na(M$kdigo_a)], M$group[!is.na(M$kdigo_a)])), min_attainable_P = NA, variable = "kdigo_a"),
  data.frame(domain = "Metabolic", characteristic = "HbA1c of 6.5% or higher, n", n_high = sum(!is.na(M$hba1c_ge65[hi])), high = as.character(sum(M$hba1c_ge65[hi], na.rm = TRUE)), n_low = sum(!is.na(M$hba1c_ge65[lo])),
             low = as.character(sum(M$hba1c_ge65[lo], na.rm = TRUE)), P = fp(fis(M$hba1c_ge65[!is.na(M$hba1c_ge65)], M$group[!is.na(M$hba1c_ge65)])), min_attainable_P = NA, variable = "hba1c_ge65"),
  data.frame(domain = "Metabolic", characteristic = "Diabetes diagnosed by a physician, n†", n_high = 6, high = as.character(sum(M$dm_interview[hi])), n_low = 6,
             low = as.character(sum(M$dm_interview[lo])), P = fp(fis(M$dm_interview, M$group)), min_attainable_P = NA, variable = "dm_interview"),
  data.frame(domain = "Physical performance", characteristic = "Grip strength in women, kg", n_high = sum(hi & M$sex == "F"), high = msd(M$grip[hi & M$sex == "F"], 1), n_low = sum(lo & M$sex == "F"),
             low = msd(M$grip[lo & M$sex == "F"], 1), P = fp(perm_p(M$grip[hi & M$sex == "F"], M$grip[lo & M$sex == "F"])[1]), min_attainable_P = signif(perm_p(M$grip[hi & M$sex == "F"], M$grip[lo & M$sex == "F"])[2], 2), variable = "grip_F"),
  data.frame(domain = "Physical performance", characteristic = "Grip strength in men, kg", n_high = sum(hi & M$sex == "M"), high = msd(M$grip[hi & M$sex == "M"], 1), n_low = sum(lo & M$sex == "M"),
             low = msd(M$grip[lo & M$sex == "M"], 1), P = fp(perm_p(M$grip[hi & M$sex == "M"], M$grip[lo & M$sex == "M"])[1]), min_attainable_P = signif(perm_p(M$grip[hi & M$sex == "M"], M$grip[lo & M$sex == "M"])[2], 2), variable = "grip_M"))
# ---- history, treatment and lifestyle from the study interview (items decoded with the data dictionary)
HX <- "History, treatment and lifestyle (study interview)†"
bin <- function(v, label) { ok <- !is.na(M[[v]]); data.frame(domain = HX, characteristic = label, n_high = sum(ok & hi), high = as.character(sum(M[[v]][hi], na.rm = TRUE)), n_low = sum(ok & lo),
                                                             low = as.character(sum(M[[v]][lo], na.rm = TRUE)), P = fp(fis(M[[v]][ok], M$group[ok])), min_attainable_P = NA, variable = v) }
num <- function(v, label, d) { p <- perm_p(M[[v]][hi], M[[v]][lo]); data.frame(domain = HX, characteristic = label, n_high = sum(!is.na(M[[v]][hi])), high = med(M[[v]][hi], d), n_low = sum(!is.na(M[[v]][lo])),
                                                                                low = med(M[[v]][lo], d), P = fp(p[1]), min_attainable_P = signif(p[2], 2), variable = v) }
stopifnot(identical(M$htn_dx, M$htn_rx))                                       # every donor with diagnosed hypertension reported a prescription
sm <- c("never", "former", "current")
hx_rows <- rbind(
  bin("htn_rx", "Hypertension diagnosed by a physician, with antihypertensive drugs prescribed in the previous 12 months, n"),
  bin("cvd", "Cardiovascular disease (myocardial infarction, heart failure, stroke, peripheral arterial disease or coronary bypass surgery), n"),
  bin("mi", "Myocardial infarction, n"), bin("hf", "Heart failure, n"), bin("af", "Atrial fibrillation, n"), bin("cath", "Cardiac catheterisation, n"),
  num("cardiomet_n", "Cardiometabolic diagnoses (hypertension, diabetes, myocardial infarction, heart failure, atrial fibrillation, stroke, peripheral arterial disease), number, median (range)", 1),
  bin("kidney_dx", "Kidney disease diagnosed by a physician, n"), bin("cancer", "Cancer, n"), bin("ra", "Rheumatoid arthritis, n"),
  bin("drugs_ge4", "Four or more drugs taken currently, n"),
  data.frame(domain = HX, characteristic = "Smoking, never/former/current", n_high = 6, high = cnt(M$smoking[hi], sm), n_low = 6, low = cnt(M$smoking[lo], sm), P = fp(fis(M$smoking, M$group)), min_attainable_P = NA, variable = "smoking"),
  bin("alcohol_4wk", "Alcohol four or more times a week, n"), bin("acute_6wk", "Acute illness in the previous 6 weeks, n"), bin("covid_ever", "COVID-19 reported, n"),
  bin("hosp_12m", "Hospital stay in the previous 12 months, n"), num("gds15", "Geriatric Depression Scale, 15 items (0 to 15), median (range)", 1))
cat_rows <- rbind(cat_rows, hx_rows)
hm <- function(h) sprintf("%02d:%02d", floor(h + 1e-9), round(60 * (h %% 1)))
clk <- function(v) sprintf("%s (%s to %s)", hm(median(v)), hm(min(v)), hm(max(v)))
pc <- perm_p(M$blood_clock_h[hi], M$blood_clock_h[lo])
cat_rows <- rbind(cat_rows, data.frame(domain = "Blood sampling", characteristic = "Clock time of blood sampling, median (range)", n_high = 6, high = clk(M$blood_clock_h[hi]), n_low = 6,
                                       low = clk(M$blood_clock_h[lo]), P = fp(pc[1]), min_attainable_P = signif(pc[2], 2), variable = "blood_clock_h"))
T <- rbind(T, cat_rows)
ord <- c("Kidney", "Blood count", "Metabolic", "Cardiovascular", "Body composition", "Physical performance", "Cognition", HX, "Blood sampling")
pos <- c(blood_clock_h = 0.5, mGFR = 1, kdigo_g = 1.5, crea = 2, eGFR09 = 3, urea = 4, uric = 5, uacr = 6, kdigo_a = 6.5, hba1c = 1, hba1c_ge65 = 1.5, dm_interview = 1.6, grip = 4, grip_F = 4.1, grip_M = 4.2)
T$o1 <- match(T$domain, ord); T$o2 <- ifelse(T$variable %in% names(pos), pos[T$variable], seq_len(nrow(T)) + 10)
T <- T[order(T$o1, T$o2), setdiff(names(T), c("o1", "o2"))]
write.csv(T, file.path(OUT, "SuppTable_clinical_characteristics.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(T[, c("characteristic", "n_high", "high", "n_low", "low", "P")], row.names = FALSE, right = FALSE)
cat("\nblood sampling clock range:", sprintf("%02d:%02d", floor(range(M$blood_clock_h)), round(60 * (range(M$blood_clock_h) %% 1))), "\n")
