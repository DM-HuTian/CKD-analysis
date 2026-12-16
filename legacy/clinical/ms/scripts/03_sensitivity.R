# Sensitivity of the primary estimate (naive fraction of CD8 T cells vs measured GFR; beta-binomial, depth batch in the model)
# to clinical covariates added one at a time and to the exclusion of donors with clinical flags.
suppressPackageStartupMessages(library(glmmTMB))
OUT <- "/home/claude/clin/ms/out"; M <- read.csv(file.path(OUT, "donor_master.csv"))
I <- read.csv(file.path(OUT, "interview_decoded.csv")); stopifnot(identical(M$donor, I$donor), identical(as.numeric(M$dm_interview), as.numeric(I$dm_dx)))   # interview items decoded with the data dictionary
M <- cbind(M, I[, setdiff(names(I), c("donor", "group"))])
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
M$male <- as.numeric(M$sex == "M"); M$late <- as.numeric(M$exam_period == "late"); M$log_uacr <- log10(M$uacr); M$grip_z <- ave(M$grip, M$sex, FUN = z)
fit <- function(dat, cov = NULL, gfr = "mGFR") {
  rhs <- sprintf("I(%s / 10)", gfr); if (length(unique(dat$batch)) > 1) rhs <- paste(rhs, "+ batch"); if (!is.null(cov)) rhs <- paste(rhs, "+ cv")
  if (!is.null(cov)) dat$cv <- if (length(unique(dat[[cov]])) == 2) dat[[cov]] else z(dat[[cov]])
  wmsg <- NULL
  m <- withCallingHandlers(glmmTMB(as.formula(paste("cbind(nN8, nCD8 - nN8) ~", rhs)), family = betabinomial(), data = dat), warning = function(w) { wmsg <<- c(wmsg, conditionMessage(w)); invokeRestart("muffleWarning") })
  co <- summary(m)$coefficients$cond; r <- grep("^I\\(", rownames(co))
  o <- c(OR = exp(co[r, 1]), lo = exp(co[r, 1] - 1.96 * co[r, 2]), hi = exp(co[r, 1] + 1.96 * co[r, 2]), P = co[r, 4], ok = as.numeric(isTRUE(m$sdr$pdHess) && is.null(wmsg)))
  if (!is.null(cov)) o <- c(o, cov_OR = exp(co["cv", 1]), cov_lo = exp(co["cv", 1] - 1.96 * co["cv", 2]), cov_hi = exp(co["cv", 1] + 1.96 * co["cv", 2]), cov_P = co["cv", 4])
  o }
sp <- function(a, b) cor(a, b, method = "spearman")
pc <- function(a, b, zc) cor(resid(lm(rank(a) ~ rank(zc))), resid(lm(rank(b) ~ rank(zc))))
base <- fit(M); cat(sprintf("primary: OR %.3f (%.3f-%.3f), P = %.4f\n", base["OR"], base["lo"], base["hi"], base["P"]))
stopifnot(abs(base["OR"] - 1.27) < 0.006, abs(base["lo"] - 1.09) < 0.006, abs(base["hi"] - 1.47) < 0.006)      # reproduces the manuscript's primary estimate

COV <- list(  # variable, label, domain
  c("age", "Age", "Demographics and body composition"), c("male", "Sex", "Demographics and body composition"), c("bmi", "Body-mass index", "Demographics and body composition"),
  c("waist", "Waist circumference", "Demographics and body composition"), c("fat_pct", "Body fat (DXA)", "Demographics and body composition"), c("lean_kg", "Lean mass (DXA)", "Demographics and body composition"),
  c("sbp", "Systolic blood pressure", "Blood pressure"), c("dbp", "Diastolic blood pressure", "Blood pressure"), c("hr", "Heart rate", "Blood pressure"),
  c("hba1c", "HbA1c", "Metabolic and kidney damage"), c("ldl", "LDL cholesterol", "Metabolic and kidney damage"), c("log_uacr", "Albumin-to-creatinine ratio (log)", "Metabolic and kidney damage"),
  c("hgb", "Haemoglobin", "Blood count"), c("lymph", "Lymphocyte count", "Blood count"), c("mono_cbc", "Monocyte count", "Blood count"), c("nlr", "Neutrophil-to-lymphocyte ratio", "Blood count"),
  c("gait", "Usual gait speed", "Physical performance"), c("tug", "Timed up-and-go", "Physical performance"), c("chair5", "Five-times chair rise", "Physical performance"),
  c("grip_z", "Grip strength (sex-standardized)", "Physical performance"), c("tinetti", "Tinetti score", "Physical performance"), c("perf", "Physical performance score", "Physical performance"),
  c("blood_clock_h", "Clock time of blood sampling", "Sampling conditions"), c("meal_h", "Time since last meal", "Sampling conditions"),
  c("vacc_days", "Days since last recorded vaccination", "Sampling conditions"), c("late", "Examination period (late vs early)", "Sampling conditions"),
  c("label_interval_days", "Days from blood sampling to date in sample label", "Sampling conditions"),
  c("htn_rx", "Hypertension, treated", "History (study interview)"), c("dm_dx", "Diabetes", "History (study interview)"), c("cvd", "Cardiovascular disease", "History (study interview)"),
  c("af", "Atrial fibrillation", "History (study interview)"), c("cath", "Cardiac catheterisation", "History (study interview)"), c("cardiomet_n", "Cardiometabolic diagnoses, number", "History (study interview)"),
  c("drugs_ge4", "Four or more drugs", "History (study interview)"), c("smoke_ever", "Ever smoker", "History (study interview)"), c("alcohol_4wk", "Alcohol four or more times a week", "History (study interview)"),
  c("covid_ever", "COVID-19 reported", "History (study interview)"), c("gds15", "Depressive symptoms (GDS-15)", "History (study interview)"))
A <- do.call(rbind, lapply(COV, function(s) { v <- s[1]; d <- M[!is.na(M[[v]]), ]; u <- fit(d); a <- fit(d, v)
  data.frame(type = "adjusted", domain = s[3], label = s[2], variable = v, n = nrow(d), excluded = paste(setdiff(M$donor, d$donor), collapse = ", "),
             OR_unadj_same_n = u[["OR"]], lo_unadj = u[["lo"]], hi_unadj = u[["hi"]], OR = a[["OR"]], lo = a[["lo"]], hi = a[["hi"]], P = a[["P"]], converged = a[["ok"]] * u[["ok"]],
             cov_OR = a[["cov_OR"]], cov_lo = a[["cov_lo"]], cov_hi = a[["cov_hi"]], cov_P = a[["cov_P"]],
             rho_same_n = sp(d$naive_cd8_pct, d$mGFR), rho_partial = pc(d$naive_cd8_pct, d$mGFR, d[[v]]), batch_in_model = length(unique(d$batch)) > 1) }))
EXC <- list(c("HIGH6,LOW6", "Acute illness in the 6 weeks before the interview"), c("HIGH1", "Cancer"), c("HIGH1,LOW4", "Rheumatoid arthritis"), c("HIGH5,HIGH6", "Current smokers"),
            c("LOW2,LOW5", "Diabetes diagnosed by a physician"), c("HIGH6,LOW2", "HbA1c of 6.5% or higher"), c("LOW2,LOW5,HIGH6", "Diabetes or HbA1c of 6.5% or higher"), c("HIGH5", "Clinical examination 57 days before blood sampling"),
            c("LOW1", "Lowest physical performance"), c("LOW5", "Measured GFR below 15 mL/min/1.73 m²"), c("HIGH4", "Measured GFR differing between data sources"))
E <- do.call(rbind, lapply(EXC, function(s) { ex <- strsplit(s[1], ",")[[1]]; d <- M[!M$donor %in% ex, ]; a <- fit(d)
  data.frame(type = "excluded", domain = "Exclusion of donors", label = s[2], variable = s[1], n = nrow(d), excluded = paste(ex, collapse = ", "), OR_unadj_same_n = NA, lo_unadj = NA, hi_unadj = NA,
             OR = a[["OR"]], lo = a[["lo"]], hi = a[["hi"]], P = a[["P"]], converged = a[["ok"]], cov_OR = NA, cov_lo = NA, cov_hi = NA, cov_P = NA, rho_same_n = sp(d$naive_cd8_pct, d$mGFR), rho_partial = NA, batch_in_model = TRUE) }))
alt <- fit(M, gfr = "mGFR_recalc")
X <- data.frame(type = "alternative", domain = "Alternative exposure", label = "Measured GFR recalculated from the clinical database", variable = "mGFR_recalc", n = 12, excluded = "", OR_unadj_same_n = NA, lo_unadj = NA, hi_unadj = NA,
                OR = alt[["OR"]], lo = alt[["lo"]], hi = alt[["hi"]], P = alt[["P"]], converged = alt[["ok"]], cov_OR = NA, cov_lo = NA, cov_hi = NA, cov_P = NA, rho_same_n = sp(M$naive_cd8_pct, M$mGFR_recalc), rho_partial = NA, batch_in_model = TRUE)
P0 <- data.frame(type = "primary", domain = "Primary model", label = "Measured GFR, depth batch in the model", variable = "none", n = 12, excluded = "", OR_unadj_same_n = NA, lo_unadj = NA, hi_unadj = NA,
                 OR = base[["OR"]], lo = base[["lo"]], hi = base[["hi"]], P = base[["P"]], converged = base[["ok"]], cov_OR = NA, cov_lo = NA, cov_hi = NA, cov_P = NA, rho_same_n = sp(M$naive_cd8_pct, M$mGFR), rho_partial = NA, batch_in_model = TRUE)
S <- rbind(P0, A, E, X); S$change <- S$OR - ifelse(is.na(S$OR_unadj_same_n), base[["OR"]], S$OR_unadj_same_n)
write.csv(S, file.path(OUT, "sensitivity_naive_cd8.csv"), row.names = FALSE, fileEncoding = "UTF-8")
num <- sapply(S, is.numeric); P <- S; P[num] <- lapply(S[num], function(v) round(v, 3))
print(P[, c("label", "n", "OR_unadj_same_n", "OR", "lo", "hi", "P", "converged", "cov_OR", "cov_P", "rho_same_n", "rho_partial", "change")], row.names = FALSE, right = FALSE)
a <- S[S$type == "adjusted", ]
cat("\nadjusted OR range:", round(range(a$OR), 2), "| converged all:", all(S$converged == 1), "| max |change| excluding DBP:", round(max(abs(a$change[a$variable != "dbp"])), 3),
    "| DBP change:", round(a$change[a$variable == "dbp"], 3), "\n")
cat("covariate P range:", round(range(a$cov_P), 3), "| covariates with P < 0.05:", paste(a$label[a$cov_P < 0.05], collapse = "; "), "\n")
cat("partial rho range:", round(range(a$rho_partial), 2), "| exclusion OR range:", round(range(S$OR[S$type == "excluded"]), 2), "\n")
