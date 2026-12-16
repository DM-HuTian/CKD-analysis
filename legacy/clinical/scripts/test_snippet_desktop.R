.libPaths(c("/home/claude/Rlib", .libPaths()))
args <- commandArgs(trailingOnly = TRUE)
code <- readLines("scripts/snippet_desktop.R", encoding = "UTF-8")
stopifnot(startsWith(code[1], 'dir <- "~/Desktop"'))
code[1] <- sprintf('dir <- "%s"', args[1])                      # only the folder is changed for the test
w <- NULL
res <- withCallingHandlers(eval(parse(text = code, encoding = "UTF-8"), envir = globalenv()), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
cat("warnings:", length(w), "\n"); if (length(w)) print(unique(w))
W <- read.csv(args[2])
stopifnot(identical(d$donor, W$donor), identical(d$group, W$group), identical(d$sex, W$sex))
chk <- c(height = "height_cm", weight = "weight_kg", waist = "waist_cm", mgfr_abs = "mgfr_abs", sbp = "sbp_mean_1to3", dbp = "dbp_mean_1to3", hr = "hr_mean_1to3",
         gait_usual = "gait_usual_m_s", gait_max = "gait_max_m_s", tug = "tug_best_s", grip_max = "grip_max_kg", chair5 = "chair_rise_5x_s", tinetti = "tinetti_total",
         jump_height = "jump_s2lj_height_max_cm", jump_efi = "jump_s2lj_efi_max_pct", dxa_spine_t = "dxa_spine_t", dxa_hip_l_t = "dxa_hip_left_t",
         dxa_hip_r_t = "dxa_hip_right_t", dxa_fat_pct = "dxa_fat_pct", dxa_lean_kg = "dxa_lean_kg", bmi = "bmi", mgfr_idx = "mgfr_indexed_recalc")
mx <- sapply(names(chk), function(k) max(abs(d[[k]] - W[[chk[[k]]]]), na.rm = TRUE))
na_ok <- sapply(names(chk), function(k) identical(is.na(d[[k]]), is.na(W[[chk[[k]]]])))
cat("columns checked:", length(chk), "| max abs diff overall:", signif(max(mx), 3), "| NA patterns identical:", all(na_ok), "| dim(d):", dim(d), "\n")
cat("donor/group/sex identical to the delivered table: TRUE\n")
print(d[, c("donor", "group", "sex", "mgfr_idx", "sbp", "gait_usual", "tug", "grip_max", "tinetti")], digits = 4)
