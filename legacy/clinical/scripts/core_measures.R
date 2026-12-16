args <- commandArgs(trailingOnly = TRUE)
csv_path <- args[1]; wide_path <- args[2]

# ---- snippet starts ----
raw <- read.csv(csv_path, colClasses = "character", check.names = FALSE)
raw <- raw[, !startsWith(names(raw), "working_files/")]        # 后一半是同名空列
key <- read.csv(wide_path, colClasses = c(probanden_id = "character"))[, c("probanden_id", "donor", "group", "sex")]
raw <- raw[match(key$probanden_id, raw$pseudo_id), ]
num <- function(v) {                                           # 空串和 SAS 特殊缺失码（.A、.P 等）记为 NA
  x <- raw[[v]]; x[x == "" | grepl("^\\.[A-Z_]?$", x)] <- NA; as.numeric(x)
}
rmax <- function(m) apply(m, 1, function(x) if (all(is.na(x))) NA else max(x, na.rm = TRUE))

d <- key[, c("donor", "group", "sex")]
d$height   <- num("MEX/SOMATOM/t_somatom_som_height")
d$weight   <- num("MEX/SOMATOM/t_somatom_som_weight")
d$bmi      <- d$weight / (d$height / 100)^2
d$waist    <- num("MEX/SOMATOM/t_somatom_som_waist")
d$mgfr_abs <- num("MEX/MGFR/t_mgfr_mgfr_mgfr")                                   # mL/min
d$mgfr_idx <- d$mgfr_abs * 1.73 / (0.007184 * d$weight^0.425 * d$height^0.725)   # DuBois

bp <- function(p) rowMeans(sapply(1:3, function(i) num(sprintf("MEX/BLOODPRE/t_bloodpre_rr_%s%d", p, i))))
d$sbp <- bp("ps"); d$dbp <- bp("pd"); d$hr <- bp("hr")                           # 第 1-3 次读数均值

gv <- function(v) { x <- num(v); ifelse(x > 10, x / 100, x) }                    # 大于 10 的是 cm/s
d$gait_usual <- gv("MEX/GAIT/t_gait_gait_velocity")
d$gait_max   <- gv("MEX/GAIT/t_gait_gait_velocity_max")
d$tug        <- pmin(num("MEX/TUG/t_tug_tug_timer_time"), num("MEX/TUG/t_tug_tug_timer_time_2"))
grip <- sapply(c(outer(1:3, c("left", "right"), function(i, s) sprintf("MEX/HANDGRIP/t_handgrip_greif_m%d_%s", i, s))), num)
d$grip_max   <- rmax(grip)
d$chair5     <- num("MEX/JUMP_5CHRT/t_jump_5chrt_jump_5chrt_totaltime")

tin <- c(balance = 3, standup = 5, standup_balance = 4, standing_stability = 4, balance_closedeyes = 3, rotation = 4, push = 4, sitdown = 2,
         step_initiation = 3, step_height = 3, step_length = 3, step_symmetry = 2, step_continuity = 3, step_deviation = 3, trunk_stability = 2, step_width = 2)
Tm <- sapply(names(tin), function(k) num(paste0("MEX/TINETTI/t_tinetti_tinetti_", k)))
d$tinetti <- 28 - rowSums(sweep(-Tm, 2, tin, "+"))                               # 28 减去各条目距最高编码的差

jmp <- function(v) rmax(sapply(c("", "_2", "_3"), function(s) num(paste0("MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_", v, s))))
d$jump_height <- jmp("jumpheight"); d$jump_efi <- jmp("efi")

d$dxa_spine_t <- num("MEX/DXA_APSPINE/t_dxa_apspine_dxa_apspine_t_score")
d$dxa_hip_l_t <- num("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score")
d$dxa_hip_r_t <- num("MEX/DXA_HIP/t_dxa_hip_dxa_hip_t_score_right")
d$dxa_fat_pct <- num("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_fat")
d$dxa_lean_kg <- num("MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_lean_mass") / 1000
# ---- snippet ends ----

W <- read.csv(wide_path)
chk <- c(height = "height_cm", weight = "weight_kg", waist = "waist_cm", mgfr_abs = "mgfr_abs", sbp = "sbp_mean_1to3", dbp = "dbp_mean_1to3", hr = "hr_mean_1to3",
         gait_usual = "gait_usual_m_s", gait_max = "gait_max_m_s", tug = "tug_best_s", grip_max = "grip_max_kg", chair5 = "chair_rise_5x_s", tinetti = "tinetti_total",
         jump_height = "jump_s2lj_height_max_cm", jump_efi = "jump_s2lj_efi_max_pct", dxa_spine_t = "dxa_spine_t", dxa_hip_l_t = "dxa_hip_left_t",
         dxa_hip_r_t = "dxa_hip_right_t", dxa_fat_pct = "dxa_fat_pct", dxa_lean_kg = "dxa_lean_kg", bmi = "bmi", mgfr_idx = "mgfr_indexed_recalc")
for (k in names(chk)) {
  a <- d[[k]]; b <- W[[chk[[k]]]]
  cat(sprintf("%-12s max|diff| = %.4f  NA pattern equal: %s  n = %d\n", k, max(abs(a - b), na.rm = TRUE), identical(is.na(a), is.na(b)), sum(!is.na(a))))
}
print(d[, c("donor", "mgfr_idx", "sbp", "gait_usual", "tug", "grip_max", "chair5", "tinetti", "jump_height")], digits = 4)
