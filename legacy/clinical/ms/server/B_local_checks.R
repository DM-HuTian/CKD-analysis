# ============================================================
# Local (Mac): the same robustness checks for BACH2, MIF, IL1B and the monocyte TNF-a/NF-kB and OXPHOS scores
# Version 2 (2026-11-19): interview items added as covariates; donors left out follow Supplementary Fig. 14b
# Needs: donor_features_for_clinical_checks.csv exported on the server, and SuppFig14_source_data.csv (clinical covariates, de-identified)
# ============================================================
library(glmmTMB)
base <- "~/Documents/Claude/Projects/singcell/临床数据补充分析_2026-11-19"
feat <- read.csv("~/Desktop/donor_features_for_clinical_checks.csv")            # 从服务器下载后放在桌面；放别处就改这一行
clin <- read.csv(file.path(base, "figures/SuppFig14_source_data.csv"))
x <- merge(clin, feat[, setdiff(names(feat), "mGFR")], by = "donor"); stopifnot(nrow(x) == 12)

zs <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
x$deep <- as.numeric(x$depth_batch == "Deep"); x$male <- as.numeric(x$sex == "M"); x$late <- as.numeric(x$examination_period == "late")
x$log_uacr <- log10(x$uacr_mg_g); x$grip_z <- ave(x$grip_kg, x$sex, FUN = zs)
x$performance <- rowMeans(cbind(zs(x$gait_speed_m_s), -zs(x$tug_s), -zs(x$chair_rise_5x_s), x$grip_z), na.rm = TRUE)
x$lab <- sub("HIGH", "H", sub("LOW", "L", x$donor))

MONO <- "cMono"                                                                # 经典单核细胞的定义：导出时对照表里更接近稿件的那一种，"cMono"（final_celltype）或 "cMonoSR"（SingleR）
FEAT <- setNames(c("BACH2, naive CD8", "BACH2, CD8", "MIF, CD8", "IL1B, classical monocytes", "TNF-a/NF-kB score, classical monocytes", "TNF-a/NF-kB score with IEG", "OXPHOS score, CD8"),
                 c("BACH2_naiveCD8_log2cpm", "BACH2_CD8_log2cpm", "MIF_CD8_log2cpm", sprintf("IL1B_%s_log2cpm", MONO), paste0("nfkb_", MONO), sprintf("nfkb_%s_withIEG", MONO), "oxphos_CD8"))
COVS <- c("age", "male", "bmi", "waist_cm", "body_fat_pct", "lean_mass_kg", "sbp_mmhg", "dbp_mmhg", "heart_rate_per_min", "hba1c_pct", "ldl_mmol_l", "log_uacr", "haemoglobin_g_dl",
          "lymphocytes_gpt_l", "monocytes_gpt_l", "nlr", "gait_speed_m_s", "tug_s", "chair_rise_5x_s", "grip_z", "tinetti", "performance", "clock_time_blood_h", "hours_since_meal",
          "days_since_vaccination", "late",
          # 访谈条目（按数据字典解码；1 = 是，0 = 否）
          "hypertension_treated", "diabetes", "cardiovascular_disease", "atrial_fibrillation", "cardiac_catheterisation", "cardiometabolic_diagnoses", "four_or_more_drugs",
          "ever_smoker", "alcohol_4_per_week", "covid19_reported", "gds15")
stopifnot(all(COVS %in% names(x)))
# 逐组去掉的供者：6 周内急性疾病；癌症；类风湿关节炎；现吸烟；糖尿病；HbA1c >= 6.5%；体检早 57 天；体能最差；mGFR 最低
EXCL <- list(c("H6", "L6"), "H1", c("H1", "L4"), c("H5", "H6"), c("L2", "L5"), c("H6", "L2"), "H5", "L1", "L5")

# 偏 Spearman：特征与 mGFR 的相关，调整 Z 里的各列（秩残差的 Pearson 相关，与稿件 Fig. 5e 相同）
pcor <- function(f, g, Z) { ok <- complete.cases(f, g, Z); R <- as.data.frame(lapply(Z[ok, , drop = FALSE], rank))
  c(rho = cor(resid(lm(rank(f[ok]) ~ ., data = R)), resid(lm(rank(g[ok]) ~ ., data = R))), n = sum(ok)) }

# ---------- 1. 每个特征：只调整批次；再逐个加入一个临床协变量；再逐组去掉供者 ----------
adj <- do.call(rbind, lapply(names(FEAT), function(f) do.call(rbind, lapply(COVS, function(v) {
  ok <- !is.na(x[[f]]) & !is.na(x[[v]]); if (length(unique(x[[v]][ok])) < 2) return(NULL)             # 协变量在这批供者里没有变化时跳过
  b <- pcor(x[[f]][ok], x$mGFR[ok], x[ok, "deep", drop = FALSE]); a <- pcor(x[[f]][ok], x$mGFR[ok], x[ok, c("deep", v)])
  data.frame(feature = FEAT[[f]], covariate = v, n = a[["n"]], rho_batch_only_same_n = b[["rho"]], rho_adjusted = a[["rho"]], change = a[["rho"]] - b[["rho"]]) }))))
exc <- do.call(rbind, lapply(names(FEAT), function(f) do.call(rbind, lapply(EXCL, function(e) { k <- !x$lab %in% e; a <- pcor(x[[f]][k], x$mGFR[k], x[k, "deep", drop = FALSE])
  data.frame(feature = FEAT[[f]], left_out = paste(e, collapse = ", "), n = a[["n"]], rho = a[["rho"]]) }))))
summ <- do.call(rbind, lapply(names(FEAT), function(f) { b <- pcor(x[[f]], x$mGFR, x[, "deep", drop = FALSE]); a <- adj[adj$feature == FEAT[[f]], ]; e <- exc[exc$feature == FEAT[[f]], ]; w <- which.max(abs(a$change))
  data.frame(feature = FEAT[[f]], n = b[["n"]], rho_mGFR_batch_adjusted = b[["rho"]], adjusted_min = min(a$rho_adjusted), adjusted_max = max(a$rho_adjusted),
             largest_change = a$change[w], by_covariate = a$covariate[w], left_out_min = min(e$rho), left_out_max = max(e$rho)) }))
num <- sapply(summ, is.numeric); summ[num] <- round(summ[num], 2); print(summ, row.names = FALSE)     # 正的 rho = mGFR 越高特征越高

# ---------- 2. 三个基因的计数模型：负二项回归，文库大小作偏移量，每升高 10 mL/min/1.73 m² 的表达倍数 ----------
nb <- function(gene, pop, v = NULL) { dat <- x[x[[paste0("n_", pop)]] >= 10, ]; dat$cnt <- dat[[sprintf("%s_%s_count", gene, pop)]]; dat$lib <- dat[[paste0("lib_", pop)]]
  rhs <- "I(mGFR / 10) + depth_batch"
  if (!is.null(v)) { dat <- dat[!is.na(dat[[v]]), ]; if (length(unique(dat[[v]])) < 2) return(NULL); dat$cv <- if (length(unique(dat[[v]])) == 2) dat[[v]] else zs(dat[[v]]); rhs <- paste(rhs, "+ cv") }
  fm <- as.formula(paste("cnt ~", rhs, "+ offset(log(lib))")); model <- "negative binomial"
  m <- tryCatch(suppressWarnings(glmmTMB(fm, family = nbinom2(), data = dat)), error = function(e) NULL)
  if (!is.null(m) && isTRUE(m$sdr$pdHess)) co <- summary(m)$coefficients$cond[2, ] else {          # 负二项不收敛（离散度估不出来）时改用拟泊松
    co <- summary(glm(fm, family = quasipoisson(), data = dat))$coefficients[2, ]; model <- "quasi-Poisson" }
  data.frame(gene = gene, population = pop, covariate = ifelse(is.null(v), "none", v), n = nrow(dat), ratio = exp(co[[1]]), lo = exp(co[[1]] - 1.96 * co[[2]]), hi = exp(co[[1]] + 1.96 * co[[2]]), P = co[[4]], model = model) }
cm <- do.call(rbind, lapply(list(c("BACH2", "naiveCD8"), c("BACH2", "CD8"), c("MIF", "CD8"), c("IL1B", MONO)), function(g) do.call(rbind, lapply(c(list(NULL), as.list(COVS)), function(v) nb(g[1], g[2], v)))))
num <- sapply(cm, is.numeric); cmr <- cm; cmr[num] <- round(cm[num], 3)
print(cmr[cmr$covariate == "none", ], row.names = FALSE)                          # 未加临床协变量
print(aggregate(ratio ~ gene + population, cm[cm$covariate != "none", ], function(v) sprintf("%.2f to %.2f", min(v), max(v))), row.names = FALSE)   # 逐个加入协变量后的范围
print(table(cm$model))                                                             # 各用了哪种模型

out <- file.path(path.expand(base), "tables")
write.csv(adj, file.path(out, "other_features_adjusted_partial_rho.csv"), row.names = FALSE); write.csv(exc, file.path(out, "other_features_left_out.csv"), row.names = FALSE)
write.csv(cm,  file.path(out, "other_features_count_models.csv"), row.names = FALSE)
