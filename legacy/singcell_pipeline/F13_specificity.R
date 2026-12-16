# ============================================================
# F13 — 这是这个程序，还是任何集合都能骑的那条轴？
#
# 背景：model B 的排序里 355 个集合 padj<0.05，274 正 81 负。倾斜是真的。
# 而决定性的证据是 MA_RAT_AGING_UP (NES +1.98, padj 3.4e-3) 和
# MA_RAT_AGING_DN (NES +2.31, padj 2.0e-5) —— 同一个研究的相反两组基因
# 同时在低 mGFR 端富集，DN 还更强。这在生物学上不可能，只能是两个集合
# 都骑上了同一条全局轴。
#
# 本脚本把 F8 的特异性检验在干净的排序（~ batch + group 的 Wald 统计量）
# 上重做：每个集合 vs 2000 个 **大小与表达量分布都匹配** 的随机集合。
#
#   P_specific 小   -> 这个集合比同样大小同样丰度的随机基因组走得更远，特异
#   P_specific ~0.5 -> 它只是骑在全局轴上，富集本身真实但不说明这个程序
#
# 关键设计：**内置对照**，用来验证检验本身有没有判断力。
#   阳性对照（已知是假的）：MA_RAT_AGING_DN / UP、RODWELL_AGING_KIDNEY_UP
#   阴性对照（已知是空的）：VISALA_AGING_LYMPHOCYTE_UP / DN
# 如果检验把 MA_RAT 判成不特异、同时把 NF-kB 判成特异，那它在工作。
# 如果它把所有东西都判成特异，它没有判断力，结果不能用。
#
# 复用 F3_figure_v12.R 留在 session 里的 rk / deg / PATH / enr / GS_B。
# 整段贴进 R，约 1-3 分钟。
# ============================================================
if (!all(vapply(c("rk", "deg", "PATH", "GS_B"), exists, TRUE)))
  stop("先跑 F3_figure_v12.R —— 本脚本复用它的 rk / deg / PATH / GS_B")
NRAND <- 2000
set.seed(1)

# ---- 按表达量分层的匹配池。全局轴最可能就是一条丰度轴，所以必须匹配丰度，
#      只匹配大小是不够的 ----
expr <- setNames(log2(deg$baseMean + 1), deg$gene)[names(rk)]
dec  <- cut(expr, unique(quantile(expr, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
pool <- split(names(rk), dec)
cat(sprintf("排序 %d 个基因，分 %d 个表达量层，每层 %d-%d 个\n",
            length(rk), length(pool), min(lengths(pool)), max(lengths(pool))))

w <- abs(rk); n <- length(rk)
es_of <- function(members) {
  hit <- names(rk) %in% members; k <- sum(hit)
  if (k < 10 || k > 500) return(NA_real_)
  run <- cumsum(ifelse(hit, w, 0)) / sum(w[hit]) - cumsum(!hit) / (n - k)
  run[which.max(abs(run))]
}
# 同样大小、同样表达量层分布的随机集合
draw_matched <- function(members) {
  tab <- table(dec[names(rk) %in% members])
  unlist(lapply(names(tab), function(d)
    sample(pool[[d]], min(tab[[d]], length(pool[[d]])))), use.names = FALSE)
}

TEST <- c(
  # panel c 现有的七条
  NFKB        = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  Hypoxia     = "HALLMARK_HYPOXIA",
  Glycolysis  = "HALLMARK_GLYCOLYSIS",
  SenMayo     = "SAUL_SEN_MAYO",
  SASP        = "REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP",
  Inflamm     = "HALLMARK_INFLAMMATORY_RESPONSE",
  AgeingUp    = "MA_RAT_AGING_UP",
  # 已经撤掉的三条，看检验怎么判
  GCN2_ISR    = "REACTOME_RESPONSE_OF_EIF2AK4_GCN2_TO_AMINO_ACID_DEFICIENCY",
  p53_G1      = "REACTOME_P53_DEPENDENT_G1_DNA_DAMAGE_RESPONSE",
  ChemStress  = "REACTOME_CELLULAR_RESPONSE_TO_CHEMICAL_STRESS",
  # 内置对照
  CTRL_RatDN  = "MA_RAT_AGING_DN",
  CTRL_Kidney = "RODWELL_AGING_KIDNEY_UP",
  CTRL_LymphU = "VISALA_AGING_LYMPHOCYTE_UP",
  CTRL_LymphD = "VISALA_AGING_LYMPHOCYTE_DN")
TEST <- TEST[TEST %in% names(PATH)]

res <- do.call(rbind, lapply(names(TEST), function(k) {
  s <- TEST[[k]]; g <- PATH[[s]]
  obs <- es_of(g)
  if (is.na(obs)) return(data.frame(key = k, msigdb = s, n = sum(names(rk) %in% g),
                                    ES = NA, NES = NA, padj = NA,
                                    rand_med = NA, P_specific = NA, stringsAsFactors = FALSE))
  nul <- replicate(NRAND, es_of(draw_matched(g)))
  nul <- nul[!is.na(nul)]
  row <- GS_B[GS_B$pathway == s, ]
  data.frame(key = k, msigdb = s, n = sum(names(rk) %in% g), ES = obs,
             NES = if (nrow(row)) row$NES[1] else NA,
             padj = if (nrow(row)) row$padj[1] else NA,
             rand_med = median(abs(nul)),
             P_specific = (1 + sum(abs(nul) >= abs(obs) - 1e-12)) / (1 + length(nul)),
             stringsAsFactors = FALSE) }))

OUT <- "~/brain/HIAC_v2_output/REBUILD/F3_v12"
dir.create(path.expand(OUT), recursive = TRUE, showWarnings = FALSE)
write.csv(res, file.path(path.expand(OUT), "F13_specificity.csv"), row.names = FALSE)

cat(sprintf("\n%-12s %5s %7s %7s %9s %9s %11s\n",
            "set", "n", "ES", "NES", "padj", "rand|ES|", "P_specific"))
cat(strrep("-", 66), "\n")
for (i in seq_len(nrow(res))) with(res[i, ] , {
  if (grepl("^CTRL", key)) cat("")
  cat(sprintf("%-12s %5d %+7.3f %+7.2f %9.3g %9.3f %11.4f%s\n",
              key, n, ES, NES, padj, rand_med, P_specific,
              ifelse(!is.na(P_specific) & P_specific < 0.05, "  *", "")))
})

cat("\n--- 检验本身有没有判断力 ---\n")
ctl_bad  <- res$P_specific[res$key %in% c("CTRL_RatDN", "CTRL_Kidney", "AgeingUp")]
ctl_null <- res$P_specific[res$key %in% c("CTRL_LymphU", "CTRL_LymphD")]
cat(sprintf("已知假阳性(MA_RAT_DN / KIDNEY / MA_RAT_UP) P_specific: %s\n",
            paste(sprintf("%.3f", ctl_bad), collapse = ", ")))
cat(sprintf("已知空集合(VISALA_LYMPHOCYTE)        P_specific: %s\n",
            paste(sprintf("%.3f", ctl_null), collapse = ", ")))
cat("\n这些对照如果 P_specific 都 >0.2，说明检验能认出骑轴的集合，\n")
cat("那么下面任何 P_specific<0.05 的集合就是真的特异。\n")
cat("如果连对照都 <0.05，这台检验没有判断力，整张表作废。\n")

cat("\n--- 全局轴有多强 ---\n")
cat(sprintf("全部 %d 个集合中 NES>0 的比例：%.1f%%\n",
            nrow(GS_B), 100 * mean(GS_B$NES > 0, na.rm = TRUE)))
cat(sprintf("padj<0.05 的 %d 个里 NES>0：%.1f%%\n",
            sum(GS_B$padj < 0.05, na.rm = TRUE),
            100 * mean(GS_B$NES[GS_B$padj < 0.05] > 0, na.rm = TRUE)))
cat(sprintf("\n写入 %s\n", file.path(OUT, "F13_specificity.csv")))
