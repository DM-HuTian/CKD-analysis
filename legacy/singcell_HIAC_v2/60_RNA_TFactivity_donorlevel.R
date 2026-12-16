# ============================================================
# 60_RNA_TFactivity_donorlevel.R
#   用 scRNA (n=12) 借功效验证 ATAC 提名的 TF 家族.
#   严格 donor-level: 每 donor 的 Naive CD8 -> pseudobulk -> decoupleR
#   TF activity -> 12 个 donor-level 值 -> HIGH vs LOW.
#   预定义家族: AP-1 / RFX / RUNX / 对照 TCF7-LEF1-KLF2.
#   报告: donor 均值, LOW-HIGH 效应, 95%CI, 原始P, BH-FDR,
#         leave-one-donor-out 方向稳定性, 连续 mGFR 模型.
#
#   依赖: decoupleR (+ OmnipathR 取 CollecTRI, 需联网或本地缓存).
#   输出 (OUT_RNA 或 OUT_ATAC):
#     60_RNA_TFactivity_donor.csv        TF × donor activity 长表
#     60_RNA_TFactivity_stats.csv        每 TF 的 donor 级统计
#     60_RNA_TFactivity_forest.pdf       预定义家族 effect + 95%CI
# ============================================================
source_if <- function() {}   # 占位, 本脚本自含
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(ggplot2) })
# --- 复用主脚本已定义的常量; 若单独跑, 这里给默认 ---
if (!exists("SEURAT_RDS")) SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (!exists("OUT"))       OUT <- "~/brain/HIAC_v2_output/05_scATAC"
if (!exists("COL_CT"))    COL_CT <- "singleR_label"
if (!exists("COL_SAMPLE"))COL_SAMPLE <- "orig.ident"
if (!exists("ATAC_FOCUS_CT")) ATAC_FOCUS_CT <- "Naive CD8 T cells"
if (!exists("COL_GROUP_VEC")) COL_GROUP_VEC <- c(HIGH="#4DBBD5", LOW="#E64B35")
if (!exists("theme_paper")) theme_paper <- theme_classic(base_size=11)
if (!requireNamespace("decoupleR", quietly=TRUE)) stop("需要 decoupleR")
cat("\n===== [60] RNA donor-level TF activity =====\n")

FAM <- list(
  `AP-1` = c("FOS","FOSB","JUN","JUNB","JUND","ATF3","BATF","JDP2"),
  RFX    = c("RFX1","RFX2","RFX3","RFX4","RFX5"),
  RUNX   = c("RUNX1","RUNX2","RUNX3"),
  ctrl   = c("TCF7","LEF1","KLF2"))
TF_TARGET <- unique(unlist(FAM))
tf2fam <- setNames(rep(names(FAM), lengths(FAM)), unlist(FAM))

rna <- readRDS(SEURAT_RDS)
md  <- rna@meta.data
cells <- rownames(md)[md[[COL_CT]]==ATAC_FOCUS_CT]
cat("[60] Naive CD8 细胞=", length(cells), "\n", sep="")

# --- donor pseudobulk (mean log-norm) ---
expr <- if (inherits(rna[["RNA"]],"Assay5")) {
  SeuratObject::LayerData(SeuratObject::JoinLayers(rna,assay="RNA"),assay="RNA",layer="data")
} else SeuratObject::GetAssayData(rna,assay="RNA",layer="data")
meta_c <- md[cells,]
donors <- unique(meta_c[[COL_SAMPLE]])
MINC <- 20
donors <- donors[sapply(donors, function(s) sum(meta_c[[COL_SAMPLE]]==s) >= MINC)]
pb <- sapply(donors, function(s)
  Matrix::rowMeans(expr[, cells[meta_c[[COL_SAMPLE]]==s], drop=FALSE]))
pb <- as.matrix(pb); cat("[60] donor 数 (>=",MINC," cells): ", length(donors), "\n", sep="")

# donor meta
dm <- meta_c[match(donors, meta_c[[COL_SAMPLE]]),
             c(COL_SAMPLE,"group","mGFR","age","sex")]
rownames(dm) <- donors
dm$group <- factor(dm$group, levels=c("HIGH","LOW"))

# --- decoupleR TF activity (CollecTRI + ulm) ---
net <- tryCatch(decoupleR::get_collectri(organism="human", split_complexes=FALSE),
                error=function(e) stop("取 CollecTRI 失败 (联网?): ", conditionMessage(e)))
acts <- decoupleR::run_ulm(mat=pb, net=net, .source="source", .target="target",
                           .mor="mor", minsize=5)
# 宽表 TF × donor
library(tidyr); library(dplyr)
A <- acts %>% filter(statistic=="ulm") %>%
  select(source, condition, score) %>%
  pivot_wider(names_from=condition, values_from=score) %>%
  as.data.frame()
rownames(A) <- A$source; A$source <- NULL; A <- A[, donors, drop=FALSE]
write.csv(cbind(TF=rownames(A), A), file.path(OUT,"60_RNA_TFactivity_donor.csv"), row.names=FALSE)

# --- 每 TF donor 级统计 (只测预定义 TF) ---
gH <- dm$group=="HIGH"; gL <- dm$group=="LOW"
tf_avail <- intersect(TF_TARGET, rownames(A))
stat <- do.call(rbind, lapply(tf_avail, function(tf){
  v <- as.numeric(A[tf,]); h <- v[gH]; l <- v[gL]
  tt <- tryCatch(t.test(l,h), error=function(e) NULL)
  eff <- mean(l)-mean(h)
  ci <- if(!is.null(tt)) tt$conf.int else c(NA,NA)
  p  <- if(!is.null(tt)) tt$p.value else NA
  # LOO 方向稳定性: 去掉每个 donor 后 effect 符号是否不变
  loo_sign <- sapply(seq_along(v), function(i){
    hh<-v[gH & seq_along(v)!=i]; ll<-v[gL & seq_along(v)!=i]
    sign(mean(ll)-mean(hh))})
  loo_stab <- mean(loo_sign==sign(eff))
  # 连续 mGFR 模型 (+age, +sex 若多水平)
  dd <- data.frame(act=v, mGFR=dm$mGFR, age=dm$age, sex=dm$sex)
  f <- "act ~ mGFR"
  if (length(unique(na.omit(dm$age)))>1) f <- paste(f,"+ age")
  if (length(unique(na.omit(dm$sex)))>1) f <- paste(f,"+ sex")
  lm_p <- tryCatch({co<-summary(lm(as.formula(f),dd))$coefficients
                    co["mGFR","Pr(>|t|)"]}, error=function(e) NA)
  data.frame(TF=tf, family=tf2fam[tf], mean_HIGH=mean(h), mean_LOW=mean(l),
             effect_LOW_minus_HIGH=eff, CI95_lo=ci[1], CI95_hi=ci[2],
             p=p, loo_dir_stable=loo_stab, mGFR_slope_p=lm_p)
}))
stat$FDR <- p.adjust(stat$p, "BH")
stat <- stat[order(stat$family, stat$p),]
write.csv(stat, file.path(OUT,"60_RNA_TFactivity_stats.csv"), row.names=FALSE)
cat("[60] 显著 (FDR<0.05): ", paste(stat$TF[which(stat$FDR<0.05)], collapse=", "), "\n", sep="")

# --- forest 图 ---
stat$TF <- factor(stat$TF, levels=stat$TF[order(stat$family, stat$effect_LOW_minus_HIGH)])
p <- ggplot(stat, aes(effect_LOW_minus_HIGH, TF, color=family)) +
  geom_vline(xintercept=0, linetype=2, linewidth=.3, color="grey50") +
  geom_errorbarh(aes(xmin=CI95_lo, xmax=CI95_hi), height=.25, linewidth=.4) +
  geom_point(aes(size=loo_dir_stable)) +
  scale_size_continuous(range=c(1.5,3.5), name="LOO dir stable") +
  labs(x="TF activity  LOW - HIGH (donor-level, 95% CI)", y=NULL,
       title="RNA TF activity (n=12 donor): ATAC-nominated families",
       subtitle="负=LOW 更低; 点大小=留一稳定性") + theme_paper
ggsave(file.path(OUT,"60_RNA_TFactivity_forest.pdf"), p, width=7, height=5.5, useDingbats=FALSE)
cat("[60] done.\n")
