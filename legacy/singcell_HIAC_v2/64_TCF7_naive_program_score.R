# ============================================================
# 64_TCF7_naive_program_score.R   ★ 新主线
#   不再单看 TCF7, 而是测 "TCF7 相关 / Naive CD8 身份程序" 是否在 LOW
#   整体减弱. donor-level: 每细胞 module score -> donor 均值 -> n=12 检验.
#   signature: naive / stem-memory / quiescence / TCF7-targets(CollecTRI).
#
#   依赖: SEURAT_RDS; AddModuleScore(Seurat). TCF7-target 需 CollecTRI net
#         (60 里已取过的 net 会被复用; 否则可联网重取, 取不到就跳过该 set).
#   输出 (OUT):
#     64_naive_program_scores_donor.csv   donor × signature
#     64_naive_program_stats.csv          每 signature: effect/CI/p/FDR/mGFR_p
#     64_naive_program_box.pdf            HIGH vs LOW 箱线
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(ggplot2); library(tidyr); library(dplyr) })
if (!exists("SEURAT_RDS")) SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
if (!exists("OUT")) OUT <- "~/brain/HIAC_v2_output/05_scATAC"
if (!exists("COL_CT")) COL_CT <- "singleR_label"; if (!exists("COL_SAMPLE")) COL_SAMPLE <- "orig.ident"
if (!exists("ATAC_FOCUS_CT")) ATAC_FOCUS_CT <- "Naive CD8 T cells"
if (!exists("COL_GROUP_VEC")) COL_GROUP_VEC <- c(HIGH="#4DBBD5", LOW="#E64B35")
if (!exists("theme_paper")) theme_paper <- theme_classic(base_size=11)
cat("\n===== [64] TCF7 / naive identity program score =====\n")

SIG <- list(
  naive_CD8   = c("TCF7","LEF1","SELL","CCR7","IL7R","BACH2","FOXP1","KLF2","S1PR1",
                  "CD27","CD28","NOSIP","ACTN1","TXK","CAMK4","PLAC8","NELL2"),
  stem_memory = c("TCF7","SELL","CCR7","IL7R","CD27","CD28","BCL2","FOXO1","ID3",
                  "BACH2","MYB","LEF1"),
  quiescence  = c("KLF2","FOXO1","IL7R","S1PR1","SELL","CCR7","TXNIP","BTG1","BTG2",
                  "KLF3","FOXP1","ZEB1"))

rna <- readRDS(SEURAT_RDS)
DefaultAssay(rna) <- "RNA"
ncd8_cells <- rownames(rna@meta.data)[rna@meta.data[[COL_CT]]==ATAC_FOCUS_CT]
sub <- subset(rna, cells = ncd8_cells)
cat("[64] Naive CD8 细胞=", ncol(sub), "\n", sep="")

# TCF7-target signature: 复用 60 的 net 或重取 CollecTRI
if (exists("net")) {
  tg <- unique(net$target[toupper(net$source)=="TCF7"])
  if (length(tg)>=10) SIG$TCF7_targets <- intersect(tg, rownames(sub))
} else if (requireNamespace("decoupleR", quietly=TRUE)) {
  net0 <- tryCatch(decoupleR::get_collectri(organism="human", split_complexes=FALSE), error=function(e) NULL)
  if (!is.null(net0)) { tg <- unique(net0$target[toupper(net0$source)=="TCF7"])
    if (length(tg)>=10) SIG$TCF7_targets <- intersect(tg, rownames(sub)) }
}
SIG <- lapply(SIG, function(g) intersect(g, rownames(sub)))
SIG <- SIG[sapply(SIG, length)>=5]
cat("[64] signatures: ", paste(names(SIG), lengths(SIG), sep="="), "\n", sep=" ")

sub <- AddModuleScore(sub, features=SIG, name="SIG_", seed=1)
score_cols <- paste0("SIG_", seq_along(SIG)); names(score_cols) <- names(SIG)

md <- sub@meta.data
donors <- unique(md[[COL_SAMPLE]]); MINC <- 20
donors <- donors[sapply(donors, function(s) sum(md[[COL_SAMPLE]]==s)>=MINC)]
# donor 均值
dscore <- sapply(score_cols, function(cc)
  sapply(donors, function(s) mean(md[md[[COL_SAMPLE]]==s, cc])))
dscore <- as.data.frame(dscore); colnames(dscore) <- names(SIG); dscore[[COL_SAMPLE]] <- donors
dm <- md[match(donors, md[[COL_SAMPLE]]), c("group","mGFR","age","sex")]; rownames(dm)<-donors
dm$group <- factor(dm$group, levels=c("HIGH","LOW"))
write.csv(cbind(dscore, dm[donors,]), file.path(OUT,"64_naive_program_scores_donor.csv"), row.names=FALSE)

gH <- dm$group=="HIGH"; gL <- dm$group=="LOW"
stat <- do.call(rbind, lapply(names(SIG), function(sg){
  v <- dscore[[sg]]; h<-v[gH]; l<-v[gL]
  tt <- tryCatch(t.test(l,h), error=function(e) NULL)
  dd <- data.frame(s=v, mGFR=dm$mGFR, age=dm$age, sex=dm$sex); f<-"s ~ mGFR"
  if(length(unique(na.omit(dm$age)))>1)f<-paste(f,"+ age"); if(length(unique(na.omit(dm$sex)))>1)f<-paste(f,"+ sex")
  lmp <- tryCatch(summary(lm(as.formula(f),dd))$coefficients["mGFR","Pr(>|t|)"], error=function(e) NA)
  data.frame(signature=sg, n_genes=length(SIG[[sg]]), mean_HIGH=mean(h), mean_LOW=mean(l),
             effect_LOW_minus_HIGH=mean(l)-mean(h),
             CI95_lo=if(!is.null(tt))tt$conf.int[1] else NA,
             CI95_hi=if(!is.null(tt))tt$conf.int[2] else NA,
             p=if(!is.null(tt))tt$p.value else NA, mGFR_slope_p=lmp)
}))
stat$FDR <- p.adjust(stat$p,"BH")
write.csv(stat, file.path(OUT,"64_naive_program_stats.csv"), row.names=FALSE)
cat("[64] 结果:\n"); print(stat[,c("signature","effect_LOW_minus_HIGH","p","FDR","mGFR_slope_p")])

# 箱线
long <- pivot_longer(cbind(dscore, group=dm[donors,"group"]),
                     cols=names(SIG), names_to="signature", values_to="score")
p <- ggplot(long, aes(group, score, color=group)) +
  geom_boxplot(width=.5, outlier.shape=NA, fill=NA, linewidth=.4) +
  geom_jitter(width=.12, size=1.8, alpha=.9) +
  facet_wrap(~signature, scales="free_y", nrow=1) +
  scale_color_manual(values=COL_GROUP_VEC) +
  labs(x=NULL, y="module score (donor mean)",
       title="Naive CD8 identity programs: HIGH vs LOW (n=12 donor)") +
  theme_paper + theme(legend.position="none")
ggsave(file.path(OUT,"64_naive_program_box.pdf"), p, width=2.4*length(SIG), height=3.4, useDingbats=FALSE)
cat("[64] done.\n")
