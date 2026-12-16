# ============================================================
# 63_TF_driver_priority.R
#   汇总三条独立证据成最终 TF/家族驱动优先级表:
#     (A) ATAC: motif 在关闭区富集            (55_TFdriver_motif_enrich_closing.csv)
#     (B) RNA : donor 级 TF activity 下降      (60_RNA_TFactivity_stats.csv)
#     (C) RNA : linked-gene 整体下调富集 (家族) (62_linkedgene_enrichment.csv)
#   优先级: 三条都中 (家族层面) = high; 两条 = medium; 一条 = low.
#
#   输出 (OUT):
#     63_TF_driver_priority.csv        每 TF: 三条证据 + 优先级
#     63_family_driver_summary.csv     家族层面汇总
# ============================================================
stopifnot(exists("OUT"))
cat("\n===== [63] TF driver priority =====\n")
rdf <- function(f){ p<-file.path(OUT,f); if(file.exists(p)) read.csv(p) else {cat("[63] 缺 ",f,"\n");NULL} }
fam_of <- function(tf){ tf<-toupper(tf)
  if(grepl("^FOS|^JUN|^ATF3$|^BATF|^JDP2", tf)) "AP-1"
  else if(grepl("^RFX[0-9]", tf)) "RFX"
  else if(grepl("^RUNX[0-9]", tf)) "RUNX"
  else if(tf %in% c("TCF7","LEF1")) "TCF/LEF"
  else if(tf=="KLF2") "KLF2" else "other" }

atac <- rdf("55_TFdriver_motif_enrich_closing.csv")   # TF, fold.enrichment, pvalue, p.adjust
rnaA <- rdf("60_RNA_TFactivity_stats.csv")            # TF, family, effect, p, FDR, ...
link <- rdf("62_linkedgene_enrichment.csv")           # family, wilcox_p, fgsea_p, median_log2FC

# --- 以 RNA 测过的预定义 TF 为主键 ---
if (is.null(rnaA)) stop("需要 60 输出.")
tab <- rnaA[,c("TF","family","effect_LOW_minus_HIGH","p","FDR","loo_dir_stable","mGFR_slope_p")]
colnames(tab) <- c("TF","family","RNA_act_effect","RNA_act_p","RNA_act_FDR","RNA_loo_stable","RNA_mGFR_p")

# (A) ATAC motif 富集
if (!is.null(atac)) {
  a <- atac[,c("TF","fold.enrichment","pvalue","p.adjust")]
  colnames(a) <- c("TF","ATAC_enrich_fold","ATAC_enrich_p","ATAC_enrich_FDR")
  tab <- merge(tab, a, by="TF", all.x=TRUE)
} else { tab$ATAC_enrich_fold<-NA; tab$ATAC_enrich_p<-NA; tab$ATAC_enrich_FDR<-NA }

# (C) 家族 linked-gene 富集
if (!is.null(link)) {
  l <- link[,c("family","wilcox_p","median_log2FC")]
  colnames(l) <- c("family","LINK_down_wilcox_p","LINK_median_log2FC")
  tab <- merge(tab, l, by="family", all.x=TRUE)
} else { tab$LINK_down_wilcox_p<-NA; tab$LINK_median_log2FC<-NA }

# --- 三条证据布尔 ---
tab$ev_ATAC <- with(tab, !is.na(ATAC_enrich_p) & ATAC_enrich_p<0.05 & ATAC_enrich_fold>1)
tab$ev_RNAact <- with(tab, !is.na(RNA_act_p) & RNA_act_p<0.05 & RNA_act_effect<0)
tab$ev_LINK <- with(tab, !is.na(LINK_down_wilcox_p) & LINK_down_wilcox_p<0.05 & LINK_median_log2FC<0)
tab$n_evidence <- rowSums(tab[,c("ev_ATAC","ev_RNAact","ev_LINK")], na.rm=TRUE)
tab$priority <- ifelse(tab$n_evidence>=3,"high", ifelse(tab$n_evidence==2,"medium",
                ifelse(tab$n_evidence==1,"low","none")))
tab <- tab[order(-tab$n_evidence, tab$RNA_act_p),]
write.csv(tab, file.path(OUT,"63_TF_driver_priority.csv"), row.names=FALSE)

# --- 家族层面汇总 ---
fam <- do.call(rbind, lapply(split(tab, tab$family), function(s){
  data.frame(family=s$family[1],
             n_TF=nrow(s),
             ATAC_enriched_TF = sum(s$ev_ATAC, na.rm=TRUE),
             RNAact_down_TF   = sum(s$ev_RNAact, na.rm=TRUE),
             LINK_down        = any(s$ev_LINK, na.rm=TRUE),
             best_priority    = c("high","medium","low","none")[which.min(match(
                                  c("high","medium","low","none"),
                                  c(s$priority,"none")))])}))
write.csv(fam, file.path(OUT,"63_family_driver_summary.csv"), row.names=FALSE)
cat("[63] 家族汇总:\n"); print(fam)
cat("[63] high-priority TF: ", paste(tab$TF[tab$priority=="high"], collapse=", "), "\n", sep="")
cat("[63] done. -> 63_TF_driver_priority.csv / 63_family_driver_summary.csv\n")
