# ============================================================
# 55_atac_TF_driver.R
#   回答 "哪个 TF 稳定驱动了染色质重塑", 而不只是 "有重塑".
#   把三条独立证据交叉:
#     (1) MOTIF 富集: 在 LOW 中关闭的 DAR 里, 谁的结合位点被显著富集
#         (Signac::FindMotifs, GC/长度匹配背景) —— "重塑区域里是谁的位点"
#     (2) 活性下降: 该 TF 的 chromVAR donor 均值 Δ(LOW-HIGH) < 0
#     (3) donor 稳定性: 所有 LOW donor 的活性都低于所有 HIGH donor
#         (clean separation), 不是被单个 donor 拉动
#   三条都满足 = 稳定驱动候选. (可再叠加该 TF 自身表达/可及性下降.)
#
#   依赖: 同一 R 会话已跑 run_atac_extended.R (obj/cv_tf/aggregate_to_donor
#         在内存); 最好也已跑 52b (用 DESeq2 的 closing peaks 更诚实).
#   输出 (05_scATAC/):
#     55_TFdriver_motif_enrich_closing.csv   关闭 DAR 的 motif 富集全表
#     55_TFdriver_motif_enrich_opening.csv   打开 DAR 的 motif 富集全表
#     55_TFdriver_evidence_table.csv         每 TF 三条证据 + 驱动判定
#     55_TFdriver_scatter.pdf                富集 vs chromVAR Δ, 标驱动候选
# ============================================================
stopifnot(exists("obj"), exists("OUT"), exists("cv_tf"), exists("aggregate_to_donor"))
cat("\n===== [55] which TF drives remodeling =====\n")
DefaultAssay(obj) <- "ATAC"

# ---------- 1. 取 closing / opening peak 集 (优先 DESeq2) ----------
f_deseq <- file.path(OUT,"52b_DAR_DESeq2_NaiveCD8.csv")
f_cell  <- file.path(OUT,"52_DAR_NaiveCD8_HIGHvsLOW.csv")
if (file.exists(f_deseq)) {
  d <- read.csv(f_deseq); src <- "DESeq2 donor pseudobulk (FDR<0.1)"
  close_pk <- d$region[!is.na(d$padj) & d$padj<0.1 & d$log2FoldChange<0]
  open_pk  <- d$region[!is.na(d$padj) & d$padj<0.1 & d$log2FoldChange>0]
  bg_pk    <- d$region
} else if (file.exists(f_cell)) {
  d <- read.csv(f_cell); src <- "cell-level LR (FDR<0.05) — 建议先跑 52b"
  close_pk <- d$region[d$p_val_adj<0.05 & d$avg_log2FC<0]
  open_pk  <- d$region[d$p_val_adj<0.05 & d$avg_log2FC>0]
  bg_pk    <- d$region
} else stop("找不到 DAR 结果, 先跑 52b 或 52.")
cat("[55] DAR 来源: ", src, " | closing=", length(close_pk),
    " opening=", length(open_pk), "\n", sep="")

# ---------- FindMotifs 需要 GC 统计, 缺则补 ----------
gc_ok <- "GC.percent" %in% colnames(obj[["ATAC"]][[]])
if (!gc_ok) {
  gp <- "BSgenome.Hsapiens.UCSC.hg38"
  if (requireNamespace(gp, quietly=TRUE)) {
    cat("[55] 补 RegionStats (GC)...\n")
    obj <- RegionStats(obj, genome=getExportedValue(gp,"BSgenome.Hsapiens.UCSC.hg38"))
  } else cat("[55][warn] 缺 GC 且无 BSgenome, FindMotifs 背景匹配可能不准.\n")
}

run_enrich <- function(pk, tag) {
  if (length(pk) < 5) { cat("[55] ", tag, " peaks<5, 跳过.\n", sep=""); return(NULL) }
  e <- tryCatch(FindMotifs(obj, features=pk, background=bg_pk),
                error=function(err){ cat("[55][err] FindMotifs ", tag, ": ",
                                          conditionMessage(err), "\n", sep=""); NULL })
  if (is.null(e)) return(NULL)
  e$TF <- e$motif.name
  e
}
enr_close <- run_enrich(close_pk, "closing")
enr_open  <- run_enrich(open_pk,  "opening")
if (!is.null(enr_close)) write.csv(enr_close, file.path(OUT,"55_TFdriver_motif_enrich_closing.csv"), row.names=FALSE)
if (!is.null(enr_open))  write.csv(enr_open,  file.path(OUT,"55_TFdriver_motif_enrich_opening.csv"), row.names=FALSE)

# ---------- 2+3. 全 motif 的 donor 级 chromVAR Δ + 稳定性 ----------
cv_rows_all <- rownames(obj[["chromvar"]])
aggA <- aggregate_to_donor(obj, cv_rows_all, "chromvar", "data", ATAC_FOCUS_CT)
dgA <- aggA$group
cv_stat <- do.call(rbind, lapply(rownames(aggA$mat), function(id){
  v <- aggA$mat[id,]; h <- v[dgA=="HIGH"]; l <- v[dgA=="LOW"]
  data.frame(motif_id=id, TF=unname(cv_tf[id]),
             cv_delta_LOW_minus_HIGH = mean(l,na.rm=TRUE)-mean(h,na.rm=TRUE),
             clean_sep_down = max(l) < min(h),     # 所有 LOW < 所有 HIGH
             clean_sep_up   = min(l) > max(h))
}))

# ---------- 整合成驱动证据表 ----------
if (!is.null(enr_close)) {
  drv <- merge(enr_close[,c("TF","fold.enrichment","pvalue","p.adjust")],
               cv_stat, by="TF", all.x=TRUE)
  colnames(drv)[2:4] <- c("enrich_fold_closing","enrich_p","enrich_FDR")
  # 稳定驱动判定: 关闭区富集 + 活性降 + donor 全一致降
  drv$is_stable_driver <- with(drv,
    !is.na(enrich_FDR) & enrich_FDR<0.05 & enrich_fold_closing>1 &
    !is.na(cv_delta_LOW_minus_HIGH) & cv_delta_LOW_minus_HIGH<0 &
    !is.na(clean_sep_down) & clean_sep_down)
  drv$driver_score <- -log10(pmax(drv$enrich_p,1e-300)) *
                      pmax(0,-drv$cv_delta_LOW_minus_HIGH) *
                      ifelse(drv$clean_sep_down %in% TRUE, 1.5, 1)
  drv <- drv[order(-drv$driver_score),]
  write.csv(drv, file.path(OUT,"55_TFdriver_evidence_table.csv"), row.names=FALSE)
  nd <- sum(drv$is_stable_driver, na.rm=TRUE)
  cat("[55] 稳定驱动候选 (富集+降+donor一致): ", nd, " 个",
      if (nd>0) paste0(": ", paste(head(drv$TF[drv$is_stable_driver],8),collapse=", ")) else "",
      "\n", sep="")

  # ---------- 图: 富集 vs chromVAR Δ ----------
  drv$lab <- ifelse(toupper(drv$TF)%in%toupper(c(FOCUS_TFS)) | drv$is_stable_driver, drv$TF, NA)
  p <- ggplot(drv, aes(log2(enrich_fold_closing), cv_delta_LOW_minus_HIGH)) +
    geom_hline(yintercept=0, linetype=2, linewidth=.3, color="grey60") +
    geom_vline(xintercept=0, linetype=2, linewidth=.3, color="grey60") +
    geom_point(aes(color=is_stable_driver, size=-log10(pmax(enrich_p,1e-300))), alpha=.8) +
    ggrepel::geom_text_repel(aes(label=lab), size=2.8, max.overlaps=30, min.segment.length=0) +
    scale_color_manual(values=c(`FALSE`="grey70",`TRUE`=COL_LOW), name="stable driver") +
    scale_size_continuous(name="-log10 enrich p", range=c(1,5)) +
    labs(x="log2 motif enrichment in CLOSING DAR",
         y="chromVAR donor Δ (LOW-HIGH)",
         title="Which TF drives the remodeling?",
         subtitle="左下象限 = 位点在关闭区富集 且 活性在 LOW 下降; 实心=donor 全一致") +
    theme_paper
  ggsave(file.path(OUT,"55_TFdriver_scatter.pdf"), p, width=7.5, height=6, useDingbats=FALSE)
} else cat("[55][warn] closing motif 富集为空, 跳过整合图.\n")

cat("[55] done.\n")
