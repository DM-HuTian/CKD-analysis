# ============================================================
# F3 — published AGING-STATE MODELS, per cell, no clock calibration needed
# CytoTRACE2 (potency/stemness, Nature Methods): does a published model
# confirm that stemness falls with mGFR in CD8, and only in CD8?
# Design = Fig3 panel a: per-cell score -> donor x compartment mean ->
# rho vs mGFR in 5 compartments, all donors + shallow batch.
# Optional block: hUSI (OCLR senescence index) if weights CSV is provided.
#
# INSTALL (once, needs internet):
#   install.packages("devtools")
#   devtools::install_github("digitalcytometry/cytotrace2", subdir="cytotrace2_r")
# Self-contained. Paste whole file into R.
# ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(dplyr); library(Matrix)
  library(ggplot2); library(tidyr)
})
SEURAT_RDS <- "~/brain/HIGH_vs_LOW_celltypenew_with_meta_singleR.rds"
OUT <- "~/brain/HIAC_v2_output/REBUILD/F3"; dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
HUSI_W <- "~/brain/hUSI_weights.csv"   # optional: columns gene,weight; skip if absent
MAXC <- 1500                            # per donor x compartment subsample cap (speed)

if (!exists("obj") || !inherits(obj,"Seurat")) obj <- readRDS(SEURAT_RDS)
m <- obj@meta.data; m$.donor <- as.character(m$orig.ident)
m$.sr <- as.character(m$singleR_label); m$.cell <- as.character(m$final_celltype)
# dplyr:: explicit — CytoTRACE2 deps (plyr/data.table) mask summarise/first
qc <- m %>% dplyr::group_by(.donor) %>%
  dplyr::summarise(mGFR=dplyr::first(mGFR), med=stats::median(nFeature_RNA), .groups="drop")
stopifnot(nrow(qc) == length(unique(m$.donor)))   # guard against masking
set.seed(1); km <- kmeans(log10(qc$med),2,25)
qc$batch <- ifelse(km$cluster==which.max(km$centers),"Deep","Shallow")
shallow <- qc$.donor[qc$batch=="Shallow"]
sp <- function(x,y){ ok<-complete.cases(x,y); if(sum(ok)<5) return(c(NA,NA))
  ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE)); c(ct$estimate,ct$p.value) }

POPS <- list(`CD8 T`=grepl("CD8 T cells",m$.sr),
             `CD4 T`=grepl("CD4 T cells|Th1|Th2|Th17|regulatory|Follicular",m$.sr),
             `Monocytes`=m$.cell %in% c("Classical monocytes","Non-classical monocytes"),
             `NK cells`=grepl("killer",m$.sr), `B cells`=grepl("B cells|Plasmablast",m$.sr))

# ---- subsample cells (per donor x compartment) so CytoTRACE2 stays fast ----
set.seed(42)
keep <- unlist(lapply(names(POPS), function(nm){
  idx <- which(POPS[[nm]])
  unlist(lapply(split(idx, m$.donor[idx]), function(i)
    if (length(i)>MAXC) sample(i,MAXC) else i))
}))
keep <- sort(unique(keep))
cat(sprintf("cells scored: %d of %d\n", length(keep), nrow(m)))
sub <- subset(obj, cells=rownames(m)[keep])

# ============================================================
# 1) CytoTRACE2 — higher score = more potency/stemness
# ============================================================
cat("\n########## CytoTRACE2 ##########\n")
if (requireNamespace("CytoTRACE2", quietly=TRUE)) {
  library(CytoTRACE2)
  t0 <- Sys.time()
  sub <- cytotrace2(sub, species="human", is_seurat=TRUE, slot_type="counts", ncores=4)
  cat(sprintf("  done in %.1f min\n", as.numeric(difftime(Sys.time(),t0,units="mins"))))
  sc <- sub@meta.data$CytoTRACE2_Score; names(sc) <- rownames(sub@meta.data)

  scan <- function(score, tag) {
    tab <- lapply(names(POPS), function(nm){
      cells <- intersect(rownames(m)[POPS[[nm]]], names(score))
      dd <- m[cells,".donor"]
      dl <- sort(unique(dd)); dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]
      s  <- sapply(dl, function(d) mean(score[cells[dd==d]]))
      mg <- qc$mGFR[match(dl,qc$.donor)]; ii <- dl %in% shallow
      a <- sp(mg,s); b <- sp(mg[ii],s[ii])
      data.frame(model=tag, pop=nm, rho=round(a[1],2), P=round(a[2],4),
                 rho_shallow=round(b[1],2), n=length(dl))
    }) %>% dplyr::bind_rows()
    cat(sprintf("\n-- %s: donor-level score ~ mGFR --\n", tag))
    print(tab, row.names=FALSE)
    tab
  }
  ct <- scan(sc, "CytoTRACE2")

  # within-CD8 subsets: composition held constant (light check, direction only)
  cat("\n-- CytoTRACE2 within CD8 subsets (composition-independent) --\n")
  for (lab in c("Naive CD8 T cells","Central memory CD8 T cells",
                "Effector memory CD8 T cells","Terminal effector CD8 T cells")) {
    cells <- intersect(rownames(m)[m$.sr==lab], names(sc))
    dd <- m[cells,".donor"]; dl <- sort(unique(dd))
    dl <- dl[sapply(dl,function(d) sum(dd==d)>=20)]
    if (length(dl)<6) { cat(sprintf("  %-32s too few donors\n", lab)); next }
    s <- sapply(dl, function(d) mean(sc[cells[dd==d]]))
    a <- sp(qc$mGFR[match(dl,qc$.donor)], s)
    cat(sprintf("  %-32s rho=%+.2f P=%.3f (n=%d)\n", lab, a[1], a[2], length(dl)))
  }

  # panel-a style figure
  aD <- dplyr::bind_rows(lapply(names(POPS), function(nm){
    cells <- intersect(rownames(m)[POPS[[nm]]], names(sc))
    dd <- m[cells,".donor"]
    dl <- sort(unique(dd)); dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]
    data.frame(pop=nm, donor=dl,
               z=as.numeric(scale(sapply(dl,function(d) mean(sc[cells[dd==d]])))),
               mGFR=qc$mGFR[match(dl,qc$.donor)], shallow=dl %in% shallow)}))
  aD$pop <- factor(aD$pop, ct$pop[order(-ct$rho)])
  aD$grp <- ifelse(aD$mGFR>=50,"High","Low")
  st <- ct %>% dplyr::mutate(sig=P<0.05, pop=factor(pop, levels(aD$pop)))
  pM <- ggplot(aD, aes(mGFR, z)) +
    geom_smooth(data=subset(aD, pop %in% st$pop[!st$sig]), method="lm", se=FALSE,
                colour="grey78", linetype="22", linewidth=.32) +
    geom_smooth(data=subset(aD, pop %in% st$pop[st$sig]), method="lm", se=FALSE,
                colour="#2B2B2B", linewidth=.6) +
    geom_point(aes(fill=grp, shape=shallow), size=1.7, colour="white", stroke=.25) +
    geom_text(data=st, aes(x=-Inf, y=Inf,
              label=sprintf("ρ = %+.2f %s\nshallow ρ = %+.2f", rho,
                            ifelse(sig, sprintf("P = %.3f",P), "n.s."), rho_shallow)),
              inherit.aes=FALSE, hjust=-0.06, vjust=1.25, size=1.9, lineheight=.95,
              colour=ifelse(st$sig,"black","grey45"), fontface=ifelse(st$sig,"bold","plain")) +
    facet_wrap(~pop, nrow=1) +
    scale_fill_manual(values=c(High="#4DBBD5", Low="#E64B35"), name=NULL) +
    scale_shape_manual(values=c(`FALSE`=21, `TRUE`=24), name=NULL,
                       labels=c(`FALSE`="deep batch",`TRUE`="shallow batch")) +
    scale_y_continuous(expand=expansion(mult=c(.10,.30))) +
    labs(x="Measured GFR (mL min⁻¹ 1.73 m⁻²)",
         y="CytoTRACE2 potency\n(z-score across donors)",
         subtitle="A published potency model: developmental potential ~ kidney function, by compartment") +
    theme_classic(base_size=7) +
    theme(strip.background=element_blank(), strip.text=element_text(size=6, face="bold"),
          legend.position="bottom", panel.grid=element_blank(),
          axis.text=element_text(colour="black", size=5.6))
  ggsave(file.path(OUT,"F3_model_CytoTRACE2.png"), pM, width=183/25.4, height=62/25.4, dpi=400)
  ggsave(file.path(OUT,"F3_model_CytoTRACE2.pdf"), pM, width=183/25.4, height=62/25.4)
  write.csv(ct, file.path(OUT,"F3_model_CytoTRACE2.csv"), row.names=FALSE)
  saveRDS(sc, file.path(OUT,"F3_CytoTRACE2_scores.rds"))
} else {
  cat("  CytoTRACE2 not installed. Run:\n")
  cat('  devtools::install_github("digitalcytometry/cytotrace2", subdir="cytotrace2_r")\n')
}

# ============================================================
# 2) hUSI (optional) — OCLR senescence index; higher = more senescent
#    score = Spearman cor between cell expression and trained weights
# ============================================================
cat("\n########## hUSI (optional) ##########\n")
if (file.exists(HUSI_W)) {
  w <- read.csv(HUSI_W); colnames(w)[1:2] <- c("gene","weight")
  ex <- tryCatch(GetAssayData(obj,assay="RNA",layer="data"),
                 error=function(e) GetAssayData(obj,assay="RNA",slot="data"))
  g <- intersect(w$gene, rownames(ex))
  cat(sprintf("  weights matched: %d / %d genes\n", length(g), nrow(w)))
  wv <- w$weight[match(g, w$gene)]
  cells <- rownames(m)[keep]
  blk <- split(cells, ceiling(seq_along(cells)/5000))
  hus <- unlist(lapply(blk, function(cc)
    apply(as.matrix(ex[g, cc, drop=FALSE]), 2, function(v) cor(v, wv, method="spearman"))))
  tabH <- lapply(names(POPS), function(nm){
    cc <- intersect(rownames(m)[POPS[[nm]]], names(hus))
    dd <- m[cc,".donor"]; dl <- sort(unique(dd))
    dl <- dl[sapply(dl,function(d) sum(dd==d)>=30)]
    s <- sapply(dl,function(d) mean(hus[cc[dd==d]], na.rm=TRUE))
    mg <- qc$mGFR[match(dl,qc$.donor)]; ii <- dl %in% shallow
    a <- sp(mg,s); b <- sp(mg[ii],s[ii])
    data.frame(model="hUSI", pop=nm, rho=round(a[1],2), P=round(a[2],4),
               rho_shallow=round(b[1],2), n=length(dl))
  }) %>% dplyr::bind_rows()
  cat("  (senescence: expect NEGATIVE rho in CD8 if kidney decline = more senescent)\n")
  print(tabH, row.names=FALSE)
  write.csv(tabH, file.path(OUT,"F3_model_hUSI.csv"), row.names=FALSE)
} else cat("  no weights at", HUSI_W, "- skipped (download from the hUSI GitHub, csv: gene,weight)\n")

cat("\nsaved ->", OUT, "\n")
