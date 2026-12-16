# Donor-level TF activity (decoupleR + CollecTRI) in Naive CD8, LOW vs HIGH.
source("00_config.R")

rna   <- readRDS(SEURAT_RDS)
cells <- rownames(rna@meta.data)[rna@meta.data[[COL_CT]] == FOCUS_CT]
pb    <- donor_pb(rna, cells, "RNA", "data", fun = Matrix::rowMeans)
donors <- colnames(pb)
dm <- rna@meta.data[match(donors, rna@meta.data[[COL_SAMPLE]]), c("group","mGFR","age","sex")]
rownames(dm) <- donors; dm$group <- factor(dm$group, levels = c("HIGH","LOW"))

net  <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)
acts <- decoupleR::run_ulm(mat = pb, net = net, .source = "source", .target = "target", .mor = "mor", minsize = 5)
A <- acts %>% filter(statistic == "ulm") %>% select(source, condition, score) %>%
  pivot_wider(names_from = condition, values_from = score) %>% as.data.frame()
rownames(A) <- A$source; A$source <- NULL; A <- A[, donors, drop = FALSE]

tf2fam <- setNames(rep(names(FAM), lengths(FAM)), unlist(FAM))
tfs    <- intersect(unlist(FAM), rownames(A))
gH <- dm$group == "HIGH"; gL <- dm$group == "LOW"
stat <- do.call(rbind, lapply(tfs, function(tf) {
  v <- as.numeric(A[tf, ]); h <- v[gH]; l <- v[gL]
  tt  <- tryCatch(t.test(l, h), error = function(e) NULL)
  loo <- sapply(seq_along(v), function(i) sign(mean(v[gL & seq_along(v) != i]) - mean(v[gH & seq_along(v) != i])))
  f   <- paste("act ~ mGFR", if (length(unique(na.omit(dm$age))) > 1) "+ age",
               if (length(unique(na.omit(dm$sex))) > 1) "+ sex")
  lmp <- tryCatch(summary(lm(as.formula(f), data.frame(act = v, mGFR = dm$mGFR, age = dm$age, sex = dm$sex)))$coefficients["mGFR","Pr(>|t|)"],
                  error = function(e) NA)
  data.frame(TF = tf, family = tf2fam[tf], effect_LOW_minus_HIGH = mean(l) - mean(h),
             CI_lo = if (!is.null(tt)) tt$conf.int[1] else NA, CI_hi = if (!is.null(tt)) tt$conf.int[2] else NA,
             p = if (!is.null(tt)) tt$p.value else NA, loo_dir_stable = mean(loo == sign(mean(l) - mean(h))),
             mGFR_slope_p = lmp)
}))
stat$FDR <- p.adjust(stat$p, "BH")
write.csv(A,    file.path(OUT, "02_rna_TFactivity_donor.csv"))
write.csv(stat, file.path(OUT, "02_rna_TFactivity_stats.csv"), row.names = FALSE)
