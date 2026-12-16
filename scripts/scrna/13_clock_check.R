# 13_clock_check.R - Supplementary Note 1: published transcriptomic ageing clocks cannot be calibrated in this cohort.
# Two clocks, each a linear model applied to the donor mean of log-normalized expression (RNA data layer):
#  - Ping et al. 2026 (ref. 37), Table S3, type "tAge": one model per reference cell type, mapped to the SingleR labels as
#    in v9 (F3_rerun_clock.R). A donor enters a model with >= 20 cells; a model is used with >= 50 of its genes present.
#  - Li et al. 2025 (ref. 51), scImmuAging: LASSO models (cv.glmnet at lambda.min; Ensembl IDs) for CD4 T, CD8 T,
#    monocytes, NK and B cells, mapped as in v9 (run_scImmuAging.R); >= 5 cells per donor. The package averages 100
#    pseudocells of 15 cells; for a linear model the expected prediction equals the prediction from the donor mean used here.
# Model genes absent from the data enter as 0 (as in the scImmuAging package).
# Calibration in a cohort aged 70-87 years: median predicted age, mean absolute error and mean bias against chronological
# age, Spearman correlation with age, and the mean difference between deep and shallow libraries. Predicted age and age
# acceleration (residual on age) against mGFR are tabulated for completeness only: no model is calibrated, so no
# age-acceleration result is reported. Descriptive.
# Panels: Supplementary Note 1, a (predicted age per donor and model), b (correlation with chronological age).
# In : processed/scrna/4_annotate/scrna_annotated.rds; results/scrna/4_annotate/donors.csv; inputs$clock_coefficients;
#      inputs$scimmuaging_models; inputs$sample_sheet and the raw features.tsv.gz files (gene symbol to Ensembl ID)
# Out: results/scrna/13_clock_check/{clock_predictions.csv, clock_calibration.csv}; results/panels/{NoteS1a, NoteS1b}
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R")); source(file.path(repo, "R", "scrna_utils.R"))
cfg <- hiac_config(repo); kp <- cfg$params$clocks
d <- hiac_step(cfg, "13_clock_check"); rf <- function(f) file.path(d[["res"]], f)
don <- read.csv(file.path(hiac_out(cfg, "results", "scrna"), "4_annotate", "donors.csv")); rownames(don) <- don$donor

# Reference cell types -> SingleR (Monaco) labels
PING_MAP <- list(Tn_CD8 = "Naive CD8 T cells", Tcm_CD8 = "Central memory CD8 T cells", Tem = "Effector memory CD8 T cells",
  CTL = "Terminal effector CD8 T cells", Tn_CD4 = "Naive CD4 T cells", Treg = "T regulatory cells", Th1 = "Th1 cells",
  Th17 = "Th17 cells", Th2 = "Th2 cells", cMC = "Classical monocytes", nMC = "Non classical monocytes",
  cDC = "Myeloid dendritic cells", pDC = "Plasmacytoid dendritic cells", NK1 = "Natural killer cells", NK2 = "Natural killer cells",
  Bn = "Naive B cells", Bm = "Non-switched memory B cells", Pla = "Plasmablasts",
  "γδT" = c("Vd2 gd T cells", "Non-Vd2 gd T cells"), HSPC = "Progenitor cells")
SCIA_MAP <- list(CD4T = CD4_LABELS, CD8T = CD8_LABELS, MONO = MONO_LABELS, NK = LINEAGES$NK, B = LINEAGES$B)
CLOCKS <- c(ping = "Ping 2026 (cell type)", scia = "scImmuAging (lineage)")

if (!panels_only()) {
  suppressPackageStartupMessages({ library(SeuratObject); library(Matrix) })
  obj <- readRDS(file.path(hiac_out(cfg, "processed", "scrna"), "4_annotate", "scrna_annotated.rds"))
  md <- obj@meta.data; ex <- LayerData(obj, assay = "RNA", layer = "data"); rm(obj); invisible(gc())

  # Models: intercept b0 and gene weights w (named by the gene symbols of the data)
  ck <- as.data.frame(readxl::read_excel(hiac_path(cfg, "inputs", "clock_coefficients"), skip = 1))
  ck <- ck[ck$Type == "tAge" & ck$`Cell type` %in% names(PING_MAP), ]
  models <- lapply(names(PING_MAP), function(m) { x <- ck[ck$`Cell type` == m, ]; w <- setNames(as.numeric(x$Coefficient), x$Feature)
    list(clock = CLOCKS[["ping"]], model = m, labels = PING_MAP[[m]], b0 = w[["(Intercept)"]], w = w[names(w) != "(Intercept)"],
         n_model = sum(names(w) != "(Intercept)"), min_cells = kp$ping_min_cells, min_genes = kp$ping_min_genes) })
  f_sc <- hiac_path(cfg, "inputs", "scimmuaging_models")
  if (file.exists(f_sc)) {
    # Ensembl ID -> gene symbol of the data, from the features.tsv.gz files the counts were read from (Read10X, column 2)
    ss <- read.delim(hiac_path(cfg, "inputs", "sample_sheet"), colClasses = "character"); ss <- ss[ss$scrna_library_id != "", ]
    ff <- file.path(hiac_path(cfg, "inputs", "scrna_dir"), sub(" .*$", "", ss$scrna_filtered_input), "features.tsv.gz")
    ff <- ff[file.exists(ff)]; if (!length(ff)) stop("no features.tsv.gz below ", hiac_path(cfg, "inputs", "scrna_dir"))
    gm <- do.call(rbind, lapply(ff, function(f) { x <- read.delim(f, header = FALSE, colClasses = "character")
      data.frame(id = x$V1, symbol = make.unique(x$V2)) }))
    gm <- gm[gm$symbol %in% rownames(ex) & !duplicated(gm$id), ]; sym <- setNames(gm$symbol, gm$id)
    sc <- readRDS(f_sc)
    for (m in names(SCIA_MAP)) {
      f <- sc[[m]]$glmnet.fit; j <- which.min(abs(f$lambda - sc[[m]]$lambda.min)); b <- f$beta[, j]; b <- b[b != 0]
      w <- b[names(b) %in% names(sym)]; w <- vapply(split(w, sym[names(w)]), sum, 0)
      models[[length(models) + 1]] <- list(clock = CLOCKS[["scia"]], model = m, labels = SCIA_MAP[[m]], b0 = unname(f$a0[j]),
        w = w, n_model = length(b), min_cells = kp$scimmuaging_min_cells, min_genes = kp$scimmuaging_min_genes)
    }
  } else message("scImmuAging models not found (", f_sc, "); that clock is skipped")

  # Predicted age per donor: b0 + sum(w * donor mean expression); genes absent from the data count as 0
  pr <- do.call(rbind, lapply(models, function(mo) {
    k <- md$singleR_label %in% mo$labels; fd <- factor(md$donor[k], don$donor); n <- as.vector(table(fd))
    g <- intersect(names(mo$w), rownames(ex))
    if (length(g) < mo$min_genes || !any(k)) return(NULL)
    s <- as.vector(crossprod(mo$w[g], as.matrix(ex[g, k, drop = FALSE] %*% t(fac2sparse(fd, drop.unused.levels = FALSE)))))
    data.frame(clock = mo$clock, model = mo$model, donor = levels(fd), n_cells = n, genes_used = length(g), genes_model = mo$n_model,
               predicted = ifelse(n >= mo$min_cells, mo$b0 + s / pmax(n, 1), NA))
  }))
  pr <- cbind(pr, don[pr$donor, c("group", "batch", "age", "mGFR")], row.names = NULL)
  write.csv(pr, rf("clock_predictions.csv"), row.names = FALSE)

  # Calibration per model
  cal <- do.call(rbind, lapply(split(pr, paste(pr$clock, pr$model), drop = TRUE), function(x) {
    x <- x[!is.na(x$predicted), ]; if (nrow(x) < 5) return(NULL)
    a <- spearman(x$age, x$predicted); g <- spearman(x$mGFR, x$predicted)
    acc <- spearman(x$mGFR, resid(lm(predicted ~ age, x)))
    data.frame(clock = x$clock[1], model = x$model[1], donors = nrow(x), genes_used = x$genes_used[1], genes_model = x$genes_model[1],
               median_predicted = median(x$predicted), min_predicted = min(x$predicted), max_predicted = max(x$predicted),
               mae = mean(abs(x$predicted - x$age)), bias = mean(x$predicted - x$age),
               rho_age = a[["rho"]], rho_age_lo = a[["lo"]], rho_age_hi = a[["hi"]], P_age = a[["P"]],
               rho_mGFR = g[["rho"]], P_mGFR = g[["P"]], rho_accel_mGFR = acc[["rho"]], P_accel_mGFR = acc[["P"]],
               deep_minus_shallow = mean(x$predicted[x$batch == "Deep"]) - mean(x$predicted[x$batch == "Shallow"]))
  }))
  cal <- cal[order(cal$clock, cal$mae), ]
  write.csv(cal, rf("clock_calibration.csv"), row.names = FALSE)
  cat(sprintf("\nChronological age %d-%d years. Models with |bias| < 10 years and Spearman P(age) < 0.05: %d of %d\n",
              min(don$age), max(don$age), sum(abs(cal$bias) < 10 & cal$P_age < 0.05), nrow(cal)))
  print(cal[, c("clock", "model", "donors", "genes_used", "genes_model", "median_predicted", "mae", "bias", "rho_age", "P_age",
                "deep_minus_shallow")], row.names = FALSE, digits = 3)
  cat(sprintf("Deep vs shallow libraries: predicted age differs by >= 10 years in %d of %d models (range %+.0f to %+.0f)\n",
              sum(abs(cal$deep_minus_shallow) >= 10, na.rm = TRUE), sum(!is.na(cal$deep_minus_shallow)),
              min(cal$deep_minus_shallow, na.rm = TRUE), max(cal$deep_minus_shallow, na.rm = TRUE)))
  hiac_session(d)
}

# ==== Panels (from the tables above) =========================================================
source(file.path(repo, "R", "plot_utils.R"))
pr <- read.csv(rf("clock_predictions.csv")); cal <- read.csv(rf("clock_calibration.csv"))
pr <- pr[!is.na(pr$predicted) & paste(pr$clock, pr$model) %in% paste(cal$clock, cal$model), ]
lev <- unlist(lapply(split(cal, cal$clock), function(x) rev(x$model)))   # within each clock, smallest error at the top
pr$model <- factor(pr$model, unique(lev)); cal$model <- factor(cal$model, unique(lev))
age_band <- annotate("rect", xmin = min(don$age), xmax = max(don$age), ymin = -Inf, ymax = Inf, fill = "grey90")
clock_lab <- as_labeller(function(x) sub(" (", "\n(", x, fixed = TRUE))

# Supplementary Note 1a  Predicted age per donor and model; band = chronological age range; shape = depth batch
n1a <- ggplot(pr, aes(predicted, model)) + age_band +
  geom_point(aes(colour = group, shape = batch), size = 1.1, alpha = .85, position = position_jitter(height = .15, width = 0, seed = 1)) +
  facet_grid(clock ~ ., scales = "free_y", space = "free_y", labeller = clock_lab) +
  scale_colour_manual(values = COL_GROUP, labels = GROUP_LAB, name = NULL) + scale_shape_manual(values = c(Shallow = 16, Deep = 17), name = NULL) +
  labs(x = "Predicted age (years)", y = NULL, subtitle = sprintf("Grey band: chronological age, %d-%d years", min(don$age), max(don$age))) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0, hjust = 0))
save_panel(cfg, n1a, "NoteS1a", 105, 110, pr)

# Supplementary Note 1b  Spearman correlation of predicted with chronological age (95% CI); mean absolute error
n1b <- ggplot(cal, aes(rho_age, model)) + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = .3) +
  geom_segment(aes(x = rho_age_lo, xend = rho_age_hi, yend = model), linewidth = .4, colour = "grey45") +
  geom_point(aes(colour = P_age < 0.05), size = 1.5) +
  geom_text(aes(x = 1.08, label = sprintf("%.0f", mae)), hjust = 0, size = 1.8) +
  facet_grid(clock ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey25"), guide = "none") +
  scale_x_continuous(limits = c(-1, 1.32), breaks = c(-1, -.5, 0, .5, 1)) +
  labs(x = "Spearman ρ, predicted vs chronological age", y = NULL, subtitle = "Right: mean absolute error (years)") +
  theme(strip.text.y = element_blank())
save_panel(cfg, n1b, "NoteS1b", 70, 110, cal)
