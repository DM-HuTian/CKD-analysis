# Plot theme, palettes and output helpers.
# Each analysis step draws its own panels right after its analysis (save_panel); the scripts in
# scripts/figures only assemble the saved panels into the figures (load_panel, save_figure).
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggrepel) })

FONT <- "sans"; BASE <- 7
COL_GROUP <- c(HIGH = "#4DBBD5", LOW = "#E64B35"); GROUP_LAB <- c(HIGH = "High mGFR", LOW = "Low mGFR")
COL_SEX <- c(F = "#B0725B", M = "#5B7FA6")
COL_BATCH <- c(Deep = "#7E6148", Shallow = "#BFBFBF")
COL_SIG <- c(sig = "#B2182B", ns = "grey60")
COL_DIV <- c(low = "#3C5488", mid = "white", high = "#B2182B")
PAL_CT <- c("T cells" = "#3C77AF", "CD4 Effector Memory T cells" = "#8FC0E0", "NKT cells" = "#1F4E79",
            "NK cells" = "#00A087", "Classical monocytes" = "#E8802A", "Non-classical monocytes" = "#A0522D",
            "Myeloid dendritic cells" = "#F5C26B", "Plasmacytoid dendritic cells" = "#8E6FB0", "B cells" = "#E64B35",
            "Plasmablasts" = "#9E2A2B", "Neutrophils" = "#C9C9C9", "Platelets" = "#8A8A8A")
PAL_LINEAGE <- c("T cells" = "#3C5488", "B cells" = "#00A087", "Myeloid" = "#EBB23F", "NK cells" = "#8491B4",
                 "Progenitor" = "#B09C85")
PAL_COMMON <- c("T cells" = "#3C77AF", "NK cells" = "#00A087", "B cells" = "#E64B35", "Monocytes" = "#E8802A",
                "Dendritic cells" = "#F5C26B", "Granulocytes" = "#C9C9C9", "Other" = "#8A8A8A")
# Names of the pseudobulk populations (scrna_utils.R) in the figures
POP_LABEL <- c("CD8 pooled" = "CD8 (all)", "Naive CD8" = "Naive CD8", "Memory CD8" = "Memory CD8",
               "Naive CD4" = "Naive CD4", "Memory CD4" = "Memory CD4", "Treg" = "Treg", "MAIT/gd T" = "MAIT/γδ T",
               "NK" = "NK", "B" = "B", "Classical monocytes" = "cMono", "Non-classical monocytes" = "ncMono", "DC" = "DC")
MGFR_LAB <- "mGFR (mL min⁻¹ 1.73 m⁻²)"

theme_nat <- function(base = BASE) {
  theme_classic(base_size = base, base_family = FONT) +
    theme(axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4),
          axis.ticks.length = unit(1.4, "pt"), axis.text = element_text(colour = "black", size = base - 1),
          axis.title = element_text(size = base), legend.title = element_text(size = base - 1),
          legend.text = element_text(size = base - 1.5), legend.key.size = unit(2.6, "mm"),
          legend.margin = margin(0, 0, 0, 0), strip.background = element_blank(),
          strip.text = element_text(size = base), plot.title = element_blank(),
          plot.subtitle = element_text(size = base - 1.5), plot.margin = margin(3, 3, 3, 3),
          panel.grid = element_blank())
}
theme_set(theme_nat())
fmt_p <- function(p) ifelse(p < 0.001, sprintf("P = %.1e", p), sprintf("P = %.3f", p))
stars <- function(p) ifelse(is.na(p) | p >= 0.05, "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", "*")))

# PDF device that keeps Unicode (superscripts, Greek letters, arrows): Quartz on macOS, else cairo, else pdf()
open_pdf <- function(f, w_in, h_in) {
  if (Sys.info()[["sysname"]] == "Darwin") grDevices::quartz(type = "pdf", file = f, width = w_in, height = h_in)
  else if (isTRUE(suppressWarnings(capabilities("cairo")))) grDevices::cairo_pdf(f, width = w_in, height = h_in)
  else grDevices::pdf(f, width = w_in, height = h_in, useDingbats = FALSE)
}

# One panel: PDF to look at, the drawn panel (grob, .rds) for the figure assembly and its source data.
# The grob holds only what is drawn; a ggplot object would also carry the script's environment.
save_panel <- function(cfg, p, name, w_mm, h_mm, data = NULL) {
  d <- file.path(cfg$data_root, cfg$layout$panels); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  open_pdf(file.path(d, paste0(name, ".pdf")), w_mm / 25.4, h_mm / 25.4)
  g <- if (inherits(p, "patchwork")) patchwork::patchworkGrob(p) else ggplotGrob(p)
  grid::grid.draw(g); dev.off()
  saveRDS(g, file.path(d, paste0(name, ".rds")))
  if (!is.null(data)) save_source(cfg, data, name)
  invisible(g)
}
# A saved panel, ready for patchwork (tags work on it)
load_panel <- function(cfg, name) wrap_elements(full = readRDS(file.path(cfg$data_root, cfg$layout$panels, paste0(name, ".rds"))))

# A whole figure as PDF and PNG (width and height in mm) to results/figures
save_figure <- function(cfg, p, name, w_mm, h_mm) {
  d <- file.path(cfg$data_root, cfg$layout$figures, if (grepl("^Figure[0-9]", name)) "main" else "supplementary")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  open_pdf(file.path(d, paste0(name, ".pdf")), w_mm / 25.4, h_mm / 25.4); print(p); dev.off()
  png(file.path(d, paste0(name, ".png")), width = w_mm / 25.4, height = h_mm / 25.4, units = "in", res = 300); print(p); dev.off()
  invisible(file.path(d, paste0(name, ".pdf")))
}
# Source data of one panel to results/source_data
save_source <- function(cfg, x, name) {
  d <- file.path(cfg$data_root, cfg$layout$source_data); dir.create(d, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(d, paste0(name, if (nrow(x) > 5000) ".csv.gz" else ".csv"))
  write.csv(x, if (grepl("gz$", f)) gzfile(f) else f, row.names = FALSE)
}


# ---- Figure assembly (scripts/figures) --------------------------------------------------------------------
# Layout in mm. R(h, ...) is a row of height h whose items are panels given as name = width, or columns
# C(w, ...) of width w that stack further rows. Panels keep their text size; their plot areas stretch or shrink to
# the space they get, and rows narrower than their container are padded on the right. Tags (a, b, ...) come from
# the panel names (Fig2c -> c, FigS4b -> b, NoteS1a -> a) in reading order; a panel with the same letter as the one
# before it (Fig4e_BACH2, Fig4e_IL1B) is not tagged again.
R <- function(h, ...) structure(list(h = h, items = list(...)), class = "fig_row")
C <- function(w, ...) structure(list(w = w, rows = list(...)), class = "fig_col")
panel_tag <- function(x) { m <- regmatches(x, regexec("^(Fig|FigS|NoteS)[0-9]+([a-z])", x))[[1]]; if (length(m)) m[3] else "" }
assemble_figure <- function(cfg, name, ..., width = 183) {
  prev <- ""
  pan <- function(n) {
    tg <- panel_tag(n); p <- load_panel(cfg, n)
    if (tg != "" && tg != prev) p <- p + labs(tag = tg)
    prev <<- tg; p
  }
  build_row <- function(r, width) {
    ps <- list(); w <- numeric(0)
    for (k in seq_along(r$items)) {
      it <- r$items[[k]]; nm <- names(r$items)[k]
      if (inherits(it, "fig_col")) { ps <- c(ps, list(build_col(it))); w <- c(w, it$w) }
      else { ps <- c(ps, list(pan(nm))); w <- c(w, it) }
    }
    if (sum(w) < width - 0.5) { ps <- c(ps, list(plot_spacer())); w <- c(w, width - sum(w)) }
    wrap_plots(ps, nrow = 1, widths = w)
  }
  build_col <- function(cl) wrap_plots(lapply(cl$rows, build_row, width = cl$w), ncol = 1, heights = sapply(cl$rows, `[[`, "h"))
  rows <- list(...)
  fig <- wrap_plots(lapply(rows, build_row, width = width), ncol = 1, heights = sapply(rows, `[[`, "h")) &
    theme(plot.tag = element_text(size = 8, face = "bold", family = FONT), plot.tag.position = c(0, 1))
  h <- sum(sapply(rows, `[[`, "h"))
  message(sprintf("%s: %d x %d mm -> %s", name, width, round(h), save_figure(cfg, fig, name, width, h)))
  invisible(fig)
}

# Source Data workbook of one figure (Figure1, SuppFig3, SuppNote2): one sheet per panel of that figure (Fig1*, FigS3*,
# NoteS2*), from the data that save_panel() wrote to results/source_data; checked for identifiers before it is written.
write_source_data <- function(cfg, name) {
  d <- file.path(cfg$data_root, cfg$layout$source_data)
  f <- list.files(d, "\\.csv(\\.gz)?$", full.names = TRUE)
  panel <- sub("\\.csv(\\.gz)?$", "", basename(f))
  fig <- ifelse(grepl("^Fig[0-9]", panel), sub("^Fig([0-9]+).*", "Figure\\1", panel),
         ifelse(grepl("^FigS", panel), sub("^FigS([0-9]+).*", "SuppFig\\1", panel), sub("^NoteS([0-9]+).*", "SuppNote\\1", panel)))
  i <- which(fig == name); if (!length(i)) stop("no source data for ", name, " in ", d)
  i <- i[order(panel[i])]
  sheets <- setNames(lapply(f[i], function(x) read.csv(if (grepl("gz$", x)) gzfile(x) else x, check.names = FALSE)), panel[i])
  check_no_ids(cfg, sheets)
  title <- sprintf("Source data, %s", sub("^Figure", "Figure ", sub("^SuppFig", "Supplementary Figure ", sub("^SuppNote", "Supplementary Note ", name))))
  w <- write_workbook(file.path(d, "workbooks", paste0("SourceData_", name, ".xlsx")), sheets,
                      paste0("Data plotted in panel ", sub("^(Fig|FigS|NoteS)[0-9]+", "", panel[i])), title)
  message(sprintf("%s: %d panels -> %s", name, length(i), basename(w)))
  invisible(w)
}
