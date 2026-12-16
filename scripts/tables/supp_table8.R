# supp_table8.R - Supplementary Table 8. Cell-cell communication (CellChat 2.2.0) and the MIF axis per donor.
# One workbook; its first sheet lists the sheets. Checked against metadata/sensitive_ids.txt before it is written.
# In : results/scrna/10_cellchat/{totals.csv, pathway_flow.csv, roles.csv, mif_roles.csv, ligand_detection.csv,
#      communications.csv.gz}; results/scrna/7_pseudobulk_de/{mif_axis_stats.csv, mif_axis_donor.csv}
# Out: results/tables/supplementary/SuppTable8.xlsx
repo <- Sys.getenv("HIAC_REPO", ".")
source(file.path(repo, "R", "config.R"))
cfg <- hiac_config(repo)

write_supp_workbook(cfg, "SuppTable8",
  title = "Supplementary Table 8. Cell-cell communication (CellChat 2.2.0) and the MIF axis per donor",
  sheets = list(
    totals = read_result(cfg, "scrna", "10_cellchat", "totals.csv"),
    pathway_flow = read_result(cfg, "scrna", "10_cellchat", "pathway_flow.csv"),
    roles = read_result(cfg, "scrna", "10_cellchat", "roles.csv"),
    mif_roles = read_result(cfg, "scrna", "10_cellchat", "mif_roles.csv"),
    ligand_detection = read_result(cfg, "scrna", "10_cellchat", "ligand_detection.csv"),
    communications = read_result(cfg, "scrna", "10_cellchat", "communications.csv.gz"),
    mif_axis_stats = read_result(cfg, "scrna", "7_pseudobulk_de", "mif_axis_stats.csv"),
    mif_axis_donor = read_result(cfg, "scrna", "7_pseudobulk_de", "mif_axis_donor.csv")),
  about = c(
    "Number and strength of interactions per group",
    "Information flow per pathway (HIGH, LOW, paired Wilcoxon P)",
    "Outgoing and incoming strength per cell type",
    "MIF sent and received per cell type",
    "Detection of ligands and receptors",
    "All inferred ligand-receptor pairs (scrna/10_cellchat.R)",
    "MIF, CD74 and CXCR4 per donor vs mGFR, with DESeq2 estimates",
    "Donor-level log2 CPM (scrna/7_pseudobulk_de.R)"))
