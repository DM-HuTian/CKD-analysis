# Locate the naive CD8 annotation
m <- obj@meta.data

for (col in c("final_celltype", "customclassif", "singleR_label", "singleR_pruned")) {
  cat("\n==========", col, "==========\n")
  print(sort(table(m[[col]]), decreasing = TRUE))
}

cat("\n########## labels containing naive / CD8 ##########\n")
for (col in c("final_celltype", "customclassif", "singleR_label", "singleR_pruned")) {
  hits <- grep("naive|CD8|Naive", unique(as.character(m[[col]])), value = TRUE, ignore.case = TRUE)
  cat(col, ":", if (length(hits)) paste(hits, collapse = " | ") else "-none-", "\n")
}

cat("\n########## existing result tables ##########\n")
print(list.files("~/brain/HIAC_v2_output", recursive = TRUE, pattern = "csv$|tsv$|txt$"))
