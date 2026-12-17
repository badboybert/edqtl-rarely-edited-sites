suppressMessages(library(readxl))
f <- "data/edqtl/M5.xlsx"
print(excel_sheets(f))
for (s in c("edQTL_gwas_coloc","eQTL_gwas_coloc")) {
  raw <- read_excel(f, sheet=s, col_names=FALSE, col_types="text", n_max=12, .name_repair="minimal")
  print(as.data.frame(raw))
}
