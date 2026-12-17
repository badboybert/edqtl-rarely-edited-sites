suppressMessages(library(ieugwasr))
tok <- Sys.getenv("OPENGWAS_JWT")
cat("OPENGWAS_JWT set:", nchar(tok) > 0, "  (nchar=", nchar(tok), ")\n", sep="")
cat("--- trying associations() for rs599839 in CAD ebi-a-GCST005195 ---\n")
out <- tryCatch(
  ieugwasr::associations(variants = "rs599839", id = "ebi-a-GCST005195"),
  error = function(e) paste("ERR:", conditionMessage(e)))
print(out)
cat("--- gwasinfo (metadata, unauth-friendly) ---\n")
info <- tryCatch(ieugwasr::gwasinfo("ebi-a-GCST005195"),
  error = function(e) paste("ERR:", conditionMessage(e)))
print(info)
