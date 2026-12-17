# Addition 6 re-derivation: fragility figures read from this run's own tables.
suppressMessages(library(data.table)); root <- commandArgs(TRUE)[1]; out <- file.path(root, "results/phase4/t12/addition6/verify")
E <- fread(file.path(out, "a_entering_tests.tsv"), sep = "\t", quote = ""); p <- E[pattern == TRUE]
cat("pattern tests", nrow(p), "; distinct leads", uniqueN(p$lead), "; distinct lead x tissue", uniqueN(p[, paste(lead, tissue)]), "; distinct host gene x outcome", uniqueN(p[, paste(host_symbol, outcome)]),
    "; distinct host gene x tissue", uniqueN(p[, paste(host_symbol, tissue)]), "\n")
print(p[, .(tests = .N, sites = uniqueN(paste(tissue, editing_site)), leads = uniqueN(lead), tissues = paste(sort(unique(tissue)), collapse = ","), outcomes = paste(sort(unique(outcome)), collapse = ","),
            tiers = paste(names(table(tier_1e5)), table(tier_1e5), sep = "=", collapse = " "), cons = sum(tier_1e6 %in% c("Strong", "Moderate")), max_H4_cons = max(H4_1e6)), by = host_symbol][order(-tests)])
cat("without the three largest genes: pattern tests", nrow(p[!(host_symbol %in% c("LARS", "WHAMM", "RAB29"))]), "of entering", nrow(E[!(host_symbol %in% c("LARS", "WHAMM", "RAB29"))]), "\n")
cat("without Adipose-Subcutaneous: pattern tests", nrow(p[tissue != "Adipose-Subcutaneous"]), "of entering", nrow(E[tissue != "Adipose-Subcutaneous"]), "\n")
cat("entering tests by tissue:\n"); print(E[, .(entering = .N, pattern = sum(pattern)), by = tissue][order(-entering)])
cat("rarely edited / same:\n"); print(E[site_class == "rarely edited" & direction == "same", .(host_symbol, tissue, editing_site, outcome, tier_1e5, tier_1e6, zero_share)])
cat("other-class entering tests: median range", range(E[site_class == "other", median]), "; zero share of rarely edited entering tests: range", range(E[site_class == "rarely edited", zero_share]), "\n")
U <- fread(file.path(out, "c_units.tsv"), sep = "\t", quote = ""); a <- U[assessable == TRUE]
cat("published assessable pairs", nrow(a), "; with one assessable site-in-tissue", sum(a$n_assessable == 1), "; mixed (some not all)", sum(a$n_pattern > 0 & a$n_pattern < a$n_assessable), "\n")
cat("pattern-every pairs: genes", uniqueN(a[pattern_every == TRUE, gene_name]), "; pattern-any: genes", uniqueN(a[pattern_any == TRUE, gene_name]), "; assessable genes", uniqueN(a$gene_name), "\n")
cat("height+BMI share of pattern-every:", sum(a[pattern_every == TRUE, trait %in% c("height", "body mass index")]), "of", sum(a$pattern_every), "; of assessable:", sum(a$trait %in% c("height", "body mass index")), "of", nrow(a), "\n")
cat("site-identifier units by group:\n"); print(U[kind == "site identifier", .N, by = group])
cat("TNFRSF14 units:\n"); print(U[gene_name %in% c("TNFRSF14", "TNFRSF14-AS1", "TRAP1")])
